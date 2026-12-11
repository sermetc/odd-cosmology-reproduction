"""Flat trajectories and flux-free displacements in Einstein-frame e-folds."""

from math import exp, log, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp


POWERS = np.array([2., 3., 6.])  # radiation, dust, w=-1 relative to the stiff sector


def edge_initial_data(log_inverse_distance, flux):
    distance = exp(-log_inverse_distance)
    edge = (3 - sqrt(3 + 6 * flux)) / 2
    # The distance can be far smaller than a floating-point spacing at the edge.
    budget = distance * (2 - 4 * edge / 3 + 2 * distance / 3)
    return edge - distance, budget


def matter_histories(initial_fractions):
    """Evaluate f_m and string-frame Omega_m on the same Einstein-frame clock."""
    flux = 0.3
    x_edge, edge_budget = edge_initial_data(60., flux)
    s = np.linspace(0., 32., 641)
    weights = initial_fractions[:, None] * np.exp(POWERS[:, None] * s)
    fractions = weights / weights.sum(axis=0)
    result = {"s": s.tolist(), "f_m": fractions[1].tolist(), "initial_flux": flux,
              "near_edge_log_inverse_distance": 60.}
    for label, velocity, budget in (("ordinary_history", 0., 1. - flux),
                                     ("near_edge_history", x_edge, edge_budget)):
        stiff = velocity**2 / 3 + flux
        root = sqrt(3 * stiff)
        # u is the integral of dt_E / a_E^3 in units fixed at the initial time.
        def affine_time(efolds, _):
            total = stiff + budget * np.dot(initial_fractions, np.exp(POWERS * efolds))
            return [1 / sqrt(total)]

        sol = solve_ivp(affine_time, (s[0], s[-1]), [0.], t_eval=s, method="DOP853",
                        rtol=1e-12, atol=1e-13, max_step=0.1)
        if not sol.success:
            raise RuntimeError(sol.message)
        total = stiff + budget * weights.sum(axis=0)
        # Integrated dilaton momentum conservation on the critical line.
        momentum = root * np.tanh(2 * root * sol.y[0] + np.arctanh(velocity / root))
        dphi_ds = momentum / np.sqrt(total)
        omega_m = budget * weights[1] / (total * (1 + dphi_ds)**2)
        result[label] = {"initial_budget": budget, "Omega_m": omega_m.tolist(),
                         "sampled_peak_Omega_m": float(max(omega_m))}
    bound = sqrt(edge_budget) * initial_fractions[1] / (2 * sqrt((x_edge*x_edge/3 + flux) * initial_fractions[2]))
    assert max(result["near_edge_history"]["Omega_m"]) <= bound < 0.001653
    assert result["ordinary_history"]["sampled_peak_Omega_m"] > 0.99
    result["near_edge_history"]["uniform_upper_bound_Omega_m"] = bound
    return result


def flux_free_displacement(log_inverse_distance, initial_fractions):
    velocity, budget = edge_initial_data(log_inverse_distance, 0.)
    log_kinetic = log(velocity**2 / 3)
    log_densities = log(budget) + np.log(initial_fractions)

    def integrand(s):
        log_total = np.logaddexp.reduce(np.r_[log_kinetic, log_densities + POWERS * s])
        return velocity * exp(-log_total / 2)

    return quad(integrand, 0., np.inf, epsabs=2e-11, epsrel=1e-11, limit=300)[0]


def edge_slopes(initial_fractions):
    log_distances = np.linspace(4., 82., 100)
    width = 0.05
    slopes = [(flux_free_displacement(v + width, initial_fractions)
               - flux_free_displacement(v - width, initial_fractions)) / (2 * width)
              for v in log_distances]
    assert abs(slopes[-1] - sqrt(3)/6) < 1e-5
    return {"ln_inv_d": log_distances.tolist(), "local_slopes": slopes,
            "limiting_slope": sqrt(3)/6}
