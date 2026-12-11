"""Flat-universe trajectory solver shared by the analysis and interactive plots."""

import numpy as np
from scipy.integrate import solve_ivp

XM = (3 - np.sqrt(3)) / 2
XP = (3 + np.sqrt(3)) / 2
N0, N1 = -20.0, 12.0          # integration range; finite stop for the time-domain integration
REF = (1.0e-4, 0.3, 0.6999)   # (Omega_r, Omega_m, Omega_Lambda) of the GR reference at N = 0


def gr_fractions(n):
    w = np.array([REF[0] * np.exp(-4 * n), REF[1] * np.exp(-3 * n), REF[2] * np.ones_like(n)])
    return w / w.sum(axis=0)  # rows: r, m, Lambda


def flat_budget(x0, h0):
    """Sum of ordinary densities on the flat surface Omega_k = 0."""
    return 1 - h0 - 2 * x0 + 2 / 3 * x0**2


def sheet_edge(h0):
    """Largest x0 on the lower flat sheet for given Omega_h0."""
    return 1.5 * (1 - np.sqrt(1 - 2 / 3 * (1 - h0)))


def reduced_rhs(N, y):
    """Exact flat dynamics in (x, ln Omega_h, phi); densities from the GR fractions."""
    x, lh, phi = y
    h = np.exp(lh)
    budget = 1 - h - 2 * x + 2 / 3 * x**2
    fr, fm, fl = gr_fractions(np.array(N - phi))
    hn = 4 * h + budget * (-fm / 2 - fr + fl) - 1 - 2 * x + 4 / 3 * x**2
    return [6 * h - 3 * x + 2 * x**2 - x * hn, -2 * (3 + hn), x]


class Orbit:
    """Flat orbit of the triple configuration from the exact reduced system."""

    def __init__(self, x0, h0, rtol=1e-11):
        assert flat_budget(x0, h0) > 0, (x0, h0)
        self.x0, self.h0 = x0, h0
        # Omega_h0 = 0 is the invariant flux-free plane; ln(0) is replaced by a
        # value so small that the flux term never contributes.
        y0 = [x0, np.log(h0) if h0 > 0 else -800.0, 0.0]
        sol = solve_ivp(reduced_rhs, (N0, N1), y0, method="DOP853", rtol=rtol, atol=1e-12,
                        dense_output=True, max_step=0.05)
        assert sol.status == 0, (x0, h0)
        self.sol = sol
        self.N = sol.t
        self.x, lh, self.phi = sol.y
        self.h = np.exp(lh)
        budget = 1 - self.h - 2 * self.x + 2 / 3 * self.x**2
        assert budget.min() > -1e-12, (x0, h0, budget.min())
        self.r, self.m, self.L = budget * gr_fractions(self.N - self.phi)
        self.delta_phi = float(self.phi[-1])

    def fractions(self):
        total = self.r + self.m + self.L
        return self.r / total, self.m / total, self.L / total

    def outcome(self):
        if abs(self.x[-1]) < 1e-4 and self.L[-1] > 1 - 1e-4:
            return "L5"
        if abs(self.x[-1] - XP) < 1e-4:
            return "V+"
        return "other"
