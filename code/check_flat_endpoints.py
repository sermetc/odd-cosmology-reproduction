"""Check the flat-sheet identities, orbit grid, and both plotted dust histories."""

from collections import Counter
from math import exp, sqrt
from pathlib import Path
import json

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import run_output as report


def check_identities():
    x, h, m, r, vacuum, w = sp.symbols("x h m r vacuum w")
    hdot = 4*h - m/2 - r + vacuum - 1 - 2*x + 4*x**2/3
    dx = 6*h - 3*x + 2*x**2 - x*hdot
    dh = -2*(3 + hdot)*h
    stiff = h + x**2/3
    dstiff = dh + 2*x*dx/3
    curvature = 1 - 2*x + 2*x**2/3 - h - m - r - vacuum
    dlog_fluid = -3*(1 + w) + (1 + 3*w)*x - 2*hdot
    residuals = [
        dstiff + (12*h + 3*m + 2*r + 6*vacuum + 4*curvature)*stiff,
        dlog_fluid*stiff - dstiff - 3*(1 - w)*(1 - x)*stiff,
        dh*stiff - h*dstiff + 4*x*h*stiff,
        (1 - x)**2 - curvature - stiff - m - r - vacuum,
    ]
    assert all(sp.expand(expression) == 0 for expression in residuals)


def integrate(sheet, initial_densities, *, end=12.0):
    """Evolve each positive density in log coordinates and reconstruct x from flatness."""
    active = initial_densities > 0

    def unpack(log_densities):
        densities = np.zeros(4)
        densities[active] = np.exp(log_densities)
        x = (3 + sheet * sqrt(3 + 6 * sum(densities))) / 2
        return x, densities

    def rhs(n, logs):
        x, (h, m, r, vacuum) = unpack(logs)
        hdot = 6*h + 1.5*m + r + 3*vacuum + 2*x - 3
        rates = np.array([-6, -3 + x, -4 + 2*x, -2*x])
        return (rates - 2 * hdot)[active]

    sol = solve_ivp(rhs, (-20, end), np.log(initial_densities[active]), method="DOP853",
                    rtol=1e-10, atol=1e-12, max_step=0.25)
    if not sol.success:
        raise RuntimeError(sol.message)
    x, densities = unpack(sol.y[:, -1])
    return np.r_[x, densities]


def check_figure_histories():
    """Directly evolve log densities in s on the flat lower sheet to check Fig. 2(c)."""
    data_path = Path(__file__).resolve().parents[1] / "FULL-SYSTEM-ORBITS.json"
    histories = json.loads(data_path.read_text())["matter_histories"]
    clock = np.array(histories["s"])
    ordinary = np.array([0.3 * exp(60), 1.e-4 * exp(80), 0.6999])  # dust, radiation, vacuum
    fractions = ordinary / ordinary.sum()
    flux = 0.3
    distance = exp(-60)
    edge_budget = distance * (2 * sqrt(3 + 6 * flux) / 3 + 2 * distance / 3)

    def rates(s, logs):
        h, m, r, vacuum = np.exp(logs)
        total = h + m + r + vacuum
        x = 3 * (1 - total) / (3 + sqrt(3 + 6 * total))
        hdot = 6*h + 1.5*m + r + 3*vacuum + 2*x - 3
        return (np.array([-6, -3 + x, -4 + 2*x, -2*x]) - 2*hdot) / (1 - x)

    for name, budget in (("ordinary_history", 0.7), ("near_edge_history", edge_budget)):
        initial = np.log(np.r_[flux, budget * fractions])
        solution = solve_ivp(rates, (clock[0], clock[-1]), initial, t_eval=clock,
                             method="DOP853", rtol=1e-11, atol=1e-12, max_step=0.1)
        if not solution.success:
            raise RuntimeError(solution.message)
        dust, radiation, vacuum = np.exp(solution.y[1:])
        ordinary_fraction = dust / (dust + radiation + vacuum)
        dust_error = np.max(np.abs(dust - histories[name]["Omega_m"]))
        fraction_error = np.max(np.abs(ordinary_fraction - histories["f_m"]))
        assert max(dust_error, fraction_error) < 1e-9, (name, dust_error, fraction_error)
        report.passed(name.replace("_", " ").capitalize(),
                      f"max dust error {dust_error:.3g}, fraction error {fraction_error:.3g}")


def main():
    report.heading("Flat-sheet endpoints")
    check_identities()
    report.passed("All four symbolic residuals vanish")
    check_figure_histories()
    x_minus, x_plus = (3 - sqrt(3)) / 2, (3 + sqrt(3)) / 2
    # Ordering throughout is flux, dust, radiation, and the w=-1 fluid.
    ordinary = np.array([0.3*np.exp(60), 1.e-4*np.exp(80), 0.6999])
    fractions = ordinary / sum(ordinary)
    l5 = [0, 0, 0, 0, 1]
    v_plus = [x_plus, 0, 0, 0, 0]
    counts = Counter()
    worst = {-1: 0., 1: 0.}
    for h in (0., 0.01, 0.1, 0.3, 0.6, 0.9):
        edge = (3 - sqrt(3 + 6*h)) / 2
        lower = np.r_[np.linspace(-8, 0, 9), np.linspace(0, edge - 1e-3, 8)[1:]]
        for sheet, grid, endpoint in ((-1, lower, l5), (1, np.linspace(x_plus + 0.05, 8, 6), v_plus)):
            for x in grid:
                budget = 1 - h - 2*x + 2*x*x/3
                if budget <= 0:
                    continue
                result = integrate(sheet, np.r_[h, budget * fractions])
                distance = max(abs(result - endpoint))
                assert distance < 1e-4, (sheet, x, h, result)
                counts[sheet] += 1
                worst[sheet] = max(worst[sheet], distance)
    assert counts == {-1: 96, 1: 32}
    report.group("Endpoints at N = 12")
    for sheet, label in ((-1, "Lower"), (1, "Upper")):
        report.passed(f"{label} sheet   {counts[sheet]} trajectories",
                      f"max coordinate error {worst[sheet]:.3e}")
    for initial, endpoint in (([0.3, 0.2, 0.4, 0], [0, 0, 1, 0, 0]),
                              ([0.3, 0, 0.4, 0], [0, 0, 0, 1, 0]),
                              ([0.3, 0, 0, 0], [x_minus, 0, 0, 0, 0])):
        result = integrate(-1, np.array(initial), end=40.)
        assert max(abs(result - endpoint)) < 1e-9, (initial, result)
    report.passed("Dust, radiation and ordinary-vacuum lower-sheet faces")


if __name__ == "__main__":
    main()
