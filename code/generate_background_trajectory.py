#!/usr/bin/env python3
"""Exact GR-submanifold orbit data for the flat cosmological system.

Writes BACKGROUND-TRAJECTORY.json only; the orbit is plotted as the GR
reference curve by code/generate_fullsystem_orbits.py.

No numerical ODE solver is needed.  On x=Omega_h=Omega_k=0 the
GR-compatible triple inventory reduces exactly to the normalized flat
radiation--matter--w=-1 background system.
"""

from __future__ import annotations

import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PAPER_DIR = ROOT
JSON_OUTPUT = PAPER_DIR / "BACKGROUND-TRAJECTORY.json"


def fractions(N: float, omega_r0: float, omega_m0: float, omega_l0: float):
    raw_r = omega_r0 * math.exp(-4 * N)
    raw_m = omega_m0 * math.exp(-3 * N)
    raw_l = omega_l0
    total = raw_r + raw_m + raw_l
    omega_r = raw_r / total
    omega_m = raw_m / total
    omega_l = raw_l / total
    q = -1.0 + 2.0 * omega_r + 1.5 * omega_m
    return omega_r, omega_m, omega_l, q


def derivative_residuals(omega_r: float, omega_m: float, omega_l: float):
    # Analytic derivatives of normalized weights.
    common = 4.0 * omega_r + 3.0 * omega_m
    analytic = (
        omega_r * (-4.0 + common),
        omega_m * (-3.0 + common),
        omega_l * common,
    )
    # autonomous field at x=Omega_h=0.
    A = -0.5 * omega_m - omega_r + omega_l - 1.0
    autonomous = (
        omega_r * (-4.0 - 2.0 * A),
        omega_m * (-3.0 - 2.0 * A),
        omega_l * (-2.0 * A),
    )
    return tuple(lhs - rhs for lhs, rhs in zip(analytic, autonomous))


def acceleration_transition(omega_r0: float, omega_m0: float, omega_l0: float) -> float:
    left, right = -2.0, 0.0
    for _ in range(100):
        middle = 0.5 * (left + right)
        q_middle = fractions(middle, omega_r0, omega_m0, omega_l0)[3]
        if q_middle > 0.0:
            left = middle
        else:
            right = middle
    return 0.5 * (left + right)


def main() -> None:
    import run_output as report

    report.heading("GR reference trajectory")
    omega_r0 = 1.0e-4
    omega_m0 = 0.3
    omega_l0 = 1.0 - omega_r0 - omega_m0
    n_min, n_max, step = -12.0, 2.0, 0.02
    count = int(round((n_max - n_min) / step)) + 1
    samples = []
    max_residual = 0.0
    for index in range(count):
        N = n_min + index * step
        omega_r, omega_m, omega_l, q = fractions(N, omega_r0, omega_m0, omega_l0)
        residuals = derivative_residuals(omega_r, omega_m, omega_l)
        max_residual = max(max_residual, *(abs(value) for value in residuals))
        assert abs(omega_r + omega_m + omega_l - 1.0) < 5.0e-15
        assert min(omega_r, omega_m, omega_l) >= 0.0
        samples.append({"N": N, "Omega_r": omega_r, "Omega_m": omega_m, "Omega_Lambda": omega_l, "q": q})
    assert max_residual < 5.0e-15

    equality_rm = math.log(omega_r0 / omega_m0)
    equality_ml = math.log(omega_m0 / omega_l0) / 3.0
    acceleration_N = acceleration_transition(omega_r0, omega_m0, omega_l0)
    # Omega_m' = Omega_m (Omega_r - 3 Omega_Lambda) on this submanifold, so the
    # matter fraction peaks exactly where Omega_r = 3 Omega_Lambda.
    peak_N = -0.25 * math.log(3.0 * omega_l0 / omega_r0)
    peak_r, peak_m, peak_l, peak_q = fractions(peak_N, omega_r0, omega_m0, omega_l0)
    assert max(row["Omega_m"] for row in samples) <= peak_m + 1.0e-12
    matter_peak = {"N": peak_N, "Omega_r": peak_r, "Omega_m": peak_m, "Omega_Lambda": peak_l, "q": peak_q}
    payload = {
        "schema_version": 1,
        "subject": "Exact representative GR-compatible background orbit",

        "invariant_submanifold": {"x": 0, "Omega_h": 0, "Omega_k": 0},
        "seed_at_N_0": {"Omega_r": omega_r0, "Omega_m": omega_m0, "Omega_Lambda": omega_l0},
        "exact_solution": {
            "E2": "Omega_r0 exp(-4N) + Omega_m0 exp(-3N) + Omega_Lambda0",
            "Omega_r": "Omega_r0 exp(-4N) / E2",
            "Omega_m": "Omega_m0 exp(-3N) / E2",
            "Omega_Lambda": "Omega_Lambda0 / E2",
            "q": "-1 + 2 Omega_r + 3 Omega_m / 2",
        },
        "equality_efolds": {"radiation_matter": equality_rm, "matter_w_minus_1": equality_ml},
        "acceleration_transition_efold": acceleration_N,
        "matter_peak": matter_peak,
        "verification": {
            "maximum_autonomous_equation_residual": max_residual,
            "nonnegativity": "PASS",
            "flat_constraint": "PASS",
            "x_and_flux_invariance": "exact",
        },
        "interpretation_limit": "Existence of one exact physical background sequence on an invariant zero-flux, constant-dilaton, flat submanifold; not a basin, genericity, perturbative-stability, or positive-flux result.",
        "effective_theory_limit": "Weak coupling can be maintained because x=0 makes phi constant. Low curvature must be imposed through the absolute H normalization on the finite segment used; the N->-infinity radiation asymptote eventually leaves any fixed low-curvature regime.",
        "samples": samples,
    }

    JSON_OUTPUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    report.table(("Event", "N"), [
        ("Radiation-matter equality", f"{equality_rm:.8f}"),
        ("Matter-vacuum equality", f"{equality_ml:.8f}"),
        ("Acceleration transition", f"{acceleration_N:.8f}"),
        ("Peak matter fraction", f"{matter_peak['N']:.6f}"),
    ])
    report.info(f"Peak Omega_m = {matter_peak['Omega_m']:.8f}")
    report.info(f"Maximum autonomous residual = {max_residual:.3e}")
    report.written(JSON_OUTPUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
