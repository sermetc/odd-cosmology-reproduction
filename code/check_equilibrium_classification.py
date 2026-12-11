#!/usr/bin/env python3
"""Consistency checks for finite and boundary equilibria.

This script consolidates the finite-branch, source-point, and compactified
boundary checks. It tests
raw algebraic coverage, physical-domain filtering, residual curvature, and
whether the no-source statement is only finite/audited-chart scoped.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
R = sp.Rational


def load_module(name: str, relpath: str):
    path = ROOT / relpath
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


base = load_module("classify_base_system_for_referee", "code/classify_base_system.py")
single = load_module("classify_single_extensions_for_referee", "code/classify_single_extensions.py")
multi = load_module("classify_multi_extensions_for_referee", "code/classify_multi_extensions.py")
compact = load_module(
    "check_compactified_source_points_for_referee",
    "code/check_compactified_source_points.py",
)
finite_certificate = load_module(
    "certify_finite_inventory_for_referee",
    "code/certify_finite_inventory.py",
)


def is_positive(expr: sp.Expr) -> bool:
    try:
        return bool(sp.simplify(expr) > 0)
    except TypeError:
        return False


def is_unstable_node(eigenvalues: list[sp.Expr]) -> bool:
    return all(is_positive(eig) for eig in eigenvalues)


def base_rows() -> list[dict[str, object]]:
    x, omega_h = sp.symbols("x Omega_h")
    x_prime = (6 - 4 * x) * omega_h - 2 * x + 4 * x**2 - R(4, 3) * x**3
    omega_h_prime = omega_h * (-4 + 4 * x - R(8, 3) * x**2 - 8 * omega_h)
    omega_k = 1 - omega_h - 2 * x + R(2, 3) * x**2
    hdot = 4 * omega_h - 1 - 2 * x + R(4, 3) * x**2
    jacobian = sp.Matrix([x_prime, omega_h_prime]).jacobian([x, omega_h])
    rows = []
    for sol in sp.solve([x_prime, omega_h_prime], [x, omega_h], dict=True):
        subs = {x: sp.simplify(sol[x]), omega_h: sp.simplify(sol[omega_h])}
        eigs = []
        for eig, mult in sp.simplify(jacobian.subs(subs)).eigenvals().items():
            eigs.extend([sp.simplify(eig)] * mult)
        ok = sp.simplify(omega_k.subs(subs))
        constraint = sp.simplify(subs[omega_h] + ok + 2 * subs[x] - R(2, 3) * subs[x] ** 2 - 1)
        assert constraint == 0
        rows.append(
            {
                "variables": {"x": subs[x], "Omega_h": subs[omega_h]},
                "Omega_k": ok,
                "q": sp.simplify(-1 - hdot.subs(subs)),
                "eigenvalues": eigs,
                "physical": bool(subs[omega_h] >= 0),
                "negative_flux": bool(subs[omega_h] < 0),
            }
        )
    return rows


def single_rows(label: str, w: sp.Expr, lam: sp.Expr) -> list[dict[str, object]]:
    return single.classify_component(label, w, lam)


def multi_rows(inventory: str, labels: tuple[str, ...]) -> list[dict[str, object]]:
    rows = [multi.classify(fixed_set, labels) for fixed_set in multi.fixed_sets()[inventory]]
    variables, equations, _, _ = multi.system_for(labels)
    raw_solutions = sp.solve(equations, variables, dict=True)
    assert len(raw_solutions) == multi.expected_raw_solution_counts()[inventory]
    return rows


def physical_status(row: dict[str, object]) -> bool:
    status = str(row.get("status", ""))
    return status.startswith("physical")


def omega_h_value(row: dict[str, object]) -> sp.Expr:
    if "Omega_h" in row:
        return sp.simplify(row["Omega_h"])
    return sp.simplify(row["variables"]["Omega_h"])


def count_sources(rows: list[dict[str, object]]) -> tuple[int, int]:
    physical_sources = 0
    negative_flux_sources = 0
    for row in rows:
        eigs = list(row["eigenvalues"])
        if not is_unstable_node(eigs):
            continue
        if physical_status(row) or row.get("physical") is True:
            physical_sources += 1
        if row.get("negative_flux") is True or bool(omega_h_value(row) < 0):
            negative_flux_sources += 1
    return physical_sources, negative_flux_sources


def main() -> None:
    finite_ledger = finite_certificate.build_ledger()
    assert finite_ledger["totals"]["raw_solver_branches"] == 68
    assert finite_ledger["totals"]["canonical_physical_sets"] == 40
    assert finite_ledger["totals"]["unmapped_raw_branches"] == 0
    assert finite_ledger["totals"]["multiply_mapped_raw_branches"] == 0

    inventories: dict[str, list[dict[str, object]]] = {
        "base": base_rows(),
        "m": single_rows("m", sp.Integer(0), sp.Integer(1)),
        "r": single_rows("r", R(1, 3), sp.Integer(0)),
        "Lambda": single_rows("Lambda", sp.Integer(-1), sp.Integer(4)),
        "m+r": multi_rows("m+r", ("m", "r")),
        "m+Lambda": multi_rows("m+Lambda", ("m", "Lambda")),
        "r+Lambda": multi_rows("r+Lambda", ("r", "Lambda")),
        "m+r+Lambda": multi_rows("m+r+Lambda", ("m", "r", "Lambda")),
    }

    expected_raw_counts = {
        "base": 4,
        "m": 7,
        "r": 7,
        "Lambda": 7,
        "m+r": 10,
        "m+Lambda": 10,
        "r+Lambda": 10,
        "m+r+Lambda": 13,
    }
    expected_physical_sets = {
        "base": 3,
        "m": 4,
        "r": 4,
        "Lambda": 5,
        "m+r": 5,
        "m+Lambda": 6,
        "r+Lambda": 6,
        "m+r+Lambda": 7,
    }

    print("Finite-branch classification")
    print("inventory raw physical_sets physical_sources negative_flux_sources")
    for name, rows in inventories.items():
        raw_count = expected_raw_counts[name]
        physical_rows = [row for row in rows if physical_status(row) or row.get("physical") is True]
        physical_source_count, negative_flux_source_count = count_sources(rows)
        assert len(physical_rows) == expected_physical_sets[name], (name, len(physical_rows))
        assert physical_source_count == 0, name
        assert negative_flux_source_count >= 1, name
        for row in physical_rows:
            assert omega_h_value(row) == 0, (name, row)
        print(
            f"{name} {raw_count} {len(physical_rows)} "
            f"{physical_source_count} {negative_flux_source_count}"
        )

    # Dust+radiation coexistence line has no nonnegative simultaneous domain.
    omega_m = sp.symbols("Omega_m", real=True)
    omega_r_line = -omega_m / 2 - R(2, 3)
    assert sp.solve_univariate_inequality(omega_r_line >= 0, omega_m) == (omega_m <= -R(4, 3))

    # Lambda coexistence families are closed and coasting on their physical domains.
    for inventory in ("m+Lambda", "r+Lambda", "m+r+Lambda"):
        rows = inventories[inventory]
        family = rows[0]
        assert str(family["q"]) == "0"
        assert str(family["stability"]) == "non-hyperbolic"

    # Compactified large-|x| charts have saddle spectra; density charts are
    # non-hyperbolic; the weighted nonzero flux branch is negative.
    for labels in [(), ("m",), ("r",), ("Lambda",), ("m", "r"), ("m", "Lambda"), ("r", "Lambda"), ("m", "r", "Lambda")]:
        for sign in (1, -1):
            result = compact.large_x_chart(labels, sign)
            mu = sp.symbols("mu")
            assert result["charpoly"].subs(mu, R(4, 3)) == 0
            assert result["charpoly"].subs(mu, -R(4, 3)) == 0
        for dominant in ("h",) + labels:
            result = compact.density_poincare_chart(labels, dominant)
            assert result["jacobian"] == sp.zeros(*result["jacobian"].shape)

    for sign in (1, -1):
        result = compact.weighted_large_x_negative_flux_branch(sign)
        assert -R(1, 3) in result["branches"]

    compactified_ledger = compact.build_compactified_ledger()
    assert compactified_ledger["totals"]["weighted_density_charts"] == 20
    assert compactified_ledger["totals"]["regular_physical_weighted_chart_sets"] == 7
    assert compactified_ledger["totals"]["physical_hyperbolic_sources"] == 0

    print("finite solver-to-ledger coverage: PASS")
    print("m+r coexistence nonnegative-domain check: PASS")
    print("Lambda coexistence family checks: PASS")
    print("complete compactified ordinary-chart checks: PASS")
    print("PASS")


if __name__ == "__main__":
    main()
