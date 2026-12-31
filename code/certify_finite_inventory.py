#!/usr/bin/env python3
"""Machine-check the finite fixed-set inventory.

The certificate is stronger than a raw branch-count comparison.  Every
solution returned by SymPy is mapped to exactly one canonical fixed point,
parameterized fixed set, or explicit physical-domain exclusion.  Solver
representatives that are endpoints of a parameterized family are recorded as
contained representatives rather than counted as additional fixed sets.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
PAPER_DIR = ROOT
JSON_OUTPUT = PAPER_DIR / "FINITE-BRANCH-LEDGER.json"
R = sp.Rational


def load_module(name: str, relative_path: str):
    path = ROOT / relative_path
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


single = load_module("single_certificate", "code/classify_single_extensions.py")
multi = load_module("multi_certificate", "code/classify_multi_extensions.py")


def text(expr: Any) -> str:
    if isinstance(expr, sp.Basic):
        return sp.sstr(sp.factor(expr))
    return str(expr)


def serialized_mapping(mapping: dict[sp.Symbol, sp.Expr]) -> dict[str, str]:
    return {str(symbol): text(value) for symbol, value in mapping.items()}


def serialized_row(row: dict[str, Any]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in row.items():
        if isinstance(value, dict):
            result[key] = {str(k): text(v) for k, v in value.items()}
        elif isinstance(value, (list, tuple)):
            result[key] = [text(item) for item in value]
        elif isinstance(value, sp.Basic):
            result[key] = text(value)
        else:
            result[key] = value
    return result


def exact_gate(values: dict[str, sp.Expr]) -> tuple[bool, list[str]]:
    failures: list[str] = []
    for name, value in values.items():
        if not name.startswith("Omega_") or name == "Omega_k":
            continue
        simplified = sp.simplify(value)
        if simplified.is_negative is True:
            failures.append(f"{name} < 0")
        elif simplified.is_nonnegative is not True:
            raise AssertionError(f"undecidable exact physical gate for {name}={simplified}")
    return not failures, failures


def base_certificate() -> dict[str, Any]:
    x, omega_h = sp.symbols("x Omega_h")
    x_prime = (6 - 4 * x) * omega_h - 2 * x + 4 * x**2 - R(4, 3) * x**3
    omega_h_prime = omega_h * (-4 + 4 * x - R(8, 3) * x**2 - 8 * omega_h)
    omega_k = 1 - omega_h - 2 * x + R(2, 3) * x**2
    hdot = 4 * omega_h - 1 - 2 * x + R(4, 3) * x**2
    equations = (x_prime, omega_h_prime)
    variables = (x, omega_h)
    jacobian = sp.Matrix(equations).jacobian(variables)
    solutions = sp.solve(equations, variables, dict=True)

    a_minus = R(3, 2) - sp.sqrt(3) / 2
    a_plus = R(3, 2) + sp.sqrt(3) / 2
    accepted_ids = {
        (sp.Integer(0), sp.Integer(0)): "B1",
        (a_minus, sp.Integer(0)): "B2",
        (a_plus, sp.Integer(0)): "B3",
    }
    branches = []
    for index, solution in enumerate(solutions, start=1):
        values = {symbol: sp.simplify(solution[symbol]) for symbol in variables}
        residuals = [sp.factor(eq.subs(values)) for eq in equations]
        assert residuals == [0, 0]
        key = (values[x], values[omega_h])
        physical, failures = exact_gate(serialized_to_expr(values))
        canonical_id = accepted_ids.get(key)
        disposition_id = canonical_id or "EXCL-B-NEGATIVE-FLUX"
        assert physical == (canonical_id is not None)
        eigenvalues = []
        for eigenvalue, multiplicity in jacobian.subs(values).eigenvals().items():
            eigenvalues.extend([sp.factor(eigenvalue)] * multiplicity)
        branches.append(
            {
                "raw_branch": f"base-raw-{index:02d}",
                "solution": serialized_mapping(values),
                "mapping_kind": "exact" if physical else "explicit_exclusion",
                "disposition_id": disposition_id,
                "physical": physical,
                "failed_gates": failures,
                "Omega_k": text(omega_k.subs(values)),
                "q": text(-1 - hdot.subs(values)),
                "eigenvalues": [text(value) for value in eigenvalues],
            }
        )
    assert len(branches) == 4
    assert {branch["disposition_id"] for branch in branches if branch["physical"]} == set(accepted_ids.values())
    return inventory_record("base", branches, 3)


def serialized_to_expr(values: dict[sp.Symbol, sp.Expr]) -> dict[str, sp.Expr]:
    return {str(symbol): value for symbol, value in values.items()}


def single_main_id(label: str, row: dict[str, Any]) -> str | None:
    x = sp.simplify(row["x"])
    omega_h = sp.simplify(row["Omega_h"])
    omega_i = sp.simplify(row["Omega_i"])
    if not str(row["status"]).startswith("physical"):
        return None
    a_minus = R(3, 2) - sp.sqrt(3) / 2
    a_plus = R(3, 2) + sp.sqrt(3) / 2
    prefix = {"m": "M", "r": "R", "Lambda": "L"}[label]
    if (x, omega_h, omega_i) == (0, 0, 0):
        return prefix + "1"
    if (x, omega_h, omega_i) == (a_minus, 0, 0):
        return prefix + "2"
    if (x, omega_h, omega_i) == (a_plus, 0, 0):
        return prefix + "3"
    if label in {"m", "r"} and (x, omega_h, omega_i) == (0, 0, 1):
        return prefix + "4"
    if label == "Lambda" and (x, omega_h, omega_i) == (1, 0, R(2, 3)):
        return "L4"
    if label == "Lambda" and (x, omega_h, omega_i) == (0, 0, 1):
        return "L5"
    raise AssertionError(f"unmapped physical single-component row: {label} {row}")


def single_certificate(label: str, w: sp.Expr, lam: sp.Expr) -> dict[str, Any]:
    rows = single.classify_component(label, w, lam)
    branches = []
    excluded = 0
    for index, row in enumerate(rows, start=1):
        main_id = single_main_id(label, row)
        physical = main_id is not None
        if not physical:
            excluded += 1
        failures = []
        if sp.simplify(row["Omega_h"]).is_negative:
            failures.append("Omega_h < 0")
        if sp.simplify(row["Omega_i"]).is_negative:
            failures.append(f"Omega_{label} < 0")
        branches.append(
            {
                "raw_branch": f"{label}-raw-{index:02d}",
                "solution": {
                    "x": text(row["x"]),
                    "Omega_h": text(row["Omega_h"]),
                    f"Omega_{label}": text(row["Omega_i"]),
                },
                "mapping_kind": "exact" if physical else "explicit_exclusion",
                "disposition_id": main_id or f"EXCL-{label}-{excluded:02d}",
                "physical": physical,
                "failed_gates": failures,
                "Omega_k": text(row["Omega_k"]),
                "q": text(row["q"]),
                "eigenvalues": [text(value) for value in row["eigenvalues"]],
                "stability": row["stability"],
            }
        )
    expected_physical = {"m": 4, "r": 4, "Lambda": 5}[label]
    assert len(branches) == 7
    assert sum(branch["physical"] for branch in branches) == expected_physical
    return inventory_record(label, branches, expected_physical)


def raw_full_solution(
    variables: tuple[sp.Symbol, ...], solution: dict[sp.Symbol, sp.Expr]
) -> dict[sp.Symbol, sp.Expr]:
    return {variable: sp.simplify(solution.get(variable, variable)) for variable in variables}


def contains_raw_solution(fixed_set, variables, raw_values) -> bool:
    candidate = multi.substitution_for(fixed_set, variables)
    parameter_values = {
        variable: raw_values[variable]
        for variable in variables
        if str(variable) in fixed_set.parameters
    }
    for variable in variables:
        candidate_value = sp.simplify(candidate[variable].subs(parameter_values))
        if sp.simplify(candidate_value - raw_values[variable]) != 0:
            return False
    return True


def raw_physical_gate(raw_values: dict[sp.Symbol, sp.Expr]) -> tuple[bool | None, list[str]]:
    failures: list[str] = []
    undecidable = False
    for variable, value in raw_values.items():
        if variable.name == "x":
            continue
        simplified = sp.simplify(value)
        if simplified.is_negative is True:
            failures.append(f"{variable} < 0")
        elif simplified.is_nonnegative is not True:
            undecidable = True
    if failures:
        return False, failures
    if undecidable:
        return None, []
    return True, []


def multi_certificate(inventory: str, labels: tuple[str, ...]) -> dict[str, Any]:
    variables, equations, omega_k, q = multi.system_for(labels)
    raw_solutions = sp.solve(equations, variables, dict=True)
    fixed_sets = multi.fixed_sets()[inventory]
    canonical_rows = {fixed.fixed_id: multi.classify(fixed, labels) for fixed in fixed_sets}
    branches = []

    for index, solution in enumerate(raw_solutions, start=1):
        raw_values = raw_full_solution(variables, solution)
        residuals = [sp.factor(equation.subs(raw_values)) for equation in equations]
        assert residuals == [0] * len(equations), (inventory, index, residuals)
        matches = [
            fixed for fixed in fixed_sets if contains_raw_solution(fixed, variables, raw_values)
        ]
        assert len(matches) == 1, (inventory, index, raw_values, [item.fixed_id for item in matches])
        fixed = matches[0]
        row = canonical_rows[fixed.fixed_id]
        raw_gate, raw_failures = raw_physical_gate(raw_values)
        canonical_physical = str(row["status"]).startswith("physical")
        if fixed.parameters:
            canonical_parameters = set(fixed.parameters)
            raw_free_parameters = {
                str(variable)
                for variable in variables
                if variable not in solution and str(variable) in canonical_parameters
            }
            if raw_free_parameters == canonical_parameters:
                mapping_kind = "parameterized_family"
            elif raw_free_parameters:
                mapping_kind = "contained_subfamily"
            else:
                mapping_kind = "contained_endpoint"
            physical: bool | str = (
                canonical_physical if raw_free_parameters else bool(raw_gate)
            )
        else:
            mapping_kind = "exact" if canonical_physical else "explicit_exclusion"
            physical = canonical_physical

        branches.append(
            {
                "raw_branch": f"{inventory}-raw-{index:02d}",
                "solution": serialized_mapping(raw_values),
                "mapping_kind": mapping_kind,
                "disposition_id": fixed.fixed_id,
                "physical": physical,
                "physical_domain": row["status"],
                "failed_gates": raw_failures,
            }
        )

    coverage = Counter(branch["disposition_id"] for branch in branches)
    assert set(coverage) == set(canonical_rows), (inventory, coverage, canonical_rows)
    assert len(branches) == multi.expected_raw_solution_counts()[inventory]
    assert all(branch["disposition_id"] for branch in branches)

    accepted_rows = [
        serialized_row(row)
        for row in canonical_rows.values()
        if str(row["status"]).startswith("physical")
    ]
    expected_physical = {
        "m+r": 5,
        "m+Lambda": 6,
        "r+Lambda": 6,
        "m+r+Lambda": 7,
    }[inventory]
    assert len(accepted_rows) == expected_physical
    record = inventory_record(inventory, branches, expected_physical)
    record["canonical_fixed_sets"] = [serialized_row(row) for row in canonical_rows.values()]
    record["accepted_canonical_sets"] = accepted_rows
    record["coverage_multiplicity"] = dict(sorted(coverage.items()))
    return record


def inventory_record(name: str, branches: list[dict[str, Any]], physical_sets: int) -> dict[str, Any]:
    return {
        "inventory": name,
        "raw_branch_count": len(branches),
        "canonical_physical_set_count": physical_sets,
        "raw_branches": branches,
        "coverage_checks": {
            "every_raw_branch_mapped_exactly_once": True,
            "no_unmapped_raw_branches": True,
        },
    }


def build_ledger() -> dict[str, Any]:
    inventories = [
        base_certificate(),
        single_certificate("m", sp.Integer(0), sp.Integer(1)),
        single_certificate("r", R(1, 3), sp.Integer(0)),
        single_certificate("Lambda", sp.Integer(-1), sp.Integer(4)),
        multi_certificate("m+r", ("m", "r")),
        multi_certificate("m+Lambda", ("m", "Lambda")),
        multi_certificate("r+Lambda", ("r", "Lambda")),
        multi_certificate("m+r+Lambda", ("m", "r", "Lambda")),
    ]
    assert sum(item["raw_branch_count"] for item in inventories) == 68
    assert sum(item["canonical_physical_set_count"] for item in inventories) == 40
    return {
        "schema_version": 1,
        "subject": "finite GR-compatible ordinary-sector classification",

        "claim": "Every finite raw solver branch maps to exactly one accepted canonical fixed point/set or an explicit failed physical gate.",
        "physical_gates": ["Omega_h >= 0", "Omega_i >= 0 for every active ordinary component"],
        "grouping_rule": "Endpoint representatives contained in a parameterized fixed set are mapped to that set and are not counted as additional canonical sets.",
        "totals": {
            "inventories": len(inventories),
            "raw_solver_branches": 68,
            "canonical_physical_sets": 40,
            "unmapped_raw_branches": 0,
            "multiply_mapped_raw_branches": 0,
        },
        "inventories": inventories,
        "verdict": "PASS",
    }


def main() -> None:
    import run_output as report

    report.heading("Finite equilibria")
    ledger = build_ledger()
    JSON_OUTPUT.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    report.table(("Configuration", "Branches", "Physical sets"), [
        (row["inventory"], row["raw_branch_count"], row["canonical_physical_set_count"])
        for row in ledger["inventories"]
    ])
    totals = ledger["totals"]
    report.passed(f"Mapped {totals['raw_solver_branches']} branches to "
                  f"{totals['canonical_physical_sets']} physical sets")
    report.written(JSON_OUTPUT.relative_to(ROOT))


if __name__ == "__main__":
    main()
