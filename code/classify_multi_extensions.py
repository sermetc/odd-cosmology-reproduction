#!/usr/bin/env python3
"""Exact fixed-set verification for GR-compatible double/triple extensions."""

from __future__ import annotations

from dataclasses import dataclass

import sympy as sp


R = sp.Rational
SQRT3 = sp.sqrt(3)

COMPONENTS = {
    "m": (sp.Integer(0), sp.Integer(1), "Omega_m"),
    "r": (R(1, 3), sp.Integer(0), "Omega_r"),
    "Lambda": (sp.Integer(-1), sp.Integer(4), "Omega_Lambda"),
}


@dataclass(frozen=True)
class FixedSet:
    inventory: str
    fixed_id: str
    substitutions: dict[str, sp.Expr]
    parameters: tuple[str, ...]
    physical_domain: str
    status_note: str = ""


def sign_label(expr: sp.Expr) -> str:
    expr = sp.simplify(expr)
    if expr == 0:
        return "zero"
    try:
        if bool(expr > 0):
            return "positive"
        if bool(expr < 0):
            return "negative"
    except TypeError:
        return "undetermined"
    return "undetermined"


def stability_label(eigenvalues: list[sp.Expr], has_parameters: bool) -> str:
    if has_parameters:
        return "non-hyperbolic"
    signs = [sign_label(sp.re(ev)) if ev.is_real is not False else "undetermined" for ev in eigenvalues]
    if "zero" in signs or "undetermined" in signs:
        return "non-hyperbolic"
    if all(s == "negative" for s in signs):
        return "stable node"
    if all(s == "positive" for s in signs):
        return "unstable node"
    return "saddle"


def curvature_label(omega_k: sp.Expr) -> str:
    return {"zero": "flat", "negative": "closed", "positive": "open"}.get(
        sign_label(omega_k), "parameter-dependent"
    )


def component_symbol(label: str) -> sp.Symbol:
    return sp.symbols(COMPONENTS[label][2])


def system_for(labels: tuple[str, ...]):
    x, omega_h = sp.symbols("x Omega_h")
    variables = [x, omega_h]
    omega = {}
    hdot = 4 * omega_h - 1 - 2 * x + R(4, 3) * x**2
    phiddot = 6 * omega_h - 3 * x + 2 * x**2

    for label in labels:
        w, lam, _ = COMPONENTS[label]
        var = component_symbol(label)
        variables.append(var)
        omega[label] = var
        c = 3 * w + R(3, 2) * lam - 2
        hdot += c * var

    equations = [
        sp.factor(phiddot - x * hdot),
        sp.factor(omega_h * (-6 - 2 * hdot)),
    ]
    for label in labels:
        w, lam, _ = COMPONENTS[label]
        var = omega[label]
        equations.append(
            sp.factor(var * (-3 * (1 + w) + (2 - lam) * x - 2 * hdot))
        )

    omega_k = sp.factor(1 - omega_h - sum(omega.values()) - 2 * x + R(2, 3) * x**2)
    q = sp.factor(-1 - hdot)
    return tuple(variables), tuple(equations), omega_k, q


def branch(
    inventory: str,
    fixed_id: str,
    substitutions: dict[str, sp.Expr],
    parameters: tuple[str, ...] = (),
    physical_domain: str = "automatic",
    status_note: str = "",
) -> FixedSet:
    return FixedSet(inventory, fixed_id, substitutions, parameters, physical_domain, status_note)


def fixed_sets() -> dict[str, list[FixedSet]]:
    a_minus = R(3, 2) - SQRT3 / 2
    a_plus = R(3, 2) + SQRT3 / 2

    return {
        "m+r": [
            branch("m+r", "MR-F", {"x": 1, "Omega_h": 0, "Omega_r": -sp.symbols("Omega_m") / 2 - R(2, 3)}, ("Omega_m",), "none", "Omega_m and Omega_r cannot both be nonnegative on this line"),
            branch("m+r", "MR1", {"x": -3, "Omega_h": -3, "Omega_m": 16, "Omega_r": 0}),
            branch("m+r", "MR2", {"x": 1, "Omega_h": -R(1, 3), "Omega_m": 0, "Omega_r": 0}),
            branch("m+r", "MR3", {"x": -1, "Omega_h": -R(1, 3), "Omega_m": 0, "Omega_r": 4}),
            branch("m+r", "MR4", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0}),
            branch("m+r", "MR5", {"x": a_minus, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0}),
            branch("m+r", "MR6", {"x": a_plus, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0}),
            branch("m+r", "MR7", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_r": 1}),
            branch("m+r", "MR8", {"x": 0, "Omega_h": 0, "Omega_m": 1, "Omega_r": 0}),
        ],
        "m+Lambda": [
            branch("m+Lambda", "ML-F", {"x": 1, "Omega_h": 0, "Omega_Lambda": sp.symbols("Omega_m") / 2 + R(2, 3)}, ("Omega_m",), "Omega_m >= 0"),
            branch("m+Lambda", "ML1", {"x": -3, "Omega_h": -3, "Omega_m": 16, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML2", {"x": 1, "Omega_h": -R(1, 3), "Omega_m": 0, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML3", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML4", {"x": a_minus, "Omega_h": 0, "Omega_m": 0, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML5", {"x": a_plus, "Omega_h": 0, "Omega_m": 0, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML6", {"x": 0, "Omega_h": 0, "Omega_m": 1, "Omega_Lambda": 0}),
            branch("m+Lambda", "ML7", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_Lambda": 1}),
            branch("m+Lambda", "ML8", {"x": 3, "Omega_h": -3, "Omega_m": 0, "Omega_Lambda": 4}),
        ],
        "r+Lambda": [
            branch("r+Lambda", "RL-F", {"x": 1, "Omega_h": 0, "Omega_Lambda": sp.symbols("Omega_r") + R(2, 3)}, ("Omega_r",), "Omega_r >= 0"),
            branch("r+Lambda", "RL1", {"x": 1, "Omega_h": -R(1, 3), "Omega_r": 0, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL2", {"x": -1, "Omega_h": -R(1, 3), "Omega_r": 4, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL3", {"x": 0, "Omega_h": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL4", {"x": a_minus, "Omega_h": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL5", {"x": a_plus, "Omega_h": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL6", {"x": 0, "Omega_h": 0, "Omega_r": 1, "Omega_Lambda": 0}),
            branch("r+Lambda", "RL7", {"x": 0, "Omega_h": 0, "Omega_r": 0, "Omega_Lambda": 1}),
            branch("r+Lambda", "RL8", {"x": 3, "Omega_h": -3, "Omega_r": 0, "Omega_Lambda": 4}),
        ],
        "m+r+Lambda": [
            branch("m+r+Lambda", "MRL-S", {"x": 1, "Omega_h": 0, "Omega_Lambda": sp.symbols("Omega_m") / 2 + sp.symbols("Omega_r") + R(2, 3)}, ("Omega_m", "Omega_r"), "Omega_m >= 0 and Omega_r >= 0"),
            branch("m+r+Lambda", "MRL1", {"x": -3, "Omega_h": -3, "Omega_m": 16, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL2", {"x": 1, "Omega_h": -R(1, 3), "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL3", {"x": -1, "Omega_h": -R(1, 3), "Omega_m": 0, "Omega_r": 4, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL4", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL5", {"x": a_minus, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL6", {"x": a_plus, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL7", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_r": 1, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL8", {"x": 0, "Omega_h": 0, "Omega_m": 1, "Omega_r": 0, "Omega_Lambda": 0}),
            branch("m+r+Lambda", "MRL9", {"x": 0, "Omega_h": 0, "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 1}),
            branch("m+r+Lambda", "MRL10", {"x": 3, "Omega_h": -3, "Omega_m": 0, "Omega_r": 0, "Omega_Lambda": 4}),
        ],
    }


def substitution_for(fixed_set: FixedSet, variables: tuple[sp.Symbol, ...]) -> dict[sp.Symbol, sp.Expr]:
    name_to_symbol = {str(var): var for var in variables}
    subs: dict[sp.Symbol, sp.Expr] = {}
    for var in variables:
        if str(var) in fixed_set.substitutions:
            subs[var] = sp.simplify(fixed_set.substitutions[str(var)])
        else:
            subs[var] = var
    for name in fixed_set.parameters:
        subs[name_to_symbol[name]] = name_to_symbol[name]
    return subs


def automatic_status(subs: dict[sp.Symbol, sp.Expr], variables: tuple[sp.Symbol, ...], parameters: tuple[str, ...]) -> str:
    if parameters:
        return "physical domain: " + ", ".join(parameters)
    failed = []
    for var in variables[1:]:
        value = sp.simplify(subs[var])
        if bool(value < 0):
            failed.append(f"{var} < 0")
    if failed:
        return "quarantined: " + ", ".join(failed)
    boundary = any(sp.simplify(subs[var]) == 0 for var in variables[1:])
    return "physical boundary" if boundary else "physical interior"


def classify(fixed_set: FixedSet, labels: tuple[str, ...]) -> dict[str, object]:
    variables, equations, omega_k, q = system_for(labels)
    subs = substitution_for(fixed_set, variables)
    residuals = [sp.factor(eq.subs(subs)) for eq in equations]
    assert residuals == [0] * len(equations), (fixed_set.fixed_id, residuals)
    friedmann = sp.factor(
        variables[1].subs(subs)
        + sum(var.subs(subs) for var in variables[2:])
        + omega_k.subs(subs)
        + 2 * variables[0].subs(subs)
        - R(2, 3) * variables[0].subs(subs) ** 2
        - 1
    )
    assert friedmann == 0, (fixed_set.fixed_id, friedmann)

    jacobian = sp.Matrix(equations).jacobian(variables)
    eigenvalues = []
    for eig, mult in sp.simplify(jacobian.subs(subs)).eigenvals().items():
        eigenvalues.extend([sp.factor(eig)] * mult)
    eigenvalues = sorted(eigenvalues, key=lambda ev: sp.sstr(ev))
    has_parameters = bool(fixed_set.parameters)

    status = automatic_status(subs, variables, fixed_set.parameters)
    if fixed_set.physical_domain != "automatic":
        status = (
            "quarantined: " + fixed_set.status_note
            if fixed_set.physical_domain == "none"
            else "physical domain: " + fixed_set.physical_domain
        )

    return {
        "id": fixed_set.fixed_id,
        "inventory": fixed_set.inventory,
        "variables": {str(var): sp.factor(subs[var]) for var in variables},
        "parameters": fixed_set.parameters,
        "Omega_k": sp.factor(omega_k.subs(subs)),
        "curvature": curvature_label(omega_k.subs(subs)) if not has_parameters else "see residual",
        "q": sp.factor(q.subs(subs)),
        "eigenvalues": eigenvalues,
        "stability": stability_label(eigenvalues, has_parameters),
        "status": status,
    }


def expected_raw_solution_counts() -> dict[str, int]:
    return {"m+r": 10, "m+Lambda": 10, "r+Lambda": 10, "m+r+Lambda": 13}


def main() -> None:
    import run_output as report

    report.heading("Multiple extensions")
    inventory_labels = {
        "m+r": ("m", "r"),
        "m+Lambda": ("m", "Lambda"),
        "r+Lambda": ("r", "Lambda"),
        "m+r+Lambda": ("m", "r", "Lambda"),
    }
    all_fixed_sets = fixed_sets()
    for inventory, labels in inventory_labels.items():
        variables, equations, _, _ = system_for(labels)
        raw_solutions = sp.solve(equations, variables, dict=True)
        assert len(raw_solutions) == expected_raw_solution_counts()[inventory]
        report.group(f"{inventory}    {len(raw_solutions)} raw branches")
        for fixed_set in all_fixed_sets[inventory]:
            row = classify(fixed_set, labels)
            report.info(str(row["id"]))
            report.info(f"  variables: {row['variables']}")
            report.info(f"  parameters: {row['parameters']}")
            report.info(f"  Omega_k: {row['Omega_k']}")
            report.info(f"  curvature: {row['curvature']}")
            report.info(f"  q: {row['q']}")
            report.info(f"  eigenvalues: {row['eigenvalues']}")
            report.info(f"  stability: {row['stability']}")
            report.info(f"  status: {row['status']}")
    report.passed("Classification complete")


if __name__ == "__main__":
    main()
