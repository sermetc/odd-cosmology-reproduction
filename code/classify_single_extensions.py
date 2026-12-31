#!/usr/bin/env python3
"""Exact fixed-point classification for GR-compatible single extensions."""

import sympy as sp


R = sp.Rational


def sign_label(expr: sp.Expr) -> str:
    expr = sp.simplify(expr)
    if expr == 0:
        return "zero"
    if bool(expr > 0):
        return "positive"
    if bool(expr < 0):
        return "negative"
    return "undetermined"


def stability_label(eigenvalues: list[sp.Expr]) -> str:
    signs = [sign_label(ev) for ev in eigenvalues]
    if "zero" in signs or "undetermined" in signs:
        return "non-hyperbolic"
    if all(s == "negative" for s in signs):
        return "stable node"
    if all(s == "positive" for s in signs):
        return "unstable node"
    return "saddle"


def curvature_label(omega_k: sp.Expr) -> str:
    return {"zero": "flat", "negative": "closed", "positive": "open"}.get(
        sign_label(omega_k), "undetermined"
    )


def system_for(w: sp.Expr, lam: sp.Expr):
    x, omega_h, omega_i = sp.symbols("x Omega_h Omega_i")
    c = 3 * w + R(3, 2) * lam - 2
    d = R(3, 2) * (lam + 3 * w - 1)
    hdot = 4 * omega_h + c * omega_i - 1 - 2 * x + R(4, 3) * x**2
    phiddot = 6 * omega_h + d * omega_i - 3 * x + 2 * x**2
    x_prime = sp.factor(phiddot - x * hdot)
    omega_h_prime = sp.factor(omega_h * (-6 - 2 * hdot))
    omega_i_prime = sp.factor(
        omega_i * (-3 * (1 + w) + (2 - lam) * x - 2 * hdot)
    )
    omega_k = 1 - omega_h - omega_i - 2 * x + R(2, 3) * x**2
    q = -1 - hdot
    return (x, omega_h, omega_i), (x_prime, omega_h_prime, omega_i_prime), omega_k, q


def classify_component(label: str, w: sp.Expr, lam: sp.Expr):
    variables, equations, omega_k, q = system_for(w, lam)
    x, omega_h, omega_i = variables
    jacobian = sp.Matrix(equations).jacobian(variables)
    solutions = sp.solve(equations, variables, dict=True)
    rows = []
    for sol in solutions:
        subs = {var: sp.simplify(sol[var]) for var in variables}
        residuals = [sp.simplify(eq.subs(subs)) for eq in equations]
        assert residuals == [0, 0, 0]
        omega_k_v = sp.simplify(omega_k.subs(subs))
        friedmann = sp.simplify(
            subs[omega_h]
            + subs[omega_i]
            + omega_k_v
            + 2 * subs[x]
            - R(2, 3) * subs[x] ** 2
            - 1
        )
        assert friedmann == 0
        j_v = sp.simplify(jacobian.subs(subs))
        eigs = []
        for eig, mult in j_v.eigenvals().items():
            eigs.extend([sp.simplify(eig)] * mult)
        eigs = sorted(eigs, key=lambda ev: float(sp.N(ev)))
        h_ok = bool(subs[omega_h] >= 0)
        i_ok = bool(subs[omega_i] >= 0)
        if h_ok and i_ok:
            boundary = subs[omega_h] == 0 or subs[omega_i] == 0
            status = "physical boundary" if boundary else "physical interior"
        else:
            failed = []
            if not h_ok:
                failed.append("Omega_h < 0")
            if not i_ok:
                failed.append(f"Omega_{label} < 0")
            status = "quarantined: " + ", ".join(failed)
        rows.append(
            {
                "label": label,
                "x": subs[x],
                "Omega_h": subs[omega_h],
                "Omega_i": subs[omega_i],
                "Omega_k": omega_k_v,
                "curvature": curvature_label(omega_k_v),
                "q": sp.simplify(q.subs(subs)),
                "eigenvalues": eigs,
                "stability": stability_label(eigs),
                "status": status,
            }
        )
    return sorted(
        rows,
        key=lambda row: (
            float(sp.N(row["Omega_h"])),
            float(sp.N(row["Omega_i"])),
            float(sp.N(row["x"])),
        ),
    )


def main() -> None:
    import run_output as report

    report.heading("Single extensions")
    components = [
        ("m", sp.Integer(0), sp.Integer(1)),
        ("r", R(1, 3), sp.Integer(0)),
        ("Lambda", sp.Integer(-1), sp.Integer(4)),
    ]
    for label, w, lam in components:
        rows = classify_component(label, w, lam)
        assert len(rows) == 7
        report.group(f"{label}    w = {w}, lambda = {lam}")
        for idx, row in enumerate(rows, start=1):
            report.info(f"{label.upper()}{idx}")
            for key in [
                "x",
                "Omega_h",
                "Omega_i",
                "Omega_k",
                "curvature",
                "q",
                "eigenvalues",
                "stability",
                "status",
            ]:
                report.info(f"  {key}: {row[key]}")
    report.passed("Classification complete")


if __name__ == "__main__":
    main()
