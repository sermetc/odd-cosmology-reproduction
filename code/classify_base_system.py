#!/usr/bin/env python3
"""Exact fixed-point classification for the base (x, Omega_h) system."""

import sympy as sp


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
    sign = sign_label(omega_k)
    return {
        "zero": "flat",
        "negative": "closed",
        "positive": "open",
    }.get(sign, "undetermined")


def main() -> None:
    import run_output as report

    report.heading("Base system")
    x, omega_h = sp.symbols("x Omega_h")
    R = sp.Rational

    x_prime = (6 - 4 * x) * omega_h - 2 * x + 4 * x**2 - R(4, 3) * x**3
    omega_h_prime = omega_h * (-4 + 4 * x - R(8, 3) * x**2 - 8 * omega_h)
    omega_k = 1 - omega_h - 2 * x + R(2, 3) * x**2
    hdot_over_h2 = 4 * omega_h - 1 - 2 * x + R(4, 3) * x**2
    q = -1 - hdot_over_h2

    jacobian = sp.Matrix([x_prime, omega_h_prime]).jacobian([x, omega_h])
    solutions = sp.solve([x_prime, omega_h_prime], [x, omega_h], dict=True)
    solutions = sorted(
        solutions,
        key=lambda s: (float(sp.N(s[omega_h])), float(sp.N(s[x]))),
    )

    expected = {
        (sp.Integer(1), -R(1, 3)),
        (sp.Integer(0), sp.Integer(0)),
        ((sp.Integer(3) - sp.sqrt(3)) / 2, sp.Integer(0)),
        ((sp.Integer(3) + sp.sqrt(3)) / 2, sp.Integer(0)),
    }
    found = {(sp.simplify(s[x]), sp.simplify(s[omega_h])) for s in solutions}
    assert found == expected

    rows = []
    for s in solutions:
        xv = sp.simplify(s[x])
        hv = sp.simplify(s[omega_h])
        subs = {x: xv, omega_h: hv}
        xp_v = sp.simplify(x_prime.subs(subs))
        hp_v = sp.simplify(omega_h_prime.subs(subs))
        ok_v = sp.simplify(omega_k.subs(subs))
        residual = sp.simplify(hv + ok_v + 2 * xv - R(2, 3) * xv**2 - 1)
        q_v = sp.simplify(q.subs(subs))
        j_v = sp.simplify(jacobian.subs(subs))
        eigs = []
        for eig, mult in j_v.eigenvals().items():
            eigs.extend([sp.simplify(eig)] * mult)
        eigs = sorted(eigs, key=lambda ev: float(sp.N(ev)))

        assert xp_v == 0
        assert hp_v == 0
        assert residual == 0

        physical = bool(hv >= 0)
        boundary = hv == 0
        status = "physical boundary" if physical and boundary else (
            "physical interior" if physical else "quarantined: Omega_h < 0"
        )

        rows.append(
            {
                "x": xv,
                "Omega_h": hv,
                "Omega_k": ok_v,
                "curvature": curvature_label(ok_v),
                "q": q_v,
                "eigenvalues": eigs,
                "stability": stability_label(eigs),
                "status": status,
            }
        )

    for idx, row in enumerate(rows, start=1):
        report.group(f"P{idx}")
        for key, value in row.items():
            report.info(f"{key}: {value}")
    report.passed("Classification complete")


if __name__ == "__main__":
    main()
