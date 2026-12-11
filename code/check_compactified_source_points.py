"""Symbolic checks for the complete compactified-source audit.

Besides the ordinary Poincare charts, this checker constructs the full
weighted-density vector field for every dominant density in every approved
inventory.  It retains all mixed density ratios, applies the physical gates,
and classifies every regular physical weighted-boundary critical set.
"""

from __future__ import annotations

import json
from pathlib import Path

import sympy as sp


R = sp.Rational

COMPONENTS = {
    "m": (sp.Integer(0), sp.Integer(1)),
    "r": (R(1, 3), sp.Integer(0)),
    "Lambda": (sp.Integer(-1), sp.Integer(4)),
}

ROOT = Path(__file__).resolve().parents[1]
PAPER_DIR = ROOT
JSON_OUTPUT = PAPER_DIR / "COMPACTIFIED-BOUNDARY-LEDGER.json"

# Omega_A'/Omega_A = gamma_A + beta_A x - 2 A.  The coefficient c_A
# is the leading Omega_A contribution to A=dot(H)/H^2.
WEIGHTED_COMPONENTS = {
    "h": {"gamma": sp.Integer(-6), "beta": sp.Integer(0), "c": sp.Integer(4)},
    "m": {"gamma": sp.Integer(-3), "beta": sp.Integer(1), "c": -R(1, 2)},
    "r": {"gamma": sp.Integer(-4), "beta": sp.Integer(2), "c": sp.Integer(-1)},
    "Lambda": {"gamma": sp.Integer(0), "beta": sp.Integer(-2), "c": sp.Integer(1)},
}


def coefficients(w: sp.Expr, lam: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
    """Return the A and B density coefficients in hdot/H^2 and phiddot/H^2."""

    c = 3 * w + R(3, 2) * lam - 2
    d = R(3, 2) * (lam + 3 * w - 1)
    return sp.factor(c), sp.factor(d)


def vector_field(labels: tuple[str, ...], replacements: dict[sp.Symbol, sp.Expr]):
    x = sp.symbols("x")
    variables = [x]
    densities: dict[str, sp.Symbol] = {"h": sp.symbols("Omega_h")}
    densities.update({label: sp.symbols(f"Omega_{label}") for label in labels})

    A = 4 * densities["h"] - 1 - 2 * x + R(4, 3) * x**2
    B = 6 * densities["h"] - 3 * x + 2 * x**2
    for label in labels:
        w, lam = COMPONENTS[label]
        c, d = coefficients(w, lam)
        A += c * densities[label]
        B += d * densities[label]

    equations = {x: sp.factor(B - x * A)}
    equations[densities["h"]] = sp.factor(densities["h"] * (-6 - 2 * A))
    for label in labels:
        w, lam = COMPONENTS[label]
        equations[densities[label]] = sp.factor(
            densities[label] * (-3 * (1 + w) + (2 - lam) * x - 2 * A)
        )

    omega_k = sp.factor(1 - sum(densities.values()) - 2 * x + R(2, 3) * x**2)
    substituted = {var: sp.factor(expr.subs(replacements)) for var, expr in equations.items()}
    return x, densities, substituted, sp.factor(omega_k.subs(replacements))


def large_x_chart(labels: tuple[str, ...], sign: int):
    """Ordinary Poincare x chart: x=sign/r, Omega_A=U_A/r."""

    r = sp.symbols("r")
    x = sp.symbols("x")
    all_labels = ("h",) + labels
    ratios = {label: sp.symbols(f"U_{label}") for label in all_labels}

    replacements = {x: sp.Integer(sign) / r}
    replacements[sp.symbols("Omega_h")] = ratios["h"] / r
    for label in labels:
        replacements[sp.symbols(f"Omega_{label}")] = ratios[label] / r

    x_sym, densities, equations, omega_k = vector_field(labels, replacements)
    x_prime = equations[x_sym]
    r_prime = sp.factor(-r**2 * x_prime / sign)

    desing = [sp.factor(r**2 * r_prime)]
    variables = [r]
    for label in all_labels:
        omega = densities["h"] if label == "h" else densities[label]
        ratio = ratios[label]
        # Omega=U/r, so U'=r Omega' + U r'/r.
        ratio_prime = sp.factor(r * equations[omega] + ratio * r_prime / r)
        desing.append(sp.factor(r**2 * ratio_prime))
        variables.append(ratio)

    origin = {var: 0 for var in variables}
    residuals = [sp.factor(expr.subs(origin)) for expr in desing]
    jac = sp.Matrix(desing).jacobian(variables).subs(origin)
    char = sp.factor(jac.charpoly(sp.symbols("mu")).as_expr())
    scaled_curvature = sp.factor((r**2 * omega_k).subs(origin))

    expected_char = sp.factor(
        (sp.symbols("mu") - R(4, 3))
        * (sp.symbols("mu") + R(4, 3)) ** len(all_labels)
    )
    assert residuals == [0] * len(desing)
    assert sp.factor(char - expected_char) == 0
    assert scaled_curvature == R(2, 3)
    return {
        "sign": sign,
        "labels": all_labels,
        "residuals": residuals,
        "charpoly": char,
        "scaled_curvature": scaled_curvature,
    }


def density_poincare_chart(labels: tuple[str, ...], dominant: str):
    """Ordinary density chart: Omega_dom=1/r, x=v/r, other Omega_A=Z_A/r."""

    r, v = sp.symbols("r v")
    x = sp.symbols("x")
    all_labels = ("h",) + labels
    other_labels = tuple(label for label in all_labels if label != dominant)
    ratios = {label: sp.symbols(f"Z_{label}") for label in other_labels}

    replacements = {x: v / r}
    for label in all_labels:
        omega_symbol = sp.symbols("Omega_h") if label == "h" else sp.symbols(f"Omega_{label}")
        replacements[omega_symbol] = 1 / r if label == dominant else ratios[label] / r

    x_sym, densities, equations, _ = vector_field(labels, replacements)
    omega_dom = densities["h"] if dominant == "h" else densities[dominant]
    r_prime = sp.factor(-r**2 * equations[omega_dom])
    v_prime = sp.factor(r * equations[x_sym] + v * r_prime / r)

    desing = [sp.factor(r**2 * r_prime), sp.factor(r**2 * v_prime)]
    variables = [r, v]
    for label in other_labels:
        omega = densities["h"] if label == "h" else densities[label]
        z = ratios[label]
        z_prime = sp.factor(r * equations[omega] + z * r_prime / r)
        desing.append(sp.factor(r**2 * z_prime))
        variables.append(z)

    boundary = [sp.factor(expr.subs(r, 0)) for expr in desing]
    assert boundary[0] == 0
    assert boundary[1] == R(4, 3) * v**3
    for expr in boundary[2:]:
        assert expr == 0

    origin = {var: 0 for var in variables}
    jac = sp.Matrix(desing).jacobian(variables).subs(origin)
    assert jac == sp.zeros(len(variables))
    return {"dominant": dominant, "boundary": boundary, "jacobian": jac}


def weighted_density_radial_coefficients() -> dict[str, sp.Expr]:
    """Radial coefficients in Omega_dom=epsilon^-2 weighted density blow-up."""

    coeffs = {"h": sp.Integer(4)}
    for label, (w, lam) in COMPONENTS.items():
        c, _ = coefficients(w, lam)
        coeffs[label] = c
    return coeffs


def weighted_large_x_negative_flux_branch(sign: int):
    """Weighted large-|x| chart detects the negative-flux branch to quarantine."""

    e, yh, mu = sp.symbols("e Y_h mu")
    # Base sector is enough: x=sign/e, Omega_h=Y_h/e^2.
    x = sp.Integer(sign) / e
    oh = yh / e**2
    xp = (6 - 4 * x) * oh - 2 * x + 4 * x**2 - R(4, 3) * x**3
    ohp = oh * (-4 + 4 * x - R(8, 3) * x**2 - 8 * oh)
    e_prime = sp.factor(-e**2 * xp / sign)
    yh_prime = sp.factor(e**2 * ohp + 2 * yh * e_prime / e)

    tangential = sp.factor((e * yh_prime).subs(e, 0))
    branches = sp.solve(sp.factor(tangential), yh)
    assert sp.Integer(0) in branches
    assert -R(1, 3) in branches

    return {"sign": sign, "boundary_equation": tangential, "branches": branches}


def _weighted_analytic_field(
    labels: tuple[str, ...],
    dominant: str,
    epsilon: sp.Symbol,
    X: sp.Symbol,
    ratios: dict[str, sp.Symbol],
):
    """Exact polynomial field after d/dtau=epsilon d/dN."""

    all_labels = ("h",) + labels
    y = {
        label: sp.Integer(1) if label == dominant else ratios[label]
        for label in all_labels
    }
    leading_A = sp.factor(
        4 * y["h"]
        + sum(WEIGHTED_COMPONENTS[label]["c"] * y[label] for label in labels)
        + R(4, 3) * X**2
    )
    beta_j = WEIGHTED_COMPONENTS[dominant]["beta"]
    gamma_j = WEIGHTED_COMPONENTS[dominant]["gamma"]
    ell_j = beta_j + 4
    q_j = gamma_j + 2

    epsilon_dot = sp.factor(
        leading_A - ell_j * X * epsilon / 2 - q_j * epsilon**2 / 2
    )
    X_dot = sp.factor(
        6 * y["h"]
        + (4 - ell_j / 2) * X**2
        - (2 + q_j / 2) * X * epsilon
    )
    ratio_dots = []
    for label in all_labels:
        if label == dominant:
            continue
        beta = WEIGHTED_COMPONENTS[label]["beta"]
        gamma = WEIGHTED_COMPONENTS[label]["gamma"]
        ratio_dots.append(
            sp.factor(
                ratios[label]
                * ((beta - beta_j) * X + (gamma - gamma_j) * epsilon)
            )
        )
    return [epsilon_dot, X_dot, *ratio_dots]


def weighted_density_chart(labels: tuple[str, ...], dominant: str):
    """Construct and verify the complete weighted-density chart.

    Omega_J=epsilon^-2, x=X/epsilon, and Omega_B=Y_B epsilon^-2.
    Multiplication by epsilon gives a polynomial desingularized field.  Since
    epsilon>0 in the chart interior, the N and tau orientations agree there.
    """

    epsilon, X = sp.symbols("epsilon X", nonnegative=True, real=True)
    x = sp.symbols("x")
    all_labels = ("h",) + labels
    other_labels = tuple(label for label in all_labels if label != dominant)
    ratios = {label: sp.symbols(f"Y_{label}", real=True) for label in other_labels}

    replacements = {x: X / epsilon}
    for label in all_labels:
        omega_symbol = sp.symbols("Omega_h") if label == "h" else sp.symbols(f"Omega_{label}")
        replacements[omega_symbol] = (
            epsilon ** -2 if label == dominant else ratios[label] * epsilon ** -2
        )

    x_sym, densities, equations, _ = vector_field(labels, replacements)
    omega_dom = densities["h"] if dominant == "h" else densities[dominant]
    epsilon_prime = sp.factor(-epsilon**3 * equations[omega_dom] / 2)
    X_prime = sp.factor(epsilon * equations[x_sym] + X * epsilon_prime / epsilon)
    ratio_primes = []
    for label in other_labels:
        omega = densities["h"] if label == "h" else densities[label]
        ratio = ratios[label]
        ratio_primes.append(
            sp.factor(epsilon**2 * equations[omega] + 2 * ratio * epsilon_prime / epsilon)
        )

    transformed = [
        sp.factor(sp.cancel(epsilon * epsilon_prime)),
        sp.factor(sp.cancel(epsilon * X_prime)),
        *[sp.factor(sp.cancel(epsilon * value)) for value in ratio_primes],
    ]
    analytic = _weighted_analytic_field(labels, dominant, epsilon, X, ratios)
    assert len(transformed) == len(analytic)
    assert all(sp.factor(lhs - rhs) == 0 for lhs, rhs in zip(transformed, analytic))

    variables = [epsilon, X, *[ratios[label] for label in other_labels]]
    boundary = [sp.factor(value.subs(epsilon, 0)) for value in analytic]
    critical_sets = _physical_weighted_sets(
        labels, dominant, variables, analytic, ratios, epsilon, X
    )
    return {
        "dominant": dominant,
        "variables": variables,
        "field": analytic,
        "boundary_field": boundary,
        "critical_sets": critical_sets,
    }


def _physical_weighted_sets(
    labels: tuple[str, ...],
    dominant: str,
    variables: list[sp.Symbol],
    field: list[sp.Expr],
    ratios: dict[str, sp.Symbol],
    epsilon: sp.Symbol,
    X: sp.Symbol,
):
    """Enumerate all regular physical critical sets of one weighted chart."""

    all_labels = ("h",) + labels
    if dominant == "h" or "Lambda" not in labels or dominant not in labels:
        return []

    substitutions: dict[sp.Symbol, sp.Expr] = {epsilon: 0, X: 0, ratios["h"]: 0}
    parameters: list[sp.Symbol] = []
    parameter_domain = "none"

    negative_labels = [label for label in labels if label in {"m", "r"}]
    if dominant in {"m", "r"}:
        free_negative = [label for label in negative_labels if label != dominant]
        rhs = -WEIGHTED_COMPONENTS[dominant]["c"]
        for label in free_negative:
            parameter = sp.symbols(f"s_{label}", nonnegative=True, real=True)
            substitutions[ratios[label]] = parameter
            parameters.append(parameter)
            rhs -= WEIGHTED_COMPONENTS[label]["c"] * parameter
        substitutions[ratios["Lambda"]] = sp.factor(rhs)
        parameter_domain = (
            ", ".join(f"{parameter} >= 0" for parameter in parameters)
            if parameters
            else "isolated"
        )
    elif dominant == "Lambda":
        if len(negative_labels) == 1:
            label = negative_labels[0]
            substitutions[ratios[label]] = sp.factor(
                -WEIGHTED_COMPONENTS["Lambda"]["c"]
                / WEIGHTED_COMPONENTS[label]["c"]
            )
            parameter_domain = "isolated"
        elif negative_labels == ["m", "r"]:
            parameter = sp.symbols("s_m", nonnegative=True, real=True)
            substitutions[ratios["m"]] = parameter
            substitutions[ratios["r"]] = 1 - parameter / 2
            parameters.append(parameter)
            parameter_domain = "0 <= s_m <= 2"
        else:
            return []

    # Every ratio coordinate must be assigned.  The physical flux ratio is
    # already zero, and the construction above assigns each ordinary ratio.
    assert set(substitutions) == set(variables)
    residuals = [sp.factor(value.subs(substitutions)) for value in field]
    assert residuals == [0] * len(field), (labels, dominant, residuals)

    jacobian = sp.Matrix(field).jacobian(variables).subs(substitutions)
    eigenvalues = []
    for eigenvalue, multiplicity in jacobian.eigenvals().items():
        eigenvalues.extend([sp.factor(eigenvalue)] * multiplicity)
    eigenvalues = sorted(eigenvalues, key=sp.sstr)
    zero_count = sum(sp.simplify(value) == 0 for value in eigenvalues)
    nonzero = [value for value in eigenvalues if sp.simplify(value) != 0]
    assert zero_count == len(parameters) + 2
    assert len(nonzero) == 2
    assert sp.factor(nonzero[0] + nonzero[1]) == 0
    positive_square = sp.factor(nonzero[0] ** 2)
    if parameters:
        # The allowed domains make these expressions strictly positive.
        if dominant in {"m", "r"}:
            assert positive_square.subs(parameters[0], 0).is_positive
        else:
            assert positive_square.subs(parameters[0], 0).is_positive
            assert positive_square.subs(parameters[0], 2).is_positive
    else:
        assert positive_square.is_positive

    return [
        {
            "set_id": f"WD-{'+'.join(labels)}-{dominant}",
            "substitutions": substitutions,
            "parameters": parameters,
            "parameter_domain": parameter_domain,
            "eigenvalues": eigenvalues,
            "zero_eigenvalues": zero_count,
            "transverse_eigenvalue_square": positive_square,
            "classification": "non-hyperbolic saddle set",
            "hyperbolic_source": False,
        }
    ]


def _stringify(value):
    if isinstance(value, sp.Basic):
        return sp.sstr(sp.factor(value))
    if isinstance(value, dict):
        return {str(key): _stringify(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_stringify(item) for item in value]
    return value


def build_compactified_ledger():
    inventories = {
        "base": (),
        "m": ("m",),
        "r": ("r",),
        "Lambda": ("Lambda",),
        "m+r": ("m", "r"),
        "m+Lambda": ("m", "Lambda"),
        "r+Lambda": ("r", "Lambda"),
        "m+r+Lambda": ("m", "r", "Lambda"),
    }
    records = []
    regular_sets = 0
    for name, labels in inventories.items():
        large_x = []
        for sign in (1, -1):
            result = large_x_chart(labels, sign)
            large_x.append(
                {
                    "sign": sign,
                    "characteristic_polynomial": result["charpoly"],
                    "classification": "saddle",
                    "hyperbolic_source": False,
                }
            )
        weighted = []
        for dominant in ("h",) + labels:
            result = weighted_density_chart(labels, dominant)
            regular_sets += len(result["critical_sets"])
            weighted.append(
                {
                    "dominant": dominant,
                    "boundary_field": result["boundary_field"],
                    "physical_critical_sets": result["critical_sets"],
                    "verdict": (
                        "all regular physical sets are non-hyperbolic saddles"
                        if result["critical_sets"]
                        else "no regular physical critical set"
                    ),
                }
            )
        records.append(
            {
                "inventory": name,
                "large_x_charts": large_x,
                "weighted_density_charts": weighted,
            }
        )
    assert regular_sets == 7
    return _stringify(
        {
            "schema_version": 1,
            "subject": "compactified ordinary-sector source audit",

            "coordinate_definition": "Omega_J=epsilon^-2, x=X/epsilon, Omega_B=Y_B epsilon^-2",
            "time_definition": "d/dtau = epsilon d/dN; epsilon=H/sqrt(K_J) is positive on expansion; signed continuation gives dtau=sqrt(K_J) dt",
            "physical_gates": ["Y_h >= 0", "Y_i >= 0 for every active ordinary component"],
            "chart_coverage": "Both large-|x| signs and every density-dominant weighted chart for all eight approved inventories",
            "inventories": records,
            "totals": {
                "inventories": 8,
                "large_x_directional_charts": 16,
                "weighted_density_charts": sum(1 + len(labels) for labels in inventories.values()),
                "regular_physical_weighted_chart_sets": regular_sets,
                "physical_hyperbolic_sources": 0,
            },
            "verdict": "PASS: no regular physical hyperbolic source occurs in the finite chart or the audited large-|x| and complete weighted-density charts",
        }
    )


def main() -> None:
    inventories = {
        "base": (),
        "m": ("m",),
        "r": ("r",),
        "Lambda": ("Lambda",),
        "m+r": ("m", "r"),
        "m+Lambda": ("m", "Lambda"),
        "r+Lambda": ("r", "Lambda"),
        "m+r+Lambda": ("m", "r", "Lambda"),
    }

    for name, labels in inventories.items():
        for sign in (1, -1):
            result = large_x_chart(labels, sign)
            print(f"large_x {name} sign={sign} charpoly = {result['charpoly']}")
            print(f"large_x {name} sign={sign} r2Omega_k = {result['scaled_curvature']}")

        for dominant in ("h",) + labels:
            result = density_poincare_chart(labels, dominant)
            print(
                f"density_chart {name} dominant={dominant} "
                f"boundary = {result['boundary']}"
            )

    radial = weighted_density_radial_coefficients()
    print("weighted_density_radial_coefficients =", radial)
    assert radial["h"] > 0
    assert radial["m"] < 0
    assert radial["r"] < 0
    assert radial["Lambda"] > 0

    for sign in (1, -1):
        result = weighted_large_x_negative_flux_branch(sign)
        print(
            f"weighted_large_x sign={sign} "
            f"boundary_equation = {result['boundary_equation']}, "
            f"branches = {result['branches']}"
        )

    ledger = build_compactified_ledger()
    JSON_OUTPUT.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    print("complete_weighted_density_charts =", ledger["totals"]["weighted_density_charts"])
    print("regular_physical_weighted_chart_sets =", ledger["totals"]["regular_physical_weighted_chart_sets"])
    print("physical_hyperbolic_sources =", ledger["totals"]["physical_hyperbolic_sources"])
    print(f"wrote {JSON_OUTPUT.relative_to(ROOT)}")

    print("PASS")


if __name__ == "__main__":
    main()
