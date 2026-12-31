#!/usr/bin/env python3
"""Exact checks behind Remark 2 (crossings of H = 0) of
main.tex.

1. Eq. (1a) is equivalent to
       (H - phidot)^2 = phidot^2/3 + sum_i R_i + F - k/a^2,
   with R_i = (8 pi G/3) rho_i e^{2 phi} and F = h^2/(12 a^6).
2. With a_E = a e^{-phi} and dt_E = e^{-phi} dt, H_E = e^{phi} (H - phidot).
3. At H = 0, Eqs. (1a) and (9) give
       Hdot = 6F + sum_i (3 w_i + 3 lambda_i/2) R_i - 2 k/a^2,
   and for lambda_i = 1 - 3 w_i the coefficients are (3/2)(1 - w_i), i.e.
   3/2 (dust), 1 (radiation), 3 (w = -1, lambda = 4).
"""
import sympy as sp

import run_output as report

report.heading("Crossing H = 0")
FAIL = []


def check(name, ok):
    report.outcome(ok, name)
    if not ok:
        FAIL.append(name)


H, pd, F, K, t = sp.symbols("H phidot F K t", real=True)   # K = k/a^2
w = sp.symbols("w1:4", real=True)
lam = sp.symbols("lambda1:4", real=True)
R = sp.symbols("R1:4", real=True)

# 1. Eq. (1a): sum R + F = H^2 - 2 phidot H + 2/3 phidot^2 + K
feq1 = sp.Eq(sum(R) + F, H**2 - 2 * pd * H + sp.Rational(2, 3) * pd**2 + K)
identity = sp.Eq((H - pd)**2, pd**2 / 3 + sum(R) + F - K)
check("(H - phidot)^2 = phidot^2/3 + sum R + F - k/a^2 is Eq. (1a)",
      sp.expand((identity.lhs - identity.rhs) - (feq1.rhs - feq1.lhs)) == 0)

# 2. Einstein-frame Hubble rate
phi = sp.Function("phi")(t)
a = sp.Function("a")(t)
aE = a * sp.exp(-phi)
HE = sp.diff(aE, t) / aE * sp.exp(phi)            # d ln a_E / dt_E with dt_E = e^{-phi} dt
check("H_E = e^{phi} (H - phidot)",
      sp.simplify(HE - sp.exp(phi) * (sp.diff(a, t) / a - sp.diff(phi, t))) == 0)

# 3. Hdot at H = 0 from Eq. (9) times H^2
Hdot = 4 * F + sum((3 * wi + sp.Rational(3, 2) * li - 2) * Ri for wi, li, Ri in zip(w, lam, R)) \
    - H**2 - 2 * H * pd + sp.Rational(4, 3) * pd**2
P = sp.Symbol("P")                                   # P = phidot^2 at H = 0
P_val = sp.solve(sp.Eq(sum(R) + F, sp.Rational(2, 3) * P + K), P)[0]
at_zero = sp.expand(Hdot.subs(H, 0).subs(pd**2, P_val))
target = 6 * F + sum((3 * wi + sp.Rational(3, 2) * li) * Ri for wi, li, Ri in zip(w, lam, R)) - 2 * K
check("Hdot|_{H=0} = 6F + sum (3w + 3 lambda/2) R - 2 k/a^2", sp.expand(at_zero - target) == 0)
coeff = lambda wv: sp.simplify(3 * wv + sp.Rational(3, 2) * (1 - 3 * wv))
check("GR-compatible coefficient is (3/2)(1 - w)",
      sp.simplify(coeff(w[0]) - sp.Rational(3, 2) * (1 - w[0])) == 0)
check("coefficients 3/2, 1, 3 for dust, radiation, (-1,4)",
      [coeff(0), coeff(sp.Rational(1, 3)), coeff(-1)] == [sp.Rational(3, 2), 1, 3])
check("6F = h^2/(2 a^6) for F = h^2/(12 a^6)",
      sp.simplify(6 * sp.Symbol("h")**2 / (12 * sp.Symbol("a")**6)
                  - sp.Symbol("h")**2 / (2 * sp.Symbol("a")**6)) == 0)

if FAIL:
    raise SystemExit(f"{len(FAIL)} check(s) failed")
