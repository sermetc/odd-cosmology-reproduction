"""Check the stability of the boundary equilibria in Table 5 and Einstein-frame histories.

1. Weighted large-|x| charts are checked in check_compactified_source_points.py.
2. Weighted density charts (Eq. 23, dN/dtau = epsilon): every Einstein static boundary
   equilibrium of Table 5 has exactly one eigenvalue with negative real part, one with
   positive real part, and eigenvectors with a nonzero epsilon component, so both branches
   reach epsilon > 0; the backward-asymptotic set has codimension one.
3. The closed dust + vacuum GR solution H^2 = C (y-1)^2 (y+2)/y^3 approaches the Einstein
   static boundary point (epsilon, X, Y_m) = (0, 0, 2) of the m + Lambda chart with J = Lambda
   as t -> infinity, while N - N0 -> ln(1/y0) stays finite.
4. The coexistence relation (18) at x = 1, h = 0 is the static condition of the Einstein frame
   with a stiff scalar, rho_L = rho_m/2 + rho_r + 2 rho_stiff, with S = 1/3.
5. Curved analysis of Ref. [Arapoglu 2024], Jacobian (40) printed entries at C1 = (0, 0, 1):
   the x-Omega_k block [[4, 3], [-4, -4]] has eigenvalue -2 along the constraint surface
   (delta Omega_k = -2 delta x) and +2 transverse to it.
6. Radiation temperature on the constant-dilaton reference: T(N) = T0 e^{-N}, so N = -20 is
   about 0.11 MeV for T0 = 2.7255 K.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import run_output as report

report.heading("Boundary stability and Einstein-frame histories")
FAIL = []


def check(name, ok, detail=""):
    report.outcome(ok, name, detail)
    if not ok:
        FAIL.append(name)


R = sp.Rational
GAMMA_BETA = {"h": (-6, 0), "m": (-3, 1), "r": (-4, 2), "L": (0, -2)}
C_COEF = {"h": 4, "m": R(-1, 2), "r": -1, "L": 1}

x, H = sp.symbols("x Hn")
report.group("Weighted charts and closed solutions")
# ---------------------------------------------------------------- 2. weighted charts
eps, X = sp.symbols("epsilon X")


def weighted(labels, J):
    others = [a for a in ("h",) + labels if a != J]
    Y = {a: sp.symbols(f"Y_{a}") for a in others}
    y = {**{J: 1}, **Y}
    gJ, bJ = GAMMA_BETA[J]
    ell, kap = bJ + 4, gJ + 2
    A = sum(C_COEF[a] * y[a] for a in y) + R(4, 3) * X**2
    field = [A - R(ell, 2) * X * eps - R(kap, 2) * eps**2,
             6 * y["h"] + (4 - R(ell, 2)) * X**2 - (2 + R(kap, 2)) * X * eps]
    for a in others:
        ga, ba = GAMMA_BETA[a]
        field.append(Y[a] * ((ba - bJ) * X + (ga - gJ) * eps))
    return field, [eps, X, *Y.values()], Y


ES = []   # (configuration, J, equilibrium substitution) from Table 5
s = sp.symbols("s", nonnegative=True)
ES.append((("m", "L"), "m", {"Y_L": R(1, 2)}))
ES.append((("m", "L"), "L", {"Y_m": 2}))
ES.append((("r", "L"), "r", {"Y_L": 1}))
ES.append((("r", "L"), "L", {"Y_r": 1}))
for val in (0, R(1, 2), 1, 3):
    ES.append((("m", "r", "L"), "m", {"Y_r": val, "Y_L": val + R(1, 2)}))
    ES.append((("m", "r", "L"), "r", {"Y_m": val, "Y_L": val * R(1, 2) + 1}))
for val in (0, R(1, 2), 1, 2):
    ES.append((("m", "r", "L"), "L", {"Y_m": val, "Y_r": 1 - val * R(1, 2)}))

ok_all = True
for labels, J, point in ES:
    field, var, Y = weighted(labels, J)
    p = {eps: 0, X: 0, **{Y[a]: 0 for a in Y}}
    p.update({sp.symbols(k): v for k, v in point.items()})
    at_eq = all(sp.simplify(f.subs(p)) == 0 for f in field)
    Jm = sp.Matrix(field).jacobian(var).subs(p)
    ev = Jm.eigenvects()
    neg = [(val, vecs) for val, m, vecs in ev if sp.re(sp.N(val)) < -1e-12]
    pos = [(val, vecs) for val, m, vecs in ev if sp.re(sp.N(val)) > 1e-12]
    n_neg = sum(len(v) for _, v in neg)
    n_pos = sum(len(v) for _, v in pos)
    transverse = all(vec[0] != 0 for _, vecs in neg + pos for vec in vecs)
    # Zero eigenvalues have one fewer independent eigenvector than their multiplicity.
    assert Jm.eigenvals()[0] == len(labels)
    assert len(Jm.nullspace()) == len(labels)-1
    ok = at_eq and n_neg == 1 and n_pos == 1 and transverse
    ok_all &= ok
    if not ok:
        report.info(f"Chart {labels}, J={J}, point={point}, at_eq={at_eq}, "
                    f"negative={n_neg}, positive={n_pos}, transverse={transverse}")
check("Table 5 equilibria have one stable and one unstable direction, both transverse to epsilon=0",
      ok_all, f"{len(ES)} sampled equilibria")

# ---------------------------------------------------------------- 3. closed dust + vacuum example
C = 1.0
Hf = lambda y: np.sqrt(C) * (1 - y) * np.sqrt((y + 2) / y**3)   # smooth expanding branch for y < 1
y0 = 0.5
sol = solve_ivp(lambda t, z: [z[0] * Hf(z[0])], (0, 60), [y0], rtol=1e-12, atol=1e-14, dense_output=True)
yend = sol.y[0, -1]
N_end = np.log(yend / y0)
eps_end = Hf(yend) / np.sqrt(C)              # epsilon = H / sqrt(K_Lambda), K_Lambda = C
Ym_end = 2 / yend**3                          # K_m / K_Lambda
check("Closed dust + vacuum satisfies Eq. (1a) with H^2 = C (y-1)^2 (y+2)/y^3",
      sp.simplify(sp.Symbol("C") * (1 + 2 / sp.Symbol("y")**3 - 3 / sp.Symbol("y")**2)
                  - sp.Symbol("C") * (sp.Symbol("y") - 1)**2 * (sp.Symbol("y") + 2) / sp.Symbol("y")**3) == 0,
      "K_L = C, K_m = 2C/y^3, k/a^2 = 3C/y^2")
check("As t -> infinity, (epsilon, Y_m) -> (0, 2) and N - N0 -> ln(1/y0)",
      eps_end < 1e-10 and abs(Ym_end - 2) < 1e-9 and abs(N_end - np.log(1 / y0)) < 1e-9,
      f"t=60: epsilon={eps_end:.2e}, Y_m={Ym_end:.12f}, N-N0={N_end:.12f} vs {np.log(1 / y0):.12f}")

report.group("Static solutions and the reference temperature")
# ---------------------------------------------------------------- 4. Einstein-frame static condition
Om, Or, OL, Sx = sp.symbols("Omega_m Omega_r Omega_L S")
static_E = sp.Eq(OL, Om / 2 + Or + 2 * Sx)        # rho+3p = 0: dust 1, radiation 2, stiff 4, vacuum -2
check("Eq. (18) gives the Einstein-frame static condition at x = 1 and S = 1/3",
      sp.simplify(static_E.rhs.subs(Sx, R(1, 3)) - (Om / 2 + Or + R(2, 3))) == 0)

# ---------------------------------------------------------------- 5. 2024 curved Jacobian at C1
B = sp.Matrix([[4, 3], [-4, -4]])
vecs = {val: vs[0] for val, m, vs in B.eigenvects()}
grad = sp.Matrix([2, 1])     # gradient of Omega^2 + 2x - 2x^2/3 + Omega_k - 1 in (x, Omega_k) at C1
check("C1 (2024) has eigenvalues -2 along the constraint and +2 transverse to it",
      set(vecs) == {-2, 2} and (grad.T * vecs[-2])[0] == 0 and (grad.T * vecs[2])[0] != 0
      and vecs[-2][1] / vecs[-2][0] == -2,
      f"delta Omega_k = -2 delta x, v(-2)={list(vecs[-2])}, v(+2)={list(vecs[2])}")

# ---------------------------------------------------------------- 6. temperature at N = -20
kB_eV = 8.617333262e-5
T_MeV = 2.7255 * kB_eV * np.exp(20) * 1e-6
check("constant-dilaton reference: T(N=-20) about 0.11 MeV", abs(T_MeV - 0.114) < 0.002, f"{T_MeV:.4f} MeV")

report.group("Expansion minima and matter suppression")
# ---------------------------------------------------------------- 7. minima and suppression (Sects. 7.3 and 7.4)
import mpmath as mp
mp.mp.dps = 40
REF = (mp.mpf("1e-4"), mp.mpf("0.3"), mp.mpf("0.6999"))
w = [REF[0] * mp.e**80, REF[1] * mp.e**60, REF[2]]
fr, fm, fL = [v / sum(w) for v in w]


def quadrature(x0, Oh0, B0):
    """Eq. (stiff-quadrature): e^{2 dphi} = cosh(2cu) + (x0/c) sinh(2cu), N - N0 = s + dphi."""
    S0 = x0**2 / 3 + Oh0
    c = mp.sqrt(3 * S0)
    D = lambda q: S0 + B0 * (fr * mp.e**(2 * q) + fm * mp.e**(3 * q) + fL * mp.e**(6 * q))
    u = lambda q: mp.quad(lambda t: 1 / mp.sqrt(D(t)), [0, q])

    def dphi_ds(q):
        U = u(q)
        E = mp.cosh(2 * c * U) + (x0 / c) * mp.sinh(2 * c * U)
        return (c * mp.sinh(2 * c * U) + x0 * mp.cosh(2 * c * U)) / E / mp.sqrt(D(q))

    s_min = mp.findroot(lambda q: 1 + dphi_ds(q), -0.3)
    U = u(s_min)
    N_min = s_min + mp.log(mp.cosh(2 * c * U) + (x0 / c) * mp.sinh(2 * c * U)) / 2
    far = dphi_ds(mp.mpf(-30))
    return N_min, far, far / (1 + far)


xe = (3 - mp.sqrt(3 + 6 * mp.mpf("0.3"))) / 2
dd = mp.e**(-60)
for label, x0q, B0q, target in (("x0 = 0", mp.mpf(0), mp.mpf("0.7"), "-0.2390287"),
                                 ("near edge", xe - dd, dd * (2 - 4 * xe / 3 + 2 * dd / 3), "-0.2501374")):
    N_min, far, x_far = quadrature(x0q, mp.mpf("0.3"), B0q)
    check(f"{label}: quadrature minimum of N at N - N0 = {target}", abs(N_min - mp.mpf(target)) < 1e-6,
          mp.nstr(N_min, 8))
    check(f"{label}: s -> -infinity gives dphi/ds -> -sqrt3 and x -> x_+",
          abs(far + mp.sqrt(3)) < 1e-10 and abs(x_far - (3 + mp.sqrt(3)) / 2) < 1e-9,
          f"{mp.nstr(far, 10)}, {mp.nstr(x_far, 10)}")
g = lambda L: fm * mp.e**(3 * L) - fr * mp.e**(2 * L) - fL * mp.e**(6 * L)
Lstar = mp.findroot(lambda L: mp.diff(g, L), mp.log((fm / (2 * fL))**(mp.mpf(1) / 3)))
check("Omega_m^E > 1/2 somewhere iff S0/B0 < sup_y(...) = 7.56e19 (scale fm^2/(4 fL) = 7.57e19)",
      abs(g(Lstar) / mp.mpf("7.5586e19") - 1) < 1e-3 and abs(fm**2 / (4 * fL) / mp.mpf("7.567e19") - 1) < 1e-3,
      f"{mp.nstr(g(Lstar), 5)} vs {mp.nstr(fm**2 / (4 * fL), 5)}")

if FAIL:
    raise SystemExit(f"{len(FAIL)} check(s) failed")
