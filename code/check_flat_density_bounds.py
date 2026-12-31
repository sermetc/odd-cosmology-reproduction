"""Check bounds on the Einstein-frame matter fraction and dilaton displacement in flat universes.

1. Proposition 1, step (iii): with one ordinary component A and a running
   dilaton, x' = 0 and the density equation give x = (gamma_A + 6)/(4 - beta_A) = 1.
2. Einstein-frame density parameters on the flat surface:
   Omega_i^E = Omega_i/(1-x)^2 and S/(1-x)^2 sum to one, and
   Omega_m^E(s) = B0 f_m0 e^{3s}/D(s) <= sqrt(B0) f_m0 / (2 sqrt(S0 f_L0)) for every real s.
3. Eq. (41): for zero flux, sqrt(3) J(B0/S0) <= Delta phi_inf <= sqrt(3) J(B0 f_L0/S0), with
   J(alpha) = (1/6) ln[(sqrt(1+alpha)+1)/(sqrt(1+alpha)-1)], hence
   Delta phi_inf = (sqrt(3)/6) ln[(2 sqrt(3) - 3)/(f_L0 d)] + o(1).
4. Numbers quoted in Sects. 7.4 and 9 for the two histories of Fig. 2(c).
"""
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import run_output as report

mp.mp.dps = 40
report.heading("Flat-universe density bounds")
FAIL = []


def check(name, ok, detail=""):
    report.outcome(ok, name, detail)
    if not ok:
        FAIL.append(name)


report.group("Constraints and density ratios")
# 1. x dichotomy in Proposition 1, step (iii)
x, Hn = sp.symbols("x Hn")
for name, (gamma, beta) in {"m": (-3, 1), "r": (-4, 2), "L": (0, -2)}.items():
    sol = sp.solve([sp.Eq(2 * Hn, gamma + beta * x), sp.Eq(-3 * x + 2 * x**2, x * Hn)], [x, Hn], dict=True)
    xs = sorted({s[x] for s in sol})
    check(f"Single component {name}", xs == [0, 1], "roots x = " + ", ".join(map(str, xs)))

# 2. Einstein-frame density parameters
X, Oh, Om, Or, OL = sp.symbols("x Omega_h Omega_m Omega_r Omega_L")
S = X**2 / 3 + Oh
flat_B = (1 - X)**2 - S
check("flat constraint: S + B = (1-x)^2",
      sp.expand(S + (1 - 2 * X + sp.Rational(2, 3) * X**2 - Oh) - (1 - X)**2) == 0)

# Ratio laws and S' with arbitrary curvature (outlook in the Conclusions)
Hn_ = 4 * Oh - Om / 2 - Or + OL - 1 - 2 * X + sp.Rational(4, 3) * X**2
xp_ = 6 * Oh - 3 * X + 2 * X**2 - X * Hn_
Ohp_ = -2 * (3 + Hn_) * Oh
Ok_ = 1 - Oh - Om - Or - OL - 2 * X + sp.Rational(2, 3) * X**2
Sp_ = sp.diff(S, X) * xp_ + Ohp_
check("S' = -S(12 Oh + 3 Om + 2 Or + 6 OL + 4 Ok) for any curvature",
      sp.simplify(Sp_ + S * (12 * Oh + 3 * Om + 2 * Or + 6 * OL + 4 * Ok_)) == 0)
rates_ = {Om: (-3 + X - 2 * Hn_, 0), Or: (-4 + 2 * X - 2 * Hn_, sp.Rational(1, 3)), OL: (-2 * X - 2 * Hn_, -1)}
check("ratio laws (ln Omega_i/S)' = 3(1-w)(1-x) for any curvature",
      all(sp.simplify(r - Sp_ / S - 3 * (1 - w_) * (1 - X)) == 0 for r, w_ in rates_.values()))

REF = (mp.mpf("1e-4"), mp.mpf("0.3"), mp.mpf("0.6999"))
N0 = -20
w = [REF[0] * mp.e**(-4 * N0), REF[1] * mp.e**(-3 * N0), REF[2]]
fr, fm, fL = [v / sum(w) for v in w]
report.group("Near-edge history")
report.info(f"GR fractions at N0=-20: f_r={mp.nstr(fr, 8)}, f_m={mp.nstr(fm, 6)}, f_L={mp.nstr(fL, 6)}")


def D(s, S0, B0):
    return S0 + B0 * (fr * mp.e**(2 * s) + fm * mp.e**(3 * s) + fL * mp.e**(6 * s))


# near-edge history of Fig. 2(c)
Oh0 = mp.mpf("0.3")
xe = (3 - mp.sqrt(3 + 6 * Oh0)) / 2
d = mp.e**(-60)
x0 = xe - d
S0 = x0**2 / 3 + Oh0
B0 = 1 - 2 * x0 + mp.mpf(2) / 3 * x0**2 - Oh0
bound = mp.sqrt(B0) * fm / (2 * mp.sqrt(S0 * fL))
grid = [mp.mpf(k) / 20 for k in range(-400, 801)]
OmE_f = lambda s: B0 * fm * mp.e**(3 * s) / D(s, S0, B0)
s_peak = mp.findroot(lambda s: mp.diff(lambda t: mp.log(OmE_f(t)), s), grid[int(np.argmax([float(OmE_f(t)) for t in grid]))])
OmE = [OmE_f(s) for s in grid] + [OmE_f(s_peak)]
OrE = [B0 * fr * mp.e**(2 * s) / D(s, S0, B0) for s in grid]
check("near edge: B0/S0 = 3.6e-26", abs(B0 / S0 / mp.mpf("3.607e-26") - 1) < 1e-3, mp.nstr(B0 / S0, 6))
check("near edge: Einstein-frame dust peak 0.001649 below bound 0.0016522 for all s",
      abs(max(OmE) - mp.mpf("0.0016494")) < 2e-7 and max(OmE) <= bound,
      f"{mp.nstr(max(OmE), 6)} <= {mp.nstr(bound, 8)}")
check("near edge: Einstein-frame radiation never exceeds 1.2e-7", max(OrE) < mp.mpf("1.2e-7"), mp.nstr(max(OrE), 4))
check("matter-era loss threshold S0/B0 ~ f_m0^2/(4 f_L0) = 7.6e19",
      abs(fm**2 / (4 * fL) / mp.mpf("7.57e19") - 1) < 1e-2, mp.nstr(fm**2 / (4 * fL), 4))

# Delta phi_inf of the near-edge history (flux 0.3): u = Omega_h/S obeys du/ds = -4 R u,
# dphi/ds = R with R = sqrt(3 (1-u) S0 / D(s)) on the branch 0 < x < 1.
u0 = Oh0 / S0
f = lambda s, y: [-4 * float(mp.sqrt(3 * (1 - y[0]) * S0 / D(s, S0, B0))) * y[0],
                  float(mp.sqrt(3 * (1 - y[0]) * S0 / D(s, S0, B0)))]
sol = solve_ivp(f, (0, 30), [float(u0), 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
dphi_edge = sol.y[1, -1]
check("near edge: Delta phi_inf = 37.67", abs(dphi_edge - 37.67) < 0.01, f"{dphi_edge:.4f}")
check("near edge: coupling grows by about 2.3e16", abs(np.exp(dphi_edge) / 2.3e16 - 1) < 0.05,
      f"{np.exp(dphi_edge):.3g}")

report.group("Initial velocity x0 = 0 and past crossings")
# x0 = 0 history (flux 0.3): reduced flat system in N with GR-shifted fractions
def gr_frac(n):
    ww = np.array([1e-4 * np.exp(-4 * n), 0.3 * np.exp(-3 * n), 0.6999])
    return ww / ww.sum()


def reduced(N, z):
    xx, h, ph = z
    Bf = 1 - h - 2 * xx + 2 / 3 * xx**2
    r_, m_, L_ = Bf * gr_frac(N - ph)
    hn = 4 * h - m_ / 2 - r_ + L_ - 1 - 2 * xx + 4 / 3 * xx**2
    return [6 * h - 3 * xx + 2 * xx**2 - xx * hn, -2 * (3 + hn) * h, xx]


sol0 = solve_ivp(reduced, (-20, 30), [0.0, 0.3, 0.0], method="DOP853", rtol=1e-11, atol=1e-13,
                 dense_output=True)
check("x0 = 0 history: Delta phi_inf = 0.73", abs(sol0.y[2, -1] - 0.726) < 0.002, f"{sol0.y[2, -1]:.4f}")
# scales of Eq. (44) for N >= N0 in units of H(N0)^2 (flat: k = 0)
Ns = np.linspace(-20, 30, 20001)
xx, h, ph = sol0.sol(Ns)
lnH2 = np.zeros_like(Ns)
hn_vals = np.array([4 * h[i] - 0.5 * ((1 - h[i] - 2 * xx[i] + 2 / 3 * xx[i]**2) * gr_frac(Ns[i] - ph[i]))[1]
                    - ((1 - h[i] - 2 * xx[i] + 2 / 3 * xx[i]**2) * gr_frac(Ns[i] - ph[i]))[0]
                    + ((1 - h[i] - 2 * xx[i] + 2 / 3 * xx[i]**2) * gr_frac(Ns[i] - ph[i]))[2]
                    - 1 - 2 * xx[i] + 4 / 3 * xx[i]**2 for i in range(len(Ns))])
lnH2[1:] = np.cumsum(0.5 * (hn_vals[1:] + hn_vals[:-1]) * np.diff(Ns)) * 2
H2 = np.exp(lnH2)
scales = np.vstack([H2, np.abs(hn_vals) * H2, xx**2 * H2, np.abs(6 * h - 3 * xx + 2 * xx**2) * H2, 12 * h * H2])
check("x0 = 0 history: every sampled Eq. (44) scale <= 3.6 H(N0)^2 for N >= N0", scales.max() <= 3.6 + 1e-9,
      f"max {scales.max():.4f}")

# Past of both histories: integrate the full system backward in N (log densities) until
# |x| = phidot/H diverges, i.e. until H = 0 in the string frame.
def full_log(N, z):
    xx, lh, lm, lr, lL = z
    h, m_, r_, L_ = np.exp([lh, lm, lr, lL])
    hn = 4 * h - m_ / 2 - r_ + L_ - 1 - 2 * xx + 4 / 3 * xx**2
    return [6 * h - 3 * xx + 2 * xx**2 - xx * hn, -2 * (3 + hn), -3 + xx - 2 * hn, -4 + 2 * xx - 2 * hn,
            -2 * xx - 2 * hn]


blow = lambda N, z: abs(z[0]) - 1e3   # x ~ (N - N_c)^(-1/2): N_c is reached within ~1e-6
blow.terminal = True
frac0 = gr_frac(-20.0)   # (r, m, L)
for label, x_init, budget, target in (("x0 = 0", 0.0, 0.7, -0.239),
                                       ("near edge", float(x0), float(B0), -0.250)):
    z0 = [x_init, np.log(0.3), np.log(budget * frac0[1]), np.log(budget * frac0[0]), np.log(budget * frac0[2])]
    back = solve_ivp(full_log, (-20.0, -22.0), z0, method="DOP853", rtol=1e-11, atol=1e-13, events=blow)
    Nc = back.t_events[0][0] + 20.0
    check(f"{label} history: H = 0 at N - N0 = {target}", abs(Nc - target) < 2e-3, f"{Nc:.4f}, x -> {back.y_events[0][0][0]:.3g}")

report.group("Zero-flux displacement bounds")
# 3. Eq. (41): sandwich bound and limiting constant (zero flux)
J = lambda a: mp.log((mp.sqrt(1 + a) + 1)**2 / a) / 6   # = (1/6) ln[(sqrt(1+a)+1)/(sqrt(1+a)-1)]
a = mp.mpf("0.37")
check("J(alpha) closed form", abs(mp.quad(lambda s: 1 / mp.sqrt(1 + a * mp.e**(6 * s)), [0, mp.inf]) - J(a)) < 1e-25)
xm = (3 - mp.sqrt(3)) / 2
const = mp.sqrt(3) / 6 * mp.log((2 * mp.sqrt(3) - 3) / fL)
report.info(f"Limiting remainder (sqrt3/6) ln[(2 sqrt3 - 3)/f_L0] = {mp.nstr(const, 6)}")
for L in (20, 40, 60, 100, 200):
    dd = mp.e**(-L)
    xx0 = xm - dd
    S0z, B0z = xx0**2 / 3, 2 * dd / mp.sqrt(3) + 2 * dd**2 / 3   # exact B(x_- - d), no cancellation
    dphi = xx0 * mp.quad(lambda s: 1 / mp.sqrt(D(s, S0z, B0z)), [0, 5, 10, 20, 40, mp.inf])
    lo, hi = mp.sqrt(3) * J(B0z / S0z), mp.sqrt(3) * J(B0z * fL / S0z)
    ok = lo <= dphi <= hi * (1 + mp.mpf("1e-12"))   # quadrature round-off at the saturated upper bound
    check(f"ln(1/d) = {L}: sandwich bound holds", ok, f"{mp.nstr(lo, 6)} <= {mp.nstr(dphi, 6)} <= {mp.nstr(hi, 6)}")
    if L == 200:
        rem = dphi - mp.sqrt(3) / 6 * L
        check("remainder approaches (sqrt3/6) ln[(2 sqrt3 - 3)/f_L0] = 20.3", abs(rem - const) < 1e-3,
              f"{mp.nstr(rem, 6)} vs {mp.nstr(const, 6)}")

if FAIL:
    raise SystemExit(f"{len(FAIL)} check(s) failed")
