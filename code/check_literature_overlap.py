#!/usr/bin/env python3
"""Verify the comparisons with earlier cosmological solutions in Section 8.

1. The flux-free open vacuum solution of Lee et al. (arXiv:2308.07149),
   written as x(u) = sigma*sqrt(3)/(sigma*sqrt(3) + cosh 2u), solves the base
   system with Omega_h = 0 for both branches sigma = +1 and sigma = -1.
   For sigma = -1, H vanishes at cosh 2u = sqrt(3).  For sigma = +1 the orbit
   starts at x_- (vacuum B2).  Both branches end at x = 0 (Milne point B1).
2. In the base system q = 2x - (4/3)x^2 - 4 Omega_h.
3. A component with the O(D,D)-symmetric charge (w, lambda) = (-1, 2),
   combined with dust (0, 1), radiation (1/3, 0) and flux, has no fixed point
   with Omega_DFT != 0 and all densities non-negative.
4. The unstable eigenvector of L1 (Milne in the (-1, 4) extension) lies along
   Omega_Lambda in the GR submanifold x = Omega_h = 0, which is invariant, and
   on it Omega_Lambda' = 2 Omega_Lambda (1 - Omega_Lambda), so the unstable
   manifold ends at L5.
"""
import sympy as sp

import run_output as report

report.heading("Comparison with earlier solutions")
FAIL = []


def check(name, ok):
    report.outcome(ok, name)
    if not ok:
        FAIL.append(name)


x, Oh, Om, Or, OL = sp.symbols("x Omega_h Omega_m Omega_r Omega_L")
u = sp.symbols("u", positive=True)
R3 = sp.sqrt(3)


def system(components):
    """Right-hand sides of Eqs. (10) for components {name: (w, lambda, Omega)}."""
    Hn = 4 * Oh - 1 - 2 * x + sp.Rational(4, 3) * x**2 + sum(
        (3 * w + sp.Rational(3, 2) * lam - 2) * O for w, lam, O in components.values())
    phidd = 6 * Oh + sp.Rational(3, 2) * sum(
        (lam + 3 * w - 1) * O for w, lam, O in components.values()) - 3 * x + 2 * x**2
    rhs = {x: phidd - x * Hn, Oh: -2 * (3 + Hn) * Oh}
    for w, lam, O in components.values():
        rhs[O] = (-3 * (1 + w) + (2 - lam) * x - 2 * Hn) * O
    return rhs, Hn


# 1. Lee et al. flux-free solution as an orbit of the base system.
base, Hn_base = system({})
for sigma in (1, -1):
    report.group(f"Flux-free solution    sigma = {sigma:+d}")
    s = sigma * R3
    phi = s / 2 * sp.log(sp.tanh(u))
    lna = s / 2 * sp.log(sp.tanh(u)) + sp.log(sp.sinh(2 * u)) / 2
    dlna = sp.simplify(sp.diff(lna, u))
    xu = sp.simplify(sp.diff(phi, u) / dlna)
    check("x(u) = sigma*sqrt3/(sigma*sqrt3 + cosh 2u)",
          sp.simplify((xu - s / (s + sp.cosh(2 * u))).rewrite(sp.exp)) == 0)
    resid = sp.diff(xu, u) / dlna - base[x].subs({x: xu, Oh: 0})
    check("Solves the base system with Omega_h = 0",
          sp.simplify(resid.rewrite(sp.exp)) == 0)
    check("x -> 0 (Milne B1) as u -> oo",
          sp.limit(xu, u, sp.oo) == 0)
    if sigma == 1:
        check("x -> x_- = (3 - sqrt3)/2 (vacuum B2) as u -> 0",
              sp.simplify(sp.limit(xu, u, 0, "+") - (3 - R3) / 2) == 0)
    else:
        u0 = sp.acosh(R3) / 2
        check("d ln a/du = 0 (H = 0) at cosh 2u = sqrt3",
              sp.simplify(dlna.subs(u, u0)) == 0)
        check("x < 0 in the expanding phase (sample u = 1, 2, 5)",
              all(xu.subs(u, v).evalf() < 0 for v in (1, 2, 5)))

report.group("Deceleration and the cosmological constant")
# 2. Deceleration parameter of the base system.
check("q = 2x - 4/3 x^2 - 4 Omega_h in the base system",
      sp.expand(-1 - Hn_base - (2 * x - sp.Rational(4, 3) * x**2 - 4 * Oh)) == 0)

# 3. O(D,D)-symmetric cosmological constant (lambda = 2): no physical fixed point.
comps = {"m": (0, 1, Om), "r": (sp.Rational(1, 3), 0, Or), "L": (-1, 2, OL)}
rhs, Hn = system(comps)
check("lambda=2: Omega_L' = -2 Hn Omega_L",
      sp.expand(rhs[OL] + 2 * Hn * OL) == 0)
unknowns = [x, Oh, Om, Or]
physical_with_L = []
unresolved = []
# Omega_L != 0 forces Hn = 0.  Enumerate which of Omega_h, Omega_m, Omega_r vanish.
for zero_h in (True, False):
    for zero_m in (True, False):
        for zero_r in (True, False):
            subs = {}
            eqs = [Hn, rhs[x]]
            if zero_h:
                subs[Oh] = 0
            else:
                eqs.append(3 + Hn)
            if zero_m:
                subs[Om] = 0
            else:
                eqs.append(rhs[Om] / Om)
            if zero_r:
                subs[Or] = 0
            else:
                eqs.append(rhs[Or] / Or)
            eqs = [sp.simplify(e.subs(subs)) for e in eqs]
            free = [v for v in unknowns + [OL] if v not in subs]
            for sol in sp.solve(eqs, free, dict=True):
                full = {**subs, **sol}
                dens = [sp.sympify(full.get(v, v)) for v in (Oh, Om, Or, OL)]
                if dens[3] == 0:
                    continue
                if any(d.free_symbols for d in dens):
                    # an unresolved family with Omega_L != 0 must be inspected
                    unresolved.append(full)
                    continue
                report.info("Candidate    " + ", ".join(f"{key}={value}" for key, value in full.items()))
                if all(d >= 0 for d in dens):
                    physical_with_L.append(full)
check("lambda=2: no fixed family with Omega_L != 0 left unresolved",
      not unresolved)
check("lambda=2: no physical fixed point with Omega_L != 0 (dust, radiation, flux)",
      not physical_with_L)

report.group("Unstable manifold from L1 to L5")
# 4. L1 unstable manifold in the GR submanifold ends at L5.
rhsL, HnL = system({"L": (-1, 4, OL)})
gr = {x: 0, Oh: 0}
check("x = Omega_h = 0 is invariant in the (-1,4) extension",
      sp.simplify(rhsL[x].subs(gr)) == 0 and sp.simplify(rhsL[Oh].subs(gr)) == 0)
check("on it Omega_L' = 2 Omega_L (1 - Omega_L)",
      sp.expand(rhsL[OL].subs(gr) - 2 * OL * (1 - OL)) == 0)
J = sp.Matrix([[sp.diff(rhsL[a], b) for b in (x, Oh, OL)] for a in (x, Oh, OL)])
JL1 = J.subs({x: 0, Oh: 0, OL: 0})
ev = {k: v for k, v in JL1.eigenvals().items()}
vecs = [vec for val, mult, vs in JL1.eigenvects() if val == 2 for vec in vs]
check("L1 eigenvalues are -4, -2, 2", sorted(ev) == [-4, -2, 2])
check("L1 unstable eigenvector is along Omega_L",
      len(vecs) == 1 and vecs[0][0] == 0 and vecs[0][1] == 0)

if FAIL:
    raise SystemExit(f"{len(FAIL)} check(s) failed")
