"""Check H = 0 crossings and asymptotic limits for flat and open universes.

The tests cover both signs of the dilaton quadrature.
Use H0=1 and phi0=0. Densities are ordered h, m, r, Lambda, k.
The cosmic-time equations below are evaluated with s as a regular clock.
"""
from math import exp, log, sqrt

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from flat_history_diagnostics import flux_free_displacement
from flat_orbit import gr_fractions


def curvature_identity():
    x, h, m, r, L = sp.symbols("x h m r L")
    k = 1 - 2*x + 2*x**2/3 - h - m - r - L
    Hn = 4*h - m/2 - r + L - 1 - 2*x + 4*x**2/3
    xp = 6*h - 3*x + 2*x**2 - x*Hn
    hp = -2*(3+Hn)*h
    S, Sp = x**2/3+h, 2*x*xp/3+hp
    assert sp.expand(Sp + S*(12*h+3*m+2*r+6*L+4*k)) == 0
    assert sp.expand((-2*(1+Hn)-4*(1-x))*S - Sp) == 0


def cosmic_equations(s, state):
    # H, v=dphi/dt, the unnormalised K_a, N-N0, phi and t-t0.
    H, v, F, M, R, L, K, N, phi, t = state
    dH = 4*F-M/2-R+L-H*H-2*H*v+4*v*v/3
    dv = 6*F-3*H*v+2*v*v
    return np.array([dH, dv, -6*H*F, (-3*H+v)*M, (-4*H+2*v)*R,
                     -2*v*L, -2*H*K, H, v, 1]) / (H-v)


def solution(sheet, densities):
    h, m, r, L, k = densities
    x = (3-sheet*sqrt(3+6*sum(densities)))/2
    S = x*x/3+h
    c = sqrt(3*S)

    def D(s):
        return S+m*exp(3*s)+r*exp(2*s)+L*exp(6*s)+k*exp(4*s)

    def exact(s):
        root = sqrt(D(s))
        u = quad(lambda v: 1/sqrt(D(v)), 0., s, epsabs=2e-13, epsrel=2e-13)[0]
        if h:
            a = (1+sheet*x/c)*exp(2*c*u)
            b = (1-sheet*x/c)*exp(-2*c*u)
            phi, P = log((a+b)/2)/2, c*(a-b)/(a+b)
        else:
            phi, P = sheet*x*u, sheet*x
        Ns = 1+P/root
        H = sheet*exp(-3*s-phi)*root*Ns
        return np.array([H, sheet*exp(-3*s-phi)*P, s+phi, phi, Ns])

    return x, exact


def check_case(sheet, dens, crosses, future):
    x, exact = solution(sheet, dens)
    initial = [1., x, *dens, 0., 0., 0.]
    # Compare the signed quadrature to the original field equations through H=0.
    def crossing(s, state):
        return state[0]

    sol = solve_ivp(cosmic_equations, (0., -sheet*1.5), initial, events=crossing,
                    dense_output=True, method="DOP853", rtol=2e-12, atol=2e-14, max_step=.02)
    assert sol.success
    for s in np.linspace(0, sol.t[-1], 16):
        np.testing.assert_allclose(sol.sol(s)[[0, 1, 7, 8]], exact(s)[:4],
                                   rtol=3e-9, atol=2e-10)
    assert len(sol.t_events[0]) == int(crosses), (sheet, dens, sol.t_events)
    if crosses:
        s0 = brentq(lambda s: exact(s)[4], *sorted([0., -sheet*1.5]))
        assert abs(sol.t_events[0][0]-s0) < 1e-9
        H, v, F, M, R, L, K = sol.sol(s0)[:7]
        assert 6*F+1.5*M+R+3*L+2*K > 0
        if sheet == 1:
            H, v = exact(-18.)[:2]
            assert H < 0 and abs(v/H-(3+sqrt(3))/2) < 1e-8
    # Normalized limits recovered from the dimensionful solution.
    s = sheet*32.
    H, v, N, phi, _ = exact(s)
    h, m, r, L, k = dens
    state = [v/H, h*exp(-6*N)/H**2, m*exp(-3*N+phi)/H**2,
             r*exp(-4*N+2*phi)/H**2, L*exp(-2*phi)/H**2, k*exp(-2*N)/H**2]
    target = {"Milne": [0,0,0,0,0,1], "L5": [0,0,0,0,1,0],
              "V+": [(3+sqrt(3))/2,0,0,0,0,0], "V-": [(3-sqrt(3))/2,0,0,0,0,0]}
    np.testing.assert_allclose(state, target[future], atol=1e-8, rtol=0)


if __name__ == "__main__":
    import run_output as report

    report.heading("Continuation through zero expansion")
    curvature_identity()
    report.passed("Curvature identity")
    cases = [
        (1, [.3,.2,.1,.2,.2], True, "L5"),
        (1, [.3,.2,.1,0.,.4], True, "Milne"),
        (1, [.3,0.,0.,0.,0.], True, "V-"),
        (1, [0.,0.,0.,0.,2.], True, "Milne"),
        (1, [0.,0.,0.,0.,1.], False, "Milne"),
        (1, [0.,0.,0.,0.,.5], False, "Milne"),
        (1, [0.,0.,0.,0.,0.], False, "V-"),
        (-1, [.3,.2,.1,.2,.2], True, "V+"),
        (-1, [.3,0.,0.,0.,0.], True, "V+"),
        (-1, [0.,0.,0.,0.,1.], True, "V+"),
        (-1, [0.,0.,0.,.5,0.], True, "V+"),
        (-1, [0.,0.,0.,0.,0.], False, "V+"),
    ]
    for data in cases:
        check_case(*data)
    report.passed("Signed quadrature, past crossings and limits", f"{len(cases)} cases")
    fractions = gr_fractions(-20.)
    for L, expected in ((50, .3643), (55, .2968)):
        def shift(y):
            return flux_free_displacement(y, fractions)
        slope = (shift(L+.01)-shift(L-.01))/.02
        assert abs(slope-expected) < 5e-5, slope
        report.passed(f"Local slope at log(1/d) = {L}", f"{slope:.7f}")
