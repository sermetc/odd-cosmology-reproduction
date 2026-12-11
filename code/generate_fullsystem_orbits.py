#!/usr/bin/env python3
"""Generate Figure 2, its numerical data, and the flat-orbit diagnostics."""

from __future__ import annotations

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER_DIR = ROOT
FIGURE_DIR = PAPER_DIR / "figures"
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp" / "cache"))
os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from flat_history_diagnostics import matter_histories, edge_slopes, flux_free_displacement

PDF_OUTPUT = FIGURE_DIR / "full-system-orbits.pdf"
JSON_OUTPUT = PAPER_DIR / "FULL-SYSTEM-ORBITS.json"

XM = (3 - np.sqrt(3)) / 2
XP = (3 + np.sqrt(3)) / 2
N0, N1 = -20.0, 12.0          # integration range; finite stop for the time-domain integration
N_PLOT = (-20.0, 6.0)         # plotted range
N_CHECK = -12.0               # start of the full five-dimensional cross-check
REF = (1.0e-4, 0.3, 0.6999)   # (Omega_r, Omega_m, Omega_Lambda) of the GR reference at N = 0
EDGE_SLOPE = XM / (np.sqrt(3) - 1)   # = sqrt(3)/2, radiation escape from V-


def rhs(N, z, flux):
    """Full autonomous system in log-density variables, plus phi' = x."""
    x, lh, lm, lr, lL, _phi = z
    h = np.exp(lh) if flux else 0.0
    m, r, L = np.exp(lm), np.exp(lr), np.exp(lL)
    hn = 4 * h - m / 2 - r + L - 1 - 2 * x + 4 / 3 * x**2
    return [6 * h - 3 * x + 2 * x**2 - x * hn, -2 * (3 + hn), -3 + x - 2 * hn,
            -4 + 2 * x - 2 * hn, -2 * x - 2 * hn, x]


def gr_fractions(n):
    w = np.array([REF[0] * np.exp(-4 * n), REF[1] * np.exp(-3 * n), REF[2] * np.ones_like(n)])
    return w / w.sum(axis=0)  # rows: r, m, Lambda


def flat_budget(x0, h0):
    """Sum of ordinary densities on the flat surface Omega_k = 0."""
    return 1 - h0 - 2 * x0 + 2 / 3 * x0**2


def sheet_edge(h0):
    """Largest x0 on the lower flat sheet for given Omega_h0."""
    return 1.5 * (1 - np.sqrt(1 - 2 / 3 * (1 - h0)))


def reduced_rhs(N, y):
    """Exact flat dynamics in (x, ln Omega_h, phi); densities from the GR fractions."""
    x, lh, phi = y
    h = np.exp(lh)
    budget = 1 - h - 2 * x + 2 / 3 * x**2
    fr, fm, fl = gr_fractions(np.array(N - phi))
    hn = 4 * h + budget * (-fm / 2 - fr + fl) - 1 - 2 * x + 4 / 3 * x**2
    return [6 * h - 3 * x + 2 * x**2 - x * hn, -2 * (3 + hn), x]


class Orbit:
    """Flat orbit of the triple configuration from the exact reduced system."""

    def __init__(self, x0, h0, rtol=1e-11):
        assert flat_budget(x0, h0) > 0, (x0, h0)
        self.x0, self.h0 = x0, h0
        # Omega_h0 = 0 is the invariant flux-free plane; ln(0) is replaced by a
        # value so small that the flux term never contributes.
        y0 = [x0, np.log(h0) if h0 > 0 else -800.0, 0.0]
        sol = solve_ivp(reduced_rhs, (N0, N1), y0, method="DOP853", rtol=rtol, atol=1e-12,
                        dense_output=True, max_step=0.05)
        assert sol.status == 0, (x0, h0)
        self.sol = sol
        self.N = sol.t
        self.x, lh, self.phi = sol.y
        self.h = np.exp(lh)
        budget = 1 - self.h - 2 * self.x + 2 / 3 * self.x**2
        assert budget.min() > -1e-12, (x0, h0, budget.min())
        self.r, self.m, self.L = budget * gr_fractions(self.N - self.phi)
        self.delta_phi = float(self.phi[-1])

    def fractions(self):
        total = self.r + self.m + self.L
        return self.r / total, self.m / total, self.L / total

    def outcome(self):
        if abs(self.x[-1]) < 1e-4 and self.L[-1] > 1 - 1e-4:
            return "L5"
        if abs(self.x[-1] - XP) < 1e-4:
            return "V+"
        return "other"


def full_system_check(orb):
    """Integrate all five variables from the reduced orbit's state at N_CHECK."""
    x, lh, phi = orb.sol.sol(N_CHECK)
    h = np.exp(lh)
    r, m, L = (1 - h - 2 * x + 2 / 3 * x**2) * gr_fractions(np.array(N_CHECK - phi))
    flux = orb.h0 > 0
    z0 = [x, lh if flux else 0.0, np.log(m), np.log(r), np.log(L), phi]
    full = solve_ivp(rhs, (N_CHECK, N1), z0, args=(flux,), method="DOP853", rtol=1e-11, atol=1e-12,
                     dense_output=True, max_step=0.05)
    if not full.success:
        raise RuntimeError(full.message)
    grid = orb.N[orb.N >= N_CHECK]
    xf, lhf, lmf, lrf, lLf, phif = full.sol(grid)
    hf = np.exp(lhf) if flux else 0 * xf
    mf, rf, Lf = np.exp(lmf), np.exp(lrf), np.exp(lLf)
    frac = np.vstack([rf, mf, Lf]) / (mf + rf + Lf)
    return (float(np.abs(xf - orb.sol.sol(grid)[0]).max()),
            float(np.abs(frac - gr_fractions(grid - phif)).max()),
            float(np.abs(1 - hf - mf - rf - Lf - 2 * xf + 2 / 3 * xf**2).max()))


def decay_slope(N, y, lo=-18.0, hi=-13.0):
    sel = (N > lo) & (N < hi)
    return float(np.polyfit(N[sel], np.log(np.abs(y[sel])), 1)[0])


def main() -> None:
    style = PAPER_DIR / "paper.mplstyle"
    if style.exists():
        plt.style.use(style)

    # 1. Scan both flat sheets with the exact reduced system.
    scan = {"lower_sheet": {}, "upper_sheet": {}}
    for h0 in (0.0, 0.01, 0.1, 0.3, 0.6, 0.9):
        lower = np.concatenate([np.linspace(-8.0, 0.0, 9), np.linspace(0.0, sheet_edge(h0) - 1e-3, 8)[1:]])
        for x0 in lower:
            res = Orbit(x0, h0).outcome()
            scan["lower_sheet"][res] = scan["lower_sheet"].get(res, 0) + 1
            assert res == "L5", (x0, h0, res)
        for x0 in np.linspace(XP + 0.05, 8.0, 6):
            if flat_budget(x0, h0) <= 0:
                continue
            res = Orbit(x0, h0).outcome()
            scan["upper_sheet"][res] = scan["upper_sheet"].get(res, 0) + 1
            assert res == "V+", (x0, h0, res)

    # 2. Representative orbits, convergence and full-system cross-check.
    cases = [
        ("GR reference", 0.0, 0.0, "black"),
        (r"$x_0=-1.5$", -1.5, 0.0, "#0072B2"),
        (r"$x_0=0.5$", 0.5, 0.0, "#E69F00"),
        (r"$x_0=0,\ \Omega_{h0}=0.9$", 0.0, 0.9, "#009E73"),
        (r"$x_0=3$", 3.0, 0.0, "#CC79A7"),
    ]
    orbits = []
    worst_x = worst_fraction = worst_constraint = 0.0
    for label, x0, h0, color in cases:
        orb = Orbit(x0, h0)
        loose = Orbit(x0, h0, rtol=1e-9)
        assert abs(orb.delta_phi - loose.delta_phi) < 1e-6, (label, orb.delta_phi, loose.delta_phi)
        if orb.outcome() == "L5":
            dx, df, dk = full_system_check(orb)
            worst_x, worst_fraction, worst_constraint = max(worst_x, dx), max(worst_fraction, df), max(worst_constraint, dk)
        orbits.append({"label": label, "x0": x0, "h0": h0, "color": color, "orbit": orb,
                       "outcome": orb.outcome(), "delta_phi": orb.delta_phi})
    assert worst_fraction < 1e-12, worst_fraction
    assert worst_x < 1e-12, worst_x
    assert worst_constraint < 1e-6, worst_constraint
    by_label = {o["label"]: o for o in orbits}
    lower = [o for o in orbits[1:] if o["outcome"] == "L5"]

    # 3. Decay rates in the radiation era (eigenvalues -1 and -2 of R4).
    slope_x = decay_slope(by_label[r"$x_0=-1.5$"]["orbit"].N, by_label[r"$x_0=-1.5$"]["orbit"].x)
    weak_flux = Orbit(0.0, 0.3)
    slope_h = decay_slope(weak_flux.N, weak_flux.h)
    assert abs(slope_x + 1) < 0.05 and abs(slope_h + 2) < 0.05, (slope_x, slope_h)

    # 4. Net dilaton change versus x0, near-edge law and saturation.
    shift_curves = []
    for h0, color, ls in ((0.0, "#202124", "-"), (0.3, "#4D4D4D", (0, (5, 2))),
                          (0.6, "#7A7A7A", (0, (5, 1.5, 1.5, 1.5))), (0.9, "#9E9E9E", (0, (1.2, 1.2)))):
        edge = sheet_edge(h0)
        xs = np.concatenate([np.linspace(-4.0, edge - 0.05, 40), edge - np.geomspace(0.05, 2e-4, 12)])
        shift_curves.append({"h0": h0, "color": color, "ls": ls, "x0": xs.tolist(),
                             "delta_phi": [Orbit(x0, h0).delta_phi for x0 in xs], "edge": float(edge)})
    edge0 = sheet_edge(0.0)
    dist = np.geomspace(1e-1, 1e-8, 22)
    near_edge = np.array([Orbit(edge0 - d, 0.0).delta_phi for d in dist])
    log_inv = np.log(1 / dist)
    mid = (log_inv > 4) & (log_inv < 15)
    edge_slope_fit = float(np.polyfit(log_inv[mid], near_edge[mid], 1)[0])
    assert abs(edge_slope_fit - EDGE_SLOPE) < 0.02, edge_slope_fit
    initial_fractions = gr_fractions(np.array(N0))
    histories = matter_histories(initial_fractions)
    slopes = edge_slopes(initial_fractions)
    infinite_shifts = np.array([flux_free_displacement(v, initial_fractions) for v in log_inv])
    assert np.max(abs(infinite_shifts - near_edge)) < 2e-5
    saturation = {str(x0): Orbit(x0, 0.0).delta_phi for x0 in (-8.0, -50.0, -100.0)}

    # 5. Figure: 2 x 2 panels, all text typeset by LaTeX in the paper's font.
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.serif": ["Computer Modern Roman"],
                         "text.latex.preamble": r"\usepackage{amsmath}"})
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(2, 2, figsize=(6.3, 5.4), gridspec_kw={"hspace": 0.45, "wspace": 0.5})
    (ax_x, ax_log), (ax_f, ax_s) = axes
    guide = "#5F6368"
    fs = 7.5
    keys = (r"$x_0=-1.5$", r"$x_0=0.5$", r"$x_0=0,\ \Omega_{h0}=0.9$", r"$x_0=3$")
    c_neg, c_pos, c_flux, c_up = (by_label[k]["color"] for k in keys)
    o_neg, o_pos, o_flux, _ = (by_label[k]["orbit"] for k in keys)

    # (a) dilaton velocity and the two flat sheets
    ax_x.axhspan(XM, XP, color="#E6E6E6", zorder=0)
    ax_x.text(-19.3, 1.5, r"no flat physical states", fontsize=fs, color=guide, va="center")
    for level, name in ((0.0, r"GR"), (XM, r"$\mathrm{V}_-$"), (XP, r"$\mathrm{V}_+$")):
        ax_x.axhline(level, color=guide, linewidth=0.6, linestyle=(0, (4, 3)))
        ax_x.text(N_PLOT[1] + 0.4, level, name, fontsize=fs, color=guide, va="center", ha="left", clip_on=False)
    for o in orbits[1:]:
        ax_x.plot(o["orbit"].N, o["orbit"].x, color=o["color"])
    ax_x.text(-16.0, 2.92, r"$x_0=3$", color=c_up, fontsize=fs, va="center")
    # Curve labels sit beside their curves in the curve colour, without leader lines.
    ax_x.text(-19.5, 0.86, r"$x_0=0.5$", color=c_pos, fontsize=fs, va="center")
    ax_x.text(-19.3, -1.2, r"$x_0=-1.5$", color=c_neg, fontsize=fs, va="center")
    ax_x.text(-10.5, 0.36, r"$x_0=0,\ \Omega_{h0}=0.9$", color=c_flux, fontsize=fs, va="center")
    ax_x.set_xlim(*N_PLOT)
    ax_x.set_ylim(-1.7, 3.3)
    ax_x.set_xlabel(r"$N=\ln a$")
    ax_x.set_ylabel(r"$x=\dot\phi/H$")
    ax_x.set_title(r"(a)", loc="left", fontsize=9)

    # (b) decay of |x| and Omega_h, with the R4 rates drawn well below the curves
    for o in lower:
        orb = o["orbit"]
        ax_log.semilogy(orb.N, np.abs(orb.x), color=o["color"])
        if o["h0"] > 0:
            ax_log.semilogy(orb.N, orb.h, color=o["color"], linestyle=(0, (1.5, 1.2)))
    # The R4 rates are drawn as thick dashed lines running parallel to, and just
    # below, the curves they describe (a factor 6 below), over the windows where
    # those curves decay at these rates (measured slopes -1.01 and -2.00).
    # Below each curve the panel is empty, so the lines are fully visible.
    ref_style = dict(color="black", linewidth=1.5, linestyle=(0, (4, 2)), zorder=5)
    offset = 6.0
    for curve_N, curve_y, (na, nb), rate in ((o_neg.N, np.abs(o_neg.x), (-17.0, -11.0), 1),
                                             (o_flux.N, o_flux.h, (-15.0, -10.0), 2)):
        n_ref = np.linspace(na, nb, 2)
        n_mid = 0.5 * (na + nb)
        y_mid = np.interp(n_mid, curve_N, curve_y) / offset
        ax_log.semilogy(n_ref, y_mid * np.exp(-rate * (n_ref - n_mid)), **ref_style)
    ax_log.legend(handles=[Line2D([], [], color=guide, label=r"$|x|$"),
                           Line2D([], [], color=guide, linestyle=(0, (1.5, 1.2)), label=r"$\Omega_h$"),
                           Line2D([], [], **{k: v for k, v in ref_style.items() if k != "zorder"},
                                  label=r"$e^{-N},\ e^{-2N}$ (R4)")],
                  loc="upper right", frameon=False, fontsize=fs, handlelength=2.0)
    ax_log.set_xlim(*N_PLOT)
    ax_log.set_ylim(1e-12, 1e2)  # headroom for the legend above the curves
    ax_log.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1e0])
    ax_log.set_xlabel(r"$N=\ln a$")
    ax_log.set_ylabel(r"$|x|,\ \Omega_h$")
    ax_log.set_title(r"(b)", loc="left", fontsize=9)

    # Panel (c) uses a common Einstein-frame clock for both initial conditions.
    s = histories["s"]
    ax_f.semilogy(s, histories["ordinary_history"]["Omega_m"], color="#0072B2",
                  label=r"string-frame $\Omega_m$, $x_0=0$")
    ax_f.semilogy(s, histories["near_edge_history"]["Omega_m"], color="#B64A2A",
                  linestyle="-.", label=r"string-frame $\Omega_m$, near edge")
    ax_f.semilogy(s[::22], histories["f_m"][::22], color="black", linestyle="none",
                  marker="o", markersize=3.1, markerfacecolor="none", label=r"$f_m$, both")
    ax_f.set(xlim=(6, 29), ylim=(1e-5, 1.8), xlabel=r"$s=\ln(a_E/a_{E0})$",
             ylabel=r"$f_m,\ \Omega_m$")
    ax_f.set_yticks([1e-5, 1e-3, 1e-1, 1])
    ax_f.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), ncol=2,
                frameon=False, fontsize=fs, columnspacing=0.9)
    ax_f.set_title(r"(c)", loc="left", fontsize=9)

    # (d) net dilaton change = change of the string coupling, with near-edge inset
    for curve in shift_curves:
        ax_s.plot(curve["x0"], curve["delta_phi"], color=curve["color"], linestyle=curve["ls"], linewidth=1.3,
                  label=rf"$\Omega_{{h0}}={curve['h0']:g}$")
    for o in lower:
        ax_s.plot([o["x0"]], [o["delta_phi"]], marker="o", markersize=4.2, color=o["color"],
                  markeredgecolor="black", markeredgewidth=0.5, zorder=5)
    ax_s.axhline(0.0, color=guide, linewidth=0.6)
    ax_s.set_xlim(-4.0, 0.7)
    ax_s.set_ylim(-1.3, 5.0)
    ax_s.set_xlabel(r"initial dilaton velocity $x_0$")
    ax_s.set_ylabel(r"$\Delta\phi_{12}=\phi(12)-\phi_0$")
    ax_s.set_title(r"(d)", loc="left", fontsize=9)
    ax_s.legend(loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=2, frameon=False, fontsize=fs,
                handlelength=2.4, columnspacing=1.2, handletextpad=0.5)
    sec = ax_s.secondary_yaxis("right", functions=(np.exp, lambda v: np.log(np.clip(v, 1e-12, None))))
    sec.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100])
    sec.set_yticklabels([r"$0.5$", r"$1$", r"$2$", r"$5$", r"$10$", r"$20$", r"$50$", r"$100$"])
    sec.set_ylabel(r"$g_s(12)/g_{s,0}$")
    inset = ax_s.inset_axes([0.17, 0.55, 0.44, 0.34])
    inset.axvspan(4, 15, color="#DFE7ED")
    inset.plot(slopes["ln_inv_d"], slopes["local_slopes"], color="#202124", linewidth=1)
    inset.axhline(np.sqrt(3)/2, color=guide, linestyle=":", linewidth=0.7)
    inset.axhline(np.sqrt(3)/6, color=guide, linestyle=":", linewidth=0.7)
    inset.set(xlim=(0, 83), ylim=(0.20, 0.97), xticks=[0, 40, 80],
              yticks=[np.sqrt(3)/6, np.sqrt(3)/2])
    inset.set_yticklabels([r"$\sqrt{3}/6$", r"$\sqrt{3}/2$"])
    inset.set_xlabel(r"$\ln(1/d)$", fontsize=6.7, labelpad=1)
    inset.set_title("local slope", fontsize=6.8, pad=1)
    inset.tick_params(labelsize=6.2, length=2, pad=1)

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PDF_OUTPUT)
    plt.close(fig)

    payload = {
        "schema_version": 3,
        "subject": "Flat full-system orbits of the m+r+Lambda configuration off the GR submanifold",

        "initial_time_N0": N0,
        "final_time_N1": N1,
        "initial_density_fractions": "those of the GR reference (Omega_r, Omega_m, Omega_Lambda) = (1e-4, 0.3, 0.6999) at N = 0, evaluated at N0 and rescaled to the flat budget 1 - Omega_h0 - 2 x0 + 2 x0^2/3",
        "method": "exact flat reduction to (x, Omega_h, phi) with Omega_i = B f_i^GR(N - phi)",
        "sheet_scan": scan,
        "decay_rates_N_-18_to_-13": {"x (x0=-1.5)": slope_x, "Omega_h (x0=0, Omega_h0=0.3)": slope_h,
                                     "R4_eigenvalues": [-1, -2]},
        "matter_histories": histories,
        "infinite_time_edge_slope": slopes,
        "near_edge_slope": {"fit_ln_inv_d_4_to_15": edge_slope_fit, "prediction_sqrt3_over_2": EDGE_SLOPE},
        "saturation_delta_phi_for_negative_x0": saturation,
        "cross_check_full_system_from_N_-12": {
            "max_abs_x_difference": worst_x,
            "max_fraction_deviation_from_GR_at_N_minus_phi": worst_fraction,
            "max_flat_constraint_violation_full_system": worst_constraint,
        },
        "representative_orbits": [
            {"label": o["label"], "x0": o["x0"], "Omega_h0": o["h0"], "outcome": o["outcome"],
             "delta_phi": o["delta_phi"], "coupling_ratio": float(np.exp(o["delta_phi"])) if o["outcome"] == "L5" else None}
            for o in orbits
        ],
        "shift_curves": [{k: v for k, v in c.items() if k != "ls"} for c in shift_curves],
        "near_edge_curve": {"ln_inv_d": log_inv.tolist(), "delta_phi_at_N1": near_edge.tolist(), "delta_phi_at_infinity": infinite_shifts.tolist()},
        "integrator": "scipy DOP853, rtol=1e-11, atol=1e-12; Delta phi stable to 1e-6 under rtol=1e-9",
    }
    JSON_OUTPUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("sheet scan:", scan)
    print(f"decay slopes: x {slope_x:.3f} (R4: -1), Omega_h {slope_h:.3f} (R4: -2)")
    print(f"near-edge slope {edge_slope_fit:.4f} (sqrt(3)/2 = {EDGE_SLOPE:.4f})")
    print("saturation:", {k: round(v, 3) for k, v in saturation.items()})
    print(f"full-system cross-check: max|dx| = {worst_x:.2e}, max|fractions - GR(N - phi)| = {worst_fraction:.2e}, "
          f"max|Omega_k| = {worst_constraint:.2e}")
    for o in orbits:
        print(f"{o['label']}: outcome {o['outcome']}, Delta phi = {o['delta_phi']:.4f}")
    print(f"wrote {PDF_OUTPUT.relative_to(ROOT)}")
    print(f"wrote {JSON_OUTPUT.relative_to(ROOT)}")
    print("PASS")


if __name__ == "__main__":
    main()
