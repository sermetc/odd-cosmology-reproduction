#!/usr/bin/env python3
"""Phase portraits for the invariant cosmological flow.

Two invariant planes of the system are shown.

Panel (a): the base system in the (x, Omega_h) plane.
Panel (b): the flux-free invariant plane Omega_h = 0 of the generalized
           w=-1 (lambda=4) configuration, in the (x, Omega_Lambda) plane.

The fixed points and their in-plane stability types are recomputed exactly
with SymPy and checked against the manuscript values before plotting.
"""

from __future__ import annotations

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
import sympy as sp

PDF_OUTPUT = FIGURE_DIR / "phase-portraits.pdf"

R = sp.Rational
x, y = sp.symbols("x y", real=True)

# Base system (y = Omega_h), Eq. (base-system) of the manuscript.
BASE = (
    (6 - 4 * x) * y - 2 * x + 4 * x**2 - R(4, 3) * x**3,
    y * (-4 + 4 * x - R(8, 3) * x**2 - 8 * y),
)
# Generalized w=-1 source with lambda=4 on Omega_h = 0 (y = Omega_Lambda).
HDOT_L = y - 1 - 2 * x + R(4, 3) * x**2
LAMBDA_PLANE = (
    -3 * x + 2 * x**2 - x * HDOT_L,
    y * (-2 * x - 2 * HDOT_L),
)

INK = "#202124"
FLOW = "#8A8F98"
FLAT = "#0072B2"
EXCLUDED = "#E6E6E6"
REGION_BOX = dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85)


def classify(field, point):
    jac = sp.Matrix(field).jacobian([x, y]).subs(point)
    eigs = [sp.nsimplify(sp.simplify(e)) for e in jac.eigenvals(multiple=True)]
    signs = [float(e) for e in eigs]
    if all(s < 0 for s in signs):
        kind = "sink"
    elif all(s > 0 for s in signs):
        kind = "source"
    else:
        kind = "saddle"
    for component in field:
        assert sp.simplify(component.subs(point)) == 0, (point, component)
    return kind, eigs


def draw_point(ax, px, py, kind, label, dx=0.0, dy=0.0, ha="left", va="bottom"):
    style = {
        "sink": dict(marker="o", markersize=6.0, markerfacecolor=INK, markeredgecolor=INK),
        "saddle": dict(marker="o", markersize=6.0, markerfacecolor="white", markeredgecolor=INK,
                       markeredgewidth=1.1),
        "source": dict(marker="D", markersize=5.2, markerfacecolor="white", markeredgecolor="#D55E00",
                       markeredgewidth=1.3),
        "excluded": dict(marker="x", markersize=6.0, markeredgecolor="#D55E00", markeredgewidth=1.4),
    }[kind]
    ax.plot([px], [py], linestyle="none", zorder=6, clip_on=False, **style)
    ax.text(px + dx, py + dy, label, fontsize=8, color=INK, ha=ha, va=va, zorder=7,
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))


def stream(ax, field, xlim, ylim):
    fx = sp.lambdify((x, y), field[0], "numpy")
    fy = sp.lambdify((x, y), field[1], "numpy")
    X, Y = np.meshgrid(np.linspace(*xlim, 400), np.linspace(*ylim, 400))
    U, V = fx(X, Y), fy(X, Y)
    speed = np.hypot(U, V)
    ax.streamplot(X, Y, U / (speed + 1e-12), V / (speed + 1e-12), density=1.15,
                  color=FLOW, linewidth=0.55, arrowsize=0.75, zorder=2)


def flat_curve(ax, xlim, ylim, label_x, label_side):
    # The flat surface 1 - 2x + 2x^2/3 dips below zero between the two
    # dilaton vacua, so it is drawn as two disjoint branches ending exactly
    # at the roots x = (3 -+ sqrt(3))/2.
    root_minus, root_plus = (3 - np.sqrt(3)) / 2, (3 + np.sqrt(3)) / 2
    for lo, hi in ((xlim[0], root_minus), (root_plus, xlim[1])):
        xs = np.linspace(lo, hi, 400)
        ys = 1 - 2 * xs + (2.0 / 3.0) * xs**2
        ys = np.where(ys <= ylim[1], ys, np.nan)
        ax.plot(xs, ys, color=FLAT, linewidth=1.5, linestyle="--", zorder=4)
    yl = 1 - 2 * label_x + (2.0 / 3.0) * label_x**2
    ax.text(label_x + 0.08, yl, r"$\Omega_k=0$", color=FLAT, fontsize=8, ha=label_side, va="center",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))


def main() -> None:
    style = PAPER_DIR / "paper.mplstyle"
    if style.exists():
        plt.style.use(style)
    # All text typeset by LaTeX in Computer Modern, the font of the manuscript.
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.serif": ["Computer Modern Roman"],
                         "text.latex.preamble": r"\usepackage{amsmath}"})

    s3 = sp.sqrt(3)
    xm, xp = (3 - s3) / 2, (3 + s3) / 2

    base_points = {
        "B1": {x: 0, y: 0},
        "B2": {x: xm, y: 0},
        "B3": {x: xp, y: 0},
    }
    base_types = {k: classify(BASE, p)[0] for k, p in base_points.items()}
    assert base_types == {"B1": "sink", "B2": "saddle", "B3": "sink"}
    excluded = {x: 1, y: R(-1, 3)}
    excluded_type, excluded_eigs = classify(BASE, excluded)
    assert excluded_type == "source", excluded_eigs

    lam_points = {
        "L1": {x: 0, y: 0},
        "L2": {x: xm, y: 0},
        "L3": {x: xp, y: 0},
        "L4": {x: 1, y: R(2, 3)},
        "L5": {x: 0, y: 1},
    }
    lam_types = {k: classify(LAMBDA_PLANE, p)[0] for k, p in lam_points.items()}
    # Within the flux-free plane L2 repels; the transverse flux eigenvalue
    # -6+2*sqrt(3) < 0 makes it a saddle of the full system.
    assert lam_types == {"L1": "saddle", "L2": "source", "L3": "sink", "L4": "saddle", "L5": "sink"}

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(6.3, 2.85), gridspec_kw={"wspace": 0.24})

    # Panel (a): base system.
    xlim_a, ylim_a = (-1.0, 3.6), (-0.55, 1.6)
    ax_a.axhspan(ylim_a[0], 0.0, color=EXCLUDED, zorder=0)
    ax_a.text(-0.92, -0.47, r"$\Omega_h<0$ (excluded)", fontsize=7.5, color="#5F6368", va="bottom")
    stream(ax_a, BASE, (xlim_a[0], xlim_a[1]), (0.0, ylim_a[1]))
    ax_a.axhline(0.0, color=INK, linewidth=0.7, zorder=3)
    flat_curve(ax_a, xlim_a, (0.0, ylim_a[1]), -0.08, "left")
    labels_a = {"B1": (-0.08, 0.06, "right"), "B2": (0.1, 0.05, "left"), "B3": (-0.1, 0.05, "right")}
    for key, point in base_points.items():
        dx, dy, ha = labels_a[key]
        draw_point(ax_a, float(point[x]), float(point[y]), base_types[key], key, dx, dy, ha)
    draw_point(ax_a, 1.0, -1.0 / 3.0, "excluded", r"$(1,-1/3)$", 0.12, 0.0, "left", "center")
    ax_a.text(-0.85, 0.30, "open", fontsize=8, color=FLAT, bbox=REGION_BOX)
    ax_a.text(3.05, 0.30, "open", fontsize=8, color=FLAT, bbox=REGION_BOX)
    ax_a.text(1.15, 0.90, "closed", fontsize=8, color=FLAT, bbox=REGION_BOX)
    ax_a.set_xlim(*xlim_a)
    ax_a.set_ylim(*ylim_a)
    ax_a.set_xlabel(r"$x=\dot\phi/H$")
    ax_a.set_ylabel(r"$\Omega_h$")
    ax_a.set_title(r"(a) base system", loc="left", fontsize=9)

    # Panel (b): flux-free plane of the w=-1 configuration.
    xlim_b, ylim_b = (-1.0, 3.6), (0.0, 1.6)
    stream(ax_b, LAMBDA_PLANE, xlim_b, ylim_b)
    ax_b.axhline(0.0, color=INK, linewidth=0.7, zorder=3)
    flat_curve(ax_b, xlim_b, ylim_b, 2.95, "left")
    labels_b = {
        "L1": (-0.08, 0.06, "right"),
        "L2": (0.12, 0.04, "left"),
        "L3": (-0.1, 0.04, "right"),
        "L4": (0.1, 0.05, "left"),
        "L5": (0.1, 0.05, "left"),
    }
    for key, point in lam_points.items():
        dx, dy, ha = labels_b[key]
        draw_point(ax_b, float(point[x]), float(point[y]), lam_types[key], key, dx, dy, ha)
    ax_b.text(-0.85, 0.30, "open", fontsize=8, color=FLAT, bbox=REGION_BOX)
    ax_b.text(1.5, 1.2, "closed", fontsize=8, color=FLAT, bbox=REGION_BOX)
    ax_b.set_xlim(*xlim_b)
    ax_b.set_ylim(*ylim_b)
    ax_b.set_xlabel(r"$x=\dot\phi/H$")
    ax_b.set_ylabel(r"$\Omega_\Lambda$")
    ax_b.set_title(r"(b) $w=-1$, $\lambda=4$, plane $\Omega_h=0$", loc="left", fontsize=9)

    handles = [
        plt.Line2D([], [], linestyle="none", marker="o", markersize=5.5, markerfacecolor=INK,
                   markeredgecolor=INK, label="sink"),
        plt.Line2D([], [], linestyle="none", marker="o", markersize=5.5, markerfacecolor="white",
                   markeredgecolor=INK, label="saddle"),
        plt.Line2D([], [], linestyle="none", marker="D", markersize=5.0, markerfacecolor="white",
                   markeredgecolor="#D55E00", markeredgewidth=1.3, label="source within the plane"),
        plt.Line2D([], [], linestyle="none", marker="x", markersize=5.5, markeredgecolor="#D55E00",
                   markeredgewidth=1.4, label=r"unphysical root ($\Omega_h<0$)"),
        plt.Line2D([], [], color=FLAT, linestyle="--", linewidth=1.5, label=r"flat surface $\Omega_k=0$"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, -0.13), handletextpad=0.3, columnspacing=1.0)

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PDF_OUTPUT)
    plt.close(fig)
    assert PDF_OUTPUT.exists() and PDF_OUTPUT.stat().st_size > 0
    print("base types:", base_types)
    print("excluded root (1,-1/3):", excluded_type, excluded_eigs)
    print("Lambda-plane types:", lam_types)
    print(f"wrote {PDF_OUTPUT.relative_to(ROOT)}")
    print("PASS")


if __name__ == "__main__":
    main()
