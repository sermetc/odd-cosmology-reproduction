"""Phase-plane figures and trajectories in e-fold time."""

import numpy as np
import plotly.graph_objects as go
import sympy as sp
from scipy.integrate import solve_ivp

from phase_fields import BASE, LAMBDA_PLANE, x, y
from flat_orbit import XM, XP

FIELDS = {name: sp.lambdify((x, y), field, "numpy")
          for name, field in (("flux", BASE), ("vacuum", LAMBDA_PLANE))}
XMIN, XMAX, YMAX = -1., 3.6, 1.6


def integrate(field, seed, span):
    def rhs(t, z):
        return field(*z)

    def boundary(t, z):
        # The density-zero axis is invariant, so seeds on it can evolve normally.
        return min(z[0] - XMIN, XMAX - z[0], YMAX - z[1])

    boundary.terminal = True
    boundary.direction = -1
    if np.linalg.norm(field(*seed)) < 1e-13:
        return np.array([0.]), np.array(seed)[:, None]
    sol = solve_ivp(rhs, (0, span), seed, events=boundary, max_step=.035,
                    rtol=1e-9, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y


def portrait(plane, seed):
    field = FIELDS[plane]
    density = "Ωₕ" if plane == "flux" else "ΩΛ"
    fig = go.Figure()
    # Normalize in plot coordinates to expose direction across the whole field.
    shafts_x, shafts_y = [], []
    for px in np.linspace(-.88, 3.48, 22):
        for py in np.linspace(.07, 1.53, 12):
            u, v = field(px, py)
            norm = np.hypot(u / .12, v / .065)
            if norm == 0:
                continue
            dx, dy = u / norm, v / norm
            tipx, tipy = px + dx / 2, py + dy / 2
            shafts_x.extend([px-dx/2, tipx, tipx-.30*dx+.22*dy*.12/.065, None])
            shafts_y.extend([py-dy/2, tipy, tipy-.30*dy-.22*dx*.065/.12, None])
    fig.add_scatter(x=shafts_x, y=shafts_y, mode="lines", line=dict(color="#b0bfc1", width=1),
                    showlegend=False, hoverinfo="skip")
    xs = np.linspace(XMIN, XMAX, 601)
    ys = 1 - 2*xs + 2*xs**2/3
    fig.add_scatter(x=xs, y=np.where(ys >= 0, ys, np.nan), mode="lines",
                    name="Flat boundary", line=dict(color="#536578", dash="dot"))
    for span, label, color in [(-8, "Past", "#bd5935"), (8, "Future", "#006c70")]:
        times, path = integrate(field, seed, span)
        fig.add_scatter(x=path[0], y=path[1], customdata=times, mode="lines",
                        name=label, line=dict(color=color, width=3),
                        hovertemplate="x = %{x:.4f}<br>"+density+" = %{y:.4f}<br>ΔN = %{customdata:.3f}")
    points = [(0,0), (XM,0), (XP,0)]
    kinds = ["sink","saddle","sink"] if plane == "flux" else ["saddle","source","sink","saddle","sink"]
    if plane == "vacuum":
        points.extend([(1,2/3),(0,1)])
    fig.add_scatter(x=[p[0] for p in points], y=[p[1] for p in points], mode="markers",
                    marker=dict(size=9,color="#283541"), cliponaxis=False, name="Equilibria",
                    text=kinds, hovertemplate="%{text} in plane<br>x = %{x:.4f}<br>"+density+" = %{y:.4f}")
    fig.add_scatter(x=[seed[0]], y=[seed[1]], mode="markers", name="Initial state",
                    marker=dict(size=11,color="white",line=dict(color="#006c70",width=3)))
    fig.update_xaxes(title="Dilaton velocity  x", range=[XMIN,XMAX])
    fig.update_yaxes(title=density, range=[0,YMAX])
    return fig
