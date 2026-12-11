"""Run the Plotly trajectory explorer on the loopback interface."""

import sys
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from dash import Dash, Input, Output, dcc, html
from plotly.subplots import make_subplots

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from flat_orbit import N1, Orbit, flat_budget, gr_fractions, sheet_edge
from phase import XMAX, XMIN, YMAX, portrait

app = Dash(__name__, title="Cosmology explorer")
config = {"displaylogo": False, "responsive": True, "scrollZoom": True}


def style(fig, key):
    fig.update_layout(template="plotly_white", uirevision=key, height=540,
                      margin=dict(l=62, r=25, t=25, b=85), font=dict(family="system-ui", size=13),
                      legend=dict(orientation="h", y=-.16), paper_bgcolor="white")
    fig.update_xaxes(gridcolor="#e8edef")
    fig.update_yaxes(gridcolor="#e8edef")
    return fig


app.layout = html.Main([
    html.Header([html.P("O(D,D)-complete cosmology"), html.H1("Trajectory explorer")]),
    dcc.Store(id="seed", data=[.36, .42]),
    dcc.Tabs(id="view", value="phase", children=[
        dcc.Tab(label="Phase portraits", value="phase"), dcc.Tab(label="Flat histories", value="flat")
    ]),
    html.Section(id="phase-panel", children=[
        html.Aside([html.H2("Invariant plane"),
                    dcc.RadioItems(id="plane", options=[
                        {"label":"Base system · flux density", "value":"flux"},
                        {"label":"Flux-free · vacuum density", "value":"vacuum"}], value="flux"),
                    html.P("Click inside the portrait to integrate through that point. Drag to zoom and double-click to reset."),
                    html.Output(id="phase-status")]),
        dcc.Graph(id="portrait", config=config)
    ]),
    html.Section(id="flat-panel", hidden=True, children=[
        html.Aside([html.H2("Initial conditions"),
                    html.Label("Dilaton velocity x", htmlFor="velocity"),
                    dcc.Slider(-3, 4, .05, value=-1.5, id="velocity", marks={-3:"−3",0:"0",4:"4"},
                               tooltip={"always_visible":True,"placement":"bottom"}),
                    html.Label("Flux density Ωₕ", htmlFor="flux"),
                    dcc.Slider(0, .9, .05, value=0, id="flux", marks={0:"0",.9:"0.9"},
                               tooltip={"always_visible":True,"placement":"bottom"}),
                    html.P("Set both controls to zero for the general-relativistic reference. Click a legend entry to toggle its curve."),
                    html.Output(id="flat-status")]),
        dcc.Graph(id="history", config=config)
    ])
])


@app.callback(Output("phase-panel","hidden"), Output("flat-panel","hidden"), Input("view","value"))
def select_view(view):
    return view != "phase", view != "flat"


@app.callback(Output("portrait","figure"), Output("phase-status","children"),
              Input("plane","value"), Input("seed","data"))
def phase_view(plane, seed):
    x, y = seed
    if not (XMIN <= x <= XMAX and 0 <= y <= YMAX):
        return style(go.Figure(), plane), "Select a point inside the physical portrait."
    fig = portrait(plane, (x, y))
    return style(fig, plane), f"Seed ({x:.4f}, {y:.4f}). Each branch runs up to 8 e-folds or stops at the portrait boundary."


@app.callback(Output("history","figure"), Output("flat-status","children"),
              Input("velocity","value"), Input("flux","value"))
def flat_view(x, h):
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=.12)
    if flat_budget(x, h) <= 0:
        edge = sheet_edge(h)
        return style(fig, "invalid"), f"Choose x below {edge:.4f} or above {3-edge:.4f} for positive ordinary density."
    orbit = Orbit(x, h)
    for row, name, values, color, dashed in [
        (1,"Velocity",orbit.x,"#006c70",False), (1,"GR velocity",np.zeros_like(orbit.N),"#536578",True),
        (2,"Radiation",orbit.r,"#276eb6",False), (2,"Dust",orbit.m,"#be5731",False),
        (2,"Vacuum",orbit.L,"#007d60",False), (2,"Flux",orbit.h,"#954a88",False),
        (2,"GR dust",gr_fractions(orbit.N)[1],"#536578",True)
    ]:
        fig.add_trace(go.Scatter(x=orbit.N, y=values, name=name, mode="lines",
                                 line=dict(color=color,dash="dash" if dashed else "solid")),row=row,col=1)
    fig.update_yaxes(title="Velocity  x", row=1,col=1)
    fig.update_yaxes(title="Density  Ω", row=2,col=1)
    fig.update_xaxes(title="Expansion  N = ln(a)", row=2,col=1)
    fig.update_layout(hovermode="x unified")
    return style(fig, "history"), f"At N = {N1:g}, x = {orbit.x[-1]:.4g}, Δφ = {orbit.delta_phi:.4g}, ΩΛ = {orbit.L[-1]:.4g}."


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=8050, debug=False)
