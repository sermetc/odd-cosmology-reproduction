"""Serve the local SVG explorer and compute flat-universe histories."""

import sys
from pathlib import Path

import numpy as np
from flask import Flask, jsonify, request

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from flat_orbit import N0, N1, Orbit, flat_budget, gr_fractions, sheet_edge

app = Flask(__name__, static_folder="assets")


@app.get("/")
def explorer():
    return app.send_static_file("explorer.html")


@app.get("/api/history")
def history():
    x = request.args.get("x", type=float)
    h = request.args.get("h", type=float)
    if x is None or h is None or not (-3 <= x <= 4 and 0 <= h <= .9):
        return jsonify(error="Choose x between −3 and 4 and flux between 0 and 0.9."), 400
    if flat_budget(x, h) <= 0:
        edge = sheet_edge(h)
        return jsonify(error=f"Choose x below {edge:.4f} or above {3-edge:.4f} for positive ordinary density."), 400
    orbit = Orbit(x, h)
    n = np.linspace(N0, N1, 641)
    velocity, log_flux, phi = orbit.sol.sol(n)
    flux = np.exp(log_flux)
    radiation, dust, vacuum = flat_budget(velocity, flux) * gr_fractions(n - phi)
    series = dict(n=n, velocity=velocity, radiation=radiation, dust=dust, vacuum=vacuum,
                  flux=flux, reference=gr_fractions(n)[1], phi=phi)
    return jsonify({name: values.tolist() for name, values in series.items()})


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=8050)
