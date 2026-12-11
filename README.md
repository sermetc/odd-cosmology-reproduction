# Equilibria and flat universes in O(D,D)-complete cosmology

This repository reproduces two calculations. The first finds equilibrium points and continuous families across eight combinations of dust, radiation and vacuum energy. The second integrates flat-universe trajectories and compares them with an exact general-relativistic reference solution.

## Install

On Linux or macOS, use Git, GNU Make and Python 3.14 (tested with CPython 3.14.6). To generate the figures, install TeX Live or MacTeX with `latex` on your path. Matplotlib uses LaTeX to typeset the axis labels.

```sh
git clone https://github.com/sermetc/odd-cosmology-reproduction.git
cd odd-cosmology-reproduction
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Interactive trajectory explorer

From the repository root, activate the virtual environment and run

```sh
python -m pip install -r interactive/requirements.txt
python interactive/explore.py
```

Open the local URL printed beside `Running on` in your terminal. Each launch automatically gets an available port, so you can run multiple copies at once. Press Ctrl+C in that terminal to stop its copy.

- **Flux plane and vacuum plane.** Hover to probe the flow direction and curvature. Click several initial states to overlay trajectories. Solid paths run forward, dashed paths run backward, and moving dots indicate direction. Use **Straddle V₋** to compare seeds on opposite sides of the flat boundary, or **3D flux lift** to see a nonzero-flux orbit projected onto the vacuum plane. **Clear paths** removes your launches from the selected plane.
- **Flat histories.** Choose the lower or upper flat sheet. The velocity slider follows the allowed range as you change the initial flux. Adjust the initial state at `N = −20`. Hover over either graph or use the expansion slider to read both graphs at the same e-fold. Toggle individual density curves in the legend. Zero initial velocity and flux recover the general-relativistic reference.

The SVG phase portraits adapt the authors’ [stringy-gravity interactive plots](https://sermet.me/stringy-gravity/). Their browser-side RK4 integration follows the normalized vector field to show orbit geometry. Animation speed is illustrative, and a reported equilibrium indicates entry into its numerical neighborhood. The history curves use the batch calculation’s SciPy solver in e-fold time.

## Reproduce and verify

Run both commands from the repository root with the virtual environment active.

```sh
make PYTHON=python all
make PYTHON=python verify
```

The first command generates the datasets, tables and figures. The second runs six checks covering the equilibrium classification, Hubble-rate crossings, exact solutions, flat endpoints, density bounds and boundary stability. A successful run exits with status zero and ends with `All boundary stability checks passed.` To repeat the calculation after changing parameters, run `make -B PYTHON=python all`, then rerun verification.

## Read the results

| Calculation | Generated files | What to look for |
| --- | --- | --- |
| Finite equilibria | `FINITE-BRANCH-LEDGER.json`, `INVENTORY-SUMMARY.tex` | Across eight configurations, 68 algebraic branches yield 40 physical points or sets. Each continuous family counts once per configuration. Shared vacua recur across configurations. |
| Boundary equilibria | `COMPACTIFIED-BOUNDARY-LEDGER.json`, `COMPACTIFIED-BOUNDARY-SUMMARY.tex` | Seven equilibrium representatives in the weighted density charts. |
| Reference trajectory | `BACKGROUND-TRAJECTORY.json` | Radiation–matter equality, the acceleration transition and the peak matter fraction along the exact solution. |
| Flat-universe evolution | `FULL-SYSTEM-ORBITS.json`, `figures/full-system-orbits.pdf` | Numerical trajectories and their comparison with the reference solution. |
| Phase portraits | `figures/phase-portraits.pdf` | Flow directions and equilibria on two invariant planes. |

For a smaller first run, use `make PYTHON=python INVENTORY-SUMMARY.tex`. This generates both equilibrium ledgers and their tables without rendering figures. The symbolic calculation starts in [certify_finite_inventory.py](code/certify_finite_inventory.py). The numerical trajectories start in [generate_fullsystem_orbits.py](code/generate_fullsystem_orbits.py).
