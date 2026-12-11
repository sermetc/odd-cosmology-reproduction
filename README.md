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

Open [the local explorer](http://127.0.0.1:8050) in your browser. Press Ctrl+C in the terminal to stop it.

- **Phase portraits.** Choose the base flux plane or the flux-free vacuum plane. Click anywhere in the plotted physical domain to set the initial state. The teal curve follows the flow forward and the orange curve traces it backward. Each branch stops at the edge of the portrait or after eight e-folds. Hover for coordinates and elapsed e-folds, drag to zoom, and double-click to reset.
- **Flat histories.** Adjust the initial dilaton velocity and flux density at `N = −20` to recompute the velocity and density curves through `N = 12`. Set both controls to zero to recover the general-relativistic reference, or set the velocity to 3 to explore the upper flat sheet. Click legend entries to hide or restore individual curves.

The app runs on your computer. It uses the same phase-plane equations and flat-orbit solver as the batch calculations.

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
