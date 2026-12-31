# Global dynamics of flat and open universes in O(D,D)-complete cosmology

This repository contains the calculations behind Figures 1–2 and Tables 4–5. The scripts classify equilibria, integrate flat-universe trajectories and check how flat and open solutions continue through zero expansion. The [interactive explorer](#interactive-trajectory-explorer) lets you choose initial conditions and follow individual trajectories.

Use [v1.0.2](https://github.com/sermetc/odd-cosmology-reproduction/tree/v1.0.2) to reproduce these results. The scripts define all inputs and require no external datasets.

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

The first command generates four JSON files, two LaTeX tables and two PDF figures. The second runs seven verification scripts. Keep Python assertions enabled. To regenerate all outputs after changing parameters, run `make -B PYTHON=python all` and repeat verification.

Each verification step has a numbered heading. A ✓ marks a successful check. If a script fails, verification stops and a ✗ identifies the script. Set `NO_COLOR=1` to disable terminal colors. Redirected logs omit color codes automatically.

The final script, [check_continuation.py](code/check_continuation.py), checks curvature identities and 12 cases covering both signs of the Einstein-frame expansion rate, crossings of `H = 0` and asymptotic limits. It also checks the local slopes at `log(1/d) = 50` and `55`. Run it separately with `python code/check_continuation.py`.

## Read the results

| Calculation | Generated files | What to look for |
| --- | --- | --- |
| Table 4 · Finite equilibria | `FINITE-BRANCH-LEDGER.json`, `INVENTORY-SUMMARY.tex` | Across eight configurations, 68 algebraic branches yield 40 physical points or sets. Each continuous family counts once per configuration. Shared vacua recur across configurations. |
| Section 6 and Table 5 · Boundary equilibria | `COMPACTIFIED-BOUNDARY-LEDGER.json`, `COMPACTIFIED-BOUNDARY-SUMMARY.tex` | The calculation checks 16 weighted large-velocity charts and 20 weighted density charts. Table 5 lists seven representatives in the density charts. |
| Section 7.1 · Reference trajectory | `BACKGROUND-TRAJECTORY.json` | Radiation–matter equality, the acceleration transition and the peak matter fraction along the exact solution. |
| Figure 1 · Phase portraits | `figures/phase-portraits.pdf` | Flow directions and equilibria on two invariant planes. |
| Figure 2 · Flat-universe evolution | `FULL-SYSTEM-ORBITS.json`, `figures/full-system-orbits.pdf` | The survey follows 128 trajectories, 96 on the lower sheet and 32 on the upper sheet. Panel (d) uses 201 samples per curve and a separate 22-point grid for the slope fit. |

For a smaller first run, use `make PYTHON=python INVENTORY-SUMMARY.tex`. This generates both equilibrium ledgers and their tables without rendering figures. The symbolic calculation starts in [certify_finite_inventory.py](code/certify_finite_inventory.py). The numerical trajectories start in [generate_fullsystem_orbits.py](code/generate_fullsystem_orbits.py).

## Remove the virtual environment

Stop any running calculations or the interactive explorer with `Ctrl+C`. Run `deactivate` in each terminal where this project's environment is active. Skip this step if you have already closed those terminals.

From the `odd-cosmology-reproduction` directory, run the following command on Linux or macOS. It checks for a project file and the virtual environment configuration before removing `.venv`.

```sh
if [ -f ./code/flat_orbit.py ] && [ -f ./.venv/pyvenv.cfg ]; then
    rm -r ./.venv
else
    echo "Check that you are in the repository root and that .venv exists."
fi
```

This removes all packages installed in `.venv`, including the optional explorer dependencies. Your source files, generated results, system Python and other virtual environments remain intact. To recreate the environment, follow the [installation steps](#install).
