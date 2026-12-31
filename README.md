# Global dynamics of flat and open universes in O(D,D)-complete cosmology

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25831432.svg)](https://doi.org/10.5281/zenodo.25831432)

This repository contains the calculations behind Figures 1–2 and Tables 4–5. The scripts classify equilibria, integrate flat-universe trajectories and check how flat and open solutions continue through zero expansion. The [interactive explorer](#interactive-trajectory-explorer) lets you choose initial conditions and follow individual trajectories.

Use [v1.0.5](https://github.com/sermetc/odd-cosmology-reproduction/tree/v1.0.5) to reproduce these results. The scripts define all inputs and require no external datasets.

## Install

On Linux or macOS, install Git, GNU Make and **CPython 3.11–3.14** with `venv` and `pip`. We tested the calculations with Python 3.14.6. For the figures, install TeX Live or MacTeX with `latex` on your path.

```sh
git clone https://github.com/sermetc/odd-cosmology-reproduction.git
cd odd-cosmology-reproduction
make setup
```

Setup prefers Python 3.14, creates or reuses `.venv` and installs prebuilt packages. Make uses that environment automatically. You can keep your usual Python version as the system default.

For a quick test without LaTeX, run `make INVENTORY-SUMMARY.tex`. This generates both equilibrium tables.

### If setup finds Python 3.15

[SciPy 1.16.3](https://pypi.org/project/scipy/1.16.3/#files) has no prebuilt package for Python 3.15. Install a compatible Python alongside it. On macOS with Homebrew, run `brew install python@3.14`. On Linux, install a supported Python and its matching `venv` package.

If an earlier attempt created `.venv` with an incompatible Python, run `deactivate` if it is active. From the repository root, set that environment aside and retry. The first command leaves any existing backup in place.

```sh
if [ -d .venv ] && [ ! -e .venv-backup ]; then mv .venv .venv-backup; fi
make setup
```

If pip reports that no matching distribution is available, check your Python version, platform and package index. Setup uses wheels only, so it will stop before trying to compile SciPy locally.

## Interactive trajectory explorer

Run these commands from the repository root. This also works as a standalone installation for the explorer without LaTeX.

```sh
make setup-interactive
.venv/bin/python interactive/explore.py
```

Open the local URL printed beside `Running on` in your terminal. Each launch automatically gets an available port, so you can run multiple copies at once. Press Ctrl+C in that terminal to stop its copy.

- **Flux plane and vacuum plane.** Hover to probe the flow direction and curvature. Click several initial states to overlay trajectories. Solid paths run forward, dashed paths run backward, and moving dots indicate direction. Use **Straddle V₋** to compare seeds on opposite sides of the flat boundary, or **3D flux lift** to see a nonzero-flux orbit projected onto the vacuum plane. **Clear paths** removes your launches from the selected plane.
- **Flat histories.** Choose the lower or upper flat sheet. The velocity slider follows the allowed range as you change the initial flux. Adjust the initial state at `N = −20`. Hover over either graph or use the expansion slider to read both graphs at the same e-fold. Toggle individual density curves in the legend. Zero initial velocity and flux recover the general-relativistic reference.

The SVG phase portraits adapt the authors’ [stringy-gravity interactive plots](https://sermet.me/stringy-gravity/). Their browser-side RK4 integration follows the normalized vector field to show orbit geometry. Animation speed is illustrative, and a reported equilibrium indicates entry into its numerical neighborhood. The history curves use the batch calculation’s SciPy solver in e-fold time.

## Reproduce and verify

After setup, run both commands from the repository root.

```sh
make all
make verify
```

The first command generates four JSON files, two LaTeX tables and two PDF figures. The second runs seven verification scripts. Keep Python assertions enabled. To regenerate all outputs after changing parameters, run `make -B all` and repeat verification.

Figure 2(d) takes 804 samples across four displacement curves. A single progress bar tracks completed samples and elapsed time. Wider terminals also show the estimated time remaining for this step. Redirected logs record one line per completed curve.

Each verification step has a numbered heading. A ✓ marks a successful check. If a script fails, verification stops and a ✗ identifies the script. Set `NO_COLOR=1` to disable terminal colors. Redirected logs omit color codes automatically.

The final script, [check_continuation.py](code/check_continuation.py), checks curvature identities and 12 cases covering both signs of the Einstein-frame expansion rate, crossings of `H = 0` and asymptotic limits. It also checks the local slopes at `log(1/d) = 50` and `55`. Run it separately with `.venv/bin/python code/check_continuation.py`.

## Read the results

| Calculation | Generated files | What to look for |
| --- | --- | --- |
| Table 4 · Finite equilibria | `FINITE-BRANCH-LEDGER.json`, `INVENTORY-SUMMARY.tex` | Across eight configurations, 68 algebraic branches yield 40 physical points or sets. Each continuous family counts once per configuration. Shared vacua recur across configurations. |
| Section 6 and Table 5 · Boundary equilibria | `COMPACTIFIED-BOUNDARY-LEDGER.json`, `COMPACTIFIED-BOUNDARY-SUMMARY.tex` | The calculation checks 16 weighted large-velocity charts and 20 weighted density charts. Table 5 lists seven representatives in the density charts. |
| Section 7.1 · Reference trajectory | `BACKGROUND-TRAJECTORY.json` | Radiation–matter equality, the acceleration transition and the peak matter fraction along the exact solution. |
| Figure 1 · Phase portraits | `figures/phase-portraits.pdf` | Flow directions and equilibria on two invariant planes. |
| Figure 2 · Flat-universe evolution | `FULL-SYSTEM-ORBITS.json`, `figures/full-system-orbits.pdf` | The survey follows 128 trajectories, 96 on the lower sheet and 32 on the upper sheet. Panel (d) uses 201 samples per curve and a separate 22-point grid for the slope fit. |

The symbolic calculation starts in [certify_finite_inventory.py](code/certify_finite_inventory.py). The numerical trajectories start in [generate_fullsystem_orbits.py](code/generate_fullsystem_orbits.py).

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

This removes all packages installed in `.venv`, including the optional explorer dependencies. Your source files, generated results, system Python and other virtual environments remain intact. If you kept a `.venv-backup` during troubleshooting, it stays in place. Run `make setup` to recreate the environment.
