# Reproduce Figures 1–2 and Tables 4–5 for flat and open O(D,D) cosmology.
PYTHON ?= $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)
CODE = code
ORBIT = $(CODE)/generate_fullsystem_orbits.py
TABLES = $(CODE)/generate_tables.py
FIGS = figures/phase-portraits.pdf figures/full-system-orbits.pdf
DATA = FINITE-BRANCH-LEDGER.json COMPACTIFIED-BOUNDARY-LEDGER.json BACKGROUND-TRAJECTORY.json FULL-SYSTEM-ORBITS.json
CHECKS = check_equilibrium_classification.py \
         check_bounce_remark.py \
         check_literature_overlap.py \
         check_flat_endpoints.py \
         check_flat_density_bounds.py \
         check_boundary_stability.py \
         check_continuation.py

.PHONY: all verify setup setup-interactive
.DELETE_ON_ERROR:
all: $(DATA) $(FIGS) INVENTORY-SUMMARY.tex COMPACTIFIED-BOUNDARY-SUMMARY.tex
	@$(PYTHON) $(CODE)/run_output.py "Outputs ready    4 datasets, 2 figures and 2 tables"

setup:
	@sh scripts/setup.sh requirements.txt

setup-interactive:
	@sh scripts/setup.sh interactive/requirements.txt

FINITE-BRANCH-LEDGER.json: $(CODE)/certify_finite_inventory.py $(CODE)/classify_single_extensions.py $(CODE)/classify_multi_extensions.py
	@$(PYTHON) $<
COMPACTIFIED-BOUNDARY-LEDGER.json: $(CODE)/check_compactified_source_points.py
	@$(PYTHON) $<

INVENTORY-SUMMARY.tex: $(TABLES) FINITE-BRANCH-LEDGER.json COMPACTIFIED-BOUNDARY-LEDGER.json
	@$(PYTHON) $<
COMPACTIFIED-BOUNDARY-SUMMARY.tex: INVENTORY-SUMMARY.tex
	@test -f $@ || $(PYTHON) $(TABLES)

figures/phase-portraits.pdf: $(CODE)/generate_phase_portraits.py $(CODE)/phase_fields.py paper.mplstyle
	@$(PYTHON) $<
FULL-SYSTEM-ORBITS.json: $(ORBIT) $(CODE)/flat_orbit.py $(CODE)/flat_history_diagnostics.py paper.mplstyle
	@$(PYTHON) $<
figures/full-system-orbits.pdf: FULL-SYSTEM-ORBITS.json
	@test -f $@ || $(PYTHON) $(ORBIT)

BACKGROUND-TRAJECTORY.json: $(CODE)/generate_background_trajectory.py
	@$(PYTHON) $<

verify: $(DATA)
	@set -e; i=0; for script in $(CHECKS); do \
		i=$$((i + 1)); \
		ODD_STEP="Verify $$i/$(words $(CHECKS))" $(PYTHON) $(CODE)/$$script || { \
			status=$$?; $(PYTHON) $(CODE)/run_output.py --failed "$$script"; exit $$status; \
		}; \
	done
	@$(PYTHON) $(CODE)/run_output.py "All $(words $(CHECKS)) verification scripts passed"
