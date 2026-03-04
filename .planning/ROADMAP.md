# Roadmap: QRW — Quantum Random Walk Code Restructuring

## Overview

Transforms 10 flat Python scripts at the project root into a properly organized `qrw/` Python package. The journey proceeds in strict dependency order: first clean up bugs that would corrupt the package API, then build the infrastructure that makes imports work, then migrate modules one layer at a time from foundation to output, then consolidate all output directories and the gnuplot pipeline as one atomic unit, and finally layer in docstrings, type hints, and README polish. Every phase is verifiable: either the code runs and imports work, or it does not.

## Phases

**Phase Numbering:**
- Integer phases (1, 2, 3): Planned milestone work
- Decimal phases (2.1, 2.2): Urgent insertions (marked with INSERTED)

Decimal phases appear between their surrounding integers in numeric order.

- [x] **Phase 1: Pre-Restructuring Audit** - Resolve duplicate functions and broken references before any file moves
- [x] **Phase 2: Package Skeleton and Infrastructure** - Create installable `qrw/` package with path infrastructure
- [x] **Phase 3: Module Migration** - Migrate all Python modules into `qrw/` subpackages in dependency order
- [x] **Phase 4: Output Directory and Gnuplot Pipeline** - Consolidate output dirs and migrate gnuplot pipeline as atomic unit
- [x] **Phase 5: Documentation, Type Hints, and Polish** - Add docstrings, type hints, README, LICENSE, and CITATION.cff

## Phase Details

### Phase 1: Pre-Restructuring Audit
**Goal**: Every script runs correctly and every public function exists exactly once, establishing a clean baseline before any restructuring begins
**Depends on**: Nothing (first phase)
**Requirements**: CLEAN-01, CLEAN-02, CLEAN-03
**Success Criteria** (what must be TRUE):
  1. Running `flake8 --select=F811 plot_walks.py` reports zero duplicate-definition warnings
  2. `plot_probs` and `plot_entropies` each exist as a single canonical definition in `plot_walks.py`
  3. `Quantum_Coin.py` either runs without `NameError` or its broken status is documented with a clear migration plan for Phase 3
**Plans**: 1 plan

Plans:
- [x] 01-01-PLAN.md — Remove duplicate function definitions from plot_walks.py and implement missing probs()/symmetric_coin() in Quantum_Coin.py

### Phase 2: Package Skeleton and Infrastructure
**Goal**: An installable `qrw` package skeleton exists with path infrastructure in place, so every subsequent module migration can use correct absolute imports and output paths from the start
**Depends on**: Phase 1
**Requirements**: PKG-01, PKG-02, PKG-03, PKG-04
**Success Criteria** (what must be TRUE):
  1. `pip install -e .` completes without errors from the project root
  2. `python -c "import qrw"` succeeds in any working directory
  3. `qrw/_paths.py` exists and all output path constants resolve correctly regardless of working directory
  4. All subpackage `__init__.py` files exist (core, analytics, plotting, animation, coin)
**Plans**: 1 plan

Plans:
- [x] 02-01-PLAN.md — Create package skeleton (pyproject.toml, qrw/ directory tree, __init__.py files, _paths.py) and verify editable install

### Phase 3: Module Migration
**Goal**: All Python logic lives inside `qrw/` subpackages with correct absolute imports, following the dependency hierarchy from foundation to output layers
**Depends on**: Phase 2
**Requirements**: MIG-01, MIG-02, MIG-03, MIG-04, MIG-05, MIG-06, MIG-07, MIG-08, MIG-09, MIG-10, MIG-11
**Success Criteria** (what must be TRUE):
  1. `from qrw.core.parametrization import ...` and `from qrw.core.simulation import ...` work and produce identical numerical outputs to the original scripts
  2. `from qrw.analytics.closed_form import ...`, `from qrw.analytics.limit_theorem import ...`, and `from qrw.analytics.limiting_distribution import ...` all import without error
  3. `from qrw.plotting.walks import ...`, `from qrw.plotting.distributions import ...`, and `from qrw.plotting.parameters import ...` import and produce identical plots to the originals
  4. `from qrw.animation.walks import ...` imports and produces identical GIF output
  5. No intra-package import uses a legacy relative or root-level module name — all use `from qrw.submodule import ...`
**Plans**: 4 plans

Plans:
- [x] 03-01-PLAN.md — Migrate core layer (parametrization_walks.py, simulation_walks.py) and rewrite Makefile to explicit targets
- [x] 03-02-PLAN.md — Migrate analytics layer (closed_form.py, limit_theorem.py) and split limiting_distribution.py into math/plotting halves
- [x] 03-03-PLAN.md — Migrate plotting layer (plot_walks.py, plot_parameters.py)
- [x] 03-04-PLAN.md — Migrate animation + coin layer (animation_walks.py, Quantum_Coin.py, symmetry_walk.py) and verify MIG-11 import compliance

### Phase 4: Output Directory and Gnuplot Pipeline
**Goal**: All outputs land in `output/data/`, `output/figures/`, and `output/animations/`; gnuplot scripts and `plot_names.sh` live in `scripts/`; and `make plot_all` produces identical figures in the new locations
**Depends on**: Phase 3
**Requirements**: DIR-01, DIR-02, DIR-03, DIR-04, DIR-05, DIR-06, DIR-07
**Success Criteria** (what must be TRUE):
  1. `output/data/`, `output/figures/`, and `output/animations/` exist and receive all generated files (old `Tabs/`, `Figures/`, `Plots/`, `Animations/` directories are no longer used)
  2. `scripts/` directory contains all `.gp` gnuplot files and `plot_names.sh`
  3. `make plot_all` runs to completion without path errors
  4. Figure file sizes and checksums of outputs produced by `make plot_all` match those produced by the original Makefile on the same input data
**Plans**: 2 plans

Plans:
- [x] 04-01-PLAN.md -- Update Python path constants (TABS_DIR -> DATA_DIR), migrate all output files to output/ subdirectories via git mv
- [x] 04-02-PLAN.md -- Migrate gnuplot scripts and plot_names.sh to scripts/, update all paths

### Phase 5: Documentation, Type Hints, and Polish
**Goal**: Every public function has a NumPy-style docstring and type hints; the README enables any paper reader to install the package and reproduce every figure; and the repository has a LICENSE and CITATION.cff
**Depends on**: Phase 4
**Requirements**: DOC-01, DOC-02, DOC-03, DOC-04, DOC-05, DOC-06, DOC-07, DOC-08, DOC-09, DOC-10
**Success Criteria** (what must be TRUE):
  1. Every public function in `qrw/` has a NumPy-style docstring with Parameters, Returns, and Notes sections; `mypy qrw/` reports no missing annotation errors
  2. README contains paper citation (arXiv:2507.23524), math context paragraph, `pip install -e .` install command, and a figure-to-Makefile-target mapping table
  3. `LICENSE` file exists at project root; `CITATION.cff` file exists and is valid
  4. All submodule `__init__.py` files have `__all__` exports and module-level docstrings explaining the physical meaning of each submodule
  5. `make help` lists all available Makefile targets with descriptions
**Plans**: 4 plans

Plans:
- [x] 05-01-PLAN.md — Docstrings and type hints for core and analytics layers (6 modules, 29 functions)
- [x] 05-02-PLAN.md — Docstrings and type hints for plotting, animation, and coin layers (6 modules, 20 functions)
- [x] 05-03-PLAN.md — README, LICENSE, and CITATION.cff
- [x] 05-04-PLAN.md — __init__.py exports and module docstrings, mypy config, Makefile help target

## Progress

**Execution Order:**
Phases execute in numeric order: 1 → 2 → 3 → 4 → 5

| Phase | Plans Complete | Status | Completed |
|-------|----------------|--------|-----------|
| 1. Pre-Restructuring Audit | 1/1 | Complete | 2026-03-02 |
| 2. Package Skeleton and Infrastructure | 1/1 | Complete | 2026-03-02 |
| 3. Module Migration | 4/4 | Complete | 2026-03-02 |
| 4. Output Directory and Gnuplot Pipeline | 2/2 | Complete | 2026-03-04 |
| 5. Documentation, Type Hints, and Polish | 4/4 | Complete | 2026-03-04 |
