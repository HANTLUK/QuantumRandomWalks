# Requirements: QRW Code Restructuring

**Defined:** 2026-03-02
**Core Value:** The restructured code must reproduce every figure and animation from the paper identically — no behavioral changes, only structural and documentation improvements.

## v1 Requirements

Requirements for the complete restructuring. Each maps to roadmap phases.

### Pre-Restructuring Cleanup

- [x] **CLEAN-01**: Duplicate `plot_probs` definitions in `plot_walks.py` resolved to single canonical definition
- [x] **CLEAN-02**: Duplicate `plot_entropies` definitions in `plot_walks.py` resolved to single canonical definition
- [x] **CLEAN-03**: Broken `Quantum_Coin.py` undefined references (`symmetric_coin`, `probs`) diagnosed and fixed or documented as excluded

### Package Infrastructure

- [x] **PKG-01**: `pyproject.toml` with hatchling build backend and all dependencies (numpy, scipy, qiskit, matplotlib) listed
- [x] **PKG-02**: `qrw/` package directory with `__init__.py` files for all subpackages
- [x] **PKG-03**: Package installable locally via `pip install -e .`
- [x] **PKG-04**: Central path module (`qrw/_paths.py`) anchoring all output paths to project root via pathlib

### Module Migration

- [x] **MIG-01**: `parametrization_walks.py` migrated to `qrw/core/parametrization.py` with absolute imports
- [x] **MIG-02**: `simulation_walks.py` migrated to `qrw/core/simulation.py` with absolute imports
- [x] **MIG-03**: `closed_form.py` migrated to `qrw/analytics/closed_form.py` with absolute imports
- [x] **MIG-04**: `limit_theorem.py` migrated to `qrw/analytics/limit_theorem.py` with absolute imports
- [x] **MIG-05**: `limiting_distribution.py` split — math to `qrw/analytics/limiting_distribution.py`, plotting to `qrw/plotting/distributions.py`
- [x] **MIG-06**: `plot_walks.py` migrated to `qrw/plotting/walks.py` with absolute imports
- [x] **MIG-07**: `plot_parameters.py` migrated to `qrw/plotting/parameters.py` with absolute imports
- [x] **MIG-08**: `animation_walks.py` migrated to `qrw/animation/walks.py` with absolute imports
- [x] **MIG-09**: `Quantum_Coin.py` migrated to `qrw/coin/correlation.py` (with fixes from CLEAN-03)
- [x] **MIG-10**: `symmetry_walk.py` migrated to `qrw/coin/symmetry.py` with absolute imports
- [x] **MIG-11**: All intra-package imports use `from qrw.submodule import ...` — no legacy import patterns

### Directory Consolidation

- [x] **DIR-01**: Output directories consolidated to `output/data/` (from `Tabs/`)
- [x] **DIR-02**: Output directories consolidated to `output/figures/` (from `Figures/`)
- [x] **DIR-03**: Output directories consolidated to `output/animations/` (from current animation output)
- [x] **DIR-04**: Gnuplot scripts moved to `scripts/` directory
- [x] **DIR-05**: `plot_names.sh` moved to `scripts/` directory
- [x] **DIR-06**: Gnuplot scripts updated with new input/output paths
- [x] **DIR-07**: Makefile updated for new directory structure — `make plot_all` produces identical outputs

### Documentation

- [x] **DOC-01**: NumPy-style docstrings on all public functions with Parameters, Returns, Notes sections
- [x] **DOC-02**: Type hints completed on all function signatures
- [x] **DOC-03**: README with paper citation (arXiv:2507.23524), math context, install command, and file guide
- [x] **DOC-04**: README figure-to-paper mapping table with exact Makefile targets
- [x] **DOC-05**: `LICENSE` file (MIT or Apache 2.0)
- [x] **DOC-06**: `CITATION.cff` file for GitHub "Cite this repository" button
- [x] **DOC-07**: `__all__` exports in all submodule `__init__.py` files
- [x] **DOC-08**: Inline `Notes` sections in docstrings with paper equation references (e.g., "Implements Eq. 3.7")
- [x] **DOC-09**: Module-level docstrings in `__init__.py` files explaining physical meaning of each submodule
- [x] **DOC-10**: Makefile `help` target listing available targets and their outputs

## v2 Requirements

Deferred to future release. Tracked but not in current roadmap.

### Extended Tooling

- **TOOL-01**: Sphinx documentation site — only if code grows beyond companion status
- **TOOL-02**: Full pytest test suite — only if new physics features are added
- **TOOL-03**: Zenodo DOI for permanent identifier — useful if citations grow

## Out of Scope

Explicitly excluded. Documented to prevent scope creep.

| Feature | Reason |
|---------|--------|
| Rewriting gnuplot in matplotlib | Gnuplot produces cairolatex output for LaTeX; matplotlib can't replicate this |
| PyPI publication | Companion code, not a library; implies maintenance promises |
| Backward compatibility shims | PROJECT.md mandates clean import break |
| CI/CD pipeline | No automated tests; correctness is figure reproduction (human judgment) |
| Jupyter notebooks | Adds separate runtime; not needed for figure reproduction |
| Configuration file (YAML/TOML) | `plot_parameters.py` already centralizes parameters |
| New physics or features | This is a restructuring project only |

## Traceability

Which phases cover which requirements. Updated during roadmap creation.

| Requirement | Phase | Status |
|-------------|-------|--------|
| CLEAN-01 | Phase 1 | Complete (2026-03-02) |
| CLEAN-02 | Phase 1 | Complete (2026-03-02) |
| CLEAN-03 | Phase 1 | Complete (2026-03-02) |
| PKG-01 | Phase 2 | Complete (2026-03-02) |
| PKG-02 | Phase 2 | Complete (2026-03-02) |
| PKG-03 | Phase 2 | Complete (2026-03-02) |
| PKG-04 | Phase 2 | Complete (2026-03-02) |
| MIG-01 | Phase 3 | Complete (2026-03-02) |
| MIG-02 | Phase 3 | Complete (2026-03-02) |
| MIG-03 | Phase 3 | Complete (2026-03-02) |
| MIG-04 | Phase 3 | Complete (2026-03-02) |
| MIG-05 | Phase 3 | Complete (2026-03-02) |
| MIG-06 | Phase 3 | Complete (2026-03-02) |
| MIG-07 | Phase 3 | Complete (2026-03-02) |
| MIG-08 | Phase 3 | Complete (2026-03-02) |
| MIG-09 | Phase 3 | Complete (2026-03-02) |
| MIG-10 | Phase 3 | Complete (2026-03-02) |
| MIG-11 | Phase 3 | Complete (2026-03-02) |
| DIR-01 | Phase 4 | Complete (2026-03-04) |
| DIR-02 | Phase 4 | Complete (2026-03-04) |
| DIR-03 | Phase 4 | Complete (2026-03-04) |
| DIR-04 | Phase 4 | Complete (2026-03-04) |
| DIR-05 | Phase 4 | Complete (2026-03-04) |
| DIR-06 | Phase 4 | Complete (2026-03-04) |
| DIR-07 | Phase 4 | Complete (2026-03-04) |
| DOC-01 | Phase 5 | Complete (2026-03-04) |
| DOC-02 | Phase 5 | Complete (2026-03-04) |
| DOC-03 | Phase 5 | Complete (2026-03-04) |
| DOC-04 | Phase 5 | Complete (2026-03-04) |
| DOC-05 | Phase 5 | Complete (2026-03-04) |
| DOC-06 | Phase 5 | Complete (2026-03-04) |
| DOC-07 | Phase 5 | Complete (2026-03-04) |
| DOC-08 | Phase 5 | Complete (2026-03-04) |
| DOC-09 | Phase 5 | Complete (2026-03-04) |
| DOC-10 | Phase 5 | Complete (2026-03-04) |

**Coverage:**
- v1 requirements: 35 total
- Mapped to phases: 35
- Unmapped: 0

---
*Requirements defined: 2026-03-02*
*Last updated: 2026-03-04 after 05-04 plan completion (all v1 requirements complete)*
