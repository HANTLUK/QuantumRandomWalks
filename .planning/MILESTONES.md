# Milestones

## v1.0 — Code Restructuring (Shipped 2026-03-04)

**Phases:** 5 | **Plans:** 12 | **Python:** 1,812 LOC across 18 modules
**Timeline:** 2026-03-02 → 2026-03-04

### What Was Delivered

Transformed 10 flat Python scripts into a properly organized `qrw/` Python package with full documentation, type hints, and a reproducible build pipeline.

### Key Accomplishments

1. **Pre-restructuring audit** — Resolved duplicate function definitions and broken references
2. **Package skeleton** — Created installable `qrw/` package with editable install and path infrastructure
3. **Module migration** — Migrated all 10 scripts into `qrw/{core,analytics,plotting,animation,coin}` subpackages with correct absolute imports
4. **Output consolidation** — Consolidated 4 output directories into `output/{data,figures,plots,animations}/`; migrated gnuplot pipeline to `scripts/`; rewrote `plot_names.sh` as `postprocess.py`
5. **Documentation polish** — Added NumPy-style docstrings and strict type hints to all 52 functions; wrote comprehensive README with math context and figure mapping; added MIT LICENSE and CITATION.cff

### Requirements

35/35 requirements complete (CLEAN-01–03, PKG-01–04, MIG-01–11, DIR-01–07, DOC-01–10)

### Archive

- `.planning/milestones/v1.0-ROADMAP.md` — Full phase details
- `.planning/milestones/v1.0-REQUIREMENTS.md` — All requirements with traceability

---
*Milestone completed: 2026-03-04*
