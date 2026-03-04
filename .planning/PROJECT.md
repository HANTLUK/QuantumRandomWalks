# QRW — Quantum Random Walks Code Restructuring

## What This Is

A properly organized Python package (`qrw`) providing the companion code for the arXiv paper "Classification of coined quantum walks on the line and comparison to correlated classical random walks" (Hantzko & Binkowski, 2025). The package simulates coined quantum random walks on the line, computes closed-form expressions, limiting distributions, and variance scaling — and produces publication-quality plots and animations via a Makefile-driven pipeline.

## Core Value

The restructured code reproduces every figure and animation from the paper identically — no behavioral changes, only structural and documentation improvements.

## Current State (v1.0 shipped 2026-03-04)

- **Package:** `qrw/` with 5 subpackages (core, analytics, plotting, animation, coin), 18 Python files, 1,812 LOC
- **Documentation:** NumPy-style docstrings and strict type hints on all 52 functions; mypy passes with `disallow_untyped_defs = true`
- **Build:** `make plot_all` reproduces all figures; `make help` lists all targets
- **Output:** `output/{data,figures,plots,animations}/` with `scripts/{cossin,limits,variances}.gp` and `scripts/postprocess.py`
- **Meta:** MIT LICENSE, CITATION.cff (CFF 1.2.0), comprehensive README (133 lines)

## Requirements

### Validated

- Simulation of coined quantum walks (symmetric and asymmetric) — existing
- Simulation of classically correlated random walks — existing
- Closed-form expressions (original and corrected) — existing
- Limiting distribution computation (classical Gaussian and quantum arcsine-type) — existing
- Limit theorem probability computation ("A new type of limit theorem") — existing
- Variance scaling plots (quantum and classical) — existing
- Gnuplot-based LaTeX figure generation (cairolatex) — existing
- GIF animations of walk evolution — existing
- Makefile-driven plot reproduction — existing
- Reorganized into `qrw/` Python package with submodules — v1.0
- Comprehensive docstrings on all functions and modules — v1.0
- Type hints throughout — v1.0
- Output directories consolidated (output/figures, output/data, output/animations, output/plots) — v1.0
- Gnuplot scripts and postprocess.py in `scripts/` — v1.0
- Makefile updated for new directory structure — v1.0
- Comprehensive README with math context, figure mapping, and usage examples — v1.0
- Clean break on imports — `from qrw import ...` only — v1.0

### Active

(None — v1.0 restructuring complete)

### Out of Scope

- Rewriting gnuplot plots in matplotlib — gnuplot produces cairolatex output for LaTeX
- Adding new physics or features — this is a restructuring project only
- Full pytest test suite — not requested; correctness verified by figure reproduction
- Publishing to PyPI — companion code, not a library
- CI/CD pipeline — no automated tests; correctness is figure reproduction

## Constraints

- **Behavioral**: All numerical outputs, plots, and animations remain identical after restructuring
- **Gnuplot**: Gnuplot scripts stay in their own language; only paths and filenames changed
- **Dependencies**: No new dependencies beyond numpy, scipy, qiskit, matplotlib
- **Imports**: Clean break — `from qrw.submodule import ...`, no backward compatibility

## Key Decisions

| Decision | Rationale | Outcome |
|----------|-----------|---------|
| Package name `qrw` | Short, matches repo name, easy to type | ✓ Good |
| Clean import break | Simpler package structure, no shim maintenance | ✓ Good |
| Keep gnuplot separate | Publication figures require LaTeX/cairolatex integration | ✓ Good |
| Consolidate output dirs | Cleaner separation: output/{data,figures,plots,animations} | ✓ Good |
| Scripts in `scripts/` | Keeps root clean; 4 files (3 .gp + postprocess.py) | ✓ Good |
| TABS_DIR → DATA_DIR | Semantic clarity; matched directory rename | ✓ Good |
| Rewrite plot_names.sh as Python | Eliminates shell dependency; pathlib is cleaner | ✓ Good |
| MIT license | Permissive, standard for companion code | ✓ Good |
| Strict type hints (NDArray) | mypy compatibility; self-documenting parameter types | ✓ Good |
| Minimal docstrings (no equation refs) | Paper is the math reference; keeps docstrings concise | ✓ Good |

---
*Last updated: 2026-03-04 after v1.0 milestone*
