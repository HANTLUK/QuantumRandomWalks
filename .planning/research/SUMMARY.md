# Project Research Summary

**Project:** QRW — Quantum Random Walk companion code restructuring
**Domain:** Scientific Python companion code repository (arXiv paper)
**Researched:** 2026-03-01
**Confidence:** HIGH

## Executive Summary

This project is a companion code repository for the arXiv paper "Classification of coined quantum walks on the line" (Hantzko & Binkowski, 2025). It is not a general-purpose library and will not be published to PyPI. The task is to restructure approximately 10 flat Python scripts into a properly organized, importable `qrw/` Python package with full docstrings, type hints, and a professional README that allows paper readers to reproduce every figure. The research consensus is clear: follow Scientific Python Development Guide conventions, use the flat layout (no `src/`), and keep the scope tightly bounded to companion code quality — not full library infrastructure.

The recommended approach is a dependency-ordered restructuring that creates the package skeleton and path infrastructure first, then migrates modules from the foundation layer upward (parametrization → simulation → analytics → plotting/animation), and finally adds docstrings, type hints, and README polish. The stack is minimal and battle-tested: hatchling for build, Ruff for linting/formatting, mypy for type checking, and Sphinx with pydata-sphinx-theme and numpydoc for optional documentation. All tools are cross-checked against current PyPI versions and the Scientific Python Development Guide.

The primary risks are operational: hardcoded output paths break when functions are called from outside the project root; duplicate function definitions in `plot_walks.py` will silently corrupt the canonical API if not resolved first; `Quantum_Coin.py` contains broken undefined-name references that will surface as runtime errors once the module is imported by the package; and the gnuplot pipeline (Python → .dat → gnuplot → .tex/.pdf → LaTeX) is a four-point integration that must be migrated as one atomic unit. All pitfalls have well-defined prevention strategies and are addressed by the phased build order from the architecture research.

---

## Key Findings

### Recommended Stack

The project already runs on Python 3.13 with numpy, scipy, matplotlib, and qiskit as dependencies — no runtime changes are needed. The tooling addition is purely for development quality: `pyproject.toml` with hatchling as build backend enables `pip install -e .` and clean imports; Ruff replaces flake8, isort, and black in a single tool; mypy in non-strict mode handles the existing partial type hint coverage; and Sphinx with numpydoc and pydata-sphinx-theme is optional but available for future use. The NumPy docstring style is mandated because it matches the exact dependency ecosystem (NumPy, SciPy, matplotlib all use numpydoc) and handles mathematical function signatures with array parameters naturally.

**Core technologies:**
- Python 3.13: runtime — already installed, no change needed
- pyproject.toml + hatchling 1.29.0: build system — enables `pip install -e .` with zero extra config
- Ruff 0.15.4: linting and formatting — replaces flake8/isort/black, Scientific Python Development Guide primary recommendation
- mypy 1.19.1: static type checking — gold standard for scientific Python; better numpy stub support than pyright
- numpydoc 1.10.0: Sphinx extension — used by NumPy, SciPy, matplotlib; native to the dependency ecosystem
- Sphinx 9.1.0 + pydata-sphinx-theme 0.16.1: documentation — optional for now, scaffolded for future use
- pre-commit: enforce Ruff and mypy automatically before each commit

### Expected Features

The feature research distinguishes sharply between what paper reviewers expect (table stakes), what makes this code stand above the median physics paper code drop (differentiators), and what would add net-negative complexity for a companion repository (anti-features). Sphinx documentation, CI/CD, Jupyter notebooks, and PyPI publishing are all explicitly anti-features for this scope.

**Must have (table stakes — v1):**
- `pyproject.toml` with listed dependencies — enables `pip install -e .` and clean imports
- `qrw/` package with submodules and `__init__.py` files — makes `from qrw.core import ...` work
- All internal imports updated to absolute package imports — no broken references after restructuring
- Duplicate function removal (`plot_probs`, `plot_entropies` in `plot_walks.py`) — prerequisite for canonical package API
- NumPy-style docstrings on all public functions — scientific Python community standard
- Type hints completed throughout — enables IDE completion and mypy
- README with paper citation, math context, install command, and figure reproduction table
- `LICENSE` file — required for open research code
- Consolidated output directories (`output/data`, `output/figures`, `output/plots`, `output/animations`)
- `scripts/` directory for gnuplot and shell scripts

**Should have (differentiators — v1.x):**
- `CITATION.cff` file — GitHub renders as "Cite this repository" button; low effort, high citation value
- `__all__` exports in submodule `__init__.py` — declares the public API explicitly
- Inline `Notes` sections in docstrings with paper equation references (e.g., "Implements Eq. 3.7")
- Module-level docstrings in `__init__.py` files explaining the physical meaning of each submodule
- Makefile `help` target — zero-effort discoverability for new users

**Defer (v2+):**
- Sphinx documentation site — only if the code grows beyond companion status into a reusable library
- Full pytest test suite — only if new physics features are added
- Zenodo DOI — useful if citations grow and a permanent identifier is needed

### Architecture Approach

The restructuring follows a strict four-layer dependency hierarchy: Foundation (core/parametrization) → Computation (core/simulation, analytics/*) → Output (plotting/*, animation/*) → Entry Layer (Makefile, scripts/). Imports flow strictly downward; no upward or cross-layer imports are permitted. The most architecturally significant operation is splitting `limiting_distribution.py`, which currently mixes pure math functions (belong in `analytics/`) with plotting and file-writing functions (belong in `plotting/distributions.py`). Output paths are centralized in a single `qrw/_paths.py` module using `pathlib.Path(__file__).resolve().parent.parent` as the anchor, eliminating all hardcoded relative path strings.

**Major components:**
1. `qrw/core/` — Foundation layer: `parametrization.py` (coin matrices, unitary parametrization, initial states) and `simulation.py` (walk evolution, probability extraction, variance). No intra-package dependencies. Everything else imports from here.
2. `qrw/analytics/` — Computation layer: `closed_form.py`, `limit_theorem.py`, `limiting_distribution.py` (math only). Pure computation, no I/O side effects, imports `core` only.
3. `qrw/plotting/` — Output layer: `walks.py`, `distributions.py`, `parameters.py`. All matplotlib output and `.dat` file generation. Imports `core` and `analytics`, never imported by them.
4. `qrw/animation/` — Output layer: `walks.py`. GIF output via FuncAnimation + PillowWriter. Separated from `plotting/` due to different output type and dependencies.
5. `qrw/coin/` — Ancillary: `correlation.py` (Quantum_Coin.py, needs bug fix) and `symmetry.py` (self-contained geometry).
6. `scripts/` — Gnuplot `.gp` files and `plot_names.sh`. Not part of the Python package.
7. `qrw/_paths.py` — Central path constants. Anchors all output paths to project root regardless of working directory.

### Critical Pitfalls

All 7 pitfalls identified have direct prevention steps. The top 5 that can break the restructuring are:

1. **Hardcoded output paths break when called from any directory other than project root** — Fix first, before any module migration, by creating `qrw/_paths.py` with pathlib-anchored constants. All output-writing functions use these constants.
2. **Duplicate `plot_probs` and `plot_entropies` definitions silently overwrite** — Audit with `flake8 --select=F811` before touching any file. Confirm identity, keep the second (last) definition only.
3. **`Quantum_Coin.py` has undefined names (`symmetric_coin`, `probs`) that raise `NameError` at runtime** — Run `python3 Quantum_Coin.py` before restructuring. Either fix missing definitions or document the file as excluded.
4. **Circular imports from `qrw/__init__.py` eager re-exports** — Keep `__init__.py` minimal. Users import from specific submodules, not from the top-level namespace. Add re-exports incrementally after confirming the full acyclic dependency graph.
5. **Gnuplot pipeline is a four-point integration** — Treat `scripts/*.gp`, `scripts/plot_names.sh`, Python output paths, and Makefile as one atomic migration unit. Changing any one without the others silently produces outputs in wrong directories.

---

## Implications for Roadmap

Based on combined research, the dependency graph and pitfall-to-phase mapping converge on a 5-phase structure. The ordering is non-negotiable: foundation infrastructure must precede any module migration, and module migration must precede docstring/type-hint polish.

### Phase 1: Pre-Restructuring Audit

**Rationale:** Two critical issues must be resolved before any file is moved or renamed. If carried into the package, duplicate function definitions create an ambiguous canonical API, and the broken `Quantum_Coin.py` will surface as import errors. This phase has zero architecture prerequisites — it operates on the existing flat scripts as-is.

**Delivers:** A clean, unambiguous baseline where every script runs correctly and every function exists exactly once. Establishes what the canonical definitions are.

**Addresses:** Duplicate function removal (FEATURES.md table stakes), broken `Quantum_Coin.py` (PITFALLS.md Pitfall 7)

**Avoids:** Silent function overwrite in the package (Pitfall 2), NameError import failures (Pitfall 7)

**No research needed:** Standard code audit; uses `flake8 --select=F811` and direct script execution.

---

### Phase 2: Package Skeleton and Infrastructure

**Rationale:** This is the critical unlock phase. `pyproject.toml`, `qrw/__init__.py`, and `qrw/_paths.py` must exist before any module can be migrated. The path infrastructure (Pitfall 1) must be established here — every subsequent module migration depends on it. The `__init__.py` policy (minimal, no eager re-exports) must be decided here to prevent circular imports (Pitfall 3).

**Delivers:** An installable `qrw` package skeleton (`pip install -e .` works), `qrw/_paths.py` with all output path constants, empty subpackage `__init__.py` files, and `pyproject.toml` with pinned dependencies including Qiskit version.

**Addresses:** Package installable locally (FEATURES.md), `pyproject.toml` with dependencies (FEATURES.md), Qiskit version pinning (Pitfall 4), path infrastructure (Pitfall 1)

**Avoids:** Hardcoded path breakage (Pitfall 1), circular imports from `__init__.py` (Pitfall 3), Qiskit API instability (Pitfall 4)

**No research needed:** Well-documented pattern; pyproject.toml configuration is directly specified in STACK.md.

---

### Phase 3: Module Migration (Foundation First)

**Rationale:** Modules migrate in dependency order: `core/` first, then `analytics/`, then `plotting/` and `animation/` and `coin/`. This matches the ARCHITECTURE.md build order table and ensures each module has its dependencies already stable when it is migrated. The key architectural decision — splitting `limiting_distribution.py` — happens here.

**Delivers:** All Python logic inside `qrw/` subpackages with correct absolute imports (`from qrw.core import ...`). The gnuplot pipeline remains temporarily at old paths; that is addressed in Phase 4.

**Sub-order within this phase:**
1. `qrw/core/parametrization.py` (from `parametrization_walks.py`)
2. `qrw/core/simulation.py` (from `simulation_walks.py`)
3. `qrw/analytics/closed_form.py`, `limit_theorem.py`, `limiting_distribution.py` (math only)
4. `qrw/coin/correlation.py` (fixed), `qrw/coin/symmetry.py`, `qrw/plotting/parameters.py`
5. `qrw/plotting/walks.py`, `qrw/plotting/distributions.py`, `qrw/animation/walks.py`
6. All `__init__.py` files populated

**Addresses:** Package structure with submodules (FEATURES.md), clean relative imports (FEATURES.md), `__all__` exports (FEATURES.md)

**Avoids:** matplotlib global state leaks — each plotting function audited for `plt.close(fig)` during migration (Pitfall 6)

**No research needed:** Build order and component responsibilities fully specified in ARCHITECTURE.md.

---

### Phase 4: Output Directory Consolidation and Gnuplot Pipeline Migration

**Rationale:** Output directory consolidation cascades across Python, gnuplot, shell script, and Makefile. These must change as one atomic unit to avoid the four-point integration failure described in Pitfall 5. This phase comes after module migration is complete and verified, so Python output paths are already using `_paths.py` constants — only the constants themselves and the gnuplot/shell script paths need updating.

**Delivers:** `output/data/`, `output/figures/`, `output/plots/`, `output/animations/` replacing the current `Tabs/`, `Figures/`, `Plots/`, `Animations/`. `scripts/` directory containing all gnuplot `.gp` files and `plot_names.sh`. Updated Makefile. `make plot_all` produces identical outputs in new paths.

**Addresses:** Consolidated output directories (FEATURES.md), `scripts/` directory (FEATURES.md), Makefile updated for new structure (FEATURES.md)

**Avoids:** Gnuplot pipeline path mismatch (Pitfall 5)

**Verification required:** After this phase, run `make plot_all` and compare file sizes/checksums of produced figures against originals.

**No research needed:** Migration steps fully specified in ARCHITECTURE.md and PITFALLS.md.

---

### Phase 5: Documentation, Type Hints, and Polish

**Rationale:** Docstrings and type hints depend on stable function signatures. Running this phase after the restructuring is complete and verified ensures the API being documented is the final one. The README figure-to-paper mapping also depends on stable Makefile targets and output paths.

**Delivers:** NumPy-style docstrings on all public functions; complete type hints throughout; comprehensive README with paper citation, math context, install command, and figure reproduction table; `LICENSE` file. Optionally: `CITATION.cff`, `__all__` declarations, inline `Notes` sections with paper equation references.

**Addresses:** NumPy docstrings (FEATURES.md), type hints (FEATURES.md), README (FEATURES.md), LICENSE (FEATURES.md), CITATION.cff (FEATURES.md differentiators), inline paper equation references (FEATURES.md differentiators)

**No research needed:** NumPy docstring format fully specified in STACK.md with examples; mypy configuration specified in STACK.md.

---

### Phase Ordering Rationale

- Phase 1 before Phase 2: You cannot define a canonical package API without first knowing what the canonical functions are. Duplicate removal must precede package creation.
- Phase 2 before Phase 3: `pyproject.toml` and path infrastructure are prerequisites for any module to import correctly from the package.
- Phase 3 before Phase 4: Output path constants in `_paths.py` must be correctly used in Python code before consolidating the actual directories; otherwise the atomic migration cannot be verified.
- Phase 4 before Phase 5: Makefile targets must be stable before writing the README's figure reproduction table.
- Phases 1 and 2 are the riskiest: they eliminate technical debt that would compound through every subsequent phase if left unresolved.

### Research Flags

Phases with standard, well-documented patterns (deeper research not needed):
- **Phase 1:** Code audit; use `flake8 --select=F811` and direct script execution — standard tooling.
- **Phase 2:** pyproject.toml configuration and hatchling setup are fully specified in STACK.md; no unknowns.
- **Phase 3:** Build order, component responsibilities, and import patterns are fully specified in ARCHITECTURE.md.
- **Phase 4:** Migration steps for gnuplot/shell/Makefile are fully specified in ARCHITECTURE.md and PITFALLS.md.
- **Phase 5:** NumPy docstring format and mypy configuration are fully specified in STACK.md with examples.

No phase requires additional research-phase depth. All findings have HIGH-confidence sources.

---

## Confidence Assessment

| Area | Confidence | Notes |
|------|------------|-------|
| Stack | HIGH | All tool versions verified against current PyPI; tooling recommendations cross-checked with Scientific Python Development Guide; qiskit stubs situation confirmed in official docs |
| Features | HIGH | Based on direct codebase analysis + community norms from pyOpenSci, Scientific Python Development Guide, and empirical study on research code quality |
| Architecture | HIGH (layout), MEDIUM (gnuplot integration) | Package layout conventions have authoritative sources; gnuplot integration patterns have fewer official sources but are well-understood from code inspection |
| Pitfalls | HIGH | All pitfalls grounded in direct code inspection of the 10 existing Python files; verified against official Python, matplotlib, Qiskit, and gnuplot documentation |

**Overall confidence:** HIGH

### Gaps to Address

- **`Quantum_Coin.py` scope:** The file is broken (undefined names `symmetric_coin`, `probs`). It is unclear from inspection alone whether the missing functions should be imported from `parametrization_walks.py` or whether the file is genuinely incomplete experimental code. Decision point in Phase 1: run the file, identify the missing definitions, and decide whether to fix or document as excluded.
- **Qiskit `.data` attribute stability:** Verified that `quantum_info.random_unitary` survives through Qiskit 2.0. However, the exact minor version used during original development is not recorded in the repo. Phase 2 should pin the version and run a smoke test: `python -c "from qiskit import quantum_info as qi; qi.random_unitary(2).data"`.
- **Gnuplot `.gp` file path inventory:** The exact `set output` and `plot "..."` path strings inside each `.gp` file need line-by-line inventory during Phase 4 to ensure complete migration. The PITFALLS.md flags this; plan for it explicitly.

---

## Sources

### Primary (HIGH confidence)
- Scientific Python Development Guide — https://learn.scientific-python.org/development/ — stack recommendations, linting, formatting, type checking
- Python Packaging User Guide (PyPA) — https://packaging.python.org/ — pyproject.toml, src vs flat layout
- PyPI: ruff, mypy, numpydoc, Sphinx, pydata-sphinx-theme, hatchling — current version verification
- numpydoc format guide — https://numpydoc.readthedocs.io/en/latest/format.html — docstring standard
- Qiskit SDK 2.0 release notes — https://quantum.cloud.ibm.com/docs/api/qiskit/release-notes/2.0 — API stability confirmation
- matplotlib pyplot documentation — https://matplotlib.org/stable/api/pyplot_summary.html — global state behavior
- gnuplot cairolatex terminal docs — http://gnuplot.info/docs/loc19366.html — pipeline integration
- Direct code inspection: all 10 Python files at project root

### Secondary (MEDIUM confidence)
- pyOpenSci Python Package Guide — https://www.pyopensci.org/python-package-guide/ — scientific package structure
- Hitchhiker's Guide to Python — https://docs.python-guide.org/writing/structure/ — project layout patterns
- Utrecht University Computational Reproducibility workshop — README requirements for research code
- Nature Scientific Data study on research code quality — https://www.nature.com/articles/s41597-022-01143-6 — empirical baseline for companion code norms

---
*Research completed: 2026-03-01*
*Ready for roadmap: yes*
