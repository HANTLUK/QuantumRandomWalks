# Phase 2: Package Skeleton and Infrastructure - Context

**Gathered:** 2026-03-02
**Status:** Ready for planning

<domain>
## Phase Boundary

Create an installable `qrw/` Python package with subpackage `__init__.py` files, a `pyproject.toml` build configuration, and a central `_paths.py` module that anchors all output paths to the project root via pathlib. No scripts are migrated — that is Phase 3. No directories are renamed — that is Phase 4.

</domain>

<decisions>
## Implementation Decisions

### Package metadata
- Version: `0.1.0` (pre-release, bump to 1.0.0 after Phase 5 completes)
- Minimum Python: `>=3.10` (modern type hint syntax, broad scientific Python compatibility)
- License: MIT
- Authors: Use paper authors from arXiv:2507.23524
- Build backend: hatchling (per PKG-01 requirement)

### Dependency bounds
- All four dependencies are **required** (not optional): numpy, scipy, qiskit, matplotlib
- Use **minimum version floors only** (e.g. `numpy>=1.24`) — no upper bounds, no exact pins
- Researcher should determine appropriate minimum versions based on APIs actually used

### Path resolution (_paths.py)
- Find project root via `Path(__file__).resolve().parent.parent` traversal from `qrw/_paths.py`
- Auto-create output directories on access (`mkdir(parents=True, exist_ok=True)`)
- Use **current directory names** for now: `Tabs/`, `Figures/`, `Plots/`, `Animations/` — Phase 4 handles the rename to `output/`

### Subpackage layout
- 5 subpackages confirmed: `core`, `analytics`, `plotting`, `animation`, `coin`
- All subpackage `__init__.py` files are **empty placeholders** — Phase 5 adds docstrings and `__all__`
- Top-level `qrw/__init__.py` includes `__version__` via `importlib.metadata`

### Claude's Discretion
- Exact minimum version numbers for each dependency (researcher determines from API usage)
- `pyproject.toml` optional metadata fields (classifiers, URLs, keywords)
- Whether `_paths.py` exposes paths as module-level constants or as functions

</decisions>

<specifics>
## Specific Ideas

No specific requirements — open to standard approaches. This is pure infrastructure; the key constraint is that it must be a clean foundation for Phase 3 module migration.

</specifics>

<code_context>
## Existing Code Insights

### Reusable Assets
- None yet — this is greenfield packaging infrastructure

### Established Patterns
- All 10 scripts use flat imports at project root (e.g. `import parametrization_walks as PW`)
- Dependencies used: numpy (all scripts), numpy.linalg (6 scripts), qiskit.quantum_info (6 scripts), matplotlib.pyplot (4 scripts), scipy (limiting_distribution.py)
- Additional stdlib imports: copy, functools.reduce, math, io

### Integration Points
- `_paths.py` must expose: `TABS_DIR`, `FIGURES_DIR`, `PLOTS_DIR`, `ANIMATIONS_DIR` (or similar) for Phase 3 migration
- `pyproject.toml` must list all dependencies so `pip install -e .` works before Phase 3 begins
- Makefile remains untouched — it still references root-level scripts until Phase 3/4

</code_context>

<deferred>
## Deferred Ideas

None — discussion stayed within phase scope

</deferred>

---

*Phase: 02-package-skeleton-and-infrastructure*
*Context gathered: 2026-03-02*
