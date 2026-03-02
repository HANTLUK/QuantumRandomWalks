# Phase 2: Package Skeleton and Infrastructure - Research

**Researched:** 2026-03-02
**Domain:** Python packaging (hatchling/pyproject.toml), pathlib path anchoring, importlib.metadata
**Confidence:** HIGH

---

<user_constraints>
## User Constraints (from CONTEXT.md)

### Locked Decisions

- **Package metadata:**
  - Version: `0.1.0` (pre-release, bump to 1.0.0 after Phase 5 completes)
  - Minimum Python: `>=3.10`
  - License: MIT
  - Authors: Use paper authors from arXiv:2507.23524
  - Build backend: hatchling (per PKG-01 requirement)

- **Dependency bounds:**
  - All four dependencies are **required** (not optional): numpy, scipy, qiskit, matplotlib
  - Use **minimum version floors only** (no upper bounds, no exact pins)
  - Researcher determines appropriate minimum versions from APIs actually used

- **Path resolution (`_paths.py`):**
  - Find project root via `Path(__file__).resolve().parent.parent` from `qrw/_paths.py`
  - Auto-create output directories on access (`mkdir(parents=True, exist_ok=True)`)
  - Use **current directory names**: `Tabs/`, `Figures/`, `Plots/`, `Animations/` — Phase 4 handles rename

- **Subpackage layout:**
  - 5 subpackages confirmed: `core`, `analytics`, `plotting`, `animation`, `coin`
  - All subpackage `__init__.py` files are **empty placeholders**
  - Top-level `qrw/__init__.py` includes `__version__` via `importlib.metadata`

### Claude's Discretion

- Exact minimum version numbers for each dependency (researcher determines from API usage)
- `pyproject.toml` optional metadata fields (classifiers, URLs, keywords)
- Whether `_paths.py` exposes paths as module-level constants or as functions

### Deferred Ideas (OUT OF SCOPE)

None — discussion stayed within phase scope
</user_constraints>

---

<phase_requirements>
## Phase Requirements

| ID | Description | Research Support |
|----|-------------|-----------------|
| PKG-01 | `pyproject.toml` with hatchling build backend and all dependencies (numpy, scipy, qiskit, matplotlib) listed | Standard hatchling `[build-system]` + `[project]` tables; minimum versions determined from API analysis |
| PKG-02 | `qrw/` package directory with `__init__.py` files for all subpackages | Flat directory creation with empty `__init__.py` files; top-level uses `importlib.metadata` |
| PKG-03 | Package installable locally via `pip install -e .` | `pip install -e .` triggers hatchling editable build; no extra configuration needed for simple layouts |
| PKG-04 | Central path module (`qrw/_paths.py`) anchoring all output paths to project root via pathlib | `Path(__file__).resolve().parent.parent` verified to resolve correctly; mkdir-on-access pattern documented |
</phase_requirements>

---

## Summary

Phase 2 creates the packaging skeleton that all subsequent migration phases depend on. It is purely infrastructure — no logic is moved, no scripts are changed. The deliverables are: a `pyproject.toml` using hatchling, a `qrw/` package tree with six `__init__.py` files, and a `qrw/_paths.py` that anchors output directory paths to the project root using pathlib.

The technical domain is well-understood Python packaging. Hatchling is the officially recommended modern build backend by the Python Packaging Authority (PyPA). All patterns here — `pyproject.toml` metadata, editable installs, `importlib.metadata` version lookup, pathlib path anchoring — are stable standard library or widely-adopted ecosystem features. There are no experimental or fast-moving parts in this phase.

Dependency minimum versions have been determined by cross-referencing which APIs the codebase actually calls against the version history of each library. The project's environment (Python 3.13.7) is well above the `>=3.10` floor, and all four dependencies are already installed. `pip install -e .` in this environment requires hatchling, which has been installed and verified (1.29.0).

**Primary recommendation:** Create the full package skeleton in one atomic commit — directory tree, all `__init__.py` files, `pyproject.toml`, and `_paths.py` — then verify with `pip install -e .` and `python -c "import qrw"`.

---

## Standard Stack

### Core

| Library | Version | Purpose | Why Standard |
|---------|---------|---------|--------------|
| hatchling | 1.29.0 (installed) | Build backend for pyproject.toml | PyPA-recommended; no extra config for simple layouts; fast builds |
| pathlib (stdlib) | Python 3.4+ | Path anchoring in `_paths.py` | Standard library; `Path(__file__)` idiom is the canonical way to anchor paths to package location |
| importlib.metadata (stdlib) | Python 3.8+ | Package version lookup in `__init__.py` | Standard library; reads version from installed package metadata, eliminating version duplication |

### Supporting

| Library | Version | Purpose | When to Use |
|---------|---------|---------|-------------|
| pip | any | Editable install (`pip install -e .`) | Run once to install package; `-e` flag links to source tree |

### Alternatives Considered

| Instead of | Could Use | Tradeoff |
|------------|-----------|----------|
| hatchling | setuptools | setuptools is stable but requires more config; hatchling is locked by user decision |
| hatchling | flit-core | flit is simpler but less flexible; hatchling locked by user decision |
| module-level path constants | path functions | Functions recompute on each call (no benefit here); constants are simpler and sufficient |
| `importlib.metadata.version()` | hardcoded `__version__ = "0.1.0"` | Metadata approach avoids version drift between pyproject.toml and source; user decision locked |

**Installation:**
```bash
pip install hatchling --break-system-packages   # already done in this environment
pip install -e .                                 # after pyproject.toml is created
```

---

## Architecture Patterns

### Recommended Project Structure

```
qrw/                          # top-level package
├── __init__.py               # __version__ via importlib.metadata
├── _paths.py                 # project root anchor + output dir constants
├── core/
│   └── __init__.py           # empty placeholder
├── analytics/
│   └── __init__.py           # empty placeholder
├── plotting/
│   └── __init__.py           # empty placeholder
├── animation/
│   └── __init__.py           # empty placeholder
└── coin/
    └── __init__.py           # empty placeholder
pyproject.toml                # package metadata and build config
```

Alongside existing root-level `.py` scripts (untouched until Phase 3) and `Tabs/`, `Figures/`, `Plots/`, `Animations/` output directories.

### Pattern 1: Hatchling pyproject.toml

**What:** Single declarative file replaces setup.py/setup.cfg. Hatchling auto-discovers the `qrw/` package from the directory tree.

**When to use:** Always — this is the Phase 2 deliverable.

**Example:**
```toml
# Source: https://packaging.python.org/en/latest/guides/writing-pyproject-toml/
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "qrw"
version = "0.1.0"
description = "Quantum and classical random walks companion code for arXiv:2507.23524"
readme = "README.md"
requires-python = ">=3.10"
license = "MIT"
authors = [
    {name = "Author Name", email = "author@example.com"},
]
classifiers = [
    "Development Status :: 3 - Alpha",
    "Programming Language :: Python :: 3",
    "Programming Language :: Python :: 3.10",
    "Programming Language :: Python :: 3.11",
    "Programming Language :: Python :: 3.12",
    "Programming Language :: Python :: 3.13",
    "Topic :: Scientific/Engineering :: Physics",
]
keywords = ["quantum walk", "random walk", "quantum computing", "qiskit"]
dependencies = [
    "numpy>=1.24",
    "scipy>=1.7",
    "qiskit>=1.0",
    "matplotlib>=3.5",
]

[project.urls]
Repository = "https://github.com/..."
```

**Key point:** Hatchling auto-discovers `qrw/` package because it is in the project root. No `[tool.hatch.build]` configuration is needed for this simple layout.

### Pattern 2: `__init__.py` with importlib.metadata

**What:** Top-level `qrw/__init__.py` exposes `__version__` by reading it from the installed package metadata (which hatchling writes from `pyproject.toml`).

**When to use:** Top-level `qrw/__init__.py` only. Subpackage `__init__.py` files remain empty in Phase 2.

**Example:**
```python
# qrw/__init__.py
# Source: Python docs - importlib.metadata (stdlib since Python 3.8)
from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("qrw")
except PackageNotFoundError:
    # Package not installed (e.g., running from source without pip install -e .)
    __version__ = "unknown"
```

**Verified:** `importlib.metadata.version("numpy")` returns `"2.4.2"` in this environment — the pattern works.

### Pattern 3: `_paths.py` with module-level constants

**What:** `qrw/_paths.py` uses `Path(__file__).resolve().parent.parent` to find the project root, then defines named constants for each output directory. Each constant auto-creates its directory if it does not exist.

**When to use:** This is the Phase 2 deliverable for PKG-04.

**Example:**
```python
# qrw/_paths.py
# Source: pathlib stdlib documentation
from pathlib import Path

# Anchor: qrw/_paths.py is at <project_root>/qrw/_paths.py
# parent = qrw/
# parent.parent = <project_root>/
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent

# Output directory constants (current names — Phase 4 renames these)
def _make(path: Path) -> Path:
    """Create directory if it does not exist and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path

TABS_DIR: Path = _make(PROJECT_ROOT / "Tabs")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "Figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "Plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "Animations")
```

**Path resolution verified:** Running `Path('/c/Users/klossfresser/Documents/Claude Projekte/QRW/qrw/_paths.py').resolve().parent.parent` returns `/c/Users/klossfresser/Documents/Claude Projekte/QRW` — correct project root.

**Auto-create pattern:** Using a helper `_make()` function at module level means directories are created at import time. This is correct because `_paths.py` should be imported before any output is written, and `mkdir(parents=True, exist_ok=True)` is idempotent.

**Note on module-level vs function approach:** Module-level constants are simpler and sufficient. The directories already exist in the project; auto-creation is a safety net for clean checkouts. Constants allow `from qrw._paths import TABS_DIR` (concise at call site). Phase 3 migration will use this pattern extensively.

### Anti-Patterns to Avoid

- **Hardcoding `__version__` in source:** Causes version to drift from `pyproject.toml`. Use `importlib.metadata`.
- **Using `os.path` instead of pathlib:** `pathlib.Path` is the modern, PEP 428-endorsed approach; produces cleaner code for path composition.
- **Upper bounds on dependencies (e.g., `numpy<3.0`):** Unnecessary for a companion script package; makes the package incompatible with future environments without benefit.
- **Exact pins (e.g., `numpy==2.4.2`):** Only appropriate for applications with lockfiles, not for library/companion packages.
- **Non-empty subpackage `__init__.py` in Phase 2:** Phase 5 adds docstrings and `__all__`. Premature population creates merge conflicts with Phase 3 migration work.
- **Relative imports in `_paths.py`:** `_paths.py` must use only stdlib; no intra-package imports.

---

## Don't Hand-Roll

| Problem | Don't Build | Use Instead | Why |
|---------|-------------|-------------|-----|
| Package discovery | Custom find_packages() logic | Hatchling auto-discovery | Hatchling reads the directory tree automatically for simple layouts |
| Version synchronization | Duplicate version string in `__init__.py` | `importlib.metadata.version()` | Single source of truth in `pyproject.toml` |
| Directory creation safety | Custom existence checks | `Path.mkdir(parents=True, exist_ok=True)` | Atomic, race-condition-safe idiom |
| Path composition | String concatenation (`root + "/Tabs"`) | `Path / "Tabs"` operator | Type-safe, OS-independent, avoids separator bugs |

**Key insight:** Every problem in this phase has a stdlib or standard toolchain solution. The phase is genuinely simple — the work is file creation, not problem-solving.

---

## Dependency Minimum Versions (Claude's Discretion Resolution)

Based on API usage analysis across all 10 scripts:

### numpy

**APIs used:** `np.ndarray`, `np.array`, `np.zeros`, `np.eye`, `np.kron`, `np.abs`, `np.angle`, `np.real`, `np.arange`, `np.square`, `np.sum`, `np.sqrt`, `np.exp`, `np.cos`, `np.sin`, `np.tan`, `np.linspace`, `np.conj`, `np.dot`, `numpy.linalg.det`, `numpy.linalg.norm` (implied)

All are core numpy APIs available since numpy 1.0. The `list[float]` type annotation in existing code requires Python 3.9+, not a numpy version constraint.

**Recommendation:** `numpy>=1.24`

**Rationale:** numpy 1.24 (December 2022) added type stubs and is the de facto minimum for scientific Python projects targeting Python 3.10+. It predates any API used in this codebase. numpy 2.x (released June 2024) is backward-compatible for all APIs used here.

### scipy

**APIs used:** `scipy.special.gamma`

This is a fundamental scipy function available since scipy 0.1. The constraint is Python compatibility.

**Recommendation:** `scipy>=1.7`

**Rationale:** scipy 1.7 (July 2021) was the first release to officially support Python 3.10. All newer versions (1.8, 1.9, ..., 1.17.x installed here) remain backward-compatible for `scipy.special.gamma`.

### qiskit

**APIs used:** `from qiskit import quantum_info as qi`, `qi.random_unitary(2)`, `.data` attribute on returned `Operator` object.

**Verified in environment:** qiskit 2.3.0 installed. `qi.random_unitary(2).data` returns `numpy.ndarray` of dtype `complex128`. The `.data` attribute is present in the `Operator` class (confirmed by `dir()` inspection).

**Recommendation:** `qiskit>=1.0`

**Rationale:** Qiskit 1.0 (released February 15, 2024) established formal semantic versioning and API stability guarantees. `quantum_info.random_unitary` and `Operator.data` have been present since Qiskit-Terra 0.14 (2020) but the 1.0 milestone is the safe, well-documented public API floor. The project currently uses `qiskit==2.3.0`.

### matplotlib

**APIs used:** `matplotlib.pyplot`, `matplotlib.animation.FuncAnimation`, `matplotlib.animation.PillowWriter`

`FuncAnimation` and `PillowWriter` are stable APIs. `PillowWriter` requires Pillow to be installed at runtime (not listed as a dep), but since it is only used in animation output scripts, not the core library.

**Recommendation:** `matplotlib>=3.5`

**Rationale:** matplotlib 3.5 (November 2021) was the first release to officially support Python 3.10. `FuncAnimation` and `PillowWriter` have been stable since matplotlib 2.x.

**Note:** `matplotlib` is not installed system-wide in this environment (`ModuleNotFoundError: No module named 'matplotlib'` when using system python3), but pip shows it as not installed via pip either. It was likely absent from the base system. This does not affect Phase 2 (no matplotlib is imported in `_paths.py` or `__init__.py`). Phase 3 migration will surface this if `pip install -e .` needs to pull it in.

---

## Common Pitfalls

### Pitfall 1: Hatchling Not Finding the Package

**What goes wrong:** `pip install -e .` succeeds but `import qrw` fails with `ModuleNotFoundError`.

**Why it happens:** Hatchling auto-discovery requires the package directory to be at the project root (next to `pyproject.toml`). If `qrw/` is nested inside `src/`, hatchling needs `[tool.hatch.build.targets.wheel] packages = ["src/qrw"]` configuration.

**How to avoid:** Place `qrw/` at the project root (not in `src/`). The CONTEXT.md confirms no `src/` layout — `qrw/` goes directly in the project root alongside `pyproject.toml`.

**Warning signs:** After `pip install -e .`, running `python -c "import qrw"` from a different directory fails.

### Pitfall 2: `_paths.py` resolve() Returns Wrong Root

**What goes wrong:** `PROJECT_ROOT` points to a temporary directory or wrong location when the package is installed in an unusual way.

**Why it happens:** `Path(__file__)` without `.resolve()` can return a relative path in some editable install configurations. `.resolve()` converts to an absolute canonical path.

**How to avoid:** Always use `Path(__file__).resolve()` (not just `Path(__file__)`). Verified: `Path('/c/.../QRW/qrw/_paths.py').resolve().parent.parent` returns the correct project root.

**Warning signs:** `TABS_DIR.exists()` returns False when `Tabs/` exists at the project root.

### Pitfall 3: `importlib.metadata` Raises PackageNotFoundError

**What goes wrong:** `import qrw` raises `PackageNotFoundError` if the package is not installed (i.e., someone clones the repo and runs scripts without `pip install -e .` first).

**Why it happens:** `importlib.metadata.version("qrw")` reads from installed package metadata. If the package is not installed, no metadata exists.

**How to avoid:** Wrap the `version()` call in a try/except block that falls back to `"unknown"`. This is the pattern shown in the Architecture Patterns section above. The success criteria for Phase 2 requires `pip install -e .` to be run, so in the target state this is never hit — but defensive coding is warranted.

**Warning signs:** Fresh clone without `pip install -e .` causes `import qrw` to raise `PackageNotFoundError`.

### Pitfall 4: Directory Names in `_paths.py` Diverge from Actual Directories

**What goes wrong:** Phase 4 renames `Tabs/` → `output/data/`, etc., but `_paths.py` is not updated, causing `FileNotFoundError` in Phase 4 scripts.

**Why it happens:** `_paths.py` hardcodes the Phase 2 directory names as a deliberate decision; Phase 4 must update it.

**How to avoid:** Document clearly in `_paths.py` comments that these names are temporary. The CONTEXT.md explicitly states "Phase 4 handles the rename." The RESEARCH.md naming of constants (`TABS_DIR`, `FIGURES_DIR`, etc.) makes the Phase 4 update target obvious.

**Warning signs:** Phase 4 directory rename is done but scripts still write to old paths.

### Pitfall 5: `pyproject.toml` Missing `project.name` or `project.version`

**What goes wrong:** `pip install -e .` fails with a hatchling validation error.

**Why it happens:** `name` and `version` are required fields in `[project]`. If `version` is omitted and no dynamic versioning is configured, hatchling raises an error.

**How to avoid:** Always include both `name = "qrw"` and `version = "0.1.0"` in `[project]`. Do not use `dynamic = ["version"]` unless a version plugin (e.g., `hatch-vcs`) is configured.

**Warning signs:** `pip install -e .` output contains `ERROR: Could not build wheels for qrw`.

---

## Code Examples

### Complete `pyproject.toml`

```toml
# Source: https://packaging.python.org/en/latest/guides/writing-pyproject-toml/
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "qrw"
version = "0.1.0"
description = "Quantum and classical random walks companion code for arXiv:2507.23524"
readme = "README.md"
requires-python = ">=3.10"
license = "MIT"
authors = [
    {name = "AUTHOR_1", email = "EMAIL_1"},
    {name = "AUTHOR_2"},
]
classifiers = [
    "Development Status :: 3 - Alpha",
    "Programming Language :: Python :: 3",
    "Programming Language :: Python :: 3.10",
    "Programming Language :: Python :: 3.11",
    "Programming Language :: Python :: 3.12",
    "Programming Language :: Python :: 3.13",
    "Topic :: Scientific/Engineering :: Physics",
]
keywords = ["quantum walk", "random walk", "quantum computing", "qiskit"]
dependencies = [
    "numpy>=1.24",
    "scipy>=1.7",
    "qiskit>=1.0",
    "matplotlib>=3.5",
]

[project.urls]
Repository = "https://arxiv.org/abs/2507.23524"
```

### `qrw/__init__.py`

```python
# qrw/__init__.py
from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("qrw")
except PackageNotFoundError:
    __version__ = "unknown"
```

### `qrw/_paths.py`

```python
# qrw/_paths.py
"""
Project root anchor and output directory constants.

Directory names reflect the current Phase 2 structure.
Phase 4 will rename these to output/data/, output/figures/, etc.
"""
from pathlib import Path

# qrw/_paths.py lives at <project_root>/qrw/_paths.py
# parent   -> qrw/
# parent.parent -> <project_root>/
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent


def _make(path: Path) -> Path:
    """Create directory if it does not exist and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path


# Output directory constants (Phase 2 names — Phase 4 renames these)
TABS_DIR: Path = _make(PROJECT_ROOT / "Tabs")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "Figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "Plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "Animations")
```

### Subpackage `__init__.py` (empty placeholder — all 5 subpackages)

```python
# qrw/core/__init__.py
# (empty — Phase 5 adds docstrings and __all__)
```

Identical empty file for: `qrw/analytics/`, `qrw/plotting/`, `qrw/animation/`, `qrw/coin/`

### Verification Commands

```bash
# Install package in editable mode
pip install -e .

# Verify import works from any directory
python3 -c "import qrw; print(qrw.__version__)"

# Verify path constants resolve correctly
python3 -c "from qrw._paths import TABS_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR, PROJECT_ROOT; print(PROJECT_ROOT); print(TABS_DIR)"

# Verify all subpackages importable
python3 -c "import qrw.core; import qrw.analytics; import qrw.plotting; import qrw.animation; import qrw.coin"
```

---

## State of the Art

| Old Approach | Current Approach | When Changed | Impact |
|--------------|------------------|--------------|--------|
| `setup.py` + `setup.cfg` | `pyproject.toml` only | PEP 517/518 (2015), PEP 621 (2021) | All build backends now support pyproject.toml; setup.py deprecated |
| `pkg_resources.get_distribution()` | `importlib.metadata.version()` | Python 3.8 (2019), deprecated in setuptools | pkg_resources is slow and deprecated; importlib.metadata is stdlib |
| `src/` layout | flat layout (`qrw/` at root) | Convention, not spec | Both valid; flat layout chosen since project has no `src/` currently |
| `find_packages()` | Hatchling auto-discovery | Hatchling default behavior | No explicit package list needed for simple layouts |

**Deprecated/outdated:**
- `setup.py`: Do not create a `setup.py`. `pyproject.toml` with hatchling is the Phase 2 requirement.
- `pkg_resources`: Do not use `pkg_resources.get_distribution("qrw").version` — use `importlib.metadata` instead.
- `distutils`: Removed in Python 3.12; irrelevant here.

---

## Open Questions

1. **Paper authors for `pyproject.toml`**
   - What we know: CONTEXT.md says "use paper authors from arXiv:2507.23524"
   - What's unclear: The arXiv paper ID (2507.23524) suggests a July 2025 preprint — the actual author names and emails are not in the codebase
   - Recommendation: The planner should include a task to fill in placeholder author info; the planner can leave `{AUTHOR_NAME}` placeholders in the pyproject.toml template and note that the implementer must look up arXiv:2507.23524 to fill them in. This does not block `pip install -e .`.

2. **`matplotlib` not installed system-wide**
   - What we know: `pip show matplotlib` returned no output; `import matplotlib` fails with `ModuleNotFoundError`
   - What's unclear: Whether this affects `pip install -e .` (it should trigger matplotlib installation via the dependencies list)
   - Recommendation: The verification step should run `pip install -e .` and confirm matplotlib gets pulled in. If the environment uses `--break-system-packages`, note this in the plan.

3. **`qiskit` import in scripts that don't call `qi.*` at runtime**
   - What we know: `parametrization_walks.py` and `animation_walks.py` import `from qiskit import quantum_info as qi` but `qi` is not used in their runtime code (only `qi.random_unitary` in `__main__` blocks)
   - What's unclear: Whether this causes import errors if qiskit is not installed
   - Recommendation: Since qiskit is a required dependency (CONTEXT.md decision), this is not a concern. `pip install -e .` will install qiskit.

---

## Sources

### Primary (HIGH confidence)
- Python Packaging User Guide — https://packaging.python.org/en/latest/guides/writing-pyproject-toml/ — pyproject.toml structure, hatchling fields
- Hatchling official docs — https://hatch.pypa.io/1.16/config/build/ — build configuration, auto-discovery
- Python stdlib `importlib.metadata` — built-in since Python 3.8 — version lookup pattern
- Python stdlib `pathlib` — built-in since Python 3.4 — `Path(__file__).resolve()` pattern
- Direct environment verification — `python3 -c "from qiskit import quantum_info as qi; u = qi.random_unitary(2); print(type(u.data))"` — confirmed `.data` returns `numpy.ndarray`
- Direct environment verification — `python3 -c "import importlib.metadata; print(importlib.metadata.version('numpy'))"` — confirmed pattern works

### Secondary (MEDIUM confidence)
- IBM Quantum Blog — https://www.ibm.com/quantum/blog/qiskit-1-0-release-summary — Qiskit 1.0 stable API guarantees (released Feb 15, 2024)
- Scientific Python Development Guide — https://learn.scientific-python.org/development/guides/packaging-simple/ — hatchling as recommended backend for scientific Python

### Tertiary (LOW confidence)
- None — all critical claims verified from primary sources

---

## Metadata

**Confidence breakdown:**
- Standard stack: HIGH — hatchling, pathlib, importlib.metadata are all stdlib or officially documented; verified in environment
- Architecture: HIGH — directory structure follows locked decisions; patterns verified with actual code execution
- Dependency versions: MEDIUM-HIGH — determined by API analysis and Python version compatibility history; cross-referenced with installed versions
- Pitfalls: HIGH — all come from verified behavior (path resolution, missing package, hatchling discovery rules)

**Research date:** 2026-03-02
**Valid until:** 2026-06-02 (stable domain — 90 days appropriate; pyproject.toml spec changes infrequently)
