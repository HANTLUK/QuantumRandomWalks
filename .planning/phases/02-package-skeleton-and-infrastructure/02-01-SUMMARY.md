---
phase: 02-package-skeleton-and-infrastructure
plan: "01"
subsystem: infra
tags: [python-packaging, hatchling, pyproject-toml, pathlib, importlib-metadata]

# Dependency graph
requires:
  - phase: 01-pre-restructuring-audit
    provides: clean baseline scripts with no duplicate definitions or broken imports
provides:
  - installable qrw package (pip install -e . works)
  - pyproject.toml with hatchling build backend and pinned dependency floors
  - qrw/__init__.py exposing __version__ via importlib.metadata
  - qrw/_paths.py with PROJECT_ROOT anchor and TABS_DIR/FIGURES_DIR/PLOTS_DIR/ANIMATIONS_DIR constants
  - 5 empty subpackage __init__.py placeholders (core, analytics, plotting, animation, coin)
affects: [03-module-migration, 04-directory-rename, 05-documentation-and-api]

# Tech tracking
tech-stack:
  added: [hatchling>=1.29.0, editables>=0.5, matplotlib>=3.5 (installed as dependency)]
  patterns: [editable install via pip install -e . --no-build-isolation, path anchoring via Path(__file__).resolve().parent.parent]

key-files:
  created:
    - pyproject.toml
    - qrw/__init__.py
    - qrw/_paths.py
    - qrw/core/__init__.py
    - qrw/analytics/__init__.py
    - qrw/plotting/__init__.py
    - qrw/animation/__init__.py
    - qrw/coin/__init__.py
  modified: []

key-decisions:
  - "Use --no-build-isolation flag for pip install -e . because network-isolated environment cannot download hatchling build deps"
  - "editables package required as implicit hatchling editable-install dependency — install before pip install -e ."
  - "Version 0.1.0 via importlib.metadata with PackageNotFoundError fallback for uninstalled runs"
  - "PROJECT_ROOT via Path(__file__).resolve().parent.parent — resolve() ensures symlink-safe absolute path"
  - "Output dirs auto-created at module import time via _make() helper — mkdir(parents=True, exist_ok=True)"

patterns-established:
  - "Path anchor pattern: Path(__file__).resolve().parent.parent from qrw/_paths.py to reach project root"
  - "Module-level constants (not functions) for directory paths — simpler, sufficient for this use case"
  - "Empty subpackage __init__.py placeholders — Phase 5 adds docstrings and __all__"

requirements-completed: [PKG-01, PKG-02, PKG-03, PKG-04]

# Metrics
duration: 2min
completed: 2026-03-02
---

# Phase 2 Plan 01: Package Skeleton and Infrastructure Summary

**Installable qrw package with hatchling pyproject.toml, importlib.metadata versioning, pathlib path anchoring, and 5 empty subpackage placeholders — editable install verified from any working directory**

## Performance

- **Duration:** 2 min
- **Started:** 2026-03-02T17:46:22Z
- **Completed:** 2026-03-02T17:48:30Z
- **Tasks:** 2
- **Files modified:** 8 created

## Accomplishments

- Created pyproject.toml with hatchling build backend, version 0.1.0, MIT license, and numpy/scipy/qiskit/matplotlib dependency floors
- Created qrw/__init__.py with __version__ via importlib.metadata (PackageNotFoundError fallback included)
- Created qrw/_paths.py with PROJECT_ROOT anchor and auto-creating TABS_DIR/FIGURES_DIR/PLOTS_DIR/ANIMATIONS_DIR constants
- Created 5 empty subpackage __init__.py placeholders for core, analytics, plotting, animation, coin
- Verified editable install works from /tmp (any working directory), all subpackages importable, existing scripts unbroken

## Task Commits

Each task was committed atomically:

1. **Task 1: Create package skeleton files** - `04b0bc4` (feat)
2. **Task 2: Install package and verify full functionality** - no new files (verification-only task)

**Plan metadata:** (docs commit follows)

## Files Created/Modified

- `pyproject.toml` - Build system config with hatchling backend, project metadata, and 4 dependencies
- `qrw/__init__.py` - Top-level package exposing __version__ via importlib.metadata
- `qrw/_paths.py` - PROJECT_ROOT anchor and output directory constants (TABS_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR)
- `qrw/core/__init__.py` - Empty placeholder for core subpackage
- `qrw/analytics/__init__.py` - Empty placeholder for analytics subpackage
- `qrw/plotting/__init__.py` - Empty placeholder for plotting subpackage
- `qrw/animation/__init__.py` - Empty placeholder for animation subpackage
- `qrw/coin/__init__.py` - Empty placeholder for coin subpackage

## Decisions Made

- Use `--no-build-isolation` flag for `pip install -e .` because the network-isolated environment cannot download hatchling build deps from PyPI. Hatchling 1.29.0 was already installed locally.
- Install `editables` package before attempting editable install — hatchling requires it as an implicit dependency for editable mode that was not pre-installed.
- Path resolution via `Path(__file__).resolve()` (not just `Path(__file__)`) ensures symlink-safe absolute path, critical for correct PROJECT_ROOT in any deployment context.

## Deviations from Plan

### Auto-fixed Issues

**1. [Rule 3 - Blocking] Installed missing editables dependency**
- **Found during:** Task 2 (Install package and verify full functionality)
- **Issue:** hatchling's editable install mode requires the `editables` package which was not pre-installed. `pip install -e .` failed with `ModuleNotFoundError: No module named 'editables'`.
- **Fix:** `pip install editables --break-system-packages` then retried with `--no-build-isolation` flag to use pre-installed hatchling instead of triggering network download.
- **Files modified:** None (environment change only)
- **Verification:** `pip install -e . --break-system-packages --no-build-isolation` succeeded, `import qrw` returns version 0.1.0 from /tmp.
- **Committed in:** No code change — environment fix only.

---

**Total deviations:** 1 auto-fixed (1 blocking)
**Impact on plan:** Auto-fix necessary to complete installation in network-isolated environment. No scope creep.

## Issues Encountered

- Initial `pip install -e .` failed due to network isolation (could not download hatchling as a build dep). Resolved by using `--no-build-isolation` to use the already-installed hatchling 1.29.0, plus pre-installing the missing `editables` package.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness

- Phase 3 (module migration) can begin: `import qrw` works from any directory, all 5 subpackages exist as importable namespaces.
- Path constants (TABS_DIR, FIGURES_DIR, etc.) are ready for Phase 3 migration — scripts can replace hardcoded relative paths with `from qrw._paths import TABS_DIR`.
- Note: Future installs in network-isolated environments need `pip install editables` before `pip install -e . --no-build-isolation`.
- Existing concern: Qiskit `.data` attribute stability across versions — smoke test still needed (logged in STATE.md).

## Self-Check: PASSED

- FOUND: pyproject.toml
- FOUND: qrw/__init__.py
- FOUND: qrw/_paths.py
- FOUND: qrw/core/__init__.py
- FOUND: qrw/analytics/__init__.py
- FOUND: qrw/plotting/__init__.py
- FOUND: qrw/animation/__init__.py
- FOUND: qrw/coin/__init__.py
- FOUND: .planning/phases/02-package-skeleton-and-infrastructure/02-01-SUMMARY.md
- FOUND: commit 04b0bc4 — feat(02-01): create qrw package skeleton

---
*Phase: 02-package-skeleton-and-infrastructure*
*Completed: 2026-03-02*
