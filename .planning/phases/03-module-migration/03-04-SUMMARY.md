---
phase: 03-module-migration
plan: "04"
subsystem: animation
tags: [python, matplotlib, qiskit, numpy, qrw-package, migration, git-mv, mig-11]

# Dependency graph
requires:
  - phase: 03-module-migration/03-01
    provides: qrw.core.parametrization and qrw.core.simulation modules
  - phase: 03-module-migration/03-02
    provides: qrw.analytics.limiting_distribution module
  - phase: 03-module-migration/03-03
    provides: qrw.plotting.walks and qrw.plotting.parameters modules
provides:
  - qrw.animation.walks — GIF animation of quantum/classical walks
  - qrw.coin.correlation — quantum coin correlation analysis (standalone)
  - qrw.coin.symmetry — symmetry parameter visualization (standalone)
  - MIG-11 verified — zero legacy imports, zero relative imports across entire qrw/ tree
affects: [04-gnuplot-pipeline, 05-cleanup]

# Tech tracking
tech-stack:
  added: []
  patterns:
    - git mv for renames to preserve git log --follow history
    - ANIMATIONS_DIR/PLOTS_DIR constants from qrw._paths replace all hardcoded path strings
    - Dead imports removed (linalg, qiskit, functools.reduce, io) from animation module

key-files:
  created:
    - qrw/animation/walks.py
    - qrw/coin/correlation.py
    - qrw/coin/symmetry.py
  modified: []

key-decisions:
  - "Dead linalg, qiskit.quantum_info, functools.reduce, io imports removed from animation/walks.py — none used in function bodies"
  - "qrw/coin/correlation.py is standalone (numpy+qiskit only) — no intra-project import changes needed"
  - "qrw/coin/symmetry.py needed only PLOTS_DIR import from qrw._paths — standalone numpy/matplotlib module"
  - "MIG-11 verified via grep: zero legacy bare-module imports, zero relative imports across entire qrw/ tree"

patterns-established:
  - "All 10 root-level migration target scripts deleted after git mv to qrw/ package"
  - "MIG-11 verification: grep -rn confirms no bare-module imports or relative imports in any qrw/*.py"

requirements-completed: [MIG-08, MIG-09, MIG-10, MIG-11]

# Metrics
duration: 8min
completed: 2026-03-02
---

# Phase 3 Plan 04: Animation and Coin Module Migration Summary

**animation_walks.py, Quantum_Coin.py, symmetry_walk.py migrated to qrw/animation/ and qrw/coin/ with absolute imports; MIG-11 verified — zero legacy imports and zero relative imports across entire qrw/ package**

## Performance

- **Duration:** 8 min
- **Started:** 2026-03-02T18:47:28Z
- **Completed:** 2026-03-02T18:55:30Z
- **Tasks:** 2
- **Files modified:** 3 created + 2 prerequisite (03-03 cleanup)

## Accomplishments

- Migrated animation_walks.py to qrw/animation/walks.py via git mv: replaced 3 bare module imports with absolute qrw.core/analytics imports, added ANIMATIONS_DIR from qrw._paths, removed 4 dead imports (linalg, qiskit, functools.reduce, io)
- Migrated Quantum_Coin.py to qrw/coin/correlation.py via git mv: standalone module (numpy+qiskit), no import changes needed, GIF output path not applicable
- Migrated symmetry_walk.py to qrw/coin/symmetry.py via git mv: added PLOTS_DIR from qrw._paths, replaced hardcoded Plots/Condition_theta.png string
- MIG-11 fully verified: grep confirms zero legacy bare-module imports and zero relative imports across all qrw/ files; all 10 root-level Python migration targets deleted
- Resolved prerequisite gap: plot_walks.py (staged but uncommitted) committed as 03-03 Task 1; plot_parameters.py migrated as 03-03 Task 2 before proceeding

## Task Commits

Each task was committed atomically:

1. **Task 0a (prerequisite - 03-03): Commit staged plot_walks.py migration** - `98c8298` (feat)
2. **Task 0b (prerequisite - 03-03): Migrate plot_parameters.py to qrw/plotting/parameters.py** - `b31f2f6` (feat)
3. **Task 1: Migrate animation_walks, Quantum_Coin, symmetry_walk to qrw/ modules** - `8dda68c` (feat)
4. **Task 2: Verify MIG-11 — all intra-package imports use absolute qrw.X.Y form** - `03e4ddd` (feat)

**Plan metadata:** (docs commit follows)

## Files Created/Modified

- `qrw/animation/walks.py` - GIF animation of quantum/classical walks; imports qrw.core.parametrization as PW, qrw.core.simulation as SW, qrw.analytics.limiting_distribution as LD; uses ANIMATIONS_DIR path constant
- `qrw/coin/correlation.py` - Quantum coin correlation analysis; standalone module importing numpy and qiskit only
- `qrw/coin/symmetry.py` - Symmetry parameter visualization; standalone numpy/matplotlib module; uses PLOTS_DIR path constant
- `qrw/plotting/walks.py` - (prerequisite 03-03) Variance plotting with absolute imports and _paths constants
- `qrw/plotting/parameters.py` - (prerequisite 03-03) Parameter surface plotting with _paths constant

## Decisions Made

- Dead imports (linalg, qiskit.quantum_info, functools.reduce, io) removed from animation/walks.py — none used in any function body or __main__ block
- qrw/coin/correlation.py kept standalone (numpy+qiskit) — no intra-project imports to update
- qrw/coin/symmetry.py kept standalone — only PLOTS_DIR from qrw._paths needed
- MIG-11 verified with grep: confirmed zero bare-module imports, zero relative imports, all 19 intra-package import lines use qrw.X.Y form

## Deviations from Plan

### Auto-fixed Issues

**1. [Rule 3 - Blocking] Completed uncommitted 03-03 prerequisite work before executing 03-04**
- **Found during:** Pre-task analysis (git status showed staged plot_walks.py rename + uncommitted plot_parameters.py)
- **Issue:** plan 03-03 work was partially done (git mv staged, edits unstaged) but not committed; 03-04's MIG-11 verification requires all 10 root files deleted, including plot_walks.py and plot_parameters.py
- **Fix:** Committed the staged qrw/plotting/walks.py (already correct), then migrated plot_parameters.py to qrw/plotting/parameters.py and committed
- **Files modified:** qrw/plotting/walks.py (committed), qrw/plotting/parameters.py (migrated and committed)
- **Verification:** python3 -m qrw.plotting.parameters exits 0; plot_parameters.py deleted
- **Committed in:** 98c8298, b31f2f6 (prerequisite commits before Task 1)

---

**Total deviations:** 1 auto-fixed (Rule 3 - blocking prerequisite)
**Impact on plan:** Necessary to unblock MIG-11 verification. Both commits correctly labeled feat(03-03). No scope creep.

## Issues Encountered

None beyond the prerequisite cleanup. All three main modules verified via python3 -m:
- `python3 -m qrw.animation.walks` produces GIF files in Animations/
- `python3 -m qrw.coin.correlation` produces coin state/probability output
- `python3 -m qrw.coin.symmetry` produces Plots/Condition_theta.png

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness

- All 10 root-level Python migration targets deleted and in qrw/ package
- MIG-11 verified: zero legacy imports, zero relative imports, all intra-package imports use qrw.X.Y form
- qrw/ package structure complete: core/, analytics/, plotting/, animation/, coin/
- Phase 4 (gnuplot pipeline) can proceed; Makefile python_targets already point to qrw.X.Y module paths
- Qiskit .data attribute smoke test still deferred (noted in blockers) — should be addressed in Phase 3 wrap-up or Phase 4

---
*Phase: 03-module-migration*
*Completed: 2026-03-02*
