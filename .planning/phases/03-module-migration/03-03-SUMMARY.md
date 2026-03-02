---
phase: 03-module-migration
plan: "03"
subsystem: plotting
tags: [matplotlib, numpy, qrw, migration, git-mv, path-constants]

# Dependency graph
requires:
  - phase: 03-module-migration/03-01
    provides: qrw.core.parametrization and qrw.core.simulation modules
  - phase: 03-module-migration/03-02
    provides: qrw.analytics.limit_theorem module
provides:
  - qrw.plotting.walks — variance plotting and tab-writing for quantum and classical walks
  - qrw.plotting.parameters — parameter surface plotting (standalone)
affects: [04-gnuplot-pipeline, 05-cleanup]

# Tech tracking
tech-stack:
  added: []
  patterns:
    - git mv for renames to preserve git log --follow history
    - TABS_DIR/PLOTS_DIR constants from qrw._paths replace all hardcoded path strings
    - Dead imports removed (qiskit, linalg) — only keep what function bodies use

key-files:
  created:
    - qrw/plotting/walks.py
    - qrw/plotting/parameters.py
  modified: []

key-decisions:
  - "git mv used for both files — preserves history for git log --follow"
  - "Dead qiskit and numpy.linalg imports removed from walks.py — neither used in any function body or __main__ block"
  - "All hardcoded Plots/ and Tabs/ path strings replaced with PLOTS_DIR / TABS_DIR constants from qrw._paths"
  - "parameters.py is standalone (only numpy/matplotlib) — no intra-project import changes needed, only _paths added"

patterns-established:
  - "Path strings: always use TABS_DIR / PLOTS_DIR constants, never hardcode directory names"
  - "Import cleanup: remove dead imports at migration time, not later"

requirements-completed: [MIG-06, MIG-07]

# Metrics
duration: 5min
completed: 2026-03-02
---

# Phase 3 Plan 03: Plotting Module Migration Summary

**plot_walks.py and plot_parameters.py migrated to qrw/plotting/ with absolute project imports, dead qiskit/linalg imports removed, and all hardcoded Plots/Tabs path strings replaced with _paths constants**

## Performance

- **Duration:** 5 min
- **Started:** 2026-03-02T18:47:39Z
- **Completed:** 2026-03-02T18:52:51Z
- **Tasks:** 2
- **Files modified:** 2

## Accomplishments

- Migrated plot_walks.py to qrw/plotting/walks.py via git mv (history preserved), updated all three bare module imports to absolute qrw package imports (LT, PW, SW), removed dead qiskit and numpy.linalg imports, replaced all seven hardcoded Plots/Tabs strings with _paths constants
- Migrated plot_parameters.py to qrw/plotting/parameters.py via git mv (history preserved), added PLOTS_DIR import and replaced hardcoded path string — standalone module requiring no intra-project import changes
- Both modules verified: `python3 -m qrw.plotting.walks` and `python3 -m qrw.plotting.parameters` exit 0 and produce correct output files

## Task Commits

Each task was committed atomically:

1. **Task 1: Migrate plot_walks.py to qrw/plotting/walks.py** - `98c8298` (feat)
2. **Task 2: Migrate plot_parameters.py to qrw/plotting/parameters.py** - `b31f2f6` (feat)

**Plan metadata:** (docs commit follows)

## Files Created/Modified

- `qrw/plotting/walks.py` - Variance plotting and tab-writing for quantum and classical walks; imports qrw.analytics.limit_theorem, qrw.core.parametrization, qrw.core.simulation; uses TABS_DIR and PLOTS_DIR path constants
- `qrw/plotting/parameters.py` - Parameter surface plotting (standalone numpy/matplotlib); uses PLOTS_DIR path constant

## Decisions Made

- git mv used for both files to preserve git log --follow history chain
- Dead imports (qiskit, numpy.linalg) removed from walks.py at migration time — neither used in any function body or __main__ block
- All seven hardcoded "Plots/" and "Tabs/" path strings in walks.py replaced with PLOTS_DIR/TABS_DIR Path objects from qrw._paths
- parameters.py needed only PLOTS_DIR added — no intra-project imports existed to update

## Deviations from Plan

None - plan executed exactly as written.

## Issues Encountered

None. The RuntimeWarning "divide by zero encountered in scalar divide" during `python3 -m qrw.plotting.walks` is pre-existing behavior (correlations includes corr=1 boundary where (1+corr)/(1-corr) diverges) — identical to original script behavior.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness

- All plotting modules now in qrw/plotting/: walks.py, parameters.py, distributions.py
- qrw/plotting/ subpackage complete for Phase 3 scope
- Phase 4 (gnuplot pipeline) can import from qrw.plotting.walks and qrw.plotting.distributions for .dat file generation
- Root is now free of all migrated Python scripts except symmetry_walk.py and remaining stubs

---
*Phase: 03-module-migration*
*Completed: 2026-03-02*
