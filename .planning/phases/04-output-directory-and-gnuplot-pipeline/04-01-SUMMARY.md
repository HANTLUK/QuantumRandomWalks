---
phase: 04-output-directory-and-gnuplot-pipeline
plan: 01
subsystem: infra
tags: [pathlib, output-dirs, file-migration, git-mv]

# Dependency graph
requires:
  - phase: 02-package-skeleton-and-infrastructure
    provides: "qrw/_paths.py with TABS_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR"
  - phase: 03-module-migration
    provides: "All Python modules using qrw._paths imports"
provides:
  - "DATA_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR constants pointing to output/ subdirectories"
  - "All output files relocated to output/{data,figures,plots,animations}/"
  - "Clean .dat filenames without trailing underscores"
affects: [04-02, gnuplot-pipeline, scripts]

# Tech tracking
tech-stack:
  added: []
  patterns: ["output/ directory structure for all generated files"]

key-files:
  created: []
  modified:
    - qrw/_paths.py
    - qrw/plotting/walks.py
    - qrw/plotting/distributions.py

key-decisions:
  - "TABS_DIR renamed to DATA_DIR across all Python modules"
  - "All output paths consolidated under output/ with four subdirectories: data, figures, plots, animations"
  - "Trailing underscores removed from .dat filenames (Correlated_Variance_.dat -> Correlated_Variance.dat)"
  - "name parameter removed from tab_variance_quantum() and tab_variance_classical() to enforce clean filenames"

patterns-established:
  - "All Python-generated output goes to output/ subdirectories, never to root-level directories"
  - "DATA_DIR for .dat files, FIGURES_DIR for gnuplot .tex/.pdf, PLOTS_DIR for matplotlib .png, ANIMATIONS_DIR for .gif"

requirements-completed: [DIR-01, DIR-02, DIR-03]

# Metrics
duration: 3min
completed: 2026-03-04
---

# Phase 4 Plan 01: Output Directory Migration Summary

**Renamed TABS_DIR to DATA_DIR, migrated all output files to output/{data,figures,plots,animations}/ via git mv, cleaned trailing underscores from .dat filenames**

## Performance

- **Duration:** 3 min
- **Started:** 2026-03-04T13:41:40Z
- **Completed:** 2026-03-04T13:45:25Z
- **Tasks:** 2
- **Files modified:** 3 Python source files + 68 output files moved

## Accomplishments
- Renamed TABS_DIR to DATA_DIR in _paths.py and all importing modules (walks.py, distributions.py)
- All four path constants now point to output/ subdirectories (output/data, output/figures, output/plots, output/animations)
- Moved 5 .dat files, 12 .tex/.pdf files, 29 .png files, and 22 .gif files via git mv preserving history
- Removed legacy directories (Tabs/, Figures/, Plots/, Animations/)
- Cleaned .dat filenames: removed trailing underscores from Correlated_Variance, Correlated_Variance_ext, Variances_Quantum

## Task Commits

Each task was committed atomically:

1. **Task 1: Update _paths.py constants and rename TABS_DIR to DATA_DIR** - `3dcc6c8` (feat)
2. **Task 2: git mv all output files to new output/ directories** - `c014782` (chore)

## Files Created/Modified
- `qrw/_paths.py` - DATA_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR now point to output/ subdirs
- `qrw/plotting/walks.py` - Import DATA_DIR instead of TABS_DIR; removed name param from tab functions; clean filenames
- `qrw/plotting/distributions.py` - Import DATA_DIR instead of TABS_DIR; updated .dat file paths
- `output/data/*.dat` - 5 .dat files with clean names (no trailing underscores)
- `output/figures/` - 12 .tex and .pdf files from gnuplot pipeline
- `output/plots/` - 29 .png matplotlib plots
- `output/animations/` - 22 .gif walk animations

## Decisions Made
- TABS_DIR renamed to DATA_DIR -- clearer semantic name for tabular data output
- Removed `name` parameter from `tab_variance_quantum()` and `tab_variance_classical()` -- parameter was always called with empty string, producing trailing underscores in filenames
- Kept `name` parameter on plot functions (plot_variance_quantum, etc.) -- these produce PNGs without the underscore problem and flexibility is useful

## Deviations from Plan

### Auto-fixed Issues

**1. [Rule 3 - Blocking] Cleared Python bytecode cache causing stale TABS_DIR import**
- **Found during:** Task 1 verification
- **Issue:** Cached .pyc files in __pycache__ directories still referenced old TABS_DIR import, causing ImportError during verification
- **Fix:** Removed all __pycache__ directories and .pyc files
- **Files modified:** __pycache__/ directories (deleted)
- **Verification:** All imports succeed after cache clear
- **Committed in:** Not committed (transient build artifacts)

**2. [Rule 1 - Bug] Cleaned up case-insensitive git entry for Limiting_All.png**
- **Found during:** Task 2 (git mv)
- **Issue:** Git tracked both Plots/Limiting_All.png and Plots/Limiting_all.png as separate entries on a case-insensitive filesystem; git mv only moved one
- **Fix:** git rm --cached the stale case-insensitive duplicate
- **Files modified:** Plots/Limiting_All.png (removed from index)
- **Verification:** output/plots/Limiting_all.png exists; no orphaned entries
- **Committed in:** c014782 (Task 2 commit)

---

**Total deviations:** 2 auto-fixed (1 blocking, 1 bug)
**Impact on plan:** Both fixes necessary for correct execution. No scope creep.

## Issues Encountered
- Some files with pre-existing unstaged modifications (e.g., Animation_Asymmetric_0.gif, Quantum_Distribution.dat) were recorded by git as delete + create rather than rename during git mv. The files are correctly located in output/ and content is preserved.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness
- output/ directory structure is established and all Python modules write to it
- Gnuplot scripts (gnuplot_cossin.gp, gnuplot_limits.gp, gnuplot_variances.gp) still reference old Tabs/ and Figures/ paths -- these need updating in Plan 04-02
- plot_names.sh still references old directory names -- needs updating in Plan 04-02

## Self-Check: PASSED

All created/modified files verified present. Both task commits (3dcc6c8, c014782) verified in git log.

---
*Phase: 04-output-directory-and-gnuplot-pipeline*
*Completed: 2026-03-04*
