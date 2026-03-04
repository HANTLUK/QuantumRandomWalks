---
phase: 04-output-directory-and-gnuplot-pipeline
plan: 02
subsystem: infra
tags: [gnuplot, makefile, postprocess, build-pipeline, scripts]

# Dependency graph
requires:
  - phase: 04-output-directory-and-gnuplot-pipeline
    plan: 01
    provides: "output/{data,figures,plots,animations}/ directory structure and clean .dat filenames"
  - phase: 03-module-migration
    provides: "All Python modules using qrw.X.Y imports with Makefile targets"
provides:
  - "scripts/{cossin,limits,variances}.gp with output/data/ and output/figures/ paths"
  - "scripts/postprocess.py replacing plot_names.sh"
  - "Makefile with working plot_all, all, and clean targets for new directory structure"
affects: [05-documentation, latex-pipeline]

# Tech tracking
tech-stack:
  added: []
  patterns: ["Build scripts in scripts/ directory, not project root", "Python postprocess replaces shell scripts"]

key-files:
  created:
    - scripts/postprocess.py
  modified:
    - scripts/cossin.gp
    - scripts/limits.gp
    - scripts/variances.gp
    - Makefile

key-decisions:
  - "gnuplot scripts renamed to drop gnuplot_ prefix (cossin.gp, limits.gp, variances.gp)"
  - "postprocess.py is standalone script (not in qrw package) -- build tool, not library code"
  - "postprocess.py uses Path(__file__).resolve().parent.parent for project root anchoring"
  - "make clean wipes output/figures/ only -- preserves data, plots, and animations"

patterns-established:
  - "All build scripts live in scripts/ directory"
  - "Shell scripts replaced with Python equivalents for consistency"

requirements-completed: [DIR-04, DIR-05, DIR-06, DIR-07]

# Metrics
duration: 2min
completed: 2026-03-04
---

# Phase 4 Plan 02: Gnuplot Pipeline Migration Summary

**Migrated gnuplot scripts to scripts/ with updated output/data and output/figures paths, replaced plot_names.sh with Python postprocess.py, and rewired Makefile**

## Performance

- **Duration:** 2 min
- **Started:** 2026-03-04T13:48:59Z
- **Completed:** 2026-03-04T13:51:23Z
- **Tasks:** 2
- **Files modified:** 6 (3 gnuplot scripts moved+updated, 1 Python script created, 1 Makefile rewritten, 1 shell script deleted)

## Accomplishments
- Moved and renamed 3 gnuplot scripts from project root to scripts/ (dropped gnuplot_ prefix)
- Updated all hardcoded Tabs/ and Figures/ paths to output/data/ and output/figures/ with clean filenames
- Created scripts/postprocess.py replicating exact plot_names.sh logic (PDF rename + .tex patching)
- Rewired Makefile: new variable names, scripts/ prefix for gnuplot, postprocess.py instead of plot_names.sh
- Deleted legacy plot_names.sh from repository

## Task Commits

Each task was committed atomically:

1. **Task 1: Move gnuplot scripts to scripts/ and update all hardcoded paths** - `5e76903` (feat)
2. **Task 2: Create postprocess.py, update Makefile, delete plot_names.sh** - `9c58d45` (feat)

## Files Created/Modified
- `scripts/cossin.gp` - Gnuplot cos/sin parameter plot (moved from gnuplot_cossin.gp, output path updated)
- `scripts/limits.gp` - Gnuplot limiting distribution plots (moved, all Tabs/ and Figures/ paths updated)
- `scripts/variances.gp` - Gnuplot variance plots (moved, paths updated with clean .dat filenames)
- `scripts/postprocess.py` - Python replacement for plot_names.sh (standalone, pathlib-based)
- `Makefile` - Rewired for scripts/ directory, postprocess.py, and output/figures/ clean target
- `plot_names.sh` - Deleted from repository

## Decisions Made
- Gnuplot scripts renamed to drop gnuplot_ prefix -- cleaner names since scripts/ directory provides namespace
- postprocess.py kept standalone (not in qrw package) -- it is a build tool, not library code
- Used `Path(__file__).resolve().parent.parent` for project root anchoring -- same pattern as qrw/_paths.py
- Used `sorted()` on glob in postprocess.py -- deterministic processing order
- Used `with_name()` instead of `with_stem()` in postprocess.py -- Python <3.9 compatibility
- make clean wipes only output/figures/ -- preserves data, plots, and animations directories

## Deviations from Plan

None - plan executed exactly as written.

## Issues Encountered

- `git rm plot_names.sh` required `-f` flag because the file had pre-existing local modifications (whitespace changes from prior unstaged work). Content was being deleted anyway, so force removal was appropriate.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness
- Phase 4 is fully complete: all output files in output/, all build scripts in scripts/, Makefile fully updated
- `make plot_all` dry-run confirms correct pipeline: clean -> gnuplot (3 scripts) -> postprocess.py
- Ready for Phase 5 (documentation/cleanup) or any further work
- Full build pipeline requires gnuplot installation to actually generate figures

## Self-Check: PASSED

All created/modified files verified present. Both task commits (5e76903, 9c58d45) verified in git log.

---
*Phase: 04-output-directory-and-gnuplot-pipeline*
*Completed: 2026-03-04*
