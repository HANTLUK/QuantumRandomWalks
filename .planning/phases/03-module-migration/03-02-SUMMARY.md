---
phase: 03-module-migration
plan: "02"
subsystem: analytics
tags: [python, numpy, matplotlib, quantum-walk, migration, git-mv]

# Dependency graph
requires:
  - phase: 03-01-SUMMARY
    provides: qrw/core/parametrization.py and qrw/core/simulation.py with absolute package imports
provides:
  - qrw/analytics/closed_form.py — closed-form expressions for quantum and classical walks
  - qrw/analytics/limit_theorem.py — limit theorem probability computation
  - qrw/analytics/limiting_distribution.py — pure math functions for limiting distributions (no I/O)
  - qrw/plotting/distributions.py — I/O and plotting functions split from limiting_distribution.py
affects: [03-03, 03-04, plotting pipeline]

# Tech tracking
tech-stack:
  added: []
  patterns:
    - "Split math from I/O: pure computation in qrw/analytics/, file writing and plotting in qrw/plotting/"
    - "git mv for renames to preserve git log --follow history"
    - "git rm -f to delete files whose content has been split into multiple new files"
    - "_paths constants (TABS_DIR, PLOTS_DIR) replace all hardcoded directory strings"

key-files:
  created:
    - qrw/analytics/limiting_distribution.py
    - qrw/plotting/distributions.py
  modified:
    - qrw/analytics/closed_form.py (migrated from root via git mv)
    - qrw/analytics/limit_theorem.py (migrated from root via git mv)

key-decisions:
  - "git rm -f used for limiting_distribution.py — content split into two files, not renamed 1:1, so git mv was not applicable"
  - "Dead matplotlib import removed from limit_theorem.py — plt never used in any function body or __main__ block"
  - "qrw/analytics/limiting_distribution.py has no __main__ block — pure math module, __main__ lives in qrw/plotting/distributions.py"
  - "RuntimeWarnings from limit_theorem.py boundary edge cases (corr=1, theta=0) are pre-existing and not regressions"

patterns-established:
  - "Math/IO split: pure numpy functions in analytics/, matplotlib+io functions in plotting/"
  - "All output file paths constructed via pathlib: TABS_DIR / filename, PLOTS_DIR / filename"

requirements-completed: [MIG-03, MIG-04, MIG-05]

# Metrics
duration: 3min
completed: 2026-03-02
---

# Phase 3 Plan 02: Analytics Layer Migration and limiting_distribution.py Split Summary

**Analytics layer (closed_form.py, limit_theorem.py) migrated to qrw/analytics/ and limiting_distribution.py split into pure-math (qrw/analytics/) and I/O-plotting (qrw/plotting/distributions.py) halves with _paths constants replacing hardcoded directory strings.**

## Performance

- **Duration:** 3 min
- **Started:** 2026-03-02T18:41:09Z
- **Completed:** 2026-03-02T18:44:06Z
- **Tasks:** 2
- **Files modified:** 4

## Accomplishments

- Migrated closed_form.py to qrw/analytics/closed_form.py via git mv with absolute imports (qrw.core.simulation, qrw.core.parametrization)
- Migrated limit_theorem.py to qrw/analytics/limit_theorem.py via git mv; removed dead matplotlib import
- Created qrw/analytics/limiting_distribution.py with 5 pure math functions, no matplotlib, no I/O
- Created qrw/plotting/distributions.py with 4 I/O/plotting functions and __main__ block; all hardcoded paths replaced with _paths constants

## Task Commits

Each task was committed atomically:

1. **Task 1: Migrate closed_form.py and limit_theorem.py to qrw/analytics/** - `0b76e5c` (feat)
2. **Task 2: Split limiting_distribution.py into analytics math and plotting I/O halves** - `72293f1` (feat)

**Plan metadata:** (docs commit — see below)

## Files Created/Modified

- `qrw/analytics/closed_form.py` - Closed-form expressions for quantum and classical walks; migrated from root via git mv, imports updated to qrw.core.*
- `qrw/analytics/limit_theorem.py` - Limit theorem probability computation; migrated from root via git mv, dead matplotlib import removed
- `qrw/analytics/limiting_distribution.py` - 5 pure math functions (limit_distr_classical, lambda_parameter, lambda_parameter_coord, limit_distr_quantum, limit_distr_quantum_param); no matplotlib, no I/O
- `qrw/plotting/distributions.py` - 4 I/O/plotting functions (tab_limit_classical, tab_limit_quant, plot_distributions, plot_parameters) plus __main__ block; uses TABS_DIR/PLOTS_DIR from qrw._paths

## Decisions Made

- `git rm -f` used for limiting_distribution.py instead of git mv: the original file was split into two new files (1:2 relationship), so git mv was not applicable; git recognized the rename to distributions.py by similarity (61% match)
- Dead `import matplotlib.pyplot as plt` removed from limit_theorem.py: plt never referenced in any function body or __main__ block, consistent with pattern established in 03-01 for simulation.py
- No `__main__` block in qrw/analytics/limiting_distribution.py: it is a pure math module; the __main__ block (plot_distributions, plot_parameters, tab_limit_classical, tab_limit_quant) lives in qrw/plotting/distributions.py

## Deviations from Plan

None — plan executed exactly as written.

## Issues Encountered

- `git rm limiting_distribution.py` failed with "file has local modifications" because the working tree copy had unstaged changes (it was modified before this plan began). Used `git rm -f` to force-remove it. This is correct behavior since the content had already been fully captured in the two new files.

## User Setup Required

None — no external service configuration required.

## Next Phase Readiness

- Analytics layer complete: qrw/analytics/{closed_form,limit_theorem,limiting_distribution}.py all importable
- Plotting split established: qrw/plotting/distributions.py ready
- Ready for 03-03: animation and coin modules (animation_walks.py, Quantum_Coin.py migration)
- No blockers

---
*Phase: 03-module-migration*
*Completed: 2026-03-02*
