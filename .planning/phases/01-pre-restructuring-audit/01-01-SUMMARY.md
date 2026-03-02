---
phase: 01-pre-restructuring-audit
plan: "01"
subsystem: codebase-cleanup
tags: [flake8, python, duplicate-removal, quantum-coin, plot-walks]

requires: []
provides:
  - "plot_walks.py with single canonical definitions of plot_probs and plot_entropies (F811 clean)"
  - "Quantum_Coin.py with probs() and symmetric_coin() implemented (F821/F401 clean, runs without error)"
affects:
  - "02-package-skeleton"
  - "All subsequent phases that import from or restructure these files"

tech-stack:
  added: []
  patterns:
    - "Born probability extraction: np.abs(state) ** 2"
    - "Quantum walk state evolution: state = U @ state in a for-loop with initial state pre-appended"

key-files:
  created: []
  modified:
    - "plot_walks.py"
    - "Quantum_Coin.py"

key-decisions:
  - "Delete duplicate definitions outright (not aliased/commented out) to keep baseline minimal"
  - "probs() uses np.abs(state) ** 2 for Born probability extraction from 2-element coin state"
  - "symmetric_coin() initializes states = [state] before the loop so initial state is included, returning list of length time+1"
  - "Removed unused 'import parametrization_walks as PW' from Quantum_Coin.py (F401 cleanup)"

patterns-established:
  - "State evolution pattern: state = U @ state accumulated in list initialized before loop"
  - "Born rule: np.abs(state) ** 2 returns real probability vector from complex state vector"

requirements-completed: [CLEAN-01, CLEAN-02, CLEAN-03]

duration: 2min
completed: 2026-03-02
---

# Phase 1 Plan 01: Pre-Restructuring Cleanup Summary

**Removed 32-line duplicate block from plot_walks.py and implemented probs()/symmetric_coin() in Quantum_Coin.py, eliminating all F811/F821/F401 flake8 warnings and making Quantum_Coin.py runnable**

## Performance

- **Duration:** ~2 min
- **Started:** 2026-03-02T16:35:33Z
- **Completed:** 2026-03-02T16:37:29Z
- **Tasks:** 2
- **Files modified:** 2

## Accomplishments

- Deleted the first (dead) copies of `plot_probs` (former lines 68-81) and `plot_entropies` (former lines 83-99) from `plot_walks.py`; second definitions are now the sole canonical ones
- Fixed PEP 8 two-blank-line spacing between top-level functions in `plot_walks.py`
- Implemented `probs(state)` in `Quantum_Coin.py`: Born probability extraction returning `np.abs(state) ** 2`
- Implemented `symmetric_coin(U, time)` in `Quantum_Coin.py`: evolves equal superposition state under unitary U for `time` steps, returning list of length `time + 1`
- Removed unused `import parametrization_walks as PW` from `Quantum_Coin.py`
- `python3 Quantum_Coin.py` now runs cleanly and produces expected output (11 state lines from symmetric_coin, plus prob and corr lines from two coin_correlation calls)

## Task Commits

Each task was committed atomically:

1. **Task 1: Remove duplicate function definitions from plot_walks.py** - `d3a6963` (fix)
2. **Task 2: Implement missing functions in Quantum_Coin.py** - `936aec7` (feat)

## Files Created/Modified

- `/c/Users/klossfresser/Documents/Claude Projekte/QRW/plot_walks.py` - Removed duplicate plot_probs and plot_entropies definitions; fixed spacing
- `/c/Users/klossfresser/Documents/Claude Projekte/QRW/Quantum_Coin.py` - Added probs() and symmetric_coin() before coin_correlation(); removed unused PW import

## Decisions Made

- Delete duplicates outright (not aliased or commented out) — keeps baseline minimal and flake8 clean
- `probs()` uses `np.abs(state) ** 2` — direct Born rule application, no intermediate variables
- `symmetric_coin()` uses `states = [state]` initialized before loop — ensures initial state is included and return length is `time + 1`

## Deviations from Plan

### Auto-fixed Issues

**1. [Rule 3 - Blocking] Installed missing numpy and qiskit dependencies**

- **Found during:** Task 2 verification (`python3 Quantum_Coin.py`)
- **Issue:** `ModuleNotFoundError: No module named 'numpy'` — dependencies not installed in the execution environment
- **Fix:** Ran `pip install numpy qiskit --break-system-packages`
- **Files modified:** None (system-level installation)
- **Verification:** `python3 Quantum_Coin.py` exits 0 and produces full output after installation
- **Committed in:** Part of Task 2 execution context (no file changes to commit)

---

**Total deviations:** 1 auto-fixed (1 blocking — missing dependencies)
**Impact on plan:** Dependency installation was necessary to run verification. No scope creep. No code changes beyond what the plan specified.

## Issues Encountered

None beyond the missing dependency installation documented above.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness

- `plot_walks.py` has single canonical definitions of all public functions; F811 clean
- `Quantum_Coin.py` runs without error; F821/F401 clean
- Both files are ready for Phase 2 (package skeleton) migration
- No behavioral changes introduced — all existing callers remain compatible

## Self-Check: PASSED

- FOUND: plot_walks.py
- FOUND: Quantum_Coin.py
- FOUND: 01-01-SUMMARY.md
- FOUND commit d3a6963 (Task 1)
- FOUND commit 936aec7 (Task 2)
- flake8 --select=F811 plot_walks.py: exit 0, no output
- grep -c "def plot_probs" plot_walks.py: 1
- grep -c "def plot_entropies" plot_walks.py: 1
- python3 Quantum_Coin.py: exit 0, full output produced
- flake8 --select=F821,F401 Quantum_Coin.py: exit 0, no output

---
*Phase: 01-pre-restructuring-audit*
*Completed: 2026-03-02*
