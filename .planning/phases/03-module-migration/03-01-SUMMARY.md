---
phase: 03-module-migration
plan: "01"
subsystem: infra
tags: [python, qrw, numpy, qiskit, makefile, module-migration]

# Dependency graph
requires:
  - phase: 02-package-skeleton-and-infrastructure
    provides: qrw package tree with editable install and _paths.py infrastructure
provides:
  - qrw/core/parametrization.py — all parametrization functions importable as qrw.core.parametrization
  - qrw/core/simulation.py — all simulation functions importable as qrw.core.simulation, dead matplotlib imports removed
  - Makefile with explicit per-module python3 -m qrw.X.Y targets replacing generic $@.py rule
affects: [03-02-analytics-migration, 03-03-plotting-migration, 03-04-animation-migration]

# Tech tracking
tech-stack:
  added: []
  patterns:
    - git mv for file rename with history preservation
    - import qrw.core.X as alias pattern for internal module references
    - Explicit Makefile targets per module (not generic pattern rules)

key-files:
  created:
    - qrw/core/parametrization.py
    - qrw/core/simulation.py
  modified:
    - Makefile

key-decisions:
  - "git mv used for file rename to preserve git log --follow history chain"
  - "Dead imports removed from simulation.py: matplotlib.pyplot, matplotlib.animation, io — never used in function bodies, pure computation module"
  - "Makefile python_files renamed to python_targets — clarifies these are Make targets not filenames"
  - "Explicit Makefile targets point to future qrw.X.Y paths even before migration — Makefile becomes functional incrementally"

patterns-established:
  - "import qrw.core.parametrization as PW — keeps PW alias to minimize diff while using full module path"
  - "Core layer modules are library modules, not output producers — no Makefile targets needed for them"

requirements-completed: [MIG-01, MIG-02]

# Metrics
duration: 5min
completed: 2026-03-02
---

# Phase 3 Plan 01: Core Module Migration Summary

**parametrization_walks.py and simulation_walks.py migrated to qrw/core/ via git mv with history preserved, dead matplotlib imports stripped from simulation, and Makefile rewritten with explicit python3 -m qrw.X.Y targets**

## Performance

- **Duration:** 5 min
- **Started:** 2026-03-02T18:36:22Z
- **Completed:** 2026-03-02T18:41:00Z
- **Tasks:** 2
- **Files modified:** 3

## Accomplishments

- Migrated parametrization_walks.py to qrw/core/parametrization.py with full git history preserved (git log --follow shows original commit)
- Migrated simulation_walks.py to qrw/core/simulation.py, updated import to qrw.core.parametrization, removed dead matplotlib/io imports
- Rewrote Makefile replacing generic `python3 $@.py` pattern rule with explicit `python3 -m qrw.X.Y` targets for all python modules

## Task Commits

Each task was committed atomically:

1. **Task 1: Migrate parametrization_walks and simulation_walks to qrw/core/** - `830de8f` (feat)
2. **Task 2: Rewrite Makefile with explicit per-module targets** - `a6c9cd1` (feat)

**Plan metadata:** (docs commit below)

## Files Created/Modified

- `qrw/core/parametrization.py` — renamed from parametrization_walks.py via git mv; pure rename, no content changes needed (no intra-project imports)
- `qrw/core/simulation.py` — renamed from simulation_walks.py via git mv; import updated to `qrw.core.parametrization as PW`; dead imports (matplotlib, io) removed
- `Makefile` — generic `$(python_files): %: python3 $@.py` rule replaced with explicit targets per module; variable renamed python_files -> python_targets

## Decisions Made

- Used `git mv` (not copy+delete) to preserve history — `git log --follow qrw/core/parametrization.py` shows original [Initial Commit] entry
- Removed matplotlib.pyplot, matplotlib.animation.FuncAnimation, matplotlib.animation.PillowWriter, and io imports from simulation.py — confirmed never used in any function body (pure numpy/qiskit computation); matches CONTEXT.md locked decision
- Makefile explicit targets point to future qrw.X.Y module paths even for not-yet-migrated modules — intentional, allows `make limit_theorem` to work as soon as that module migrates

## Deviations from Plan

None - plan executed exactly as written.

## Issues Encountered

None — both modules ran without error immediately after migration. The `python` command not found (python3 required) was expected in this environment.

## User Setup Required

None - no external service configuration required.

## Next Phase Readiness

- qrw/core/parametrization and qrw/core/simulation are importable and tested
- Plan 03-02 can now migrate analytics layer (limit_theorem.py, closed_form.py) which import from parametrization_walks — must update those imports to qrw.core.parametrization
- Makefile targets for analytics layer already point to qrw.analytics.X paths (ready to become functional after 03-02)
- Smoke test for Qiskit .data attribute stability (noted as deferred concern in STATE.md) could be done now — both modules use qiskit quantum_info successfully

## Self-Check: PASSED

- FOUND: qrw/core/parametrization.py
- FOUND: qrw/core/simulation.py
- FOUND: Makefile
- FOUND: .planning/phases/03-module-migration/03-01-SUMMARY.md
- FOUND commits: 830de8f, a6c9cd1

---
*Phase: 03-module-migration*
*Completed: 2026-03-02*
