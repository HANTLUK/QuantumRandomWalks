# Project State

## Project Reference

See: .planning/PROJECT.md (updated 2026-03-01)

**Core value:** The restructured code must reproduce every figure and animation from the paper identically — no behavioral changes, only structural and documentation improvements.
**Current focus:** Phase 1 — Pre-Restructuring Audit

## Current Position

Phase: 1 of 5 (Pre-Restructuring Audit)
Plan: 0 of TBD in current phase
Status: Context gathered, ready to plan
Last activity: 2026-03-02 — Phase 1 context gathered

Progress: [░░░░░░░░░░] 0%

## Performance Metrics

**Velocity:**
- Total plans completed: 0
- Average duration: —
- Total execution time: 0 hours

**By Phase:**

| Phase | Plans | Total | Avg/Plan |
|-------|-------|-------|----------|
| - | - | - | - |

**Recent Trend:**
- Last 5 plans: —
- Trend: —

*Updated after each plan completion*

## Accumulated Context

### Decisions

Decisions are logged in PROJECT.md Key Decisions table.
Recent decisions affecting current work:

- [Pre-project]: Package name `qrw` — short, matches repo name
- [Pre-project]: Clean import break — no backward compatibility shims
- [Pre-project]: Keep gnuplot separate — publication figures require LaTeX/cairolatex integration
- [Pre-project]: Consolidate output to `output/data`, `output/figures`, `output/animations`
- [Pre-project]: Scripts in `scripts/` — keeps root clean

### Pending Todos

None yet.

### Blockers/Concerns

- `Quantum_Coin.py` contains undefined names (`symmetric_coin`, `probs`) — must be diagnosed in Phase 1 before migration
- Gnuplot pipeline is a four-point integration (Python → .dat → gnuplot → .tex/.pdf → LaTeX) — must migrate atomically in Phase 4
- Qiskit `.data` attribute stability across versions — smoke test needed in Phase 2

## Session Continuity

Last session: 2026-03-02
Stopped at: Phase 1 context gathered
Resume file: .planning/phases/01-pre-restructuring-audit/01-CONTEXT.md
