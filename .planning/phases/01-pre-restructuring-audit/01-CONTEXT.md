# Phase 1: Pre-Restructuring Audit - Context

**Gathered:** 2026-03-02
**Status:** Ready for planning

<domain>
## Phase Boundary

Resolve duplicate function definitions in `plot_walks.py` and broken undefined references in `Quantum_Coin.py`, establishing a clean baseline where every script runs correctly and every public function exists exactly once. No files are moved or renamed — this operates on the existing flat scripts as-is.

</domain>

<decisions>
## Implementation Decisions

### Duplicate Functions in plot_walks.py
- `plot_probs` is defined twice (lines 68-81 and 101-114) — both definitions are character-for-character identical
- `plot_entropies` is defined twice (lines 83-99 and 116-132) — both definitions are character-for-character identical
- Resolution: delete the first copy of each, keep the second (last) definition — this is what Python uses at runtime anyway

### Quantum_Coin.py Disposition
- **Fix and keep** — implement the missing `probs()` and `symmetric_coin()` functions so the file works completely
- Do NOT exclude or partially salvage — the full file should be functional after this phase

### Missing Function Definitions
- `probs(state)`: Implement as Born probability extraction — return `np.abs(state)**2` as an array (standard `|psi_i|^2` computation)
- `symmetric_coin(U, time)`: Implement as state evolution under U starting from the equal superposition `(1/sqrt(2))(|0> + |1>)`, returning the list of states at each time step

### Verification
- After fixing, `python Quantum_Coin.py` must execute without errors and print output
- All scripts in the project should remain runnable

### Claude's Discretion
- Where to place `probs()` and `symmetric_coin()` — local helpers in `Quantum_Coin.py` or shared utilities in `parametrization_walks.py`, based on usage patterns and cleanest design
- Exact verification approach for the duplicate removal (visual vs programmatic)

</decisions>

<specifics>
## Specific Ideas

No specific requirements — the fixes are well-defined by the codebase analysis.

</specifics>

<code_context>
## Existing Code Insights

### Reusable Assets
- `parametrization_walks.py`: Contains `psi_param()`, `unitary_theta()`, `unitary_symmetric()` — quantum state and unitary constructors. `probs()` and `symmetric_coin()` may belong here if they are general-purpose operations.
- `simulation_walks.py`: Contains walk simulation functions that `plot_walks.py` and `Quantum_Coin.py` both depend on.

### Established Patterns
- Functions in `plot_walks.py` follow a consistent pattern: compute data, then save to file (either plot or .dat table)
- `Quantum_Coin.py`'s `coin_correlation()` follows the same evolve-and-collect pattern as simulation functions
- No test infrastructure exists — verification is done by running `if __name__ == "__main__":` blocks

### Integration Points
- `plot_walks.py` imports: `limit_theorem`, `parametrization_walks`, `simulation_walks`
- `Quantum_Coin.py` imports: `parametrization_walks`, `qiskit.quantum_info`
- No other files import from `plot_walks.py` or `Quantum_Coin.py`

</code_context>

<deferred>
## Deferred Ideas

None — discussion stayed within phase scope.

</deferred>

---

*Phase: 01-pre-restructuring-audit*
*Context gathered: 2026-03-02*
