# Phase 1: Pre-Restructuring Audit - Research

**Researched:** 2026-03-02
**Domain:** Python static analysis, AST-level duplicate removal, NumPy quantum state computation
**Confidence:** HIGH

---

<user_constraints>
## User Constraints (from CONTEXT.md)

### Locked Decisions

- `plot_probs` is defined twice (lines 68-81 and 101-114) — both definitions are character-for-character identical. Resolution: delete the first copy of each, keep the second (last) definition.
- `plot_entropies` is defined twice (lines 83-99 and 116-132) — both definitions are character-for-character identical. Resolution: delete the first copy of each, keep the second (last) definition.
- `Quantum_Coin.py`: Fix and keep — implement the missing `probs()` and `symmetric_coin()` functions so the file works completely. Do NOT exclude or partially salvage.
- `probs(state)`: Implement as Born probability extraction — return `np.abs(state)**2` as an array (standard `|psi_i|^2` computation).
- `symmetric_coin(U, time)`: Implement as state evolution under U starting from the equal superposition `(1/sqrt(2))(|0> + |1>)`, returning the list of states at each time step.
- After fixing, `python Quantum_Coin.py` must execute without errors and print output.
- All scripts in the project should remain runnable.
- No files are moved or renamed — this operates on the existing flat scripts as-is.

### Claude's Discretion

- Where to place `probs()` and `symmetric_coin()` — local helpers in `Quantum_Coin.py` or shared utilities in `parametrization_walks.py`, based on usage patterns and cleanest design.
- Exact verification approach for the duplicate removal (visual vs programmatic).

### Deferred Ideas (OUT OF SCOPE)

None — discussion stayed within phase scope.
</user_constraints>

---

<phase_requirements>
## Phase Requirements

| ID | Description | Research Support |
|----|-------------|-----------------|
| CLEAN-01 | Duplicate `plot_probs` definitions in `plot_walks.py` resolved to single canonical definition | Confirmed by flake8 F811 at line 101; deletion of lines 68-81 is the correct fix |
| CLEAN-02 | Duplicate `plot_entropies` definitions in `plot_walks.py` resolved to single canonical definition | Confirmed by flake8 F811 at line 116; deletion of lines 83-99 is the correct fix |
| CLEAN-03 | Broken `Quantum_Coin.py` undefined references (`symmetric_coin`, `probs`) diagnosed and fixed | Confirmed by flake8 F821 at lines 17, 20, 28; both functions must be added locally |
</phase_requirements>

---

## Summary

Phase 1 is a targeted code audit with two well-defined sub-tasks: remove duplicate function definitions from `plot_walks.py` and implement two missing functions in `Quantum_Coin.py`. No files are moved, no imports are changed across the project, and no behavioral changes are introduced.

The duplicates in `plot_walks.py` are verified identical character-for-character. Flake8 confirms `plot_probs` at line 101 shadows the definition at line 68, and `plot_entropies` at line 116 shadows line 83. Python silently uses the last definition at runtime, so deleting lines 68-99 (the first copies of both functions) leaves behavior completely unchanged.

`Quantum_Coin.py` has two undefined names: `probs` (called at lines 17 and 20 inside `coin_correlation`) and `symmetric_coin` (called at line 28 in the `__main__` block). Both must be added as local function definitions in `Quantum_Coin.py`. The `PW` import (`parametrization_walks`) is currently unused and will remain unused after the fix — it should be removed to clear the F401 warning, unless the implementation of `symmetric_coin` chooses to use `PW.psi_param`. Analysis of usage patterns confirms local placement is the right design choice (see Architecture Patterns).

**Primary recommendation:** Implement both missing functions locally in `Quantum_Coin.py`, delete lines 68-99 of `plot_walks.py`, and verify with `flake8 --select=F811 plot_walks.py` (zero warnings) and `python Quantum_Coin.py` (no errors, prints output).

---

## Standard Stack

### Core
| Library | Version | Purpose | Why Standard |
|---------|---------|---------|--------------|
| Python | 3.13.7 | Runtime | Already installed in project environment |
| numpy | installed | Array operations, `np.abs`, `np.sqrt` | All quantum state math uses NumPy arrays |
| flake8 | 7.3.0 | Static analysis, F811/F821 detection | Project success criteria use flake8 directly |
| qiskit.quantum_info | installed | `random_unitary(2).data` in `__main__` | Already imported in `Quantum_Coin.py` |

### Supporting
| Library | Version | Purpose | When to Use |
|---------|---------|---------|-------------|
| pyflakes | 3.4.0 | Underlying F821/F811 detection engine | Used via flake8; no direct invocation needed |

**Verification command (from ROADMAP success criteria):**
```bash
flake8 --select=F811 plot_walks.py
python Quantum_Coin.py
```

**Installation (already installed in environment):**
```bash
pip install flake8 --break-system-packages
```

---

## Architecture Patterns

### Pattern 1: Duplicate Deletion in plot_walks.py

**What:** Lines 68-99 of `plot_walks.py` contain the first definitions of `plot_probs` (lines 68-81) and `plot_entropies` (lines 83-99). Lines 101-132 contain character-for-character identical second definitions. Python uses the last definition, so the first copies are dead code.

**When to use:** Delete whenever flake8 F811 reports a "redefinition of unused" warning for function definitions that are provably identical.

**Current file structure (verified by Read):**
```
plot_walks.py
  Lines  1-10:  imports
  Lines 12-14:  walk_variance()
  Lines 16-29:  plot_variance_quantum()
  Lines 31-36:  tab_variance_quantum()
  Lines 38-39:  correlated_variance()
  Lines 41-56:  plot_variance_classical()
  Lines 58-66:  tab_variance_classical()
  Lines 68-81:  plot_probs()         <-- DELETE (first copy)
  Lines 83-99:  plot_entropies()     <-- DELETE (first copy)
  Lines 101-114: plot_probs()        <-- KEEP (canonical)
  Lines 116-132: plot_entropies()    <-- KEEP (canonical)
  Lines 135-145: if __name__ == "__main__":
```

**Fix:** Delete lines 68-99 (both first-copy definitions, 32 lines total). The blank line between the deleted block and the kept block may need to be kept or cleaned to maintain PEP 8 two-blank-line spacing between top-level functions.

**Example — what stays after deletion:**
```python
# ... tab_variance_classical() ends at former line 66 ...

def plot_probs(t: int = 10, val: int = 1, theta: float = 0.1*np.pi, name: str = ""):
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0,0.25*np.pi,100)
    phi = np.linspace(0,0.5*np.pi,100)
    TH,PHI = np.meshgrid(thgamma,phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("prob")
    ax.set_ylim([0,0.25*np.pi])
    ax.set_xlim([0,0.5*np.pi])
    prob = np.array([[np.cos(theta)**(-2*(t-1))*LT.probs_a_new_type(PW.unitary_theta(theta),PW.psi_param(thgamma,phi),t)[val] for thgamma,phi in zip(thgammas,phis)] for thgammas,phis in zip(TH,PHI)])
    ax.scatter(PHI,TH,prob)
    plt.savefig(f"Plots/plot_probs_{name}.png",dpi=150)

def plot_entropies(t: int = 10, theta: float = 0.1*np.pi, name: str = ""):
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0,0.25*np.pi,100)
    phi = np.linspace(0,0.5*np.pi,100)
    TH,PHI = np.meshgrid(thgamma,phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("entropy")
    ax.set_ylim([0,0.25*np.pi])
    ax.set_xlim([0,0.5*np.pi])
    def entropy(probs):
        probs = probs[probs > 0]
        return - np.sum(np.log(probs)*np.array(probs))
    entropies = np.array([[entropy(LT.probs_a_new_type(PW.unitary_theta(theta),PW.psi_param(thgamma,phi),t)) for thgamma,phi in zip(thgammas,phis)] for thgammas,phis in zip(TH,PHI)])
    ax.scatter(PHI,TH,entropies)
    plt.savefig(f"Plots/plot_entropies_{name}.png",dpi=150)


if __name__ == "__main__":
    ...
```

### Pattern 2: Local Helper Functions in Quantum_Coin.py

**What:** `probs()` and `symmetric_coin()` are called inside `Quantum_Coin.py` and nowhere else in the project. They belong as module-level function definitions added before `coin_correlation()`.

**Placement rationale (Claude's discretion resolved):**
- `probs(state)` in this context operates on a **2-element coin qubit state vector** (e.g., `[1, 0]`, `[0, 1]`). It returns `np.abs(state)**2`, i.e., `[|a|^2, |b|^2]`.
- This is **distinct** from `probs_quantum` in `simulation_walks.py`, which operates on the full walk state vector of length `2*(2t+1)` and extracts position probabilities by summing over coin components.
- `symmetric_coin()` evolves a coin-only state (no position space); it is conceptually separate from the full walk simulation in `simulation_walks.py`.
- Neither function is imported or called by any other file in the project (confirmed by grep across all `.py` files).
- **Conclusion:** Local placement in `Quantum_Coin.py` is correct. Do not add to `parametrization_walks.py`.

**`PW` import handling:** After implementing `probs()` and `symmetric_coin()` locally, the `import parametrization_walks as PW` line remains. If neither new function uses `PW`, remove the import to clear the F401 warning. If `symmetric_coin` uses `PW.psi_param` for the equal superposition, retain it.

**Recommended implementation (fits locked decisions verbatim):**

```python
# Source: locked decisions from 01-CONTEXT.md

def probs(state: np.ndarray) -> np.ndarray:
    """
    Born probability extraction for a 2-element coin qubit state.

    Parameters
    ----------
    state : np.ndarray
        Complex-valued 2-element state vector [alpha, beta].

    Returns
    -------
    np.ndarray
        Probability vector [|alpha|^2, |beta|^2].
    """
    return np.abs(state) ** 2


def symmetric_coin(U: np.ndarray, time: int) -> list:
    """
    Evolve the equal superposition state under coin unitary U for `time` steps.

    Parameters
    ----------
    U : np.ndarray
        2x2 unitary coin operator.
    time : int
        Number of time steps to evolve.

    Returns
    -------
    list of np.ndarray
        List of state vectors at each time step (length = time + 1,
        including the initial state).
    """
    state = np.array([1, 1], dtype=complex) / np.sqrt(2)
    states = [state]
    for _ in range(time):
        state = U @ state
        states.append(state)
    return states
```

**Note on `PW` import:** `symmetric_coin` does not need `PW` (the equal superposition is constructed inline). The `import parametrization_walks as PW` line should be removed to eliminate the F401 warning.

### Pattern 3: Verification Sequence

**What:** Ordered sequence of checks that confirm both fixes are correct and complete.

**Steps:**
1. Run `python3 -m flake8 --select=F811 plot_walks.py` — must exit 0 with no output.
2. Run `python3 Quantum_Coin.py` — must exit 0 and print output (the `__main__` block calls `symmetric_coin`, `coin_correlation` twice).
3. Optional: Run `python3 -m flake8 --select=F821,F401 Quantum_Coin.py` — must exit 0 with no output.

### Anti-Patterns to Avoid

- **Keeping both definitions and aliasing:** Do not replace the duplicate by assigning `plot_probs_old = plot_probs`. Just delete the first copy.
- **Adding `probs()` to `simulation_walks.py` or `parametrization_walks.py`:** It operates on a different domain (coin state, not walk state). Cross-module placement creates confusing API surface for Phase 3 migration.
- **Implementing `symmetric_coin` as a walk simulation:** It is a pure coin evolution — no position space, no walker tensor product. It should not call `simulation_walk`.
- **Changing the `__main__` block of `Quantum_Coin.py`:** The `__main__` block exercises the functions as-is. Fix the missing functions so the existing calls work; don't modify the test code.

---

## Don't Hand-Roll

| Problem | Don't Build | Use Instead | Why |
|---------|-------------|-------------|-----|
| Detecting duplicate definitions | Custom AST parser | `flake8 --select=F811` | flake8 is the success criterion tool per ROADMAP; already installed |
| Detecting undefined names | Manual grep | `flake8 --select=F821` | Already catches both missing functions precisely (lines 17, 20, 28) |
| Born probability computation | Custom loop over state | `np.abs(state) ** 2` | One NumPy expression; handles both real and complex states correctly |

**Key insight:** Both problems in this phase have exact tool-verified diagnoses. The fixes are surgical — no new libraries, no new design patterns, no architectural decisions. The planner's tasks are "delete these lines" and "add these two functions."

---

## Common Pitfalls

### Pitfall 1: Off-by-One Line Ranges When Deleting Duplicates

**What goes wrong:** The editor deletes lines 68-100 instead of 68-99, accidentally removing the `def plot_probs` line of the second definition (line 101). Or the blank line at line 100 is preserved, creating a triple blank line between `tab_variance_classical` and `plot_probs`.

**Why it happens:** Line number boundaries are easy to miscount; both duplicate blocks are immediately adjacent.

**How to avoid:** After deletion, verify:
1. `def plot_probs` (canonical) is the next function after `tab_variance_classical`
2. Exactly two blank lines separate them (PEP 8)
3. `flake8 --select=F811 plot_walks.py` exits 0

**Warning signs:** flake8 still reports F811, or the file has syntax errors after editing.

### Pitfall 2: Returning a List vs. np.ndarray from `probs()`

**What goes wrong:** `probs()` returns `list(np.abs(state)**2)` — then code that indexes with boolean arrays (like `prob_vec[state_ind]` in `coin_correlation`) may fail or behave unexpectedly.

**Why it happens:** The locked decision says "return as an array"; Python lists and NumPy arrays have different indexing semantics.

**How to avoid:** Return `np.abs(state) ** 2` directly (already a NumPy array). Do not wrap in `list()`.

**Warning signs:** `TypeError` when indexing `prob_vec` with an integer inside `coin_correlation`.

### Pitfall 3: `symmetric_coin` Returns States Not Including Initial State

**What goes wrong:** `symmetric_coin` returns only the `time` evolved states, not the initial state, making the output list length `time` instead of `time + 1`.

**Why it happens:** Off-by-one in the state accumulation loop.

**How to avoid:** Initialize `states = [state]` before the loop (as shown in Code Examples). The `__main__` block joins all states to a string and prints — an empty or short list would produce clearly wrong output.

**Warning signs:** Output has fewer lines than expected when running `python Quantum_Coin.py`.

### Pitfall 4: Leaving the Unused `PW` Import After Fixing

**What goes wrong:** The F401 warning (`'parametrization_walks as PW' imported but unused`) remains after fixing F821, causing flake8 to still exit non-zero.

**Why it happens:** The locked plan fixes the undefined names but the original import was only there to support functions that were never written.

**How to avoid:** Remove `import parametrization_walks as PW` from `Quantum_Coin.py` if neither new function uses it. Verify with `python3 -m flake8 Quantum_Coin.py`.

**Warning signs:** flake8 exits 1 with F401 after the F821 fixes.

---

## Code Examples

Verified from direct inspection of source files:

### Exact Duplicate Block to Delete from plot_walks.py (lines 68-99)

```python
# DELETE THESE 32 LINES (lines 68-99 of current plot_walks.py):

def plot_probs(t: int = 10, val: int = 1, theta: float = 0.1*np.pi, name: str = ""):
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0,0.25*np.pi,100)
    phi = np.linspace(0,0.5*np.pi,100)
    TH,PHI = np.meshgrid(thgamma,phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("prob")
    ax.set_ylim([0,0.25*np.pi])
    ax.set_xlim([0,0.5*np.pi])
    prob = np.array([[np.cos(theta)**(-2*(t-1))*LT.probs_a_new_type(PW.unitary_theta(theta),PW.psi_param(thgamma,phi),t)[val] for thgamma,phi in zip(thgammas,phis)] for thgammas,phis in zip(TH,PHI)])
    ax.scatter(PHI,TH,prob)
    plt.savefig(f"Plots/plot_probs_{name}.png",dpi=150)

def plot_entropies(t: int = 10, theta: float = 0.1*np.pi, name: str = ""):
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    thgamma = np.linspace(0,0.25*np.pi,100)
    phi = np.linspace(0,0.5*np.pi,100)
    TH,PHI = np.meshgrid(thgamma,phi)
    ax.set_xlabel("phi")
    ax.set_ylabel("th")
    ax.set_zlabel("entropy")
    ax.set_ylim([0,0.25*np.pi])
    ax.set_xlim([0,0.5*np.pi])
    def entropy(probs):
        probs = probs[probs > 0]
        return - np.sum(np.log(probs)*np.array(probs))
    entropies = np.array([[entropy(LT.probs_a_new_type(PW.unitary_theta(theta),PW.psi_param(thgamma,phi),t)) for thgamma,phi in zip(thgammas,phis)] for thgammas,phis in zip(TH,PHI)])
    ax.scatter(PHI,TH,entropies)
    plt.savefig(f"Plots/plot_entropies_{name}.png",dpi=150)

# (blank line at line 100 also deleted)
```

### Functions to Add to Quantum_Coin.py (insert before `coin_correlation`)

```python
# Source: locked decisions from 01-CONTEXT.md + usage analysis

def probs(state: np.ndarray) -> np.ndarray:
    """
    Born probability extraction for a 2-element coin qubit state.

    Parameters
    ----------
    state : np.ndarray
        Complex-valued 2-element state vector [alpha, beta].

    Returns
    -------
    np.ndarray
        Probability vector [|alpha|^2, |beta|^2].
    """
    return np.abs(state) ** 2


def symmetric_coin(U: np.ndarray, time: int) -> list:
    """
    Evolve the equal superposition state under coin unitary U for `time` steps.

    Parameters
    ----------
    U : np.ndarray
        2x2 unitary coin operator.
    time : int
        Number of time steps to evolve.

    Returns
    -------
    list of np.ndarray
        State vectors at each time step (length = time + 1, including initial).
    """
    state = np.array([1, 1], dtype=complex) / np.sqrt(2)
    states = [state]
    for _ in range(time):
        state = U @ state
        states.append(state)
    return states
```

### Final Quantum_Coin.py Structure After Fix

```python
import numpy as np
from qiskit import quantum_info as qi
# Note: `import parametrization_walks as PW` removed (was F401 unused)


def probs(state: np.ndarray) -> np.ndarray:
    """Born probability extraction for a 2-element coin qubit state."""
    return np.abs(state) ** 2


def symmetric_coin(U: np.ndarray, time: int) -> list:
    """Evolve equal superposition under U for `time` steps."""
    state = np.array([1, 1], dtype=complex) / np.sqrt(2)
    states = [state]
    for _ in range(time):
        state = U @ state
        states.append(state)
    return states


def coin_correlation(U: np.ndarray, state_ind: int = 0, time: int = 20):
    """Simulates the correlation of the quantum coin for (0,1) or (1,0) m"""
    psi_0 = np.array([1, 0])
    psi_1 = np.array([0, 1])
    states = [psi_0, psi_1]
    state = states[state_ind]
    prob_list = []
    corr_list = []
    prob_list.append(probs(state))
    for step in range(time):
        state = U @ state
        prob_vec = probs(state)
        prob_list.append(prob_vec)
        corr_list.append((prob_vec[state_ind] - prob_vec[state_ind-1]))
    return [prob_list, corr_list]


if __name__ == "__main__":
    for i in range(1):
        U = qi.random_unitary(2).data
        string = "\n".join([str(state) for state in symmetric_coin(U, 10)])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U, 0)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
        prob_coin, corr_coin = coin_correlation(U, 1)
        string = "\n".join([str(state) for state in prob_coin])
        print(f"{string}")
        string = "\n".join([str(corr) for corr in corr_coin])
        print(f"{string}")
```

---

## State of the Art

| Old Approach | Current Approach | When Changed | Impact |
|--------------|------------------|--------------|--------|
| Manual code review for duplicates | `flake8 --select=F811` | flake8 2.x+ | Automated detection of F811 (redefinition of unused) |
| Manual grep for undefined names | `flake8 --select=F821` | pyflakes 0.x+ | Automated detection of F821 (undefined name) |

**No deprecated patterns apply in this phase** — all tools and Python constructs used (NumPy array ops, function definition, matrix multiply `@`) are current and stable.

---

## Open Questions

1. **Should `coin_correlation` docstring be fixed in Phase 1?**
   - What we know: The docstring is truncated ("for (0,1) or (1,0) m" — "m" appears to be cut off mid-sentence). This is a documentation defect, not a runtime defect.
   - What's unclear: Whether Phase 1 scope includes any cosmetic fixes beyond the two broken-runtime issues.
   - Recommendation: Leave the truncated docstring untouched. Phase 5 addresses all docstrings. Touching it now risks scope creep.

2. **Does `python plot_walks.py` need to succeed as part of Phase 1 verification?**
   - What we know: The ROADMAP success criteria only check `flake8 --select=F811 plot_walks.py` and `Quantum_Coin.py` runtime. The `__main__` block of `plot_walks.py` calls `plot_variance_quantum` and `tab_variance_quantum`, which write to `Plots/` and `Tabs/` directories — these exist in the current repo.
   - What's unclear: Whether running `python plot_walks.py` is expected to succeed as an implicit "all scripts runnable" check.
   - Recommendation: The explicit success criteria do not include running `plot_walks.py`. Do not add this as a verification step unless the planner explicitly requires it.

---

## Sources

### Primary (HIGH confidence)

- Direct file inspection via Read tool — `plot_walks.py` lines 68-132 confirmed identical duplicate blocks
- Direct file inspection via Read tool — `Quantum_Coin.py` lines 17, 20, 28 confirmed undefined name call sites
- `flake8 7.3.0` run output — `F811 redefinition of unused 'plot_probs' from line 68` at line 101; `F811 redefinition of unused 'plot_entropies' from line 83` at line 116
- `flake8 7.3.0` run output — `F821 undefined name 'probs'` at lines 17, 20; `F821 undefined name 'symmetric_coin'` at line 28
- `grep` across all `.py` files — confirmed `probs()` and `symmetric_coin()` are not defined or imported anywhere else in the project

### Secondary (MEDIUM confidence)

- NumPy documentation (standard knowledge): `np.abs(state) ** 2` correctly computes Born probabilities for complex-valued state vectors — this is the universal quantum computing convention

### Tertiary (LOW confidence)

None in this phase — all findings are directly verified by file inspection and tool execution.

---

## Metadata

**Confidence breakdown:**
- Standard stack: HIGH — flake8 installed and verified; Python 3.13.7 confirmed in environment
- Architecture: HIGH — all placement decisions verified by grep (no other callers), file inspection (coin state vs. walk state domain distinction), and locked user decisions
- Pitfalls: HIGH — all pitfalls derived from direct code inspection and tool output, not speculation

**Research date:** 2026-03-02
**Valid until:** Stable indefinitely — this phase fixes specific, statically identified defects; no external dependencies that could change
