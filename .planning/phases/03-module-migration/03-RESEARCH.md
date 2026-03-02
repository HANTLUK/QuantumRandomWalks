# Phase 3: Module Migration - Research

**Researched:** 2026-03-02
**Domain:** Python package restructuring — moving root-level scripts into `qrw/` subpackages with absolute imports
**Confidence:** HIGH

<user_constraints>
## User Constraints (from CONTEXT.md)

### Locked Decisions

- **Original file handling:** Delete root-level `.py` files after migrating their code into `qrw/`. Use `git mv` to preserve file history through the rename. Update Makefile targets as each script migrates so the build stays functional throughout. Clean break — no backward compatibility shims (per REQUIREMENTS.md out-of-scope).

- **limiting_distribution.py split (MIG-05):**
  - Pure math → `qrw/analytics/limiting_distribution.py`: `limit_distr_classical`, `lambda_parameter`, `lambda_parameter_coord`, `limit_distr_quantum`, `limit_distr_quantum_param`
  - Everything with I/O or matplotlib → `qrw/plotting/distributions.py`: `tab_limit_classical`, `tab_limit_quant`, `plot_distributions`, `plot_parameters`, `__main__`
  - Tab-writing functions stay alongside their plotting module (no central export module)
  - All output paths use `qrw._paths` constants (e.g., `TABS_DIR`, `PLOTS_DIR`) instead of hardcoded strings

- **simulation_walks.py migration (MIG-02):**
  - Remove dead `matplotlib` and `FuncAnimation` imports — `simulation_walks.py` is pure simulation, animation code lives separately in `animation_walks.py`
  - All simulation logic moves to `qrw/core/simulation.py` as pure computation (numpy/qiskit only)
  - `__main__` block preserved for quick sanity checks via `python -m qrw.core.simulation`

- **Script execution model:**
  - Makefile remains the primary entry point for generating figures, data, and animations
  - Makefile targets updated from `python plot_walks.py` to `python -m qrw.plotting.walks` (etc.)
  - All `__main__` blocks preserved in migrated modules — each module stays independently runnable
  - All file-writing functions use `qrw._paths` constants for output directory resolution

### Claude's Discretion

- Migration order within dependency layers (which scripts to migrate first within a wave)
- Whether to batch multiple script migrations into single plans or one-per-plan
- Import alias conventions in the new modules (e.g., keep `PW`/`SW`/`LT` aliases or use longer names)
- How to handle `parametrization_walks as PW` style imports becoming `from qrw.core.parametrization import ...`

### Deferred Ideas (OUT OF SCOPE)

None — discussion stayed within phase scope
</user_constraints>

<phase_requirements>
## Phase Requirements

| ID | Description | Research Support |
|----|-------------|-----------------|
| MIG-01 | `parametrization_walks.py` migrated to `qrw/core/parametrization.py` with absolute imports | Foundation layer; no intra-project imports to update — pure numpy/qiskit. `__main__` preserved. |
| MIG-02 | `simulation_walks.py` migrated to `qrw/core/simulation.py` with absolute imports | Depends on MIG-01. Dead matplotlib/FuncAnimation imports removed. `from qrw.core.parametrization import ...` replaces `import parametrization_walks as PW`. |
| MIG-03 | `closed_form.py` migrated to `qrw/analytics/closed_form.py` with absolute imports | Depends on MIG-01, MIG-02. Imports `parametrization_walks as PW` and `simulation_walks as SW` → both become absolute imports. |
| MIG-04 | `limit_theorem.py` migrated to `qrw/analytics/limit_theorem.py` with absolute imports | Depends on MIG-01, MIG-02. Imports `parametrization_walks as PW` and `simulation_walks as SW` → both become absolute imports. |
| MIG-05 | `limiting_distribution.py` split — math to `qrw/analytics/limiting_distribution.py`, plotting to `qrw/plotting/distributions.py` | Depends on MIG-01. Math module imports `from qrw.core.parametrization import ...`. Plotting module imports from both analytics and core. Hardcoded `"Tabs/"` / `"Plots/"` paths replaced with `TABS_DIR` / `PLOTS_DIR` from `qrw._paths`. |
| MIG-06 | `plot_walks.py` migrated to `qrw/plotting/walks.py` with absolute imports | Depends on MIG-01, MIG-02, MIG-04. Imports `LT`, `PW`, `SW` → all become absolute. Hardcoded `"Plots/"` / `"Tabs/"` paths replaced with `_paths` constants. |
| MIG-07 | `plot_parameters.py` migrated to `qrw/plotting/parameters.py` with absolute imports | Standalone — no intra-project imports. Only numpy + matplotlib. Hardcoded `"Plots/"` path replaced. |
| MIG-08 | `animation_walks.py` migrated to `qrw/animation/walks.py` with absolute imports | Depends on MIG-01, MIG-02, MIG-05 (analytics part). Imports `PW`, `SW`, `LD` (limiting_distribution) — all become absolute. Hardcoded `"Animations/"` path replaced. |
| MIG-09 | `Quantum_Coin.py` migrated to `qrw/coin/correlation.py` (with fixes from CLEAN-03) | Standalone — no intra-project imports after CLEAN-03. Hardcoded nothing; no output files. |
| MIG-10 | `symmetry_walk.py` migrated to `qrw/coin/symmetry.py` with absolute imports | Standalone — no intra-project imports. Only numpy + matplotlib. Hardcoded `"Plots/"` path replaced. |
| MIG-11 | All intra-package imports use `from qrw.submodule import ...` — no legacy import patterns | Cross-cutting. Every migrated module: no bare module-name imports, no relative imports, all use `from qrw.X.Y import Z` form. |
</phase_requirements>

---

## Summary

Phase 3 migrates 10 root-level Python scripts into the `qrw/` subpackage tree that was created in Phase 2. The subpackage directories (`qrw/core/`, `qrw/analytics/`, `qrw/plotting/`, `qrw/animation/`, `qrw/coin/`) all have `__init__.py` files in place. The `qrw/_paths.py` module provides `TABS_DIR`, `PLOTS_DIR`, `FIGURES_DIR`, and `ANIMATIONS_DIR` Path constants as drop-in replacements for hardcoded directory strings.

There is a clear dependency hierarchy: `parametrization_walks.py` is the foundation with no project imports; `simulation_walks.py` depends only on it; `closed_form.py`, `limit_theorem.py`, and `limiting_distribution.py` (math portion) depend on core; `plot_walks.py`, `plot_parameters.py`, `animation_walks.py`, and `limiting_distribution.py` (plotting portion) depend on analytics and core. `Quantum_Coin.py` and `symmetry_walk.py` are standalone. This hierarchy dictates a safe migration order: core first, analytics second, plotting/animation/coin third.

One correction to note: CONTEXT.md states that `animation_walks` is "standalone (duplicates some simulation code internally)" — however, reading the actual source file reveals it imports `parametrization_walks as PW`, `simulation_walks as SW`, and `limiting_distribution as LD`. It is NOT standalone; it sits in the same output layer as plotting modules. Migration must therefore wait until MIG-01, MIG-02, and MIG-05 (analytics portion) are complete.

**Primary recommendation:** Migrate in strict dependency order — core layer first (MIG-01, MIG-02), analytics layer second (MIG-03, MIG-04, MIG-05 analytics), then plotting/animation/coin layer (MIG-05 plotting, MIG-06, MIG-07, MIG-08, MIG-09, MIG-10). Update the Makefile target for each script immediately after its migration.

---

## Standard Stack

### Core (already in pyproject.toml — no new dependencies)

| Library | Version | Purpose | Why Standard |
|---------|---------|---------|--------------|
| Python pathlib | stdlib | Absolute path construction | Replace hardcoded `"Tabs/"` strings; `_paths.py` already uses it |
| numpy | project dep | Array math — all modules use it | Already installed |
| qiskit | project dep | Quantum simulation, `random_unitary` | Already installed |
| scipy | project dep | `scipy.special.gamma` in closed_form | Already installed |
| matplotlib | project dep | Plotting and animation | Already installed |

### Supporting

| Library | Version | Purpose | When to Use |
|---------|---------|---------|-------------|
| `git mv` | git builtin | Preserve file history through rename | Use for every file migration so `git log --follow` works |
| `python -m module.path` | Python interpreter flag | Run module as script | Replace `python script.py` in Makefile targets |

No new packages need installing for Phase 3.

---

## Architecture Patterns

### Recommended Migration Target Structure

```
qrw/
├── core/
│   ├── __init__.py
│   ├── parametrization.py   # MIG-01: from parametrization_walks.py
│   └── simulation.py        # MIG-02: from simulation_walks.py (dead imports removed)
├── analytics/
│   ├── __init__.py
│   ├── closed_form.py       # MIG-03: from closed_form.py
│   ├── limit_theorem.py     # MIG-04: from limit_theorem.py
│   └── limiting_distribution.py  # MIG-05 (math half): from limiting_distribution.py
├── plotting/
│   ├── __init__.py
│   ├── walks.py             # MIG-06: from plot_walks.py
│   ├── parameters.py        # MIG-07: from plot_parameters.py
│   └── distributions.py     # MIG-05 (plotting half): from limiting_distribution.py
├── animation/
│   ├── __init__.py
│   └── walks.py             # MIG-08: from animation_walks.py
├── coin/
│   ├── __init__.py
│   ├── correlation.py       # MIG-09: from Quantum_Coin.py
│   └── symmetry.py          # MIG-10: from symmetry_walk.py
└── _paths.py                # already exists — use throughout
```

### Pattern 1: Absolute Import Replacement

**What:** Every `import module_name as ALIAS` or `import module_name` using a legacy root-level module name must become `from qrw.subpackage.module import name1, name2, ...` or `import qrw.subpackage.module as ALIAS`.

**When to use:** Every time a migrated module needs another project module.

**Example — replacing the PW alias pattern:**
```python
# OLD (root-level import)
import parametrization_walks as PW
# usage: PW.unitary_param(theta, phi_1, phi_2)

# NEW (absolute import, keep alias for minimal diff)
import qrw.core.parametrization as PW
# usage unchanged: PW.unitary_param(theta, phi_1, phi_2)
```

**Example — replacing SW alias:**
```python
# OLD
import simulation_walks as SW

# NEW
import qrw.core.simulation as SW
```

**Example — replacing LT alias:**
```python
# OLD
import limit_theorem as LT

# NEW
import qrw.analytics.limit_theorem as LT
```

**Example — replacing LD alias (limiting_distribution):**
```python
# OLD (in animation_walks.py)
import limiting_distribution as LD
# usage: LD.lambda_parameter_coord(theta, phi, xi)

# NEW — only the math functions moved to analytics; import from there
import qrw.analytics.limiting_distribution as LD
```

### Pattern 2: Path Constant Replacement

**What:** Replace every hardcoded `"Tabs/"`, `"Plots/"`, `"Figures/"`, `"Animations/"` string with the corresponding `qrw._paths` constant.

**When to use:** Every file-write or plt.savefig call.

**Example:**
```python
# OLD
with io.open(f"Tabs/Correlated_Variance_{name}.dat", "w") as file:
    ...
plt.savefig(f"Plots/Walk_Variance{name}.png", dpi=150)
ani.save(f"Animations/{name}.gif", writer=PillowWriter(fps=10))

# NEW
from qrw._paths import TABS_DIR, PLOTS_DIR, ANIMATIONS_DIR

with io.open(TABS_DIR / f"Correlated_Variance_{name}.dat", "w") as file:
    ...
plt.savefig(PLOTS_DIR / f"Walk_Variance{name}.png", dpi=150)
ani.save(ANIMATIONS_DIR / f"{name}.gif", writer=PillowWriter(fps=10))
```

Note: `pathlib.Path / str` produces a Path object. `matplotlib.pyplot.savefig` and `io.open` accept Path objects directly since Python 3.6+.

### Pattern 3: `git mv` for History Preservation

**What:** Use `git mv` instead of manual copy+delete so `git log --follow <new_path>` tracks history through the rename.

**When to use:** Every file migration.

**Example:**
```bash
# Stage the file move (git tracks it as rename)
git mv parametrization_walks.py qrw/core/parametrization.py
# Then edit the newly located file to fix imports
# Then git add + commit
```

Note: After `git mv`, the file is staged as a rename. Make import edits before committing so the commit captures both rename and import changes together.

### Pattern 4: Preserving `__main__` Blocks

**What:** Keep each module's `if __name__ == "__main__":` block intact, updating any internal import references.

**When to use:** All migrated modules — they must remain independently runnable.

**Example — running after migration:**
```bash
# OLD
python parametrization_walks.py

# NEW
python -m qrw.core.parametrization
```

### Pattern 5: Makefile Target Update

**What:** For each migrated script, update the Makefile target from `python3 script_name.py` to `python3 -m qrw.subpackage.module`.

**Example — updating Makefile incrementally:**
```makefile
# OLD (root-level scripts)
$(python_files): %:
	python3 $@.py

# NEW (after migration, explicit per-target form)
plot_all: clean $(gnuplot_files)
	bash plot_names.sh

animation_walks:
	python3 -m qrw.animation.walks

limit_theorem:
	python3 -m qrw.analytics.limit_theorem

closed_form:
	python3 -m qrw.analytics.closed_form

plot_walks:
	python3 -m qrw.plotting.walks

limiting_distribution:
	python3 -m qrw.plotting.distributions
```

The Makefile currently uses the variable-based `$(python_files)` pattern with a generic rule `python3 $@.py`. As each file migrates, the generic rule no longer applies; the planner should decide whether to convert all targets at once or incrementally.

### Anti-Patterns to Avoid

- **Relative imports inside qrw/:** Do not use `from . import` or `from ..analytics import`. The project mandates all imports use full `from qrw.X.Y import Z` form (MIG-11).
- **Keeping old root-level files:** CONTEXT.md mandates deletion after migration. Do not leave stubs or backward compatibility shims.
- **Committing broken intermediate states:** Do not commit a module with `import parametrization_walks as PW` while `parametrization_walks.py` has already been deleted. Migrate and fix imports atomically per file.
- **Using string paths instead of Path objects:** `"Tabs/" + name + ".dat"` is fragile. Use `TABS_DIR / f"{name}.dat"`.
- **Forgetting to import _paths constants:** Each module that writes files must import the specific constants it uses (`from qrw._paths import TABS_DIR` etc.).

---

## Don't Hand-Roll

| Problem | Don't Build | Use Instead | Why |
|---------|-------------|-------------|-----|
| Output directory paths | Custom path-building logic | `qrw._paths` constants (already built) | Already handles `mkdir`, project root anchor, Phase 4 rename in one place |
| Package editability | Manual `sys.path` manipulation | `pip install -e .` (already done in Phase 2) | Editable install means `import qrw` resolves correctly from any working directory |
| Import aliasing | New naming scheme for module contents | Keep existing aliases (`PW`, `SW`, `LT`, `LD`) using `import qrw.X.Y as ALIAS` | Minimizes diff, preserves code readability, zero behavior change |

**Key insight:** Phase 2 did all the infrastructure work. Phase 3 is mechanical: copy code, fix imports, replace path strings, delete originals. There is nothing new to build.

---

## Common Pitfalls

### Pitfall 1: animation_walks.py is NOT standalone

**What goes wrong:** CONTEXT.md notes "animation_walks is standalone (duplicates some simulation code internally)" — but the actual source file imports `parametrization_walks as PW`, `simulation_walks as SW`, and `limiting_distribution as LD`. Treating it as standalone and migrating it before its dependencies causes `ImportError`.

**Why it happens:** The CONTEXT.md description refers to internal code duplication (some simulation math appears inside the animation functions), not to import independence.

**How to avoid:** Read the actual import block at the top of each file, not the CONTEXT.md summary. Migration of `animation_walks.py` (MIG-08) must wait until MIG-01, MIG-02, and MIG-05 (analytics portion) are complete.

**Warning signs:** `ModuleNotFoundError: No module named 'parametrization_walks'` when running `python -m qrw.animation.walks` after migration without completing prerequisite migrations.

### Pitfall 2: `io.open` with string path vs Path object

**What goes wrong:** `io.open(TABS_DIR / "file.dat", "w")` works fine in Python 3.6+, but `io.open(TABS_DIR + "/file.dat", "w")` fails because `Path + str` raises `TypeError`.

**Why it happens:** The old code uses f-string concatenation with string directory names. After replacing with Path constants, the concatenation operator must change to `/`.

**How to avoid:** Always use `TABS_DIR / f"filename_{suffix}.dat"` — the Path division operator, not string concatenation.

**Warning signs:** `TypeError: unsupported operand type(s) for +: 'PosixPath' and 'str'`

### Pitfall 3: `git mv` then immediate edit loses rename detection

**What goes wrong:** Running `git mv old.py new.py && sed -i ... new.py` then committing can sometimes confuse git's rename detection if the edit changes too many lines.

**Why it happens:** Git uses similarity heuristics for rename detection. Very large diffs can drop below the threshold.

**How to avoid:** Commit in two steps if needed: first `git mv` (no content change), then a second commit with import edits. For these files (import changes are small), a single commit is fine. Do NOT do full file rewrites that change >60% of lines in the same commit as the rename.

**Warning signs:** `git log --follow qrw/core/parametrization.py` shows no history before the "migration" commit.

### Pitfall 4: Makefile generic rule breaks after partial migration

**What goes wrong:** The current Makefile uses `$(python_files): %: python3 $@.py`. When `plot_walks.py` is deleted after migrating to `qrw/plotting/walks.py`, running `make plot_walks` tries to run `python3 plot_walks.py`, which fails with "file not found".

**Why it happens:** The generic Makefile rule expands the target name into a filename. After migration the old filename no longer exists.

**How to avoid:** Update the Makefile target for each script in the same plan/commit as the migration. Do not leave a target pointing at a deleted file.

**Warning signs:** `python3: can't open file '.../plot_walks.py': [Errno 2] No such file or directory`

### Pitfall 5: `limiting_distribution.py` split creates a circular dependency if done wrong

**What goes wrong:** `qrw/plotting/distributions.py` (plotting half of MIG-05) imports `from qrw.analytics.limiting_distribution import limit_distr_quantum_param, ...`. If the analytics module is not yet migrated when the plotting module runs, it fails.

**Why it happens:** The split creates a dependency from `qrw/plotting/` onto `qrw/analytics/`. This is fine and correct — but both halves must be created together in the same plan so neither half is ever committed in a broken state.

**How to avoid:** Create both `qrw/analytics/limiting_distribution.py` and `qrw/plotting/distributions.py` in the same task/plan, and delete the original `limiting_distribution.py` only after both are verified.

**Warning signs:** `ImportError: cannot import name 'limit_distr_quantum_param' from 'qrw.analytics.limiting_distribution'` if the analytics half is missing a function.

### Pitfall 6: Unused imports not cleaned up

**What goes wrong:** `simulation_walks.py` has dead `matplotlib` and `FuncAnimation` imports that were never used. If carried over to `qrw/core/simulation.py`, they create unnecessary dependencies and confuse readers.

**Why it happens:** The original script accumulated imports that were never cleaned up.

**How to avoid:** CONTEXT.md explicitly mandates removing these dead imports for MIG-02. For other files, do a quick scan during migration — imports that are not referenced anywhere in the file body should be removed.

**Warning signs:** A `core/` module that imports `matplotlib` (which belongs in `plotting/`).

### Pitfall 7: `plot_distributions` in `limiting_distribution.py` uses `PW.unitary_theta` and `PW.psi_param`

**What goes wrong:** The plotting half (`qrw/plotting/distributions.py`) calls `PW.unitary_theta(theta)` and `PW.psi_param(phi, xi)`. If you only import `qrw.analytics.limiting_distribution` in `distributions.py` without also importing `qrw.core.parametrization`, these calls fail.

**Why it happens:** The original `limiting_distribution.py` imports `parametrization_walks as PW` at the top and uses it in both math and plotting functions.

**How to avoid:** `qrw/plotting/distributions.py` must import both:
```python
import qrw.core.parametrization as PW
from qrw.analytics.limiting_distribution import (
    limit_distr_classical, limit_distr_quantum_param, lambda_parameter_coord
)
```

---

## Code Examples

### Full import block for `qrw/core/simulation.py` (MIG-02)

```python
# Source: derived from simulation_walks.py — dead matplotlib/FuncAnimation imports REMOVED
import numpy as np
from numpy import linalg as la
from qiskit import quantum_info as qi
import copy
from functools import reduce

import qrw.core.parametrization as PW

# Module body identical to simulation_walks.py
# __main__ block preserved
```

### Full import block for `qrw/analytics/closed_form.py` (MIG-03)

```python
# Source: derived from closed_form.py
import numpy as np
from numpy import linalg as la
from qiskit import quantum_info as qi
import math
from scipy.special import gamma

import qrw.core.simulation as SW
import qrw.core.parametrization as PW
```

### Full import block for `qrw/analytics/limit_theorem.py` (MIG-04)

```python
# Source: derived from limit_theorem.py
import numpy as np
from numpy import linalg as la
from qiskit import quantum_info as qi
import copy
from functools import reduce
import math
import matplotlib.pyplot as plt

import qrw.core.parametrization as PW
import qrw.core.simulation as SW
```

### Full import block for `qrw/analytics/limiting_distribution.py` (MIG-05 math half)

```python
# Source: math functions from limiting_distribution.py
import numpy as np
from numpy import linalg as la

import qrw.core.parametrization as PW

# Functions: limit_distr_classical, lambda_parameter, lambda_parameter_coord,
#            limit_distr_quantum, limit_distr_quantum_param
# NO __main__ block here — __main__ goes to qrw/plotting/distributions.py
```

### Full import block for `qrw/plotting/distributions.py` (MIG-05 plotting half)

```python
# Source: I/O + matplotlib functions from limiting_distribution.py
import numpy as np
import matplotlib.pyplot as plt
import io

import qrw.core.parametrization as PW
from qrw.analytics.limiting_distribution import (
    limit_distr_classical,
    limit_distr_quantum_param,
    lambda_parameter_coord,
)
from qrw._paths import TABS_DIR, PLOTS_DIR

# Functions: tab_limit_classical, tab_limit_quant, plot_distributions, plot_parameters
# __main__ block preserved, updated to use new function names
```

### Full import block for `qrw/plotting/walks.py` (MIG-06)

```python
# Source: derived from plot_walks.py
import numpy as np
import io
import matplotlib.pyplot as plt
from numpy import linalg as la
from qiskit import quantum_info as qi

import qrw.analytics.limit_theorem as LT
import qrw.core.parametrization as PW
import qrw.core.simulation as SW
from qrw._paths import TABS_DIR, PLOTS_DIR
```

### Full import block for `qrw/animation/walks.py` (MIG-08)

```python
# Source: derived from animation_walks.py
import numpy as np
from numpy import linalg as la
from qiskit import quantum_info as qi
import copy
from functools import reduce
import io

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

import qrw.core.parametrization as PW
import qrw.core.simulation as SW
import qrw.analytics.limiting_distribution as LD
from qrw._paths import ANIMATIONS_DIR
```

### Makefile target replacement pattern

```makefile
# Replace generic rule for each migrated script:

# OLD (generic, deletes after file removal):
# $(python_files): %:
# 	python3 $@.py

# NEW (explicit per-module targets):
animation_walks:
	python3 -m qrw.animation.walks

limit_theorem:
	python3 -m qrw.analytics.limit_theorem

closed_form:
	python3 -m qrw.analytics.closed_form

plot_walks:
	python3 -m qrw.plotting.walks

limiting_distribution:
	python3 -m qrw.plotting.distributions
```

---

## Dependency Hierarchy (Migration Wave Order)

This is the definitive migration order, derived from reading actual import statements:

**Wave 1 — Foundation (no project imports):**
- MIG-01: `parametrization_walks.py` → `qrw/core/parametrization.py`

**Wave 2 — Core (depends on Wave 1 only):**
- MIG-02: `simulation_walks.py` → `qrw/core/simulation.py`

**Wave 3 — Analytics (depends on Wave 1 and/or Wave 2):**
- MIG-03: `closed_form.py` → `qrw/analytics/closed_form.py` (needs PW + SW)
- MIG-04: `limit_theorem.py` → `qrw/analytics/limit_theorem.py` (needs PW + SW)
- MIG-05 analytics: math portion of `limiting_distribution.py` → `qrw/analytics/limiting_distribution.py` (needs PW only)

**Wave 4 — Output layer (depends on Waves 1–3):**
- MIG-05 plotting: plotting portion of `limiting_distribution.py` → `qrw/plotting/distributions.py` (needs PW + analytics.limiting_distribution)
- MIG-06: `plot_walks.py` → `qrw/plotting/walks.py` (needs LT + PW + SW)
- MIG-07: `plot_parameters.py` → `qrw/plotting/parameters.py` (standalone — numpy + matplotlib only)
- MIG-08: `animation_walks.py` → `qrw/animation/walks.py` (needs PW + SW + analytics.limiting_distribution)
- MIG-09: `Quantum_Coin.py` → `qrw/coin/correlation.py` (standalone after CLEAN-03)
- MIG-10: `symmetry_walk.py` → `qrw/coin/symmetry.py` (standalone — numpy + matplotlib only)

MIG-05 spans Wave 3 and Wave 4 — create both halves in a single plan/task to avoid broken intermediate states.

---

## State of the Art

| Old Approach | Current Approach | Notes |
|--------------|------------------|-------|
| Root-level `import module_name` | `import qrw.subpackage.module as ALIAS` | Python absolute imports; works because `qrw` is pip-installed with `-e .` |
| Hardcoded `"Tabs/"` strings | `qrw._paths.TABS_DIR / "filename"` | pathlib.Path; cross-platform, auto-creates dirs |
| `python3 script.py` | `python3 -m qrw.subpackage.module` | Runs module `__main__` block; works from any CWD |
| `git rm + cp` | `git mv` | Preserves rename history in `git log --follow` |

---

## Open Questions

1. **Makefile refactor scope**
   - What we know: Current Makefile uses a generic rule `$(python_files): %: python3 $@.py` that breaks as files are deleted
   - What's unclear: Whether to rewrite the entire Makefile at once (clean, explicit targets) or update targets one-by-one during each migration
   - Recommendation: Rewrite Makefile as part of the first migration plan (MIG-01) so all targets are explicit from the start. This avoids the fragile generic rule breaking during intermediate states.

2. **`limit_theorem.py` has `import matplotlib.pyplot as plt`**
   - What we know: Reading the file, `matplotlib` is imported but never used in the function bodies or `__main__` block — it is dead code
   - What's unclear: Whether this should be silently removed or noted
   - Recommendation: Remove the dead `matplotlib` import during MIG-04 migration (same rationale as removing dead matplotlib imports from `simulation_walks.py` in MIG-02).

3. **`plot_walks.py` has `from qiskit import quantum_info as qi`**
   - What we know: `qi` is imported but never referenced in the function bodies of `plot_walks.py`
   - What's unclear: Whether this is dead code or used in a `__main__` block that was removed
   - Recommendation: Remove during MIG-06 migration if confirmed unused.

---

## Sources

### Primary (HIGH confidence)
- Direct source code inspection of all 10 root-level `.py` files — actual import statements documented
- Direct inspection of `qrw/_paths.py` — confirmed `TABS_DIR`, `PLOTS_DIR`, `FIGURES_DIR`, `ANIMATIONS_DIR` exist
- Direct inspection of `qrw/__init__.py` — package infrastructure confirmed
- Direct inspection of `Makefile` — current target structure documented
- Python 3 official documentation: `pathlib.Path` accepts as argument to `io.open` since 3.6; `plt.savefig` accepts Path since 3.6
- Python `-m` flag behavior: runs `__main__` in module context with correct package resolution

### Secondary (MEDIUM confidence)
- Git rename detection heuristics: default similarity threshold is 50%. Small import changes well within rename detection. Source: git documentation.

### Tertiary (LOW confidence)
- None

---

## Metadata

**Confidence breakdown:**
- Dependency hierarchy: HIGH — derived from reading actual import statements in every source file
- Import patterns: HIGH — Python absolute import semantics are stable and well-documented
- Path replacement: HIGH — `pathlib.Path / str` operator and `io.open(Path)` behavior verified
- Makefile patterns: HIGH — GNU make target syntax, Python `-m` flag documented
- git mv behavior: MEDIUM — rename detection heuristics may vary

**Research date:** 2026-03-02
**Valid until:** 2026-04-02 (Python packaging is stable; no fast-moving dependencies)
