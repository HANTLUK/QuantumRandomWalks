# Phase 5: Documentation, Type Hints, and Polish - Research

**Researched:** 2026-03-04
**Domain:** Python documentation (NumPy-style docstrings, type hints, mypy), project metadata (LICENSE, CITATION.cff, README), Makefile self-documentation
**Confidence:** HIGH

## Summary

Phase 5 is a pure documentation and polish phase. No behavioral changes to the code. The work divides into four distinct domains: (1) adding NumPy-style docstrings and type hints to all 42 functions across 12 modules in `qrw/`, (2) writing a comprehensive README with math context and reproduction instructions, (3) creating LICENSE and CITATION.cff files, and (4) populating `__init__.py` files with `__all__` exports and module docstrings plus adding a `make help` target.

The codebase currently has partial docstrings in a non-standard format (Google-style `Args:`/`Returns:` instead of NumPy-style `Parameters`/`Returns`), inconsistent type hints (some functions annotated, many not), and all five subpackage `__init__.py` files are empty. The existing README is minimal (20 lines) and lacks installation instructions, math context, and figure mapping.

**Primary recommendation:** Work module-by-module through `qrw/`, converting each file's docstrings to NumPy format and adding full type annotations in a single pass per file, then handle the standalone files (README, LICENSE, CITATION.cff, `__init__.py` exports, Makefile help) as a separate pass.

<user_constraints>

## User Constraints (from CONTEXT.md)

### Locked Decisions

- **Docstring style:** Minimal NumPy-style: Parameters, Returns, and a one-line summary. No paper equation references or inline LaTeX -- the paper is the math reference. Normalize all existing docstrings to the same uniform NumPy format (rewrite inconsistent ones).
- **Docstring scope:** All functions get NumPy-style docstrings -- public and private helpers alike. Uniform treatment across the entire `qrw/` tree.
- **Module docstrings:** `__init__.py` files get module-level docstrings with a bit of physics context. E.g., explain what coin operators or walk spaces are, but keep it brief -- not a textbook. All `__init__.py` files get `__all__` exports listing public API.
- **README content:** Brief math paragraph explaining what coined quantum walks are. Figure-to-command mapping table (which make target produces which output). Usage examples showing how to use the package programmatically. Annotated project structure tree. Installation instructions (`pip install -e .`). Paper citation (arXiv:2507.23524).
- **License:** MIT license -- permissive, standard for companion code.
- **Type hints:** Strict type hints where possible (e.g., `NDArray[np.float64]` over plain `np.ndarray`). Aim for mypy compatibility. Complex return types get proper annotations (tuples, etc.).

### Claude's Discretion

No specific areas marked for discretion -- all decisions are locked above.

### Deferred Ideas (OUT OF SCOPE)

None -- discussion stayed within phase scope.

</user_constraints>

<phase_requirements>

## Phase Requirements

| ID | Description | Research Support |
|----|-------------|-----------------|
| DOC-01 | NumPy-style docstrings on all public functions with Parameters, Returns, Notes sections | NumPy docstring format specification; function inventory (42 functions across 12 modules); existing partial docstrings need format conversion |
| DOC-02 | Type hints completed on all function signatures | numpy.typing NDArray usage patterns; mypy configuration for pyproject.toml; Python 3.13 typing features |
| DOC-03 | README with paper citation, math context, install command, and file guide | README structure template; pyproject.toml metadata for consistency; arXiv citation format |
| DOC-04 | README figure-to-paper mapping table with exact Makefile targets | Complete Makefile target inventory; gnuplot script output mapping; Python module output mapping |
| DOC-05 | LICENSE file (MIT) | MIT license full text template |
| DOC-06 | CITATION.cff file for GitHub "Cite this repository" button | CFF 1.2.0 schema with preferred-citation for arXiv preprint |
| DOC-07 | `__all__` exports in all submodule `__init__.py` files | Inventory of all public names per subpackage; all 5 `__init__.py` files currently empty |
| DOC-08 | Inline Notes sections in docstrings with paper equation references | User locked decision: NO paper equation references -- "the paper is the math reference". Notes sections used sparingly for algorithm context only |
| DOC-09 | Module-level docstrings in `__init__.py` files explaining physical meaning of each submodule | Physics context for each subpackage: core (walk spaces, unitaries), analytics (closed-form solutions, limit theorems), plotting (matplotlib output), animation (GIF generation), coin (qubit coin operators) |
| DOC-10 | Makefile `help` target listing available targets and their outputs | Self-documenting Makefile pattern using `## comment` annotations and grep/awk |

**NOTE on DOC-08:** The CONTEXT.md explicitly states "No paper equation references or inline LaTeX -- the paper is the math reference." This overrides the REQUIREMENTS.md wording for DOC-08. The Notes section should contain brief algorithmic context only, not equation citations.

</phase_requirements>

## Standard Stack

### Core

| Library | Version | Purpose | Why Standard |
|---------|---------|---------|--------------|
| numpy.typing | (bundled with numpy 2.4.2) | `NDArray[np.float64]`, `ArrayLike` type aliases | Official numpy typing module; provides dtype-parameterized array types |
| mypy | latest (install needed) | Static type checker for verifying annotations | Industry standard; required by success criteria (`mypy qrw/` must pass) |

### Supporting

| Library | Version | Purpose | When to Use |
|---------|---------|---------|-------------|
| typing | stdlib | `Callable`, `Any`, `Optional` for complex signatures | For callback parameters like `probabilities` in `simulation_walk` |
| pathlib | stdlib | Already in use via `_paths.py` | Type hints for `Path` parameters |

### Not Needed

| Library | Why Not |
|---------|---------|
| sphinx / numpydoc | No docs site (deferred to TOOL-01); docstrings are for code readers, not HTML generation |
| pydocstyle | Not required by success criteria; manual docstring review is sufficient for 42 functions |
| numpy.typing.mypy_plugin | **Deprecated** as of numpy 2.3; modern numpy uses static type inference without plugin |

**Installation (mypy only):**
```bash
pip install mypy
```

## Architecture Patterns

### Module-by-Module Documentation Pattern

The codebase has 12 Python modules with 42 functions total. Process each module as a unit: convert all docstrings + add all type hints in a single edit pass. This avoids partial states where some functions in a module are documented and others are not.

**Module inventory (by dependency order):**

| Module | Functions | Has Partial Docstrings | Has Partial Type Hints |
|--------|-----------|----------------------|----------------------|
| `qrw/_paths.py` | 1 (`_make`) | Yes (1-liner) | Yes (complete) |
| `qrw/core/parametrization.py` | 8 | Yes (Google-style Args/Returns) | Partial (some params typed, no returns) |
| `qrw/core/simulation.py` | 8 | Partial (3 of 8) | Partial |
| `qrw/analytics/closed_form.py` | 4 | Yes (Google-style) | Partial (params typed, no returns) |
| `qrw/analytics/limit_theorem.py` | 3 | Yes (Google-style) | Partial |
| `qrw/analytics/limiting_distribution.py` | 5 | Yes (Google-style) | Partial |
| `qrw/plotting/walks.py` | 8 | None (0 of 8) | Partial |
| `qrw/plotting/distributions.py` | 4 | Partial (2 of 4) | None |
| `qrw/plotting/parameters.py` | 2 | None | Partial |
| `qrw/animation/walks.py` | 1 (`animation_walk`) | Yes (Google-style) | None |
| `qrw/coin/correlation.py` | 3 | Yes (mixed: 2 NumPy, 1 partial) | Yes (mostly complete) |
| `qrw/coin/symmetry.py` | 2 | Yes (Google-style) | Partial |

### NumPy Docstring Format (Exact Template)

Every function must follow this exact format:

```python
def function_name(param1: type1, param2: type2) -> return_type:
    """One-line summary of what the function does.

    Parameters
    ----------
    param1 : type1
        Description of param1.
    param2 : type2
        Description of param2.

    Returns
    -------
    result : return_type
        Description of what is returned.
    """
```

Key formatting rules (from numpydoc specification):
- Section headers use `----------` underline (same length as header text)
- Parameter format: `name : type` (space-colon-space)
- Description indented 4 spaces below parameter line
- One blank line between sections
- No trailing blank line before closing `"""`

### Type Hint Patterns for This Codebase

```python
import numpy as np
import numpy.typing as npt
from pathlib import Path

# Array parameters -- use NDArray with specific dtype
def func(arr: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]: ...

# Complex arrays
def func(arr: npt.NDArray[np.complex128]) -> npt.NDArray[np.complex128]: ...

# Mixed real/complex (common in this codebase)
# Use np.complexfloating for arrays that may be real or complex
def func(unitary: npt.NDArray[np.complexfloating]) -> npt.NDArray[np.complexfloating]: ...

# Dict returns (common pattern in simulation.py, closed_form.py)
def func(...) -> dict[str, Any]: ...
# Or more specifically:
SimulationResult = dict[str, list[npt.NDArray[np.complexfloating]] | npt.NDArray[np.float64]]

# Callable parameters
from typing import Callable
def simulation_walk(
    walk_matrix: npt.NDArray[np.complexfloating],
    initial_state: npt.NDArray[np.complexfloating],
    time: int,
    probabilities: Callable[[npt.NDArray[np.complexfloating]], npt.NDArray[np.float64]] = probs_quantum,
    animation: bool = False,
) -> dict[str, Any]: ...

# List of arrays
def func(...) -> list[npt.NDArray[np.complexfloating]]: ...

# Tuple returns
def func(...) -> list[npt.NDArray[np.complexfloating]]: ...
# (symmetric_initial_state returns a list of two arrays)

# None returns (plotting functions)
def plot_variance_quantum(angles: npt.NDArray[np.float64], time: int = 20, name: str = "") -> None: ...
```

### mypy Configuration

Add to `pyproject.toml`:

```toml
[tool.mypy]
python_version = "3.10"
warn_return_any = true
warn_unused_configs = true
disallow_untyped_defs = true
disallow_incomplete_defs = true

[[tool.mypy.overrides]]
module = ["qiskit.*", "scipy.*"]
ignore_missing_imports = true
```

Key decisions:
- `python_version = "3.10"` -- matches `requires-python = ">=3.10"` in pyproject.toml
- `disallow_untyped_defs = true` -- enforces that all functions have annotations (matches success criteria)
- `ignore_missing_imports` for qiskit/scipy -- these may not ship py.typed markers
- Do NOT add `numpy.typing.mypy_plugin` -- deprecated since numpy 2.3

### `__init__.py` Structure Pattern

```python
"""Subpackage description with physics context.

Brief explanation of what physical concepts this subpackage implements,
e.g., what coin operators are in the context of quantum walks.
"""

__all__ = [
    "public_function_1",
    "public_function_2",
]
```

### Anti-Patterns to Avoid

- **Mixing docstring styles:** Do NOT leave any Google-style `Args:`/`Returns:` docstrings. Convert ALL to NumPy format in a single pass.
- **Over-annotating with `Any`:** Prefer specific types. Use `np.complexfloating` over `Any` for arrays that could be real or complex.
- **Adding `Notes` sections with LaTeX:** User explicitly locked decision: no paper equation references. Keep Notes brief and algorithmic only.
- **Using `np.ndarray` in type hints:** Use `npt.NDArray[np.float64]` or `npt.NDArray[np.complex128]` for specificity as per user decision.

## Don't Hand-Roll

| Problem | Don't Build | Use Instead | Why |
|---------|-------------|-------------|-----|
| Makefile help target | Custom help script | `grep -E` + `awk` self-documenting pattern | Standard, zero-dependency, well-understood |
| License text | Write from memory | Copy verbatim from choosealicense.com/licenses/mit/ | Legal text must be exact |
| CITATION.cff | Guess the schema | Follow CFF 1.2.0 schema specification | GitHub parses this file; schema violations break "Cite this repository" |
| Type alias for simulation results | Inline complex types everywhere | Define `SimulationResult` type alias once | Avoids 10+ repetitions of the same complex dict type |

## Common Pitfalls

### Pitfall 1: Inconsistent Parameter/Return Type Between Docstring and Annotation
**What goes wrong:** Docstring says `np.ndarray` but type hint says `NDArray[np.float64]`, or vice versa.
**Why it happens:** Updating type hints without updating docstring types, or copying from existing Google-style docstrings.
**How to avoid:** Always update the docstring type and the function signature annotation together. The docstring type should match or simplify the annotation (e.g., annotation is `npt.NDArray[np.float64]`, docstring says `NDArray[np.float64]`).
**Warning signs:** mypy passes but docstring types are stale.

### Pitfall 2: mypy Errors from Untyped Third-Party Libraries
**What goes wrong:** `mypy qrw/` fails with "Cannot find implementation or library stub for module named 'qiskit'"
**Why it happens:** qiskit and scipy may not ship `py.typed` marker files.
**How to avoid:** Add `[[tool.mypy.overrides]]` for `qiskit.*` and `scipy.*` with `ignore_missing_imports = true`.
**Warning signs:** First mypy run produces a wall of import errors.

### Pitfall 3: CITATION.cff with arXiv Preprint (Not Journal Article)
**What goes wrong:** Using `type: article` and `journal:` for an arXiv preprint, which is technically incorrect.
**Why it happens:** CFF schema examples show journal articles, but arXiv preprints are not journal articles.
**How to avoid:** For arXiv preprints, use `type: article` with `journal: "arXiv"` and include the `doi` or `url` field pointing to the arXiv page. This is the accepted convention.
**Warning signs:** GitHub "Cite this repository" renders incorrectly.

### Pitfall 4: `__all__` Lists Missing Re-exported Names
**What goes wrong:** Users do `from qrw.core import *` and expected names are not available.
**Why it happens:** `__all__` lists only names defined in `__init__.py`, not names imported from submodules.
**How to avoid:** For this project, `__init__.py` files should list the public API of their submodules. Either: (a) keep `__all__` as a flat list of the module's own exports, or (b) re-export from submodules. Given the project's import pattern (`from qrw.core.simulation import ...`), option (a) is correct -- `__all__` in each `__init__.py` lists what the package directly exposes, which may be empty or just submodule names.
**Warning signs:** `dir(qrw.core)` shows unexpected results.

### Pitfall 5: Return Type Annotations for Dict-Returning Functions
**What goes wrong:** Functions like `simulation_walk` return `dict[str, ...]` with heterogeneous value types (lists, arrays), making precise typing verbose.
**Why it happens:** The codebase uses dicts as ad-hoc result containers.
**How to avoid:** Use `dict[str, Any]` as the pragmatic choice. A TypedDict would be more precise but adds complexity for a companion-code project. The docstring can describe the exact keys and their types.
**Warning signs:** mypy complains about dict value type mismatches.

### Pitfall 6: Numpy Complex vs Float Array Ambiguity
**What goes wrong:** Annotating unitary matrices as `NDArray[np.float64]` when they contain complex entries.
**Why it happens:** Some unitaries in the codebase are purely real (e.g., `unitary_theta`), others are complex (e.g., `unitary_param`).
**How to avoid:** Use `npt.NDArray[np.complexfloating]` for all unitary/state parameters, since even "real" unitaries flow through complex arithmetic paths. For explicitly real outputs like probabilities, use `npt.NDArray[np.float64]`.
**Warning signs:** mypy type errors when passing `unitary_param()` output to functions typed as `NDArray[np.float64]`.

## Code Examples

### NumPy Docstring Conversion (Before/After)

**Before** (current Google-style in `parametrization.py`):
```python
def classically_correlated_matrix(correlation_parameter: float) -> np.ndarray:
    """
    Matrix for the classically correlated_ walk
    Args:
        correlation_parameter: parametrization
    Returns:
        matrix: parametrized by corr
    """
```

**After** (target NumPy-style with full type hints):
```python
def classically_correlated_matrix(
    correlation_parameter: float,
) -> npt.NDArray[np.float64]:
    """Transition matrix for the classically correlated walk.

    Parameters
    ----------
    correlation_parameter : float
        Correlation parameter c in [-1, 1].

    Returns
    -------
    matrix : NDArray[np.float64]
        2x2 stochastic matrix parametrized by the correlation.
    """
```

### CITATION.cff for arXiv Preprint

```yaml
cff-version: 1.2.0
message: "If you use this software, please cite the paper below."
title: "QRW -- Quantum Random Walks"
version: "0.1.0"
date-released: "2025-07-30"
url: "https://github.com/<owner>/QRW"
authors:
  - family-names: "Hantzko"
    given-names: "Lukas"
  - family-names: "Binkowski"
    given-names: "Lennart"
license: MIT
preferred-citation:
  type: article
  authors:
    - family-names: "Hantzko"
      given-names: "Lukas"
    - family-names: "Binkowski"
      given-names: "Lennart"
  title: "Classification of coined quantum walks on the line and comparison to correlated classical random walks"
  year: 2025
  journal: "arXiv"
  url: "https://arxiv.org/abs/2507.23524"
```

### MIT LICENSE File

```
MIT License

Copyright (c) 2025 Lukas Hantzko, Lennart Binkowski

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### Self-Documenting Makefile Help Target

```makefile
.PHONY: help
help: ## Show this help message
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "  %-25s %s\n", $$1, $$2}'

.DEFAULT_GOAL := help
```

Each existing target gets a `## description` comment:
```makefile
plot_all: clean $(gnuplot_scripts) ## Generate all publication figures
all: $(python_targets) $(gnuplot_scripts) ## Run all Python and gnuplot targets
clean: ## Remove generated figures from output/figures/
limit_theorem: ## Run limit theorem comparison
closed_form: ## Run closed-form expression verification
plot_walks: ## Generate walk variance plots and data tables
limiting_distribution: ## Generate limiting distribution plots and data
animation_walks: ## Generate walk animation GIFs
```

### `__init__.py` with Module Docstring and `__all__`

```python
"""Core walk definitions: coin unitaries, initial states, and simulation engine.

This subpackage provides the building blocks for coined quantum walks on the
line.  The parametrization module defines SU(2) coin operators in the Hopf
parametrization and initial qubit states.  The simulation module implements
the shift-coin dynamics on a finite lattice with periodic boundary conditions.
"""

__all__ = [
    "parametrization",
    "simulation",
]
```

### Type Hint Pattern for Simulation Result Dict

```python
from typing import Any

def simulation_walk(
    walk_matrix: npt.NDArray[np.complexfloating],
    initial_state: npt.NDArray[np.complexfloating],
    time: int,
    probabilities: Callable[
        [npt.NDArray[np.complexfloating]], npt.NDArray[np.float64]
    ] = probs_quantum,
    animation: bool = False,
) -> dict[str, Any]:
    """Simulate a coined quantum or classical walk on the line.

    Parameters
    ----------
    walk_matrix : NDArray[np.complexfloating]
        2x2 coin unitary (quantum) or stochastic matrix (classical).
    initial_state : NDArray[np.complexfloating]
        2-element initial coin state.
    time : int
        Number of time steps.
    probabilities : callable, optional
        Function to extract position probabilities from the full state.
        Defaults to `probs_quantum` (Born rule).
    animation : bool, optional
        If True, keep zero-probability positions for animation frames.

    Returns
    -------
    result : dict[str, Any]
        Dictionary with keys ``"states"`` (list of state arrays),
        ``"probs"`` (list of probability arrays), and ``"variance"``
        (1-d array of standard deviations at each time step).
    """
```

## State of the Art

| Old Approach | Current Approach | When Changed | Impact |
|--------------|------------------|--------------|--------|
| `numpy.typing.mypy_plugin` | Static type inference (no plugin needed) | numpy 2.3 (2024) | Do NOT add plugin to mypy config |
| `np.ndarray` in type hints | `npt.NDArray[np.float64]` | numpy 1.20+ (2021) | More specific, better mypy support |
| Google-style docstrings | NumPy-style docstrings | N/A (both are current) | NumPy-style is standard for scientific Python |
| `Optional[X]` | `X \| None` | Python 3.10+ (2021) | Cleaner syntax, project requires 3.10+ |
| `List[X]`, `Dict[K,V]` | `list[X]`, `dict[K,V]` | Python 3.9+ (2020) | Lowercase builtins, project requires 3.10+ |

## Codebase Inventory

### Complete Function Inventory (42 functions across 12 modules)

**`qrw/_paths.py`** (1 function):
- `_make(path)` -- already documented and typed

**`qrw/core/parametrization.py`** (8 functions):
- `classically_correlated_matrix(correlation_parameter)` -- has Google-style docstring, partial types
- `classically_correlated_state(bias_parameter)` -- has Google-style docstring, partial types
- `unitary_param(theta, phi_1, phi_2)` -- has Google-style docstring, partial types, missing return type
- `unitary_theta(theta)` -- has Google-style docstring, partial types, missing return type
- `unitary_symmetric(theta)` -- has Google-style docstring, partial types, missing return type
- `psi_param(phi, xi)` -- has Google-style docstring, partial types, missing return type
- `symmetric_initial_state(U)` -- has Google-style docstring, partial types, missing return type
- `check_symmetric_initial_state(U)` -- minimal docstring, missing return type

**`qrw/core/simulation.py`** (8 functions):
- `can_vector(dim, i)` -- no docstring, has types
- `can_matrix(dim, i, j)` -- no docstring, has types
- `probs_classical(vec)` -- no docstring, has types
- `probs_quantum(vec)` -- no docstring, has types
- `states(vec)` -- no docstring, has types
- `simulation_symmetric_quantum_walk(unitary, time, animation)` -- has Google-style, missing types
- `simulation_classically_correlated_walk(correlation, bias, time, animation)` -- has Google-style, missing types
- `simulation_walk(walk_matrix, initial_state, time, probabilities, animation)` -- has Google-style, missing types

**`qrw/analytics/closed_form.py`** (4 functions):
- `fact(n)` -- no docstring, partial types
- `closed_form_classical(corr, bias, t)` -- has Google-style, partial types
- `closed_form(unitary, psi, t)` -- has Google-style, partial types
- `corrected_closed_form(unitary, psi, t)` -- has Google-style, partial types

**`qrw/analytics/limit_theorem.py`** (3 functions):
- `kappa(gamma, delta, n, k)` -- has Google-style, has types
- `probs_a_new_type(unitary, psi, t)` -- has Google-style, partial types
- `test_random(t)` -- has Google-style, no types

**`qrw/analytics/limiting_distribution.py`** (5 functions):
- `limit_distr_classical(corr, samples)` -- has Google-style, partial types
- `lambda_parameter(unitary, psi)` -- has Google-style, partial types
- `lambda_parameter_coord(theta, phi, xi)` -- has Google-style, no types
- `limit_distr_quantum(unitary, psi, samples)` -- has Google-style, partial types
- `limit_distr_quantum_param(theta, phi, xi, samples)` -- has Google-style, no types

**`qrw/plotting/walks.py`** (8 functions):
- `walk_variance(theta, time)` -- no docstring, no types
- `plot_variance_quantum(angles, time, name)` -- no docstring, partial types
- `tab_variance_quantum(angles, time)` -- no docstring, partial types
- `correlated_variance(corr, bias, time)` -- no docstring, no types
- `plot_variance_classical(corrs, bias, time, name)` -- no docstring, partial types (wrong: `corrs: float` should be array-like)
- `tab_variance_classical(corrs, bias, time)` -- no docstring, partial types
- `plot_probs(t, val, theta, name)` -- no docstring, partial types
- `plot_entropies(t, theta, name)` -- no docstring, partial types

**`qrw/plotting/distributions.py`** (4 functions):
- `tab_limit_classical()` -- no docstring, no types
- `tab_limit_quant()` -- has docstring (1-liner), no types
- `plot_distributions()` -- has docstring (1-liner), no types
- `plot_parameters()` -- has docstring (1-liner), no types

**`qrw/plotting/parameters.py`** (2 functions):
- `prob(thetaW, thetaS, phi)` -- no docstring, partial types
- `plot_parameters()` -- no docstring, no types

**`qrw/animation/walks.py`** (1 function):
- `animation_walk(walk_output, name)` -- has Google-style, partial types

**`qrw/coin/correlation.py`** (3 functions):
- `probs(state)` -- has NumPy-style (already correct format), has types
- `symmetric_coin(U, time)` -- has NumPy-style (already correct format), has types
- `coin_correlation(U, state_ind, time)` -- minimal docstring, partial types

**`qrw/coin/symmetry.py`** (2 functions):
- `parameters(alpha, kz, theta)` -- has Google-style, partial types
- `plot_symmetry_parameters()` -- no docstring, no types

### Output Mapping (for README figure table)

| Makefile Target | Command | Output Files |
|----------------|---------|-------------|
| `plot_all` | `make plot_all` | All gnuplot figures (runs clean + gnuplot + postprocess) |
| `plot_walks` | `python3 -m qrw.plotting.walks` | `output/plots/Walk_Variance.png`, `output/plots/Correlated_Variance_.png`, `output/data/Variances_Quantum.dat`, `output/data/Correlated_Variance.dat`, `output/data/Correlated_Variance_ext.dat` |
| `limiting_distribution` | `python3 -m qrw.plotting.distributions` | `output/plots/Limiting_All.png`, `output/plots/Plot_Parameter_Limiting.png`, `output/data/Classical_Distribution.dat`, `output/data/Quantum_Distribution.dat` |
| `limit_theorem` | `python3 -m qrw.analytics.limit_theorem` | (stdout comparison only) |
| `closed_form` | `python3 -m qrw.analytics.closed_form` | (stdout comparison only) |
| `animation_walks` | `python3 -m qrw.animation.walks` | `output/animations/Animation_Asymmetric_0.gif`, `output/animations/Animation_Asymmetric_1.gif` |
| `cossin` | `gnuplot scripts/cossin.gp` | `output/figures/gnuplot_cossq.tex` + `.pdf` |
| `limits` | `gnuplot scripts/limits.gp` | `output/figures/Classical_Distribution.tex`, `Quantum_Distribution_Symmetric_Cut.tex`, `Quantum_Distribution.tex` + `.pdf` |
| `variances` | `gnuplot scripts/variances.gp` | `output/figures/Classical_Variance.tex`, `Quantum_Variance.tex` + `.pdf` |
| `clean` | `rm -rf output/figures && mkdir -p output/figures` | (removes figures) |

### `__all__` Export Candidates Per Subpackage

**`qrw/core/__init__.py`:**
- Submodules: `parametrization`, `simulation`

**`qrw/analytics/__init__.py`:**
- Submodules: `closed_form`, `limit_theorem`, `limiting_distribution`

**`qrw/plotting/__init__.py`:**
- Submodules: `walks`, `distributions`, `parameters`

**`qrw/animation/__init__.py`:**
- Submodules: `walks`

**`qrw/coin/__init__.py`:**
- Submodules: `correlation`, `symmetry`

## Open Questions

1. **Year for LICENSE copyright**
   - What we know: Authors are Lukas Hantzko and Lennart Binkowski (from pyproject.toml). Paper posted 2025.
   - What's unclear: Whether copyright year should be 2025 (paper year) or 2026 (current year).
   - Recommendation: Use 2025 as the start year since the code predates this restructuring. Format: "Copyright (c) 2025 Lukas Hantzko, Lennart Binkowski"

2. **GitHub repository URL for CITATION.cff**
   - What we know: pyproject.toml has no `[project.urls]` Repository entry, only a Paper URL.
   - What's unclear: The actual GitHub repository URL.
   - Recommendation: Leave `url` field as a placeholder or omit it; the repo owner can fill it in.

3. **CITATION.cff date-released**
   - What we know: arXiv paper identifier is 2507.23524, suggesting July 2025 posting.
   - What's unclear: Exact release date of the software.
   - Recommendation: Use the arXiv posting date or current date; owner can update.

## Sources

### Primary (HIGH confidence)
- [numpydoc Style guide](https://numpydoc.readthedocs.io/en/latest/format.html) - Complete NumPy docstring format specification
- [NumPy typing reference](https://numpy.org/devdocs/reference/typing.html) - NDArray, ArrayLike, deprecation of mypy plugin
- [mypy configuration file docs](https://mypy.readthedocs.io/en/stable/config_file.html) - pyproject.toml configuration syntax
- [GitHub CITATION.cff docs](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files) - CFF 1.2.0 schema and examples
- [CFF schema guide](https://github.com/citation-file-format/citation-file-format/blob/main/schema-guide.md) - Complete CITATION.cff field reference
- [MIT License template](https://choosealicense.com/licenses/mit/) - Canonical MIT license text
- [Self-documenting Makefile pattern](https://marmelab.com/blog/2016/02/29/auto-documented-makefile.html) - grep/awk help target implementation

### Secondary (MEDIUM confidence)
- Direct codebase inspection (all 12 modules read, 42 functions inventoried)
- pyproject.toml metadata (authors, version, dependencies)

## Metadata

**Confidence breakdown:**
- Standard stack: HIGH - numpy.typing and mypy are well-documented, stable tools
- Architecture: HIGH - NumPy docstring format is a well-defined specification; all modules read and inventoried
- Pitfalls: HIGH - mypy configuration for scientific Python is a known domain; CFF schema is documented
- Code examples: HIGH - all examples verified against official documentation

**Research date:** 2026-03-04
**Valid until:** 2026-06-04 (90 days -- all tools are stable, documentation standards do not change frequently)
