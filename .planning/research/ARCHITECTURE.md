# Architecture Research

**Domain:** Scientific Python companion code — quantum random walk simulation and analysis
**Researched:** 2026-03-01
**Confidence:** HIGH (package layout conventions); MEDIUM (gnuplot integration patterns — limited official sources)

## Standard Architecture

### System Overview

```
┌─────────────────────────────────────────────────────────────────┐
│                     Entry Layer (scripts + CLI)                  │
│  Makefile (orchestrates all)   scripts/ (gnuplot, shell)         │
└─────────────────────┬───────────────────────────────────────────┘
                       │ invokes python qrw/...
┌─────────────────────▼───────────────────────────────────────────┐
│                  Output Layer  (qrw/plotting/, qrw/animation/)   │
│  ┌─────────────┐  ┌──────────────┐  ┌───────────────────────┐   │
│  │  plotting/  │  │  animation/  │  │ limiting_distribution/│   │
│  │ (matplotlib)│  │ (Pillow GIF) │  │  (distribution plots) │   │
│  └──────┬──────┘  └───────┬──────┘  └────────────┬──────────┘   │
└─────────┼─────────────────┼──────────────────────┼──────────────┘
          │ reads .dat files │ imports              │ imports
┌─────────▼─────────────────▼──────────────────────▼──────────────┐
│                  Computation Layer  (qrw/core/, qrw/analytics/)  │
│  ┌──────────────┐  ┌──────────────┐  ┌─────────────────────┐    │
│  │ core/        │  │ analytics/   │  │ core/               │    │
│  │ simulation   │  │ closed_form  │  │ parametrization     │    │
│  │              │  │ limit_theorem│  │                     │    │
│  │              │  │ limiting_dist│  │                     │    │
│  └──────┬───────┘  └──────────────┘  └──────────┬──────────┘    │
└─────────┼────────────────────────────────────────┼──────────────┘
          │ imports parametrization                │ (no imports)
┌─────────▼────────────────────────────────────────▼──────────────┐
│                  Foundation Layer  (qrw/core/parametrization)    │
│         coin matrices, initial states, unitary parameterization  │
└─────────────────────────────────────────────────────────────────┘
                                │
┌───────────────────────────────▼─────────────────────────────────┐
│               Output Directories (NOT part of qrw/ package)      │
│    output/data/ (.dat files)  output/figures/ (.tex + .pdf)      │
│    output/animations/ (.gif)  output/plots/ (matplotlib .png)    │
└─────────────────────────────────────────────────────────────────┘
```

### Component Responsibilities

| Component | Responsibility | Communicates With |
|-----------|----------------|-------------------|
| `qrw/core/parametrization.py` | Coin matrices, initial states, Hopf parametrization, symmetry states | Nothing (foundation, no imports from qrw) |
| `qrw/core/simulation.py` | Walk evolution engine, probability extraction, variance computation | `core.parametrization` |
| `qrw/analytics/closed_form.py` | Closed-form and corrected closed-form expressions (original paper) | `core.parametrization`, `core.simulation` |
| `qrw/analytics/limit_theorem.py` | Combinatorial probability from "A new type of limit theorem" | `core.parametrization`, `core.simulation` |
| `qrw/analytics/limiting_distribution.py` | Asymptotic distribution, lambda parameter, data table generation | `core.parametrization` |
| `qrw/plotting/walks.py` | Matplotlib variance plots, 3D probability surfaces, data table export | `core.simulation`, `core.parametrization`, `analytics.limit_theorem` |
| `qrw/plotting/distributions.py` | Distribution shape plots (matplotlib), parameter space visualization | `analytics.limiting_distribution`, `core.parametrization` |
| `qrw/plotting/parameters.py` | 3D coin parameter surface plots (standalone) | Nothing |
| `qrw/animation/walks.py` | GIF animation of walk evolution using FuncAnimation | `core.simulation`, `core.parametrization`, `analytics.limiting_distribution` |
| `qrw/coin/correlation.py` | Quantum coin correlation analysis | `core.parametrization` |
| `qrw/coin/symmetry.py` | Bloch-sphere symmetry parameter visualization | Nothing (self-contained geometry) |
| `scripts/` | gnuplot `.gp` files (read `.dat`, produce `.tex`+`.pdf`), `plot_names.sh` | Reads from `output/data/`, writes to `output/figures/` |
| `Makefile` | Orchestrates: run Python scripts → run gnuplot → run shell patches | Calls all above |

## Recommended Project Structure

```
qrw/                              # repo root
├── qrw/                          # importable package (flat layout — no src/)
│   ├── __init__.py               # top-level public API re-exports
│   ├── core/
│   │   ├── __init__.py
│   │   ├── parametrization.py    # was: parametrization_walks.py
│   │   └── simulation.py         # was: simulation_walks.py
│   ├── analytics/
│   │   ├── __init__.py
│   │   ├── closed_form.py        # was: closed_form.py
│   │   ├── limit_theorem.py      # was: limit_theorem.py
│   │   └── limiting_distribution.py  # was: limiting_distribution.py (math only)
│   ├── plotting/
│   │   ├── __init__.py
│   │   ├── walks.py              # was: plot_walks.py (variance, 3D probs, tables)
│   │   ├── distributions.py      # was: limiting_distribution.py (plot_* functions)
│   │   └── parameters.py         # was: plot_parameters.py
│   ├── animation/
│   │   ├── __init__.py
│   │   └── walks.py              # was: animation_walks.py
│   └── coin/
│       ├── __init__.py
│       ├── correlation.py         # was: Quantum_Coin.py
│       └── symmetry.py            # was: symmetry_walk.py
├── scripts/                       # non-Python tooling
│   ├── gnuplot_limits.gp          # was: gnuplot_limits.gp
│   ├── gnuplot_variances.gp       # was: gnuplot_variances.gp
│   ├── gnuplot_cossin.gp          # was: gnuplot_cossin.gp
│   └── plot_names.sh              # was: plot_names.sh
├── output/                        # generated files (gitignored or committed selectively)
│   ├── data/                      # .dat files (was: Tabs/)
│   ├── figures/                   # .tex + .pdf from gnuplot (was: Figures/)
│   ├── plots/                     # .png from matplotlib (was: Plots/)
│   └── animations/                # .gif files (was: Animations/)
├── Makefile                       # updated for new paths
├── pyproject.toml                 # package metadata (replaces any setup.py)
└── README.md
```

### Structure Rationale

- **Flat layout (no `src/`):** The `src/` layout is the current best practice for packages published to PyPI, because it prevents accidental import of the development copy. This project is NOT published to PyPI — it is a companion code repository. A flat layout at the repo root is correct here: simpler, no install step needed, and consistent with how NumPy, SciPy, and Matplotlib themselves are structured for development. Users clone and run; there is no pip install workflow to protect. (Source: Python Packaging User Guide, pyOpenSci; flat layout is explicitly recommended for projects that don't require the installation protection.)

- **`qrw/core/`:** The foundation. Has no intra-package dependencies. Must be restructured first. Everything else imports from here.

- **`qrw/analytics/`:** Pure mathematics and numerical expressions. No plotting side-effects. Imports `core` only. The split of `limiting_distribution.py` is necessary: the original file contains both math functions (`limit_distr_quantum`, `lambda_parameter`) and plotting functions (`plot_distributions`, `tab_limit_classical`). Math goes to `analytics/`, plots go to `plotting/distributions.py`.

- **`qrw/plotting/`:** All matplotlib output and `.dat` file generation. Imports `core` and `analytics`. This layer writes to `output/data/` and `output/plots/`. Never imported by `analytics/` or `core/`.

- **`qrw/animation/`:** GIF output via matplotlib FuncAnimation. Separated from `plotting/` because its output type, dependencies (PillowWriter), and use pattern (called rarely, produces large files) differ from static plots.

- **`qrw/coin/`:** Two standalone modules. `correlation.py` (Quantum_Coin.py) has a bug in `__main__` (`symmetric_coin` referenced but undefined) — isolating it prevents contamination. `symmetry.py` (symmetry_walk.py) is self-contained geometry with no walk simulation dependency; grouping in `coin/` is semantically clearer than forcing it into `analytics/`.

- **`scripts/`:** Gnuplot stays in gnuplot — the decision to keep it is already made (LaTeX cairolatex integration required). Scripts live outside the Python package, in `scripts/`. Shell scripts go here too. Makefile paths updated to point `scripts/*.gp` and `scripts/plot_names.sh`.

- **`output/`:** Consolidates the current four directories (`Animations/`, `Figures/`, `Plots/`, `Tabs/`). Cleaner separation from source. All Python output paths and gnuplot `set output` paths updated to match.

## Architectural Patterns

### Pattern 1: Dependency-Layered Modules

**What:** Enforce a strict one-direction import graph. `core` → nothing. `analytics` → `core` only. `plotting`/`animation` → `core` + `analytics`. Cross-layer imports (e.g., `analytics` importing from `plotting`) are forbidden.

**When to use:** Always. This is the fundamental constraint that makes the restructuring safe and reversible.

**Trade-offs:** Requires splitting `limiting_distribution.py` — slightly more files, but each file has a single responsibility.

**Example:**
```python
# qrw/plotting/distributions.py
# CORRECT: plotting imports from analytics
from qrw.analytics.limiting_distribution import limit_distr_quantum, lambda_parameter
from qrw.core.parametrization import unitary_theta, psi_param
import matplotlib.pyplot as plt

# WRONG: analytics should never import from plotting
# from qrw.plotting.distributions import plot_distributions  # never do this
```

### Pattern 2: Public API via `__init__.py` Re-exports

**What:** Each subpackage's `__init__.py` re-exports the public symbols its users need. The top-level `qrw/__init__.py` exposes the most commonly used entry points. Internal utilities remain importable by full path but are not advertised.

**When to use:** For the most frequently used functions (simulation, parametrization). Less important for `analytics/` internals.

**Trade-offs:** Adds maintenance overhead — `__init__.py` must be updated when the API changes. Worth it for the primary simulation and parametrization functions; skip for internal-only helpers.

**Example:**
```python
# qrw/__init__.py
from qrw.core.parametrization import (
    unitary_param,
    unitary_symmetric,
    psi_param,
    symmetric_initial_state,
    classically_correlated_matrix,
    classically_correlated_state,
)
from qrw.core.simulation import simulation_walk, simulation_symmetric_quantum_walk

# Users can then write:
# from qrw import simulation_walk, unitary_param
```

### Pattern 3: Output Path Constants at Module Level

**What:** Define output directory paths as module-level constants (or a single config module), not as hardcoded strings scattered through function bodies. All functions that write files use these constants.

**When to use:** Required — path consolidation is a core goal of this restructuring, and scattered hardcoded paths make the transition from `Tabs/` to `output/data/` fragile.

**Trade-offs:** Adds a config module or requires each plotting module to know the output root. Simplest: define `OUTPUT_DATA`, `OUTPUT_PLOTS`, `OUTPUT_ANIMATIONS`, `OUTPUT_FIGURES` as string constants in a `qrw/_paths.py` and import from there.

**Example:**
```python
# qrw/_paths.py
import pathlib

PROJECT_ROOT = pathlib.Path(__file__).parent.parent
OUTPUT_DATA = PROJECT_ROOT / "output" / "data"
OUTPUT_PLOTS = PROJECT_ROOT / "output" / "plots"
OUTPUT_ANIMATIONS = PROJECT_ROOT / "output" / "animations"

# qrw/plotting/walks.py
from qrw._paths import OUTPUT_DATA, OUTPUT_PLOTS
import io

def tab_variance_quantum(angles, time=20, name=""):
    with io.open(OUTPUT_DATA / f"Variances_Quantum_{name}.dat", "w") as file:
        ...
```

## Data Flow

### Walk Simulation to Publication Figure

```
Makefile: python3 qrw/plotting/walks.py
    ↓
qrw/plotting/walks.py
    ↓ calls
qrw/core/simulation.simulation_walk(unitary, psi, time)
    ↓ calls
qrw/core/parametrization.symmetric_initial_state(unitary)
    ↓ returns {"states": [...], "probs": [...], "variance": [...]}
    ↓
tab_variance_quantum() → writes output/data/Variances_Quantum_.dat

Makefile: gnuplot scripts/gnuplot_variances.gp
    ↓
gnuplot reads output/data/Variances_Quantum_.dat
    ↓
gnuplot writes output/figures/Quantum_Variance.tex + .pdf

Makefile: bash scripts/plot_names.sh
    ↓
plot_names.sh renames PDFs, patches .tex references
    ↓
output/figures/Quantum_Variance_pdf.pdf  (ready for LaTeX \input{})
```

### Key Data Flows

1. **Python → .dat → gnuplot → .tex/.pdf:** The dominant pipeline for publication figures. Python generates tabular data; gnuplot applies LaTeX-compatible cairolatex styling. Shell script post-processes filenames to satisfy LaTeX `\input{}` conventions.

2. **Python → .png (matplotlib):** Direct matplotlib output for exploratory plots. Not used in the paper; no gnuplot step. Output goes to `output/plots/`.

3. **Python → .gif (animation):** Walk evolution animations via FuncAnimation + PillowWriter. Self-contained; no gnuplot step. Output goes to `output/animations/`.

4. **Parametrization → Simulation → Analytics:** Core numerical chain. `parametrization` provides matrices and states; `simulation` evolves the walk and returns probability distributions; `analytics` modules consume those distributions for verification and closed-form comparison.

## Build Order

**Phase ordering follows the dependency graph — restructure foundation before anything that imports it.**

| Order | Module | Why This Position |
|-------|--------|-------------------|
| 1 | `qrw/core/parametrization.py` | No intra-package deps; everything else depends on it |
| 2 | `qrw/core/simulation.py` | Depends on `core.parametrization` only |
| 3 | `qrw/analytics/closed_form.py` | Depends on `core.*` |
| 3 | `qrw/analytics/limit_theorem.py` | Depends on `core.*` |
| 3 | `qrw/analytics/limiting_distribution.py` | Depends on `core.parametrization` only |
| 4 | `qrw/coin/correlation.py` | Depends on `core.parametrization` |
| 4 | `qrw/coin/symmetry.py` | Self-contained (no qrw imports) |
| 4 | `qrw/plotting/parameters.py` | Self-contained (no qrw imports) |
| 5 | `qrw/plotting/distributions.py` | Depends on `analytics.limiting_distribution` |
| 5 | `qrw/plotting/walks.py` | Depends on `core.*` + `analytics.limit_theorem` |
| 5 | `qrw/animation/walks.py` | Depends on `core.*` + `analytics.limiting_distribution` |
| 6 | `__init__.py` files | Written after modules are stable |
| 7 | `Makefile` + `scripts/` paths | Updated after output dirs are consolidated |

## Splitting `limiting_distribution.py`

This is the most architecturally significant split in the restructuring. The original file contains two distinct concerns:

**Math functions (go to `qrw/analytics/limiting_distribution.py`):**
- `limit_distr_classical(corr, samples)` → pure computation
- `limit_distr_quantum(unitary, psi, samples)` → pure computation
- `limit_distr_quantum_param(theta, phi, xi, samples)` → pure computation
- `lambda_parameter(unitary, psi)` → pure computation
- `lambda_parameter_coord(theta, phi, xi)` → pure computation
- `tab_limit_classical()` → writes `.dat` files (borderline: move to `plotting/`)
- `tab_limit_quant()` → writes `.dat` files (borderline: move to `plotting/`)

**Plot functions (go to `qrw/plotting/distributions.py`):**
- `plot_distributions()` → matplotlib, writes `.png`
- `plot_parameters()` → matplotlib, writes `.png`

**Recommendation:** Move `tab_limit_*` functions to `qrw/plotting/distributions.py` alongside `plot_*`. Rationale: tab functions write output files as a side effect, which is an output-layer concern. This keeps `analytics/` as pure computation with no I/O side effects.

## Anti-Patterns

### Anti-Pattern 1: Circular Imports

**What people do:** As the package grows, `analytics` imports from `plotting` (e.g., to combine plot generation with computation in a convenience function).

**Why it's wrong:** Creates circular import chains that fail at import time. The one-direction dependency graph is the only constraint that guarantees the package stays restructuring-safe.

**Do this instead:** Only `plotting` imports from `analytics`, never the reverse. Convenience functions that combine computation + plotting belong in `plotting/`, not `analytics/`.

### Anti-Pattern 2: Duplicate Function Definitions

**What people do:** The current `plot_walks.py` defines `plot_probs` and `plot_entropies` twice (lines 68-99, then lines 101-132 identically). Python silently uses the last definition.

**Why it's wrong:** The last definition silently overrides the first; bugs in either go undetected. In a package with multiple importers, this creates undefined behavior.

**Do this instead:** During restructuring, identify which definition is canonical (they are identical in this case), keep one, delete the duplicate. Add a comment noting the original duplication was resolved.

### Anti-Pattern 3: Hardcoded Output Paths Scattered Across Modules

**What people do:** Each module writes to its own hardcoded path (`"Tabs/"`, `"Plots/"`, `"Animations/"`, `"Figures/"`) spread across `plot_walks.py`, `limiting_distribution.py`, `animation_walks.py`.

**Why it's wrong:** Moving or renaming output directories requires editing every function in every module. The Makefile also needs updating independently, creating sync failures.

**Do this instead:** Centralize path definitions in `qrw/_paths.py`. Both Python modules and the Makefile derive paths from a single source of truth.

### Anti-Pattern 4: `src/` Layout for a Companion Code Repo

**What people do:** Apply the `src/` layout because it is recommended for Python packages in 2025.

**Why it's wrong:** The `src/` layout solves a specific problem — preventing accidental import of the development copy when running tests against an installed package. This project is never installed via pip; it is cloned and run. The `src/` layout adds a mandatory `pip install -e .` step with no benefit and breaks the existing Makefile's `python3 script.py` invocation pattern.

**Do this instead:** Use a flat layout: `qrw/` package lives at the repo root. This matches how the existing `parametrization_walks.py` etc. are already used (imported by filename from the same directory), and is the pattern used by NumPy, SciPy, and Matplotlib themselves in development.

## Integration Points

### External Services

| Service | Integration Pattern | Notes |
|---------|---------------------|-------|
| gnuplot | Makefile invokes `gnuplot scripts/foo.gp`; gnuplot reads `.dat` from `output/data/`, writes `.tex`+`.pdf` to `output/figures/` | gnuplot scripts need `set output` and `using` column paths updated for new directory layout |
| LaTeX (cairolatex) | gnuplot uses `set term cairolatex pdf` to produce `.tex` files with `\input{}` of the companion `.pdf` | `plot_names.sh` renames `.pdf` → `_pdf.pdf` and patches `.tex`; shell script path arguments must be updated |

### Internal Boundaries

| Boundary | Communication | Notes |
|----------|---------------|-------|
| `core` ↔ `analytics` | Direct Python import; `analytics` imports `core`, never reverse | Enforced by convention; no runtime mechanism prevents violations |
| `analytics` ↔ `plotting` | Direct Python import; `plotting` imports `analytics`, never reverse | Same enforcement model |
| `plotting` → `output/data/` | File I/O (`io.open`, `pathlib`) | `.dat` files are the interface between Python and gnuplot |
| `output/data/` ↔ gnuplot | gnuplot `using 1:N` column references into `.dat` files | Column count and ordering in `.dat` files must not change; gnuplot scripts reference columns by number |
| gnuplot → `output/figures/` | gnuplot writes `.tex` + `.pdf` | `plot_names.sh` post-processes these; both must agree on naming convention |

## Sources

- [src layout vs flat layout — Python Packaging User Guide](https://packaging.python.org/en/latest/discussions/src-layout-vs-flat-layout/) — HIGH confidence; official PyPA documentation
- [Python Package Structure — pyOpenSci](https://www.pyopensci.org/python-package-guide/package-structure-code/python-package-structure.html) — HIGH confidence; authoritative scientific Python community guide
- [Simple packaging — Scientific Python Development Guide](https://learn.scientific-python.org/development/guides/packaging-simple/) — HIGH confidence; maintained by the Scientific Python project
- [Structuring Your Project — Hitchhiker's Guide to Python](https://docs.python-guide.org/writing/structure/) — MEDIUM confidence; widely cited, community maintained
- [Python Application Layouts — Real Python](https://realpython.com/python-application-layouts/) — MEDIUM confidence; thorough practical guide
- Direct code analysis of 10 existing Python files — HIGH confidence (observed import graph, function definitions, output paths)

---
*Architecture research for: QRW — scientific Python companion code restructuring*
*Researched: 2026-03-01*
