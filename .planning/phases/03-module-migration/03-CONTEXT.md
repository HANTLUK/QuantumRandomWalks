# Phase 3: Module Migration - Context

**Gathered:** 2026-03-02
**Status:** Ready for planning

<domain>
## Phase Boundary

Migrate all 10 root-level Python scripts into `qrw/` subpackages with absolute imports, following the dependency hierarchy (core → analytics → plotting/animation/coin). Delete originals after migration. Update Makefile to reference new module paths. No directory renames (Phase 4) and no documentation additions (Phase 5).

</domain>

<decisions>
## Implementation Decisions

### Original file handling
- **Delete** root-level `.py` files after migrating their code into `qrw/`
- Use `git mv` to preserve file history through the rename
- Update Makefile targets as each script migrates so the build stays functional throughout
- Clean break — no backward compatibility shims (per REQUIREMENTS.md out-of-scope)

### limiting_distribution.py split (MIG-05)
- **Pure math** → `qrw/analytics/limiting_distribution.py`: `limit_distr_classical`, `lambda_parameter`, `lambda_parameter_coord`, `limit_distr_quantum`, `limit_distr_quantum_param`
- **Everything with I/O or matplotlib** → `qrw/plotting/distributions.py`: `tab_limit_classical`, `tab_limit_quant`, `plot_distributions`, `plot_parameters`, `__main__`
- Tab-writing functions stay alongside their plotting module (no central export module)
- All output paths use `qrw._paths` constants (e.g., `TABS_DIR`, `PLOTS_DIR`) instead of hardcoded strings

### simulation_walks.py migration (MIG-02)
- Remove dead `matplotlib` and `FuncAnimation` imports — `simulation_walks.py` is pure simulation, animation code lives separately in `animation_walks.py`
- All simulation logic moves to `qrw/core/simulation.py` as pure computation (numpy/qiskit only)
- `__main__` block preserved for quick sanity checks via `python -m qrw.core.simulation`

### Script execution model
- Makefile remains the primary entry point for generating figures, data, and animations
- Makefile targets updated from `python plot_walks.py` to `python -m qrw.plotting.walks` (etc.)
- All `__main__` blocks preserved in migrated modules — each module stays independently runnable
- All file-writing functions use `qrw._paths` constants for output directory resolution

### Claude's Discretion
- Migration order within dependency layers (which scripts to migrate first within a wave)
- Whether to batch multiple script migrations into single plans or one-per-plan
- Import alias conventions in the new modules (e.g., keep `PW`/`SW`/`LT` aliases or use longer names)
- How to handle `parametrization_walks as PW` style imports becoming `from qrw.core.parametrization import ...`

</decisions>

<specifics>
## Specific Ideas

No specific requirements — open to standard approaches. The key constraint is that every script's output must be identical before and after migration.

</specifics>

<code_context>
## Existing Code Insights

### Reusable Assets
- `qrw/_paths.py`: `PROJECT_ROOT`, `TABS_DIR`, `FIGURES_DIR`, `PLOTS_DIR`, `ANIMATIONS_DIR` — ready for use in migrated modules
- `qrw/__init__.py`: `__version__` via `importlib.metadata` — package is installable

### Established Patterns
- Cross-module dependency chain: `parametrization_walks` → `simulation_walks` → `closed_form`/`limit_theorem`/`plot_walks`
- `limiting_distribution` depends on `parametrization_walks` only
- `plot_parameters`, `symmetry_walk`, `Quantum_Coin` are standalone (no cross-module imports)
- `animation_walks` is standalone (duplicates some simulation code internally)
- Output patterns: `.dat` files to `Tabs/`, `.png` plots to `Plots/`, `.tex`/`.pdf` figures to `Figures/`, `.gif` animations to `Animations/`

### Integration Points
- Makefile targets must be updated to `python -m qrw.submodule` syntax as each script migrates
- `_paths.py` constants replace all hardcoded `"Tabs/"`, `"Figures/"`, `"Plots/"`, `"Animations/"` strings
- `pyproject.toml` already lists all dependencies — no changes needed

</code_context>

<deferred>
## Deferred Ideas

None — discussion stayed within phase scope

</deferred>

---

*Phase: 03-module-migration*
*Context gathered: 2026-03-02*
