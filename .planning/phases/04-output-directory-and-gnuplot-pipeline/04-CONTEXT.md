# Phase 4: Output Directory and Gnuplot Pipeline - Context

**Gathered:** 2026-03-02
**Status:** Ready for planning

<domain>
## Phase Boundary

Consolidate all output directories into an `output/` tree, move gnuplot scripts and `plot_names.sh` into `scripts/`, and update all paths so `make plot_all` produces identical outputs in the new locations. Delete legacy directories completely.

</domain>

<decisions>
## Implementation Decisions

### Directory structure
- Four output subdirectories: `output/data/` (.dat files), `output/figures/` (gnuplot .tex/.pdf), `output/plots/` (Python PNGs), `output/animations/` (GIFs)
- Separate by format: gnuplot LaTeX-bound outputs in figures/, standalone Python PNGs in plots/
- Clean up .dat filenames (e.g., remove trailing underscores like `Correlated_Variance_.dat`), update gnuplot references to match
- Keep import-time auto-creation of directories via `_paths.py` `_make()` pattern

### Legacy cleanup
- Delete old directories completely (Tabs/, Figures/, Plots/, Animations/) via `git rm` — clean break
- Generated output files in new output/ directory remain git-tracked (paper companion repo — clone and see results)
- `make clean` only wipes `output/figures/` (gnuplot outputs), preserves data, plots, and animations

### Script organization
- Drop `gnuplot_` prefix when moving to scripts/: `scripts/cossin.gp`, `scripts/limits.gp`, `scripts/variances.gp`
- Rewrite `plot_names.sh` in Python as `scripts/postprocess.py` (standalone build tool, not inside qrw package)
- Flat scripts/ directory — no subdirectories (only 4 files)

### Claude's Discretion
- Exact Makefile target structure and variable naming for new paths
- Granular clean targets (make clean-data, etc.) vs single make clean — at minimum make clean wipes output/figures/
- Internal structure of scripts/postprocess.py (argument handling, error reporting)
- Whether to add a SCRIPTS_DIR variable to Makefile or use direct paths

</decisions>

<specifics>
## Specific Ideas

- The `qrw/_paths.py` module was designed for this phase — update the four path constants (TABS_DIR, FIGURES_DIR, PLOTS_DIR, ANIMATIONS_DIR) to point to output/ subdirectories
- Gnuplot scripts have hardcoded `"Tabs/..."` and `"Figures/..."` paths that need updating to `output/data/` and `output/figures/`
- plot_names.sh logic (rename PDFs, patch .tex references) must be preserved exactly in the Python rewrite

</specifics>

<code_context>
## Existing Code Insights

### Reusable Assets
- `qrw/_paths.py`: Already has `TABS_DIR`, `FIGURES_DIR`, `PLOTS_DIR`, `ANIMATIONS_DIR` constants with `_make()` auto-creation — only values need updating
- All Python modules already use `_paths` constants — no per-module path changes needed after `_paths.py` update

### Established Patterns
- `_make(PROJECT_ROOT / "dirname")` pattern for directory constants — extend to `output/` subdirectories
- `git mv` for file moves (preserves history) — use for gnuplot scripts
- Makefile explicit targets with `python3 -m qrw.X.Y` — extend for gnuplot and postprocess calls

### Integration Points
- `qrw/_paths.py` is the single point of change for all Python output paths
- Gnuplot scripts read `.dat` from data dir and write `.tex`/`.pdf` to figures dir — both paths must be updated in each .gp file
- `plot_names.sh` (becoming `scripts/postprocess.py`) reads from figures dir — must match gnuplot output location
- Makefile `plot_all` target chains: Python → gnuplot → postprocess — all three must agree on paths

</code_context>

<deferred>
## Deferred Ideas

None — discussion stayed within phase scope

</deferred>

---

*Phase: 04-output-directory-and-gnuplot-pipeline*
*Context gathered: 2026-03-02*
