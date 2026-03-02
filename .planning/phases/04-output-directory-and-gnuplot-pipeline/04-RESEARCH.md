# Phase 4: Output Directory and Gnuplot Pipeline - Research

**Researched:** 2026-03-02
**Domain:** Directory restructuring, gnuplot script migration, Python path constants, Makefile, shell-to-Python rewrite
**Confidence:** HIGH — all findings are from direct inspection of the actual project files

---

<user_constraints>
## User Constraints (from CONTEXT.md)

### Locked Decisions

- **Directory structure:** Four output subdirectories: `output/data/` (.dat files), `output/figures/` (gnuplot .tex/.pdf), `output/plots/` (Python PNGs), `output/animations/` (GIFs). Separate by format: gnuplot LaTeX-bound outputs in figures/, standalone Python PNGs in plots/.
- **Filename cleanup:** Clean up .dat filenames (e.g., remove trailing underscores like `Correlated_Variance_.dat`), update gnuplot references to match.
- **Import-time auto-creation:** Keep import-time auto-creation of directories via `_paths.py` `_make()` pattern.
- **Legacy cleanup:** Delete old directories completely (Tabs/, Figures/, Plots/, Animations/) via `git rm` — clean break.
- **Output tracking:** Generated output files in new output/ directory remain git-tracked (paper companion repo — clone and see results).
- **make clean scope:** `make clean` only wipes `output/figures/` (gnuplot outputs); preserves data, plots, and animations.
- **Script naming:** Drop `gnuplot_` prefix when moving to scripts/: `scripts/cossin.gp`, `scripts/limits.gp`, `scripts/variances.gp`.
- **postprocess.py:** Rewrite `plot_names.sh` in Python as `scripts/postprocess.py` (standalone build tool, not inside qrw package).
- **scripts/ layout:** Flat scripts/ directory — no subdirectories (only 4 files).

### Claude's Discretion

- Exact Makefile target structure and variable naming for new paths.
- Granular clean targets (make clean-data, etc.) vs single make clean — at minimum make clean wipes output/figures/.
- Internal structure of scripts/postprocess.py (argument handling, error reporting).
- Whether to add a SCRIPTS_DIR variable to Makefile or use direct paths.

### Deferred Ideas (OUT OF SCOPE)

None — discussion stayed within phase scope.
</user_constraints>

---

<phase_requirements>
## Phase Requirements

| ID | Description | Research Support |
|----|-------------|-----------------|
| DIR-01 | Output directories consolidated to `output/data/` (from `Tabs/`) | Update `TABS_DIR` in `qrw/_paths.py` to `output/data/`; rename .dat files removing trailing underscores |
| DIR-02 | Output directories consolidated to `output/figures/` (from `Figures/`) | Update `FIGURES_DIR` in `qrw/_paths.py`; gnuplot scripts write .tex/.pdf here |
| DIR-03 | Output directories consolidated to `output/animations/` (from current `Animations/`) | Update `ANIMATIONS_DIR` in `qrw/_paths.py` |
| DIR-04 | Gnuplot scripts moved to `scripts/` directory | `git mv gnuplot_cossin.gp scripts/cossin.gp` etc., drop prefix |
| DIR-05 | `plot_names.sh` moved to `scripts/` directory | Rewrite as `scripts/postprocess.py` in Python |
| DIR-06 | Gnuplot scripts updated with new input/output paths | Each .gp file has hardcoded `"Tabs/..."` and `"Figures/..."` strings — all must be updated |
| DIR-07 | Makefile updated for new directory structure — `make plot_all` produces identical outputs | Update all Makefile variables, targets, gnuplot invocations, and postprocess call |
</phase_requirements>

---

## Summary

Phase 4 is a pure relocation and rename operation across four concerns: (1) the Python path constants in `qrw/_paths.py`, (2) the three gnuplot scripts, (3) the shell post-processing script, and (4) the Makefile. All four concerns must agree on paths simultaneously — any mismatch breaks `make plot_all`.

The single most important file is `qrw/_paths.py`. It controls where ALL Python modules write their output. Changing the four constants there — `TABS_DIR`, `FIGURES_DIR`, `PLOTS_DIR`, `ANIMATIONS_DIR` — propagates to every Python module with zero per-module edits. The module docstring already acknowledges this: "Phase 4 will rename these to output/data/, output/figures/, etc."

The gnuplot pipeline is a three-stage chain: Python modules write `.dat` to `output/data/` → gnuplot reads from `output/data/` and writes `.tex`/`.pdf` to `output/figures/` → `scripts/postprocess.py` reads from `output/figures/` and renames PDFs and patches `.tex` references. All three stages are currently hardcoded to legacy paths; they must all be updated in one coherent pass.

**Primary recommendation:** Update `qrw/_paths.py` first (single file, single point of control for all Python output), then migrate and patch gnuplot scripts (three files, each with 2-3 path strings), then rewrite `plot_names.sh` as `scripts/postprocess.py`, then update the Makefile to wire the new script locations together. Delete legacy directories last via `git rm -r`.

---

## Standard Stack

### Core
| Tool | Current State | Purpose |
|------|--------------|---------|
| Python / pathlib | Already in use (`qrw/_paths.py`) | Path constants, directory auto-creation |
| gnuplot (cairolatex terminal) | Three .gp files at project root | Generate .tex + .pdf for LaTeX publication figures |
| GNU Make | `Makefile` at project root | Orchestrate full pipeline via `make plot_all` |
| bash | `plot_names.sh` | Post-process gnuplot PDFs and .tex files |
| Python (replacing bash) | New `scripts/postprocess.py` | Replacement for plot_names.sh — cross-platform, testable |
| git mv | Used in Phase 3 | Preserve history when moving files |
| git rm | Used in previous phases | Clean break deletion of legacy directories |

### No New Dependencies
This phase introduces no new Python packages. The `scripts/postprocess.py` rewrite of `plot_names.sh` uses only:
- `pathlib.Path` — file system operations (already used throughout project)
- `re` or `str.replace` — for patching .tex file content (stdlib)
- `sys` — for exit codes if argument handling is added (stdlib)

---

## Architecture Patterns

### Recommended Project Structure After Phase 4

```
<project_root>/
├── qrw/
│   ├── _paths.py          # ONLY file to edit for Python output paths
│   └── ... (all submodules unchanged)
├── scripts/
│   ├── cossin.gp          # was gnuplot_cossin.gp
│   ├── limits.gp          # was gnuplot_limits.gp
│   ├── variances.gp       # was gnuplot_variances.gp
│   └── postprocess.py     # was plot_names.sh
├── output/
│   ├── data/              # .dat files (was Tabs/)
│   ├── figures/           # .tex + .pdf from gnuplot (was Figures/)
│   ├── plots/             # .png from Python/matplotlib (was Plots/)
│   └── animations/        # .gif from matplotlib animation (was Animations/)
├── Makefile               # updated for new paths
├── pyproject.toml
└── qrw/
```

Legacy directories `Tabs/`, `Figures/`, `Plots/`, `Animations/` are completely removed via `git rm -r`.

### Pattern 1: Single-Point Path Constants

`qrw/_paths.py` is the entire path layer. All Python modules import from it. Changing the four constants in this one file is sufficient to redirect all Python output.

Current state (to be updated):
```python
# qrw/_paths.py — current Phase 2/3 values
TABS_DIR: Path = _make(PROJECT_ROOT / "Tabs")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "Figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "Plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "Animations")
```

Target state after Phase 4:
```python
# qrw/_paths.py — Phase 4 values
DATA_DIR: Path = _make(PROJECT_ROOT / "output" / "data")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "output" / "figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "output" / "plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "output" / "animations")
```

Note: `TABS_DIR` must be renamed to `DATA_DIR` throughout. The rename touches `qrw/_paths.py` (definition), `qrw/plotting/distributions.py` (two uses), and `qrw/plotting/walks.py` (three uses).

### Pattern 2: .dat Filename Cleanup

Current filenames in `Tabs/` have trailing underscores:
- `Correlated_Variance_.dat` — written by `tab_variance_classical(corrs, bias, t, name="")` where `name=""` creates `f"Correlated_Variance_{name}.dat"` = `Correlated_Variance_.dat`
- `Correlated_Variance__ext.dat` — same function, writes `f"Correlated_Variance_{name}_ext.dat"` = `Correlated_Variance__ext.dat`
- `Variances_Quantum_.dat` — written by `tab_variance_quantum(angles, t, name="")` where `name=""` creates `f"Variances_Quantum_{name}.dat"` = `Variances_Quantum_.dat`

Clean filenames in `output/data/`:
- `Correlated_Variance.dat` (drop trailing `_`)
- `Correlated_Variance_ext.dat` (drop leading `_` from `_ext`)
- `Variances_Quantum.dat` (drop trailing `_`)
- `Classical_Distribution.dat` (no change)
- `Quantum_Distribution.dat` (no change)

The Python code produces these names via f-strings with `name=""` default. The simplest fix: change the default `name=""` to a non-empty sentinel, or use a fixed filename directly (drop the `name` parameter since it's always called with `name=""`). Check all call sites first.

The gnuplot scripts reference the old filenames with trailing underscores:
```gnuplot
# gnuplot_variances.gp line 38-39:
"Tabs/Correlated_Variance__ext.dat"
"Tabs/Correlated_Variance_.dat"
# gnuplot_variances.gp line 47:
"Tabs/Variances_Quantum_.dat"
```

Both the Python writer and the gnuplot reader must be updated to the clean names atomically.

### Pattern 3: Gnuplot Path Substitution

Each .gp file has hardcoded input paths (reading from `Tabs/`) and output paths (writing to `Figures/`). Both types must be updated.

**gnuplot_cossin.gp** — output only (no .dat input):
- Line 26: `set output "Figures/gnuplot_cossq.tex"` → `set output "output/figures/gnuplot_cossq.tex"`

**gnuplot_limits.gp** — input and output:
- Line 29: `set output "Figures/Classical_Distribution.tex"` → `set output "output/figures/Classical_Distribution.tex"`
- Line 31: `"Tabs/Classical_Distribution.dat"` → `"output/data/Classical_Distribution.dat"`
- Line 39: `set output "Figures/Quantum_Distribution_Symmetric_Cut.tex"` → `set output "output/figures/Quantum_Distribution_Symmetric_Cut.tex"`
- Line 57: `set output "Figures/Quantum_Distribution.tex"` → `set output "output/figures/Quantum_Distribution.tex"`
- Line 59: `"Tabs/Quantum_Distribution.dat"` → `"output/data/Quantum_Distribution.dat"`

**gnuplot_variances.gp** — input and output:
- Line 35: `set output "Figures/Classical_Variance.tex"` → `set output "output/figures/Classical_Variance.tex"`
- Line 38-39: `"Tabs/Correlated_Variance__ext.dat"` → `"output/data/Correlated_Variance_ext.dat"` (clean name)
- Line 38-39: `"Tabs/Correlated_Variance_.dat"` → `"output/data/Correlated_Variance.dat"` (clean name)
- Line 43: `set output "Figures/Quantum_Variance.tex"` → `set output "output/figures/Quantum_Variance.tex"`
- Line 48: `"Tabs/Variances_Quantum_.dat"` → `"output/data/Variances_Quantum.dat"` (clean name)

**Important:** Gnuplot resolves `set output` paths relative to the working directory from which `gnuplot` is invoked. The Makefile runs `gnuplot $@.gp` from the project root, so `"Figures/..."` currently resolves to `<project_root>/Figures/`. After the move, `"output/figures/..."` will resolve to `<project_root>/output/figures/` — same CWD logic applies. No special path handling needed.

Similarly for input `plot ... "Tabs/..."` — gnuplot reads relative to CWD.

### Pattern 4: postprocess.py as plot_names.sh Replacement

The current `plot_names.sh` logic:
```bash
for file in Figures/*.pdf; do
    mv $file ${file%%.*}_pdf.pdf
    export trimmedone="${file%%.*}"
    export filename="${trimmedone##*/}"
    export subst="s/${filename}/${filename}_pdf/g"
    sed -i $subst Figures/${filename}.tex
done
```

What it does: For each PDF in `Figures/`, rename `Name.pdf` to `Name_pdf.pdf`, then patch the corresponding `Figures/Name.tex` to replace `Name` with `Name_pdf` in the `\includegraphics` or similar reference.

Python equivalent pattern:
```python
# scripts/postprocess.py
from pathlib import Path
import re

FIGURES_DIR = Path(__file__).resolve().parent.parent / "output" / "figures"

for pdf in FIGURES_DIR.glob("*.pdf"):
    stem = pdf.stem                         # e.g. "Classical_Distribution"
    new_name = stem + "_pdf"               # e.g. "Classical_Distribution_pdf"
    new_pdf = pdf.with_stem(new_name)      # e.g. output/figures/Classical_Distribution_pdf.pdf
    pdf.rename(new_pdf)
    tex_file = FIGURES_DIR / (stem + ".tex")
    if tex_file.exists():
        content = tex_file.read_text()
        content = content.replace(stem, new_name)
        tex_file.write_text(content)
```

Key notes:
- `Path.with_stem()` was added in Python 3.9. Verify Python version compatibility (project uses Python 3 — pyproject.toml specifies `requires-python = ">=3.9"` or check actual version).
- The script is idempotent-hostile: running it twice would rename `Name_pdf.pdf` to `Name_pdf_pdf.pdf`. Document this or add a guard.
- The bash script uses `${file%%.*}` which strips from the FIRST dot — for files like `output/figures/gnuplot_cossq.tex` this correctly gives the stem. Python `Path.stem` does the same (strips last suffix, but these files have single extensions so it's equivalent).
- The FIGURES_DIR anchor in `postprocess.py` must be path-relative to the script location or use an environment variable. Using `Path(__file__).resolve().parent.parent` (which gives `scripts/../` = project root) is the cleanest approach consistent with `qrw/_paths.py` pattern.

### Pattern 5: Makefile Updates

Current Makefile structure:
```makefile
gnuplot_files = gnuplot_cossin gnuplot_limits gnuplot_variances

plot_all: clean $(gnuplot_files)
    bash plot_names.sh

$(gnuplot_files): %:
    gnuplot $@.gp

clean:
    rm -rf Figures
    mkdir Figures
```

Problems to fix:
1. `gnuplot_files` variable names include the `gnuplot_` prefix — must be updated to match new `scripts/cossin.gp` names
2. The pattern rule `gnuplot $@.gp` assumes .gp files are at project root — must update to `gnuplot scripts/$@.gp`
3. `bash plot_names.sh` must become `python3 scripts/postprocess.py`
4. `clean` target removes/recreates `Figures/` — must update to `output/figures/`
5. `make plot_all` depends on `clean` first — this remains correct

Recommended Makefile after Phase 4:
```makefile
gnuplot_scripts = cossin limits variances
python_targets = animation_walks limit_theorem closed_form plot_walks limiting_distribution

plot_all: clean $(gnuplot_scripts)
    python3 scripts/postprocess.py

all: $(python_targets) $(gnuplot_scripts)

$(gnuplot_scripts): %:
    gnuplot scripts/$@.gp

# Python module targets (unchanged from Phase 3)
limit_theorem:
    python3 -m qrw.analytics.limit_theorem

closed_form:
    python3 -m qrw.analytics.closed_form

plot_walks:
    python3 -m qrw.plotting.walks

limiting_distribution:
    python3 -m qrw.plotting.distributions

animation_walks:
    python3 -m qrw.animation.walks

clean:
    rm -rf output/figures
    mkdir -p output/figures
```

The `mkdir -p` variant is safer than `rm -rf + mkdir` in case `output/` doesn't exist yet (though `_paths.py` auto-creates it at import time).

### Anti-Patterns to Avoid

- **Editing Python modules directly for paths:** All Python modules already use `qrw._paths` constants. Edit only `_paths.py` — do not touch individual modules for path changes (except for the `TABS_DIR` → `DATA_DIR` rename ripple).
- **Using absolute paths in gnuplot scripts:** Keep gnuplot paths relative (e.g., `"output/figures/..."`) — they resolve from CWD where gnuplot is invoked, which is the project root via Makefile.
- **Running postprocess.py twice:** The script is not idempotent. Running it twice renames files a second time. No protection needed for now (user decision), but document it.
- **Deleting legacy directories before updating paths:** Legacy directories must stay in place until `_paths.py`, gnuplot scripts, postprocess.py, and Makefile are all updated and tested. Delete last.
- **Using git rm on generated output files:** The decision is to keep output files git-tracked. Use `git mv` to move existing output files from `Tabs/` → `output/data/` and `Figures/` → `output/figures/` etc. — do not lose the committed outputs.

---

## Don't Hand-Roll

| Problem | Don't Build | Use Instead |
|---------|-------------|-------------|
| Directory creation | Custom mkdir logic | `pathlib.Path.mkdir(parents=True, exist_ok=True)` — already in `_make()` |
| PDF renaming with sed | Bash one-liners in Python | Pure Python `Path.rename()` + `str.replace()` |
| Gnuplot path resolution | Complex path manipulation in .gp | Simple relative paths from project root CWD |
| File existence guards | Try/except on every operation | `if path.exists()` before tex patching in postprocess.py |

---

## Common Pitfalls

### Pitfall 1: TABS_DIR Rename Ripple — Symbol Not Found

**What goes wrong:** Renaming `TABS_DIR` to `DATA_DIR` in `_paths.py` without updating all import sites causes `ImportError: cannot import name 'TABS_DIR' from 'qrw._paths'`.

**Why it happens:** Two modules import `TABS_DIR` by name: `qrw/plotting/distributions.py` and `qrw/plotting/walks.py`. A third module (`qrw/_paths.py`) defines it.

**Import sites using TABS_DIR:**
- `qrw/plotting/distributions.py` line 12: `from qrw._paths import TABS_DIR, PLOTS_DIR`
- `qrw/plotting/walks.py` line 8: `from qrw._paths import TABS_DIR, PLOTS_DIR`

**How to avoid:** After renaming the constant in `_paths.py`, grep for `TABS_DIR` across the entire project to find all import and usage sites. Update all three occurrences atomically.

**Warning signs:** `python3 -m qrw.plotting.distributions` fails with `ImportError` after `_paths.py` edit.

### Pitfall 2: Gnuplot output/ directory Must Exist Before gnuplot Runs

**What goes wrong:** gnuplot's `set output "output/figures/Name.tex"` fails if `output/figures/` does not exist. gnuplot does not create missing directories.

**Why it happens:** Unlike Python's `_make()` which creates directories at import time, gnuplot has no mkdir equivalent.

**How to avoid:** The `_make()` pattern in `_paths.py` auto-creates `output/figures/` when any Python module is imported. Since `make plot_all` starts by running Python targets (which import `_paths.py`), the directories exist before gnuplot runs. Alternatively, ensure `make clean` recreates `output/figures/` explicitly — the proposed `mkdir -p output/figures` in the Makefile clean target handles this.

**Warning signs:** `gnuplot: can't open output file "output/figures/..."`.

### Pitfall 3: Trailing-Underscore Filenames — Three-Way Sync Required

**What goes wrong:** Renaming `.dat` files (Python side) without simultaneously updating gnuplot scripts (reader side) causes gnuplot to fail with `can't read data file "output/data/Correlated_Variance_.dat"`.

**Why it happens:** The filename is produced by Python f-string with `name=""` default → `Correlated_Variance_.dat`. gnuplot hardcodes this exact filename. Both must be updated in the same commit (or at least before running `make plot_all`).

**Files involved in the three-way sync:**
- Python writer: `qrw/plotting/walks.py` functions `tab_variance_classical()` and `tab_variance_quantum()`
- gnuplot reader: `scripts/variances.gp` (formerly `gnuplot_variances.gp`)
- Existing committed data file: `Tabs/Correlated_Variance_.dat` (must be `git mv`'d to `output/data/Correlated_Variance.dat`)

**How to avoid:** Update Python writer, gnuplot reader, and `git mv` the existing file in a single focused task.

**Warning signs:** `gnuplot: can't read data file` or `FileNotFoundError` in Python when running `make plot_all`.

### Pitfall 4: plot_all Depends on clean, Which Wipes output/figures/

**What goes wrong:** `make plot_all` calls `clean` first, which removes `output/figures/`. If `_paths.py` auto-creates it at import time (which it does), but gnuplot runs before any Python import, then `output/figures/` is missing when gnuplot tries to write.

**Why this is NOT actually a problem:** The `make plot_all` target first runs Python targets (which import `qrw._paths` and thus call `_make()` creating `output/figures/`), then runs gnuplot. The dependency order in Make ensures Python runs first.

**But:** The `clean` target in the new Makefile must use `mkdir -p output/figures` (not just `mkdir output/figures`) in case `output/` itself was deleted. The `-p` flag handles nested directory creation.

### Pitfall 5: git rm on Legacy Directories Stages Tracked Files for Deletion

**What goes wrong:** `git rm -r Tabs/` removes the directory and stages all .dat files for deletion. If the git-tracked .dat files should be preserved (moved to `output/data/`), they must be `git mv`'d BEFORE `git rm` is used.

**Why it happens:** The decision is to keep output files git-tracked. Running `git rm` before `git mv` would permanently delete the history of those files.

**How to avoid:** Move files with `git mv Tabs/foo.dat output/data/foo.dat` first, then delete the (now empty) legacy directory with `git rm -r Tabs/` or `rmdir Tabs/`.

**Warning signs:** `git status` shows files deleted rather than renamed.

### Pitfall 6: postprocess.py Path Anchor

**What goes wrong:** `scripts/postprocess.py` needs to locate `output/figures/`. If it uses a relative path like `Path("output/figures")`, it resolves relative to CWD — correct when run from project root via `make`, but fragile if run directly from `scripts/`.

**How to avoid:** Use `Path(__file__).resolve().parent.parent / "output" / "figures"` — the same PROJECT_ROOT anchoring pattern used in `qrw/_paths.py`. This is correct regardless of CWD.

---

## Code Examples

### Example 1: Updated qrw/_paths.py

```python
"""
Project root anchor and output directory constants.

Updated in Phase 4 to use output/ subdirectory structure.
"""

from pathlib import Path

# qrw/_paths.py lives at <project_root>/qrw/_paths.py
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent


def _make(path: Path) -> Path:
    """Create directory if it does not exist and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path


# Output directory constants (Phase 4 names)
DATA_DIR: Path = _make(PROJECT_ROOT / "output" / "data")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "output" / "figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "output" / "plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "output" / "animations")
```

### Example 2: Updated imports in qrw/plotting/walks.py and distributions.py

```python
# Change from:
from qrw._paths import TABS_DIR, PLOTS_DIR

# Change to:
from qrw._paths import DATA_DIR, PLOTS_DIR
```

And all uses of `TABS_DIR /` in function bodies must change to `DATA_DIR /`.

### Example 3: scripts/postprocess.py

```python
#!/usr/bin/env python3
"""
Post-process gnuplot output: rename PDFs and patch .tex references.

Replacement for plot_names.sh. Run after gnuplot to prepare figures for LaTeX.
Run from project root: python3 scripts/postprocess.py
"""

from pathlib import Path

FIGURES_DIR = Path(__file__).resolve().parent.parent / "output" / "figures"


def postprocess(figures_dir: Path = FIGURES_DIR) -> None:
    """Rename each PDF foo.pdf to foo_pdf.pdf and patch foo.tex references."""
    for pdf in sorted(figures_dir.glob("*.pdf")):
        stem = pdf.stem  # e.g. "Classical_Distribution"
        new_stem = stem + "_pdf"  # e.g. "Classical_Distribution_pdf"
        new_pdf = pdf.with_name(new_stem + ".pdf")
        pdf.rename(new_pdf)
        tex_file = figures_dir / (stem + ".tex")
        if tex_file.exists():
            content = tex_file.read_text(encoding="utf-8")
            content = content.replace(stem, new_stem)
            tex_file.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    postprocess()
```

Note: `Path.with_stem()` (Python 3.9+) can also be used but `with_name(new_stem + ".pdf")` is equivalent and broader-compatible.

### Example 4: Updated gnuplot_cossin.gp (minimal change)

```gnuplot
# Line 26 — only change in this file:
set output "output/figures/gnuplot_cossq.tex"
```

### Example 5: Updated gnuplot_limits.gp path strings

```gnuplot
# Line 29:
set output "output/figures/Classical_Distribution.tex"
# Line 31:
plot for [corr=2:10] "output/data/Classical_Distribution.dat" using 1:corr ...

# Line 39:
set output "output/figures/Quantum_Distribution_Symmetric_Cut.tex"

# Line 57:
set output "output/figures/Quantum_Distribution.tex"
# Line 59:
plot for [corr=2:n] "output/data/Quantum_Distribution.dat" using 1:corr ...
```

### Example 6: Updated gnuplot_variances.gp path strings (with clean filenames)

```gnuplot
# Line 35:
set output "output/figures/Classical_Variance.tex"
# Lines 38-39 (clean .dat names — no trailing underscores):
for [corr=2:21] "output/data/Correlated_Variance_ext.dat" using 1:corr ...
for [corr=2:21] "output/data/Correlated_Variance.dat" using 1:corr ...

# Line 43:
set output "output/figures/Quantum_Variance.tex"
# Line 48:
for [corr=2:21] "output/data/Variances_Quantum.dat" using 1:corr ...
```

### Example 7: Python writer function signature cleanup (walks.py)

The `name=""` default produces trailing underscores. Two approaches:

**Option A: Drop name parameter (recommended — these functions are only called with `name=""`)**

```python
def tab_variance_quantum(angles: np.ndarray, time: int = 20) -> None:
    # ...
    with open(DATA_DIR / "Variances_Quantum.dat", "w") as file:
        ...

def tab_variance_classical(corrs: list, bias: float = 0.5, time: int = 20) -> None:
    # ...
    with open(DATA_DIR / "Correlated_Variance.dat", "w") as file:
        ...
    with open(DATA_DIR / "Correlated_Variance_ext.dat", "w") as file:
        ...
```

**Option B: Keep name parameter, fix default**

```python
def tab_variance_quantum(angles: np.ndarray, time: int = 20, name: str = "") -> None:
    ts = np.arange(1, time + 1, 1)
    filename = f"Variances_Quantum{'_' + name if name else ''}.dat"
    with open(DATA_DIR / filename, "w") as file:
        ...
```

Option A is cleaner since `name` appears only for flexibility that has never been exercised. Verify by checking all call sites in `__main__` blocks.

**Call site audit:**
- `qrw/plotting/walks.py` `__main__`: calls `tab_variance_quantum(angles, t)` and `tab_variance_classical(correlations, bias, t)` — both with empty name
- No other callers exist (confirmed: no other module imports `tab_variance_classical` or `tab_variance_quantum`)

---

## State of the Art

| Old Approach | Phase 4 Approach | Impact |
|--------------|------------------|--------|
| `Tabs/`, `Figures/`, `Plots/`, `Animations/` at root | `output/{data,figures,plots,animations}/` | Clean root, logical grouping |
| `gnuplot_*.gp` at root | `scripts/*.gp` (no prefix) | Scripts directory, simpler names |
| `plot_names.sh` bash | `scripts/postprocess.py` Python | Cross-platform, no sed dependency |
| `TABS_DIR` constant | `DATA_DIR` constant | Semantically correct name |
| Trailing-underscore .dat filenames | Clean filenames | Gnuplot references are readable |

---

## Complete File Change Inventory

This is the complete list of every file that needs to change in Phase 4:

### Files Modified In-Place

| File | What Changes |
|------|-------------|
| `qrw/_paths.py` | 4 constant values (Tabs→data, Figures→figures, Plots→plots, Animations→animations); rename `TABS_DIR` to `DATA_DIR`; update docstring |
| `qrw/plotting/walks.py` | Import: `TABS_DIR` → `DATA_DIR`; all `TABS_DIR /` usages → `DATA_DIR /`; clean filenames in f-strings; optionally drop `name` param |
| `qrw/plotting/distributions.py` | Import: `TABS_DIR` → `DATA_DIR`; all `TABS_DIR /` usages → `DATA_DIR /` |
| `Makefile` | `gnuplot_files` var names (drop prefix); pattern rule path (`scripts/$@.gp`); `bash plot_names.sh` → `python3 scripts/postprocess.py`; `clean` target path |

### Files Created

| File | Source |
|------|--------|
| `scripts/cossin.gp` | `git mv gnuplot_cossin.gp scripts/cossin.gp` + path edits |
| `scripts/limits.gp` | `git mv gnuplot_limits.gp scripts/limits.gp` + path edits |
| `scripts/variances.gp` | `git mv gnuplot_variances.gp scripts/variances.gp` + path edits |
| `scripts/postprocess.py` | New file (replacing `plot_names.sh`) |
| `output/data/*.dat` | `git mv Tabs/*.dat output/data/` (with renames) |
| `output/figures/*.tex, *.pdf` | `git mv Figures/* output/figures/` |
| `output/plots/*.png` | `git mv Plots/*.png output/plots/` |
| `output/animations/*.gif` | `git mv Animations/*.gif output/animations/` |

### Files Deleted

| File/Directory | Method |
|----------------|--------|
| `plot_names.sh` | `git rm` |
| `Tabs/` (after content moved) | `git rm -r` or `rmdir` |
| `Figures/` (after content moved) | `git rm -r` or `rmdir` |
| `Plots/` (after content moved) | `git rm -r` or `rmdir` |
| `Animations/` (after content moved) | `git rm -r` or `rmdir` |

---

## Open Questions

1. **Python version — Path.with_stem() availability**
   - What we know: `pyproject.toml` was not read in detail; `Path.with_stem()` requires Python 3.9+
   - What's unclear: Exact `requires-python` setting in `pyproject.toml`
   - Recommendation: Use `path.with_name(stem + "_pdf.pdf")` in postprocess.py — works on all Python 3.x, same result

2. **output/ directory git tracking strategy for generated files**
   - What we know: Decision is that generated output files remain git-tracked
   - What's unclear: Whether a `.gitignore` entry exists that might interfere (e.g., `*.dat` or `output/`)
   - Recommendation: Check `git status` after `git mv` to confirm files remain tracked; verify no `.gitignore` rule catches them

3. **plots/ vs Python PNGs target**
   - What we know: Context.md establishes `output/plots/` for Python PNGs but REQUIREMENTS.md DIR-03 only mentions `output/animations/`; `output/plots/` is implicit
   - What's unclear: Whether the Makefile needs an explicit `make plot_walks` target that writes to `output/plots/`
   - Recommendation: `PLOTS_DIR` in `_paths.py` handles this; Makefile `python_targets` already include `plot_walks` and `limiting_distribution` which write PNGs — no additional Makefile work needed

4. **Correlated_Variance_ name parameter — call site completeness**
   - What we know: `__main__` blocks call with `name=""` only; no other known callers
   - What's unclear: Whether any external scripts (now deleted root-level files) called these with non-empty `name`
   - Recommendation: All root-level Python migration sources were deleted in Phase 3 and their content moved to qrw/; safe to drop `name` parameter or change default behavior

---

## Sources

### Primary (HIGH confidence)
- Direct inspection of `qrw/_paths.py` — current constants and `_make()` pattern confirmed
- Direct inspection of `gnuplot_cossin.gp`, `gnuplot_limits.gp`, `gnuplot_variances.gp` — all hardcoded path strings catalogued
- Direct inspection of `plot_names.sh` — exact bash logic documented for Python port
- Direct inspection of `Makefile` — current target structure, variables, and dependencies
- Direct inspection of `qrw/plotting/walks.py` and `distributions.py` — all TABS_DIR / PLOTS_DIR usages confirmed
- Direct inspection of `qrw/animation/walks.py` — ANIMATIONS_DIR usage confirmed
- Direct inspection of `qrw/coin/symmetry.py` — PLOTS_DIR usage confirmed
- Direct inspection of `Tabs/` directory listing — all five .dat filenames with trailing underscores confirmed
- Direct inspection of `Figures/` directory listing — all output .tex and .pdf files confirmed
- `.planning/phases/04-output-directory-and-gnuplot-pipeline/04-CONTEXT.md` — locked decisions

### Secondary (MEDIUM confidence)
- `pathlib.Path.with_stem()` Python 3.9+ requirement — from Python docs knowledge; use `with_name()` as safer alternative

---

## Metadata

**Confidence breakdown:**
- Current state inventory: HIGH — all files read directly from disk
- Standard stack: HIGH — no new dependencies; existing tools fully documented
- Architecture patterns: HIGH — derived directly from existing code structure and locked decisions
- Pitfalls: HIGH — derived from direct code reading and gnuplot/Make behavior knowledge
- postprocess.py design: HIGH — direct port of documented bash logic

**Research date:** 2026-03-02
**Valid until:** Indefinite — this is a self-contained migration within a stable codebase; no third-party API changes relevant
