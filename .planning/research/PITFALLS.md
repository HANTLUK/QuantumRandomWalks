# Pitfalls Research

**Domain:** Scientific Python package restructuring — research companion code (quantum random walks)
**Researched:** 2026-03-01
**Confidence:** HIGH (code directly inspected; findings grounded in direct codebase analysis and verified against official sources)

---

## Critical Pitfalls

### Pitfall 1: Hardcoded Output Paths Break on Working-Directory Change

**What goes wrong:**
Every Python file currently writes outputs relative to the current working directory — `Plots/`, `Tabs/`, `Animations/`, `Figures/`. For example, `plot_walks.py` calls `plt.savefig("Plots/Walk_Variance.png")` and `limiting_distribution.py` writes to `"Tabs/Classical_Distribution.dat"`. After moving these files into `qrw/` submodules, importing and calling them from a script in a different directory will silently write to the wrong location or raise a `FileNotFoundError` when the target directory does not exist.

**Why it happens:**
Scripts designed to be run directly from the project root always resolve paths relative to `os.getcwd()`, which equals the project root when run with `python script.py`. When the same function is imported from inside a package and called from a different script, `os.getcwd()` is still the caller's working directory — not the package source directory. This is a systemic assumption baked into all 10 Python files.

**How to avoid:**
Establish a single canonical output root, passed as a configuration value or computed via `pathlib.Path`. The safest approach for a companion code repo (not installed as a library) is to define a `config.py` or `paths.py` module inside `qrw/` that resolves the project root once using `Path(__file__).resolve().parent.parent`, then builds all output paths from that anchor. All output-writing functions should accept an explicit `output_dir` argument with the computed default. Never rely on `os.getcwd()` in library code.

**Warning signs:**
- Any call to `open("Tabs/...")`, `plt.savefig("Plots/...")`, or `ani.save("Animations/...")` with a bare relative path string
- Functions that write files but have no parameter controlling where output goes
- A `FileNotFoundError` on the target directory when calling a function from a new entry point

**Phase to address:**
Package skeleton creation phase — establish path constants before touching any module logic. Every subsequent module refactoring depends on this being solved first.

---

### Pitfall 2: Duplicate Function Definitions Are Silently Dropped

**What goes wrong:**
`plot_walks.py` currently defines `plot_probs` twice (lines 68–81 and lines 101–114) and `plot_entropies` twice (lines 83–99 and lines 116–132). Python silently overwrites the first definition with the second at module load time. During restructuring, if the developer naively moves the file's contents into a package module without noticing the duplicates, the moved module will have the same silent behaviour — the first version simply disappears. If the two versions differ in logic (even subtly), incorrect output will result with no error.

**Why it happens:**
Python does not raise an error for duplicate function names; the last definition wins. Both duplicate pairs in `plot_walks.py` appear textually identical, suggesting a copy-paste editing artifact. However, identity cannot be assumed without line-by-line comparison. The restructuring process is the right moment to audit this — but it is easy to forget because the code currently "works".

**How to avoid:**
Before touching any file during restructuring, run `pylint --disable=all --enable=function-redefined *.py` or use `flake8` with the `--select=F811` flag. Confirm that the two copies of each function are truly identical. Then keep exactly one canonical definition in the appropriate submodule. If they differ, determine which version produces correct figures by comparing against the paper.

**Warning signs:**
- `flake8` or `pylint` warnings about `F811 redefinition of unused name`
- Two functions with the same name in the same file
- Outputs that differ between "run the old script" and "call the new module function" for the same parameters

**Phase to address:**
Pre-restructuring audit phase (before any file is split into submodules).

---

### Pitfall 3: Circular Imports Introduced by the Dependency Chain

**What goes wrong:**
The existing module dependency chain is: `parametrization_walks` → `simulation_walks` → `closed_form` / `limit_theorem` / `limiting_distribution` → `plot_walks` / `animation_walks`. When packaging into submodules (e.g., `qrw.core`, `qrw.simulation`, `qrw.plotting`), if `qrw/__init__.py` imports from multiple submodules that also import each other through the package's own namespace (i.e., `from qrw.simulation import ...` inside a module that is itself imported by `qrw/__init__.py`), Python will fail with `ImportError: cannot import name X` or return a partially-initialised module.

**Why it happens:**
When you move flat scripts into a package and add convenience re-exports in `__init__.py`, each submodule import triggers `__init__.py` to run again (partially), before earlier imports have finished. The current code uses direct module imports (`import parametrization_walks as PW`) that work fine as flat scripts but become circular if `__init__.py` tries to eagerly import everything.

**How to avoid:**
Keep `qrw/__init__.py` minimal — do not eagerly re-export all submodule functions at the package level. Users of the package import from the specific submodule (`from qrw.simulation import simulation_walk`), not from the top-level package namespace. Submodules import each other using absolute package paths (`from qrw.core import parametrization`) not relative star imports. Verify the dependency graph matches the existing linear chain before packaging.

**Warning signs:**
- `ImportError: cannot import name 'X' from partially initialized module 'qrw'`
- `AttributeError` on a module that exists but only partially loaded
- Tests that pass when run individually but fail when run together

**Phase to address:**
Package skeleton creation phase — the `__init__.py` policy must be decided before any submodule is written.

---

### Pitfall 4: Qiskit API Instability Breaks the Package at Install Time

**What goes wrong:**
The codebase imports `from qiskit import quantum_info as qi` and uses `qi.random_unitary(2).data`. Qiskit has had major breaking changes in its API across versions (0.x metapackage → 1.0 focused release → 2.0). The `quantum_info` module's import path and the `.data` attribute on `Operator` objects changed between major versions. If a user installs a different Qiskit version than the one used during development, the code will fail with an `ImportError` or `AttributeError` at runtime.

**Why it happens:**
Qiskit 1.0 dropped the metapackage structure and split out several subpackages. Qiskit 2.0 removed additional modules (e.g., `qiskit.pulse` entirely). The `quantum_info` module survived to 2.0, but version pinning is not documented anywhere in the current project. A user cloning the repo and running `pip install qiskit` will get whatever the current major version is.

**How to avoid:**
Pin the Qiskit version in `requirements.txt` or `pyproject.toml` to the exact minor version known to work. At minimum, specify `qiskit>=1.0,<3.0`. Verify that `from qiskit import quantum_info as qi` and `qi.random_unitary(2).data` work on the pinned version. Note: the `.data` attribute returns the underlying numpy array from an `Operator` object — confirm this accessor is stable on the pinned version. Verified: Qiskit 2.0 release notes show no removals to `quantum_info.random_unitary` (HIGH confidence from official docs).

**Warning signs:**
- `ImportError: cannot import name 'quantum_info' from 'qiskit'`
- `AttributeError: 'Operator' object has no attribute 'data'`
- Any Qiskit deprecation warnings printed at import time

**Phase to address:**
Dependency documentation phase — `requirements.txt` or `pyproject.toml` creation.

---

### Pitfall 5: Gnuplot Output File Paths Must Be Updated in Both the .gp File and the Shell Script

**What goes wrong:**
Each gnuplot script hardcodes output paths like `set output "Figures/gnuplot_cossq.tex"` and reads data from `"Tabs/Classical_Distribution.dat"`. The shell script `plot_names.sh` assumes `Figures/*.pdf` and `Figures/*.tex` are in that exact directory. The `Makefile` assumes gnuplot scripts are at the project root (`gnuplot $@.gp`). If scripts are moved to `scripts/` and outputs are consolidated under `output/figures/`, `output/data/`, and `output/animations/`, there are four interdependent locations that must be updated consistently: the `.gp` files, the shell script path glob, the Makefile rule for gnuplot, and any Python code that writes `.dat` files consumed by gnuplot.

**Why it happens:**
Gnuplot scripts are not Python — they have no concept of a working directory anchor equivalent to `pathlib`. Every path in a `.gp` file is resolved relative to wherever `gnuplot` is invoked. The `Makefile` currently invokes gnuplot from the project root, so relative paths in `.gp` files work. Moving the `.gp` file without changing the `Makefile` invocation path or the paths inside the `.gp` file will silently write output to the wrong place or fail to find data files.

**How to avoid:**
Move gnuplot scripts to `scripts/` but invoke them from the project root in the Makefile: `gnuplot scripts/gnuplot_cossin.gp`. Update all `set output` and `plot "..."` paths inside each `.gp` file to match the new consolidated output directory (`output/figures/` and `output/data/`). Update `plot_names.sh` to use the new directory glob. Treat the Makefile + gnuplot scripts + shell script as one atomic unit — changing one requires changing all.

**Warning signs:**
- Gnuplot runs without error but no output appears in the expected directory
- `plot_names.sh` finds no `.pdf` files to rename (because they landed in the old `Figures/` directory)
- LaTeX cannot find the included `.tex` file because the PDF reference was not patched

**Phase to address:**
Directory consolidation phase — treat the gnuplot pipeline as a single atomic migration step.

---

### Pitfall 6: matplotlib pyplot Global State Leaks Between Calls

**What goes wrong:**
Several functions in `plot_walks.py` create figures with `plt.figure()` but only some call `plt.close()` after saving. For example, `plot_variance_quantum` saves a figure but does not close it; `plot_variance_classical` does call `plt.close()`. When these functions are moved into a package and called in sequence from an entry-point script (e.g., `make all` triggering multiple Python scripts), unclosed figures accumulate in memory and can cause `RuntimeWarning: More than 20 figures have been opened` or trigger unexpected figure-state bleed between calls. In headless (no-display) environments, `plt.show()` is a no-op but `plt.close()` is still required.

**Why it happens:**
`matplotlib.pyplot` uses a global stateful figure registry. Functions written as standalone scripts that are "run once then exit" never notice missing `plt.close()` calls because the process terminates. When the same functions are imported and called multiple times in one process (as happens in a package), unclosed figures pile up.

**How to avoid:**
Every function that creates a figure must call `plt.close(fig)` after saving. Use the explicit object-oriented API (`fig, ax = plt.subplots()`) rather than the implicit `plt.gca()` style to avoid state bleed. Pass the `Figure` object explicitly so closures are unambiguous. Add `plt.close('all')` as a safeguard in entry-point scripts after a batch of plot calls.

**Warning signs:**
- `RuntimeWarning: More than 20 figures have been opened`
- Functions that call `plt.figure()` or `plt.subplots()` without a matching `plt.close()`
- Plots that appear to include data from a previous call

**Phase to address:**
Per-module refactoring phase — audit every plotting function during its migration.

---

### Pitfall 7: Broken References in `Quantum_Coin.py` — Undefined Names at Runtime

**What goes wrong:**
`Quantum_Coin.py` calls `symmetric_coin(U, 10)` in its `__main__` block (line 28), but `symmetric_coin` is never defined or imported in the file. Similarly, `probs(state)` is called in `coin_correlation` (line 17) but is not defined. The script will raise a `NameError` when run. During restructuring, if this file is moved into the package without first identifying and fixing these missing definitions, the package will have a broken module that causes import errors or silent test failures.

**Why it happens:**
The file appears to be in an unfinished or experimental state — either functions were removed or the file was partially ported from another module. The current flat-script setup means this module is never imported by any other module, so the error is dormant. Packaging exposes latent broken code.

**How to avoid:**
Before restructuring, run every Python file standalone: `python3 Quantum_Coin.py`. Identify and fix all `NameError`/`AttributeError` failures. Either complete the missing definitions, import them from `simulation_walks` or `parametrization_walks`, or exclude the file from the package if it is genuinely unused. Do not silently carry broken code into the package.

**Warning signs:**
- `NameError: name 'symmetric_coin' is not defined`
- `NameError: name 'probs' is not defined`
- Any file whose `if __name__ == "__main__"` block has never been run

**Phase to address:**
Pre-restructuring audit phase — run all scripts before touching any structure.

---

## Technical Debt Patterns

Shortcuts that seem reasonable but create long-term problems.

| Shortcut | Immediate Benefit | Long-term Cost | When Acceptable |
|----------|-------------------|----------------|-----------------|
| Keep bare relative paths (`"Tabs/..."`) during restructuring | No path refactor needed yet | Every entry point must be run from project root; breaks if called from a script elsewhere | Never — fix immediately in skeleton phase |
| Carry duplicate `plot_probs` and `plot_entropies` into new module as-is | Zero effort | Silent loss of one function version; confusion about which is canonical | Never |
| Leave `Quantum_Coin.py` broken and just exclude it from package | Avoid debugging someone else's experimental code | Dead code in repo; misleads future readers | Acceptable only if file is documented as "excluded / in progress" |
| Use `import module as alias` (e.g., `import simulation_walks as SW`) in submodule code | Familiar pattern from flat scripts | Does not work once modules are inside a package — must use `from qrw.simulation import ...` or relative imports | Never in package code |
| Eager `__init__.py` re-exports of all functions | Convenience for users | High circular-import risk given the existing dependency chain | Only safe after the full dependency graph is confirmed acyclic |

---

## Integration Gotchas

Common mistakes when connecting to external components.

| Integration | Common Mistake | Correct Approach |
|-------------|----------------|------------------|
| Gnuplot + Python data pipeline | Changing Python output directory without updating `.gp` `plot "..."` paths | Treat `.gp` files, Python `io.open()` paths, and Makefile as one atomic unit; update all together |
| Gnuplot + `plot_names.sh` | Moving `.gp` files to `scripts/` but not updating the Makefile invocation path | Invoke gnuplot as `gnuplot scripts/gnuplot_cossin.gp` from project root in Makefile |
| `cairolatex` PDF+TEX pairs | Renaming the `.tex` output without updating the embedded PDF reference | `plot_names.sh` patches references; verify it runs after every gnuplot invocation, not just manually |
| Qiskit `random_unitary` | Assuming `.data` attribute exists on all Qiskit versions | Pin Qiskit version; verify `.data` returns `np.ndarray` on pinned version before finalising imports |
| matplotlib in batch mode | Calling multiple plot functions without `plt.close()` between them | Explicitly close each figure after `savefig`; use `fig, ax = plt.subplots()` + `plt.close(fig)` |

---

## Performance Traps

| Trap | Symptoms | Prevention | When It Breaks |
|------|----------|------------|----------------|
| Rebuilding the full walker matrix (`simulation_walk`) for every variance data point | `tab_variance_quantum` with many angles is very slow | Not a restructuring concern — do not optimise during refactoring | Only matters at `time > 500`; current usage is `time=150`, acceptable |
| `closed_form` / `corrected_closed_form` combinatorial loops with `math.factorial` | Slow for large `t` | Not a restructuring concern | Current usage is `t=2` for tests; not a blocker |
| Re-importing heavy modules (`qiskit`, `matplotlib`) at module load time | Slow `from qrw import ...` first import | Expected and unavoidable; document in README that first import is slow | Always present; not a regression |

---

## "Looks Done But Isn't" Checklist

Things that appear complete but are missing critical pieces.

- [ ] **Package import works**: Verify `from qrw.simulation import simulation_walk` succeeds from project root AND from a subdirectory — both must work
- [ ] **Gnuplot pipeline**: Running `make plot_all` after restructuring must produce identical `.tex` + `_pdf.pdf` pairs in the new output directory — compare file sizes and checksums against originals
- [ ] **Numerical identity**: For a fixed seed and parameters, `corrected_closed_form` and `simulation_walk` must return bitwise-identical outputs before and after refactoring — verify with `np.testing.assert_array_equal`
- [ ] **Duplicate function audit**: Confirm `plot_probs` and `plot_entropies` exist exactly once each in the new package with the correct (second/last) definition
- [ ] **`Quantum_Coin.py` status declared**: Either the file is fixed and included, or it is explicitly documented as excluded — not silently omitted
- [ ] **All output directories exist before writing**: The package must create `output/figures/`, `output/data/`, `output/animations/` if they do not exist; no bare `open(path, "w")` without `path.parent.mkdir(parents=True, exist_ok=True)`
- [ ] **Makefile `clean` target updated**: The new `clean` must remove the new output directories, not the old `Figures/` directory

---

## Recovery Strategies

When pitfalls occur despite prevention, how to recover.

| Pitfall | Recovery Cost | Recovery Steps |
|---------|---------------|----------------|
| Wrong output paths after restructuring | LOW | Grep for `"Tabs/"`, `"Plots/"`, `"Figures/"`, `"Animations/"` across all `.py` files; replace with path constants |
| Circular import introduced by `__init__.py` | MEDIUM | Empty `__init__.py`; replace all `from qrw import X` with `from qrw.submodule import X`; re-add re-exports incrementally one at a time |
| Gnuplot outputs in wrong directory | LOW | Update `set output` and `plot "..."` lines in each `.gp` file; re-run `make plot_all` |
| Qiskit version mismatch | LOW–MEDIUM | Pin version in `requirements.txt`; test with `pip install qiskit==<version>`; if `.data` removed, use `np.array(result)` |
| Numerical output differs after refactoring | HIGH | `git diff` the function body to find logic change; check for evaluation order differences; compare against original script output with `np.testing.assert_allclose` |
| Duplicate function survived into package | LOW | `flake8 --select=F811 qrw/`; remove first definition after confirming identity with second |

---

## Pitfall-to-Phase Mapping

| Pitfall | Prevention Phase | Verification |
|---------|------------------|--------------|
| Hardcoded output paths | Package skeleton — `qrw/paths.py` created first | Call a plotting function from a subdirectory; confirm output lands in `output/` |
| Duplicate function definitions | Pre-restructuring audit | `flake8 --select=F811 qrw/` returns zero warnings |
| Circular imports from `__init__.py` | Package skeleton — `__init__.py` policy fixed | `python -c "from qrw.simulation import simulation_walk"` runs without error |
| Qiskit API instability | Dependency documentation — `requirements.txt` / `pyproject.toml` | `pip install -r requirements.txt` + `python -c "from qiskit import quantum_info as qi; qi.random_unitary(2).data"` succeeds |
| Gnuplot pipeline path mismatch | Directory consolidation — `.gp` files + Makefile updated together | `make plot_all` produces all expected `.tex` + `_pdf.pdf` pairs |
| matplotlib global state leaks | Per-module refactoring — each plotting function audited | Run all plotting functions in sequence in one process; no `RuntimeWarning` about figure count |
| Broken `Quantum_Coin.py` | Pre-restructuring audit | `python3 Quantum_Coin.py` exits without `NameError` |

---

## Sources

- Direct code inspection: all 10 Python files at project root read and analysed (HIGH confidence)
- [Python official docs — Floating-point arithmetic](https://docs.python.org/3/tutorial/floatingpoint.html) (HIGH confidence)
- [Qiskit SDK 2.0 release notes](https://quantum.cloud.ibm.com/docs/api/qiskit/release-notes/2.0) — confirmed no quantum_info removals (HIGH confidence)
- [Matplotlib pyplot global state — official docs](https://matplotlib.org/stable/api/pyplot_summary.html) (HIGH confidence)
- [Scientific Python Development Guide — packaging](https://learn.scientific-python.org/development/) (MEDIUM confidence)
- [pyOpenSci Python package structure guide](https://www.pyopensci.org/python-package-guide/package-structure-code/python-package-structure.html) (MEDIUM confidence)
- [Python bug tracker — duplicate method names issue #28776](https://bugs.python.org/issue28776) (MEDIUM confidence)
- [gnuplot cairolatex terminal docs](http://gnuplot.info/docs/loc19366.html) (HIGH confidence)
- WebSearch findings on circular imports — multiple sources agree (MEDIUM confidence)
- WebSearch findings on hardcoded paths — multiple sources agree (MEDIUM confidence)

---
*Pitfalls research for: scientific Python package restructuring (quantum random walks companion code)*
*Researched: 2026-03-01*
