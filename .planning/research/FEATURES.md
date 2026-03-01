# Feature Research

**Domain:** Scientific Python companion code repository (paper-linked, not PyPI package)
**Researched:** 2026-03-01
**Confidence:** HIGH

---

## Context: What Kind of Repository Is This

This is a *companion code repository* for a published arXiv paper. Its audience is:
- Reviewers and readers of the paper who want to reproduce figures
- Other researchers in quantum walks who want to understand or reuse the math
- Future collaborators (including the authors themselves)

It is **not** a general-purpose library for end users. It will never be on PyPI. No one will
`pip install qrw` from an index. This scope constraint is decisive for several feature
trade-offs below.

---

## Feature Landscape

### Table Stakes (Users Expect These)

Features that reviewers, peers, and readers of a scientific paper expect to find. Missing
any of these causes the companion code to feel unprofessional or non-reproducible.

| Feature | Why Expected | Complexity | Notes |
|---------|--------------|------------|-------|
| **Package installable locally** (`pip install -e .`) | Standard Python since 2020; allows `from qrw import ...` without PYTHONPATH hacks | LOW | Requires `pyproject.toml` only. No PyPI upload needed. |
| **`pyproject.toml` with dependencies listed** | Reviewers must know exactly what to install; `requirements.txt` is insufficient for packages | LOW | Declare numpy, scipy, qiskit, matplotlib as dependencies. Use `pip install -e .` for local dev. |
| **`__init__.py` per submodule** | Python packaging convention; makes `from qrw.core import simulate_walk` work | LOW | One per directory. Root `__init__.py` exports the main public API. |
| **NumPy-style docstrings on all public functions** | Scientific Python ecosystem standard (NumPy, SciPy, QuTiP all use numpydoc). Enables `help()` and future Sphinx autodoc. | MEDIUM | All functions already have partial docstrings; this is fleshing them out to full numpydoc format with Parameters, Returns, Notes sections. |
| **Type hints on all function signatures** | PEP 484; expected since Python 3.10+ became standard; enables IDE completion and static analysis | MEDIUM | Already partially present (e.g., `angles: np.ndarray`, `time: int`). Complete coverage needed. |
| **README explaining the paper, math context, and how to reproduce figures** | Reviewers need to orient themselves before running any code. This is the #1 differentiator between usable and unusable companion code. | MEDIUM | Must include: paper citation, physics context, dependency install command, and a "how to reproduce each figure" section with exact commands or Makefile targets. |
| **Consolidated output directories** | `Tabs/`, `Plots/`, `Animations/`, `Figures/` scattered at root is confusing; standard is `output/data`, `output/figures`, `output/animations` | LOW | Pure rename + path update in Python and gnuplot scripts. |
| **No duplicate function definitions** | `plot_probs` and `plot_entropies` are each defined twice in `plot_walks.py`. This is a bug risk and causes confusion. | LOW | Pick the canonical definition and delete the duplicate. |
| **Clean relative imports within the package** | All intra-package imports must use `from qrw.submodule import ...` not `import simulation_walks as SW` | LOW | Systematic find-and-replace during restructure. Required for the package to work at all when installed. |
| **Figure-to-paper mapping in README** | Readers want to know which script/target produces which paper figure. Missing this makes the code useless for reproducibility. | LOW | A table: Figure 3 → `make gnuplot_limits` → `output/figures/Quantum_Distribution.pdf` |
| **`LICENSE` file** | Standard for open source research code; required by arXiv companion code norms | LOW | MIT or Apache 2.0 are conventional for physics companion code. |

### Differentiators (Competitive Advantage)

Features that make this companion code stand out from the median physics paper code drop —
which is typically a pile of flat scripts with no structure and a one-paragraph README.

| Feature | Value Proposition | Complexity | Notes |
|---------|-------------------|------------|-------|
| **Module-level docstrings in `__init__.py` files** | Explains the physical meaning of each submodule (e.g., "core: simulation engine for coined quantum walks on Z"). Helps readers navigate the physics before reading code. | LOW | A paragraph per submodule describing what physical concepts it implements. |
| **`CITATION.cff` file** | Machine-readable citation format. GitHub renders it as "Cite this repository" button. Encourages correct academic citation. | LOW | Maps directly to the existing BibTeX entry in README. |
| **Inline `Notes` sections in docstrings with paper references** | Links specific functions to paper equations. E.g., `Notes: Implements Eq. (3.7) from Hantzko & Binkowski 2025`. | LOW-MEDIUM | Adds value for readers correlating code to paper without being a full documentation site. |
| **`scripts/` directory for gnuplot and shell scripts** | Keeps root directory clean. Signals intentional organisation. The pattern matches established scientific codebases (QuTiP, qmsolve). | LOW | Move `gnuplot_*.gp`, `plot_names.sh` to `scripts/`. Update Makefile paths. |
| **Makefile with `help` target** | `make help` prints available targets and what they produce. Zero-effort discoverability for new users. | LOW | Add `.PHONY: help` with `@grep -E '^[a-zA-Z_-]+:' $(MAKEFILE_LIST)` or manually curated output. |
| **Consistent parameter names between paper and code** | When variable names in code match notation in the paper (e.g., `theta`, `lambda_parameter`), readers can follow the math without a dictionary. The existing code already does this partially. | LOW | Audit during docstring phase; rename any divergences. |
| **`__all__` exports in submodule `__init__.py`** | Explicitly declares the public API. Prevents accidental exposure of internal helpers. Helps IDE auto-complete. | LOW | List the functions intended for external use in each submodule. |

### Anti-Features (Explicitly NOT Build)

Features that would seem like improvements but would violate project constraints or add
net-negative complexity for this kind of repository.

| Feature | Why Requested | Why Problematic | Alternative |
|---------|---------------|-----------------|-------------|
| **Sphinx documentation site** | Looks professional; used by NumPy, SciPy | This is a paper companion, not a library. Sphinx setup (conf.py, autodoc, themes, build pipeline) adds days of work with zero benefit to the scientific audience. | Good README + numpydoc docstrings readable via `help()` are sufficient. |
| **Full test suite (pytest)** | Software engineering best practice | PROJECT.md explicitly marks this out of scope. Tests require fixtures that mirror the physics, which is a research effort, not an engineering one. Correctness is validated by matching paper figures. | `if __name__ == "__main__":` blocks in each module serve as lightweight smoke tests. |
| **PyPI publication** | Makes code installable by anyone | This code is version-pinned to one paper. Publishing to PyPI implies maintenance and version promises the authors haven't signed up for. | `pip install -e .` from the cloned repo is the right install pattern for companion code. |
| **Backward compatibility shims** | Eases transition for any existing users | PROJECT.md explicitly mandates a clean import break. Shims add code surface to maintain indefinitely and obscure the new structure. | Clean break: new imports only, documented in README migration note if needed. |
| **Rewriting gnuplot in matplotlib** | Unified toolchain | gnuplot produces cairolatex output for LaTeX inclusion, which is the publication format. Matplotlib can't replicate this without significant effort. | Keep gnuplot. Move scripts to `scripts/`. Update paths only. |
| **CI/CD pipeline (GitHub Actions)** | Catches regressions | Nothing to test against automatically; the correctness criterion is figure reproduction, which requires human judgment. CI without tests adds noise. | Makefile-driven manual reproduction is the right validation method. |
| **Jupyter notebooks** | Interactive exploration | Adds a separate runtime environment to maintain; creates hidden state issues; not needed for figure reproduction. | Python scripts with `if __name__ == "__main__":` blocks are self-documenting and runnable. |
| **Configuration file for parameters** | Centralise magic numbers | The existing `plot_parameters.py` already centralises plotting parameters. A separate YAML/TOML config would add a parsing layer for no gain in a code that runs one way only. | Keep `plot_parameters.py` as the parameter file; make its role clear via docstrings and README. |

---

## Feature Dependencies

```
[pyproject.toml]
    └──enables──> [pip install -e . (local install)]
                      └──enables──> [from qrw import ... (clean imports)]
                                        └──enables──> [__init__.py exports]
                                                          └──enables──> [__all__ declarations]

[Package structure (qrw/ with submodules)]
    └──required by──> [clean imports]
    └──required by──> [module-level docstrings]

[NumPy-style docstrings]
    └──enables──> [Notes sections with paper equation references]
    └──enables──> [future Sphinx autodoc, if ever desired]

[Consolidated output directories]
    └──requires──> [Updated Makefile]
    └──requires──> [Updated gnuplot script paths]
    └──requires──> [Updated Python output paths]

[scripts/ directory]
    └──requires──> [Updated Makefile paths]

[README figure-to-paper mapping]
    └──requires──> [Makefile targets named per figure]
    └──requires──> [Consolidated output directories (clear output paths)]

[Duplicate function removal]
    └──blocks nothing, but must happen before]──> [Package restructure]
    (resolving now prevents confusion about which definition becomes canonical)
```

### Dependency Notes

- **`pyproject.toml` is the critical unlock**: Without it, `from qrw import ...` cannot work cleanly. This must be Phase 1.
- **Output directory consolidation cascades**: Changes to output paths touch Python, gnuplot, and Makefile simultaneously. Plan these together.
- **Docstrings depend on stable function signatures**: Type hint work and docstring work should happen together, after the restructure is stable, not before.
- **Duplicate removal must precede package creation**: Choosing the canonical `plot_probs` / `plot_entropies` definition is a prerequisite for knowing what goes into the package.

---

## MVP Definition

This is a restructuring project, so "MVP" means the minimum state that constitutes a
*correct, navigable, reproducible* companion code repository.

### Launch With (v1 — Restructure Complete)

- [x] `pyproject.toml` with dependencies — enables local install
- [x] `qrw/` package with submodules and `__init__.py` files — enables clean imports
- [x] All internal imports updated to `from qrw.submodule import ...` — no broken references
- [x] Duplicate functions removed — codebase is unambiguous
- [x] Output directories consolidated to `output/data`, `output/figures`, `output/animations`
- [x] Makefile updated for new structure — `make plot_all` still works
- [x] `scripts/` directory with gnuplot scripts relocated — root is clean
- [x] NumPy-style docstrings on all public functions — readable via `help()`
- [x] Type hints completed throughout — IDE and static analysis ready
- [x] README with: paper citation, math context, install command, figure reproduction table, file guide
- [x] `LICENSE` file — standard for open research code

### Add After Validation (v1.x)

- [ ] `CITATION.cff` — add once README is stable; low effort, high citation value
- [ ] `__all__` exports — add when public API is clear from use patterns
- [ ] Inline `Notes` sections with paper equation references — add per function as docstrings are reviewed

### Future Consideration (v2+)

- [ ] Sphinx documentation — only if the code grows beyond companion status into a reusable library
- [ ] Test suite — only if the authors continue developing new physics features
- [ ] Zenodo DOI — useful if the paper gets significant citations and the code needs a permanent identifier

---

## Feature Prioritization Matrix

| Feature | User Value | Implementation Cost | Priority |
|---------|------------|---------------------|----------|
| `pyproject.toml` + local install | HIGH | LOW | P1 |
| Package structure (`qrw/` submodules) | HIGH | MEDIUM | P1 |
| Clean imports throughout | HIGH | LOW | P1 |
| Duplicate function removal | HIGH | LOW | P1 |
| NumPy docstrings on public API | HIGH | MEDIUM | P1 |
| Type hints completion | MEDIUM | MEDIUM | P1 |
| README with figure reproduction guide | HIGH | MEDIUM | P1 |
| `LICENSE` file | MEDIUM | LOW | P1 |
| Consolidated output directories | MEDIUM | LOW | P1 |
| `scripts/` directory | MEDIUM | LOW | P1 |
| Makefile `help` target | MEDIUM | LOW | P2 |
| `CITATION.cff` | MEDIUM | LOW | P2 |
| `__all__` exports | LOW | LOW | P2 |
| Inline paper equation references in Notes | MEDIUM | LOW | P2 |
| Module-level docstrings | MEDIUM | LOW | P2 |

---

## Comparable Repository Analysis

Rather than "competitors", these are representative companion code repositories in physics/quantum:

| Feature | Median physics paper code | QuTiP (qutip.org) | This project (target) |
|---------|--------------------------|-------------------|-----------------------|
| Package installable | Rarely | Yes (PyPI) | Yes (local) |
| Docstrings | None or minimal | Full numpydoc | Full numpydoc |
| Type hints | Never | Partial | Full |
| README quality | Title + citation only | Comprehensive | Comprehensive |
| Figure reproduction | `python script.py` guesswork | Examples in docs | Makefile + README table |
| Output organisation | Flat / ad hoc | Clean directories | `output/{data,figures,animations}` |
| License | Missing | BSD | MIT or similar |
| Scripts directory | Mixed at root | Separate | `scripts/` |

The target for this project is the right column: better than median physics paper code,
without trying to match a full library like QuTiP. The boundary is clear: companion code,
not a reusable framework.

---

## Sources

- pyOpenSci Python Package Guide — package structure: https://www.pyopensci.org/python-package-guide/package-structure-code/python-package-structure.html (MEDIUM confidence — authoritative for scientific Python packaging)
- Scientific Python Development Guide — inline documentation: https://learn.scientific-python.org/development/tutorials/module/ (HIGH confidence — official Scientific Python community standards)
- Scientific Python Development Guide — documentation writing: https://learn.scientific-python.org/development/guides/docs/ (HIGH confidence)
- numpydoc style guide: https://numpydoc.readthedocs.io/en/latest/format.html (HIGH confidence — official numpydoc format)
- Utrecht University Computational Reproducibility workshop — README requirements: https://utrechtuniversity.github.io/workshop-computational-reproducibility/chapters/readme-files.html (MEDIUM confidence — research community norms)
- Python Packaging User Guide — pyproject.toml: https://packaging.python.org/en/latest/guides/writing-pyproject-toml/ (HIGH confidence — official Python packaging authority)
- Large-scale study on research code quality: https://www.nature.com/articles/s41597-022-01143-6 (MEDIUM confidence — empirical evidence for what goes wrong in companion code)
- Codebase analysis of existing QRW scripts (first-hand, HIGH confidence)

---

*Feature research for: Scientific Python companion code repository (quantum random walks)*
*Researched: 2026-03-01*
