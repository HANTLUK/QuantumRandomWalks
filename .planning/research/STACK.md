# Stack Research

**Domain:** Scientific Python package restructuring (companion code for academic paper)
**Researched:** 2026-03-01
**Confidence:** HIGH (all tool versions verified against PyPI; tooling recommendations cross-checked against Scientific Python Development Guide)

---

## Context: What This Project Is

This is NOT a library to publish to PyPI. It is a companion code repository for an arXiv paper. The goals are:

1. Reorganize flat scripts into an importable `qrw/` Python package
2. Add docstrings and type hints for readability and correctness
3. Generate HTML documentation from docstrings
4. Enforce code quality via linting and formatting

This context affects every tool choice: no need for complex versioning, release pipelines, or conda-forge packaging. Keep the stack minimal and battle-tested.

---

## Recommended Stack

### Core Technologies

| Technology | Version | Purpose | Why Recommended |
|------------|---------|---------|-----------------|
| Python | 3.13 (already in use) | Runtime | Already installed; Python 3.13 is current stable (Oct 2024 release) |
| pyproject.toml | (standard, no version) | Single config file for all tools | Replaces setup.py/setup.cfg; now the universal standard; all tools below read it |
| hatchling | 1.29.0 | Build backend | PyPA-maintained; recommended by Scientific Python Development Guide; minimal config for pure Python |
| Ruff | 0.15.4 | Linting + formatting (replaces flake8/isort/black) | Rust-speed; replaces 5 separate tools in one; Scientific Python Development Guide primary recommendation |
| mypy | 1.19.1 | Static type checking | Gold standard for scientific Python; Scientific Python Development Guide recommends mypy over pyright for this domain |
| numpydoc | 1.10.0 | Sphinx extension for NumPy-style docstrings | Used by NumPy, SciPy, matplotlib themselves; native to the scientific Python stack |
| Sphinx | 9.1.0 | Documentation generation from docstrings | Dominant in scientific Python; better numpydoc integration than MkDocs |
| pydata-sphinx-theme | 0.16.1 | HTML documentation theme | Used by NumPy, pandas, SciPy; gives professional scientific Python look without configuration |

### Supporting Libraries (existing, not new)

| Library | Version | Purpose | Notes |
|---------|---------|---------|-------|
| numpy | 2.4.x (latest) | Array computing, linear algebra | Already a dependency; package must declare it |
| scipy | 1.17.x (latest) | Scientific computing | Already a dependency |
| matplotlib | latest | Plotting | Already a dependency |
| qiskit | latest (qiskit-terra >= 0.45) | Quantum circuit and DensityMatrix operations | Already a dependency; `quantum_info` submodule used |

### Development Tools

| Tool | Purpose | Configuration |
|------|---------|---------------|
| pre-commit | Run Ruff and mypy automatically before each commit | `.pre-commit-config.yaml` in project root |
| pip (editable install) | Install the `qrw` package for development | `pip install -e .` after pyproject.toml exists |

---

## Package Layout Decision: Flat (not src/)

**Use flat layout: `qrw/` at project root, not `src/qrw/`.**

Rationale:
- This is a companion code repo, not a distributed library. The src/ layout's main benefit (preventing accidental import of uninstalled local code) does not apply here — there is no risk of shadowing an installed copy on PyPI.
- NumPy, SciPy, and matplotlib themselves use flat layout. The Scientific Python community has not mandated src/ for scientific packages.
- The gnuplot scripts and Makefile at the root work more naturally with a flat layout.
- Simpler for paper readers who clone the repo and want to run scripts directly.

Project root structure:

```
qrw/                   # Python package
  __init__.py
  core/
  plotting/
  animation/
  closed_form.py
  ...
scripts/               # gnuplot + shell scripts
docs/                  # Sphinx documentation source
output/                # generated data, figures, animations
pyproject.toml
Makefile
README.md
```

---

## Docstring Standard: NumPy Style

**Use NumPy-style docstrings throughout.**

Rationale:
- NumPy, SciPy, and matplotlib — the exact dependencies of this codebase — all use NumPy-style docstrings. Readers of this code already know the format.
- NumPy-style is designed for mathematical/scientific functions with array parameters, return types, and equations. Ideal for functions like `unitary_param(theta, phi_1, phi_2)`.
- The `numpydoc` Sphinx extension renders them correctly.
- Google-style is better for short, informal docstrings (web services, CLI tools). Not appropriate here.

Example (for this codebase):
```python
def unitary_param(theta: float, phi_1: float, phi_2: float) -> np.ndarray:
    """
    Construct a 2x2 unitary matrix in Hopf parametrization.

    Parameters
    ----------
    theta : float
        Rotation angle, typically in [0, pi/2].
    phi_1 : float
        First phase angle.
    phi_2 : float
        Second phase angle.

    Returns
    -------
    np.ndarray
        Shape (2, 2) unitary matrix.

    Notes
    -----
    Uses the standard SU(2) parametrization. See paper Section 2.
    """
```

---

## Type Checking Strategy: Gradual with mypy

**Use mypy in non-strict mode initially, tighten per module.**

Rationale:
- The existing code already has partial type hints (`vec: np.ndarray`, `theta: float`). mypy can run immediately and catch real errors.
- Strict mode (`--strict`) on numpy/qiskit code generates many false positives due to stub quality. Start with `disallow_untyped_defs = true` and `warn_return_any = true`.
- Do NOT use pyright: it has better VS Code integration but mypy is what the Scientific Python Development Guide recommends and what numpy/scipy themselves use for CI.
- Do NOT use the new `ty` (Astral) or `pyrefly` (Meta): both are alpha/beta as of early 2026. Not ready for production use.

mypy configuration in `pyproject.toml`:
```toml
[tool.mypy]
python_version = "3.13"
disallow_untyped_defs = true
warn_return_any = true
warn_unused_configs = true
ignore_missing_imports = true   # necessary for qiskit stubs
```

---

## Linting and Formatting: Ruff Only

**Use Ruff for both linting and formatting. Do not install black, flake8, or isort separately.**

Rationale:
- Ruff 0.15.4 replaces all three. Its formatter is Black-compatible (99.9% identical output) so no visual surprise for users who know Black.
- Scientific Python Development Guide lists Ruff as the primary recommendation.
- Single tool = single version to update = no inter-tool conflicts.

Ruff configuration in `pyproject.toml`:
```toml
[tool.ruff]
line-length = 88
target-version = "py313"

[tool.ruff.lint]
select = [
    "E",    # pycodestyle errors
    "W",    # pycodestyle warnings
    "F",    # pyflakes
    "I",    # isort
    "UP",   # pyupgrade
    "B",    # flake8-bugbear
    "RUF",  # ruff-specific rules
]
ignore = ["E501"]  # line too long — handled by formatter

[tool.ruff.format]
quote-style = "double"
indent-style = "space"
```

---

## Documentation Generation: Sphinx + numpydoc + pydata-sphinx-theme

**Use Sphinx with autodoc + numpydoc + pydata-sphinx-theme.**

Rationale:
- Sphinx is used by every major scientific Python library and is the only tool with mature numpydoc support.
- MkDocs (mkdocs-material) does not integrate cleanly with numpydoc; Google-style docstrings work better there. Since this codebase uses NumPy-style, Sphinx is the correct choice.
- pydata-sphinx-theme is used by NumPy, pandas, SciPy, and astropy — it gives immediate visual credibility and handles math (LaTeX equations) natively via MathJax, which matters for a quantum walks paper.

Sphinx extensions to enable:
- `sphinx.ext.autodoc` — auto-import docstrings from modules
- `sphinx.ext.autosummary` — generate summary tables automatically
- `sphinx.ext.napoleon` — parse NumPy/Google style (backup for autodoc)
- `sphinx.ext.mathjax` — render math equations in docs
- `numpydoc` — full NumPy docstring rendering

---

## Build System: pyproject.toml + hatchling

**Use a single `pyproject.toml` with hatchling as build backend.**

This allows `pip install -e .` to work, making `from qrw import ...` available anywhere without manual sys.path manipulation.

Minimal `pyproject.toml`:
```toml
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "qrw"
version = "0.1.0"
description = "Companion code for 'Classification of coined quantum walks on the line' (Hantzko & Binkowski, 2025)"
requires-python = ">=3.10"
dependencies = [
    "numpy>=1.26",
    "scipy>=1.11",
    "matplotlib>=3.7",
    "qiskit>=1.0",
]

[project.optional-dependencies]
dev = ["ruff", "mypy", "pre-commit"]
docs = ["sphinx", "numpydoc", "pydata-sphinx-theme"]
```

---

## Installation

```bash
# Install the package in editable mode (development)
pip install -e .

# Install dev tools
pip install -e ".[dev]"

# Install documentation tools
pip install -e ".[docs]"

# Run linter (check only)
ruff check qrw/

# Run formatter
ruff format qrw/

# Run type checker
mypy qrw/

# Build documentation
cd docs && make html
```

---

## Alternatives Considered

| Category | Recommended | Alternative | Why Not |
|----------|-------------|-------------|---------|
| Build backend | hatchling | setuptools | setuptools requires more configuration; hatchling is cleaner for pure Python |
| Build backend | hatchling | PDM / Poetry | Overkill for a companion code repo; adds lock files and virtual env management we don't need |
| Formatter | Ruff format | Black | Black requires a separate install; Ruff format is identical output and already installed |
| Linter | Ruff | flake8 + isort + pylint | Three tools vs one; Ruff covers all of them faster |
| Type checker | mypy | pyright | pyright has better VS Code IntelliSense but mypy has better numpy stub support and is what SciPy/numpy CI use |
| Type checker | mypy | ty (Astral) | ty is alpha/beta as of 2026-03; no production track record |
| Doc theme | pydata-sphinx-theme | sphinx-book-theme | Both are good; pydata is used by NumPy/SciPy directly — stronger scientific Python identity |
| Doc generator | Sphinx | MkDocs | MkDocs does not have mature numpydoc support; NumPy-style docstrings render poorly |
| Layout | flat | src/ | src/ benefits (preventing shadow imports) don't apply to a non-PyPI companion repo |
| Docstring style | NumPy | Google | Google style is better for short informal docs; NumPy style is standard for the scipy/numpy ecosystem |

---

## What NOT to Use

| Avoid | Why | Use Instead |
|-------|-----|-------------|
| `setup.py` | Deprecated for pure Python; increases complexity with no benefit for this project | `pyproject.toml` with hatchling |
| `setup.cfg` | Superseded by `pyproject.toml` | `pyproject.toml` |
| `black` + `isort` separately | Replaced by `ruff format` and `ruff check --select I`; two tools instead of one | Ruff |
| `flake8` | Replaced by Ruff; slower; no formatter | Ruff |
| `pylint` | Extremely verbose false-positive rate on scientific numpy code; not used by major scientific libraries | Ruff (covers the actionable subset) |
| `py` (Astral ty) | Alpha in 2026; no stability guarantees | mypy |
| Google-style docstrings | Poor fit for mathematical functions with array parameters; not used by numpy/scipy | NumPy-style |
| `sphinx-autoapi` | More complex than `autodoc`; harder to configure for numpydoc | `sphinx.ext.autodoc` + `numpydoc` |
| Jupyter notebooks for docs | This codebase is scripts, not notebooks | Sphinx + RST/MyST |

---

## Version Compatibility Notes

| Concern | Detail |
|---------|--------|
| Python 3.13 + mypy | mypy 1.19.1 supports Python 3.13; no issues expected |
| Python 3.13 + numpy 2.x | numpy 2.x drops some legacy APIs; if existing code uses deprecated API, ruff's UP rules will flag it |
| numpydoc 1.10.0 | Requires Python >= 3.10 and Sphinx >= 6; Sphinx 9.1.0 is compatible |
| qiskit stubs | `qiskit` does not ship complete type stubs; `ignore_missing_imports = true` in mypy config is required |
| hatchling 1.29.0 | Requires Python >= 3.10; compatible with Python 3.13 |

---

## Sources

- [Scientific Python Development Guide — Style & static checks](https://learn.scientific-python.org/development/guides/style/) — Ruff, mypy versions; configuration examples (MEDIUM: matches PyPI versions)
- [Scientific Python Development Guide — Packaging](https://learn.scientific-python.org/development/guides/packaging-simple/) — hatchling recommendation (MEDIUM: official scientific Python community docs)
- [PyPI: ruff 0.15.4](https://pypi.org/project/ruff/) — current version verified (HIGH: official PyPI)
- [PyPI: mypy 1.19.1](https://pypi.org/project/mypy/) — current version verified (HIGH: official PyPI)
- [PyPI: numpydoc 1.10.0](https://pypi.org/project/numpydoc/) — current version verified (HIGH: official PyPI)
- [PyPI: Sphinx 9.1.0](https://pypi.org/project/sphinx/) — current version verified (HIGH: official PyPI)
- [PyPI: pydata-sphinx-theme 0.16.1](https://pypi.org/project/pydata-sphinx-theme/) — current version verified (HIGH: official PyPI)
- [PyPI: hatchling 1.29.0](https://pypi.org/project/hatchling/) — current version verified (HIGH: official PyPI)
- [PyPI: pyright 1.1.408](https://pypi.org/project/pyright/) — version verified; rejected in favor of mypy (HIGH: official PyPI)
- [Python Packaging User Guide — src vs flat layout](https://packaging.python.org/en/latest/discussions/src-layout-vs-flat-layout/) — layout tradeoffs (HIGH: official PyPA docs)
- [PyOpenSci Python Package Guide — Package Structure](https://www.pyopensci.org/python-package-guide/package-structure-code/python-package-structure.html) — layout recommendations (MEDIUM: community guide)
- [Sphinx napoleon extension — NumPy docstring examples](https://www.sphinx-doc.org/en/master/usage/extensions/example_numpy.html) — docstring format (HIGH: official Sphinx docs)
- [astral-sh/ruff-pre-commit](https://github.com/astral-sh/ruff-pre-commit) — pre-commit hook configuration (HIGH: official Ruff repo)

---

*Stack research for: QRW — Scientific Python companion code restructuring*
*Researched: 2026-03-01*
