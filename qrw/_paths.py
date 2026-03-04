"""
Project root anchor and output directory constants.

All output is written to output/ subdirectories:
  output/data/        .dat tabular data files
  output/figures/     .tex/.pdf gnuplot/cairolatex figures
  output/plots/       .png matplotlib plots
  output/animations/  .gif walk animations
"""

from pathlib import Path

# qrw/_paths.py lives at <project_root>/qrw/_paths.py
# parent   -> qrw/
# parent.parent -> <project_root>/
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent


def _make(path: Path) -> Path:
    """Create directory if it does not exist and return it.

    Parameters
    ----------
    path : Path
        Directory path to create.

    Returns
    -------
    Path
        The same path, guaranteed to exist on disk.
    """
    path.mkdir(parents=True, exist_ok=True)
    return path


# Phase 4 output directory structure
DATA_DIR: Path = _make(PROJECT_ROOT / "output" / "data")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "output" / "figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "output" / "plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "output" / "animations")
