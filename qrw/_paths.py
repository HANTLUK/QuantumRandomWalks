"""
Project root anchor and output directory constants.

Directory names reflect the current Phase 2 structure.
Phase 4 will rename these to output/data/, output/figures/, etc.
"""

from pathlib import Path

# qrw/_paths.py lives at <project_root>/qrw/_paths.py
# parent   -> qrw/
# parent.parent -> <project_root>/
PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent


def _make(path: Path) -> Path:
    """Create directory if it does not exist and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path


# Output directory constants (Phase 2 names — Phase 4 renames these)
TABS_DIR: Path = _make(PROJECT_ROOT / "Tabs")
FIGURES_DIR: Path = _make(PROJECT_ROOT / "Figures")
PLOTS_DIR: Path = _make(PROJECT_ROOT / "Plots")
ANIMATIONS_DIR: Path = _make(PROJECT_ROOT / "Animations")
