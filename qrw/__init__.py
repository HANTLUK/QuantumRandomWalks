"""Quantum and classical random walks companion code for arXiv:2507.23524.

Implements coined quantum walks on the integer line with SU(2) coin operators
in the Hopf parametrization, together with a correlated classical walk for
comparison.  Provides closed-form amplitudes, a limit theorem, variance
analysis, publication-quality plotting, and GIF animation.
"""

from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("qrw")
except PackageNotFoundError:
    # Package not installed (e.g., running from source without pip install -e .)
    __version__ = "unknown"

__all__ = ["core", "analytics", "plotting", "animation", "coin"]
