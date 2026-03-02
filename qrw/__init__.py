"""Quantum and classical random walks companion code for arXiv:2507.23524."""

from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("qrw")
except PackageNotFoundError:
    # Package not installed (e.g., running from source without pip install -e .)
    __version__ = "unknown"
