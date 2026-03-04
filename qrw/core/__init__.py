"""Core walk definitions: coin unitaries, initial states, and simulation engine.

This subpackage provides the building blocks for coined quantum walks on the
line.  The parametrization module defines SU(2) coin operators in the Hopf
parametrization and qubit initial states.  The simulation module implements
the shift-coin dynamics on a finite lattice with periodic boundary conditions.
"""

__all__ = [
    "parametrization",
    "simulation",
]
