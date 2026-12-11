"""Finite-displacement spin-lattice coupling (SLC) workflow.

See ``docs/SLC_DESIGN.md`` for the design contract.  The physics follows
Miranda et al., Phys. Rev. Materials 9, 024409 (2025); runs use the RS-LMTO-ASA
impurity-mode displacement support (``slc_mode = 'seca' | 'eca'``).
"""

from .config import SLCConfig, SLCConfigError
from .symmetry import (
    MeasuredDerivative,
    SLCCrystal,
    SymmetryCoverageError,
    SymmetryPlan,
    build_symmetry_plan,
)

__all__ = [
    "MeasuredDerivative",
    "SLCConfig",
    "SLCConfigError",
    "SLCCrystal",
    "SymmetryCoverageError",
    "SymmetryPlan",
    "build_symmetry_plan",
]
