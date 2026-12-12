"""Finite-displacement spin-lattice coupling (SLC) workflow.

See ``docs/SLC_DESIGN.md`` for the design contract.  The physics follows
Miranda et al., Phys. Rev. Materials 9, 024409 (2025); runs use the RS-LMTO-ASA
impurity-mode displacement support (``slc_mode = 'seca' | 'eca'``).
"""

from .config import SLCConfig, SLCConfigError
from .generator import advance_slc_stage, plan_stage, prepare_slc_stage, render_slc_slurm
from .parser import collect_measurements, stage_status
from .symmetry import (
    MeasuredDerivative,
    SLCCrystal,
    SymmetryCoverageError,
    SymmetryPlan,
    build_symmetry_plan,
)
from .tensor import SLCIncompleteError, SLCTensor
from .zone_series import advance_zone_series, collect_zone_series, prepare_zone_series, zone_series_status

__all__ = [
    "SLCIncompleteError",
    "SLCTensor",
    "advance_slc_stage",
    "advance_zone_series",
    "collect_zone_series",
    "prepare_zone_series",
    "zone_series_status",
    "collect_measurements",
    "plan_stage",
    "prepare_slc_stage",
    "render_slc_slurm",
    "stage_status",
    "MeasuredDerivative",
    "SLCConfig",
    "SLCConfigError",
    "SLCCrystal",
    "SymmetryCoverageError",
    "SymmetryPlan",
    "build_symmetry_plan",
]
