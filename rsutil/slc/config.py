"""Validated configuration of a finite-displacement spin-lattice coupling (SLC) stage.

The configuration is a frozen, JSON-round-trippable value.  Everything in it is
part of the scientific identity of an SLC stage (see ``docs/SLC_DESIGN.md``),
so changing any field creates a different stage directory.  Operational
settings (Slurm resources, executables) are deliberately absent.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, fields
from typing import Any, Mapping, Sequence

from ..core.hashing import scientific_hash

SLC_CONFIG_SCHEMA = "rsutil-slc-config-v1"

MODES = ("sECA", "ECA")
AMPLITUDE_UNITS = ("alat", "angstrom")

#: RS-LMTO settings written into every SLC deck unless overridden.  The
#: Chebyshev one-shot route is the only one that is spin-axis invariant and
#: smooth in the displacement (rslmtoasa docs/slc_finite_displacement.md, §7).
DEFAULT_RSLMTO: Mapping[str, Any] = {
    "recur": "chebyshev",
    "intersite_mode": "one_shot",
    "exchange_integration": "moments",
    "strux_backend": "legacy",
    "local_radius": 0.0,
    "nstep_eca": 40,
    "nstep_host_axis": 60,
    "mix_beta": 0.1,
    "mixtype": "broyden",
}

#: Keys that must be given explicitly because they change Γ strongly
#: (lld: depth convergence; hoh: factor ~4 for bcc Fe).
REQUIRED_RSLMTO = ("lld", "hoh")


class SLCConfigError(ValueError):
    """Raised for an invalid SLC configuration."""


def _float_tuple(value: Any, name: str) -> tuple[float, ...]:
    if isinstance(value, (str, bytes)):
        raise SLCConfigError(f"{name} must be a sequence of numbers")
    try:
        result = tuple(float(item) for item in value)
    except TypeError:
        result = (float(value),)
    if not all(math.isfinite(item) for item in result):
        raise SLCConfigError(f"{name} must contain finite numbers")
    return result


def _axis(value: Sequence[float]) -> tuple[float, float, float]:
    vector = _float_tuple(value, "sqa axis")
    if len(vector) != 3:
        raise SLCConfigError("each sqa axis needs three components")
    norm = math.sqrt(sum(item * item for item in vector))
    if norm < 1e-12:
        raise SLCConfigError("sqa axes must be non-zero")
    return tuple(item / norm for item in vector)  # type: ignore[return-value]


@dataclass(frozen=True)
class SLCConfig:
    """Scientific settings of one SLC stage.

    Lengths are in units of the host lattice parameter ``alat`` unless stated
    otherwise.  ``amplitudes`` use ``amplitude_unit``.
    """

    mode: str = "sECA"
    soc: bool = False
    noncollinear: bool = False
    amplitudes: tuple[float, ...] = (0.01,)
    amplitude_unit: str = "alat"
    use_neg_u_symmetry: bool = False
    one_sided: bool = False
    pair_cutoff: float = 1.0
    site_cutoff: float = 1.0
    include_onsite: bool = False
    eca_radius: float = 0.0
    sqa_axes: tuple[tuple[float, float, float], ...] | None = None
    magnetic_signs: tuple[int, ...] | None = None
    reuse_host_axis: tuple[str, ...] = ()
    symprec: float = 1e-5
    mag_symprec: float = 1e-3
    rslmto: Mapping[str, Any] = field(default_factory=dict)
    rslmto_commit: str | None = None

    def __post_init__(self) -> None:
        if self.noncollinear:
            raise NotImplementedError(
                "noncollinear reference states are reserved for a later version of rsutil.slc; "
                "v1 supports collinear FM/AFM/ferrimagnetic references only"
            )
        mode = str(self.mode)
        canonical = {item.lower(): item for item in MODES}.get(mode.lower())
        if canonical is None:
            raise SLCConfigError(f"mode must be one of {MODES}, got {self.mode!r}")
        object.__setattr__(self, "mode", canonical)
        for name in ("soc", "use_neg_u_symmetry", "one_sided", "include_onsite"):
            if not isinstance(getattr(self, name), bool):
                raise SLCConfigError(f"{name} must be a boolean")
        amplitudes = _float_tuple(self.amplitudes, "amplitudes")
        if not amplitudes or any(value <= 0 for value in amplitudes):
            raise SLCConfigError("amplitudes must be a non-empty list of positive numbers")
        if len(set(amplitudes)) != len(amplitudes):
            raise SLCConfigError("amplitudes must be distinct")
        object.__setattr__(self, "amplitudes", tuple(sorted(amplitudes)))
        if self.amplitude_unit not in AMPLITUDE_UNITS:
            raise SLCConfigError(f"amplitude_unit must be one of {AMPLITUDE_UNITS}")
        if self.one_sided and self.use_neg_u_symmetry:
            raise SLCConfigError("one_sided and use_neg_u_symmetry are alternative ways to drop -u; pick one")
        for name in ("pair_cutoff", "site_cutoff"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise SLCConfigError(f"{name} must be positive")
            object.__setattr__(self, name, value)
        if not math.isfinite(float(self.eca_radius)) or self.eca_radius < 0:
            raise SLCConfigError("eca_radius must be non-negative")
        object.__setattr__(self, "eca_radius", float(self.eca_radius))
        if self.sqa_axes is not None:
            axes = tuple(_axis(item) for item in self.sqa_axes)
            if not axes:
                raise SLCConfigError("sqa_axes, when given, must not be empty")
            object.__setattr__(self, "sqa_axes", axes)
        if self.magnetic_signs is not None:
            signs = tuple(int(value) for value in self.magnetic_signs)
            if any(value not in (-1, 0, 1) for value in signs):
                raise SLCConfigError("magnetic_signs must contain -1, 0 or +1")
            object.__setattr__(self, "magnetic_signs", signs)
        object.__setattr__(self, "reuse_host_axis", tuple(str(item) for item in self.reuse_host_axis))
        for name in ("symprec", "mag_symprec"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise SLCConfigError(f"{name} must be positive")
            object.__setattr__(self, name, value)
        rslmto = dict(DEFAULT_RSLMTO)
        rslmto.update(dict(self.rslmto or {}))
        missing = [key for key in REQUIRED_RSLMTO if key not in rslmto]
        if missing:
            raise SLCConfigError(
                "rslmto settings must give " + ", ".join(missing)
                + " explicitly (Γ depends strongly on both; see docs/SLC_DESIGN.md §0.2)"
            )
        if int(rslmto["lld"]) < 1:
            raise SLCConfigError("rslmto.lld must be a positive integer")
        rslmto["lld"] = int(rslmto["lld"])
        rslmto["hoh"] = bool(rslmto["hoh"])
        if "nsp" in rslmto:
            nsp = int(rslmto["nsp"])
            allowed = (2, 4) if self.soc else (1,)
            if nsp not in allowed:
                raise SLCConfigError(
                    f"rslmto.nsp={nsp} is not allowed with soc={self.soc} (allowed: {allowed}); "
                    "nsp=2 is collinear+SOC with the spin axis fixed to +z"
                )
            rslmto["nsp"] = nsp
        if str(rslmto.get("recur", "")).lower() == "block":
            # Allowed for reproducing legacy numbers, but recorded loudly.
            rslmto["recur"] = "block"
        object.__setattr__(self, "rslmto", rslmto)

    # ------------------------------------------------------------------ helpers
    @property
    def nsp(self) -> int:
        """RS-LMTO ``nsp`` of every SLC run: 1 without SOC, 4 with SOC.

        ``rslmto.nsp = 2`` (collinear + SOC) is accepted with SOC when every spin
        axis is z (RS-LMTO forces +z for nsp < 3); the host is then used directly.
        """

        if "nsp" in self.rslmto:
            return int(self.rslmto["nsp"])
        return 4 if self.soc else 1

    def amplitudes_alat(self, alat: float) -> tuple[float, ...]:
        """Displacement amplitudes in alat units."""

        if self.amplitude_unit == "alat":
            return self.amplitudes
        if alat <= 0:
            raise SLCConfigError("alat must be positive")
        return tuple(value / alat for value in self.amplitudes)

    def signs_for_displacement(self, neg_u_equivalent: bool) -> tuple[int, ...]:
        """Displacement signs generated for one displacement direction."""

        if self.one_sided:
            return (1,)
        if self.use_neg_u_symmetry and neg_u_equivalent:
            return (1,)
        return (1, -1)

    def to_dict(self) -> dict[str, Any]:
        data: dict[str, Any] = {"schema_version": SLC_CONFIG_SCHEMA}
        for item in fields(self):
            value = getattr(self, item.name)
            if isinstance(value, tuple):
                value = [list(entry) if isinstance(entry, tuple) else entry for entry in value]
            elif isinstance(value, Mapping):
                value = dict(sorted(value.items()))
            data[item.name] = value
        return data

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "SLCConfig":
        payload = dict(data)
        schema = payload.pop("schema_version", SLC_CONFIG_SCHEMA)
        if schema != SLC_CONFIG_SCHEMA:
            raise SLCConfigError(f"unsupported SLC config schema {schema!r}")
        known = {item.name for item in fields(cls)}
        unknown = sorted(set(payload) - known)
        if unknown:
            raise SLCConfigError("unknown SLC config keys: " + ", ".join(unknown))
        for name in ("amplitudes", "reuse_host_axis"):
            if name in payload and payload[name] is not None:
                payload[name] = tuple(payload[name])
        if payload.get("sqa_axes") is not None:
            payload["sqa_axes"] = tuple(tuple(axis) for axis in payload["sqa_axes"])
        if payload.get("magnetic_signs") is not None:
            payload["magnetic_signs"] = tuple(payload["magnetic_signs"])
        return cls(**payload)

    def identity_hash(self) -> str:
        """Scientific hash of the normalized configuration."""

        return scientific_hash(self.to_dict())


__all__ = [
    "AMPLITUDE_UNITS",
    "DEFAULT_RSLMTO",
    "MODES",
    "REQUIRED_RSLMTO",
    "SLCConfig",
    "SLCConfigError",
    "SLC_CONFIG_SCHEMA",
]
