"""Validated configuration of a finite-displacement spin-lattice coupling (SLC) stage.

The configuration is a frozen, JSON-round-trippable value.  Everything in it is
part of the scientific identity of an SLC stage (see ``docs/SLC_DESIGN.md``),
so changing any field creates a different stage directory.  Operational
settings (Slurm resources, executables) are deliberately absent.

Solver settings (``nsp`` and with it SOC, ``lld``, ``recur``, ``hoh``, ``ccor``,
structure-constant backend, ...) are *not* part of this configuration: every
embedded run inherits them from the host deck, so impurity runs always match
their host.  Only the settings of the embedded runs themselves are given here
(``embedded``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, fields
from typing import Any, Mapping, Sequence

from ..core.hashing import scientific_hash
from ..embedding.zone import ZonePolicy

SLC_CONFIG_SCHEMA = "rsutil-slc-config-v2"

MODES = ("sECA", "ECA")
AMPLITUDE_UNITS = ("alat", "angstrom")
TEXTURES = ("collinear",)

#: Settings of the embedded (impurity-mode) runs and the derived per-axis host
#: runs.  ``mixtype``/``mixing_beta`` of ``None`` keep the host's values;
#: ``intersite_mode``/``exchange_integration`` of ``None`` keep the host's
#: exchange post-processing (they never change the SCF).
DEFAULT_EMBEDDED: Mapping[str, Any] = {
    "self_steps": 40,
    "mixing_beta": None,
    "mixtype": None,
    "host_axis_steps": 60,
    "local_radius": 0.0,
    "intersite_mode": None,
    "exchange_integration": None,
}

#: Former keys, with the reason they are gone or their new name.
_REMOVED = {
    "soc": "SOC follows the host's nsp (2 or 4: with SOC)",
    "rslmto": "solver settings are inherited from the host deck; embedded-run settings go in 'embedded'",
    "pair_cutoff": "renamed bond_cutoff, in Å",
    "site_cutoff": "renamed displacement_cutoff, in Å",
    "eca_radius": "renamed scf_radius, in Å (or use scf_shells)",
    "noncollinear": "use texture='collinear' (noncollinear textures are not supported yet)",
    "reuse_host_axis": "the host is reused automatically for the axis it is converged along",
}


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

    Lengths are in Å; ``amplitudes`` use ``amplitude_unit``.

    * ``bond_cutoff``: longest bond ``|r_j − r_i|`` whose exchange tensor is
      differentiated;
    * ``displacement_cutoff``: largest distance of the displaced atom ``k`` from
      both bond ends (``k ∈ {i, j}`` always included; three-site terms need it
      past the nearest-neighbour distance);
    * ``scf_radius`` / ``scf_shells`` (ECA only): the self-consistent zone
      around the displaced atom, as in :mod:`rsutil.impurity`.
    """

    mode: str = "sECA"
    texture: str = "collinear"
    amplitudes: tuple[float, ...] = (0.01,)
    amplitude_unit: str = "alat"
    use_neg_u_symmetry: bool = False
    one_sided: bool = False
    bond_cutoff: float = 2.9
    displacement_cutoff: float = 2.9
    include_onsite: bool = False
    scf_radius: float = 0.0
    scf_shells: int = 0
    sqa_axes: tuple[tuple[float, float, float], ...] | None = None
    magnetic_signs: tuple[int, ...] | None = None
    symprec: float = 1e-5
    mag_symprec: float = 1e-3
    embedded: Mapping[str, Any] = field(default_factory=dict)
    rslmto_commit: str | None = None

    def __post_init__(self) -> None:
        if self.texture not in TEXTURES:
            raise NotImplementedError(
                f"texture {self.texture!r}: only collinear magnetic textures (FM/AFM/ferrimagnetic, moments along "
                "one axis, which may be x or y with nsp=4) are supported"
            )
        mode = str(self.mode)
        canonical = {item.lower(): item for item in MODES}.get(mode.lower())
        if canonical is None:
            raise SLCConfigError(f"mode must be one of {MODES}, got {self.mode!r}")
        object.__setattr__(self, "mode", canonical)
        for name in ("use_neg_u_symmetry", "one_sided", "include_onsite"):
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
        for name in ("bond_cutoff", "displacement_cutoff"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise SLCConfigError(f"{name} must be positive (Å)")
            object.__setattr__(self, name, value)
        object.__setattr__(self, "scf_radius", float(self.scf_radius))
        object.__setattr__(self, "scf_shells", int(self.scf_shells))
        try:
            self.zone_policy()
        except ValueError as exc:
            raise SLCConfigError(str(exc)) from exc
        if self.mode == "sECA" and (self.scf_radius > 0 or self.scf_shells > 0):
            raise SLCConfigError("sECA freezes every potential: scf_radius/scf_shells need mode='ECA'")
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
        for name in ("symprec", "mag_symprec"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise SLCConfigError(f"{name} must be positive")
            object.__setattr__(self, name, value)
        embedded = dict(DEFAULT_EMBEDDED)
        given = dict(self.embedded or {})
        unknown = sorted(set(given) - set(DEFAULT_EMBEDDED))
        if unknown:
            raise SLCConfigError(
                "unknown embedded settings: " + ", ".join(unknown)
                + " (solver settings such as lld, recur, hoh, nsp are inherited from the host)"
            )
        embedded.update(given)
        for name in ("self_steps", "host_axis_steps"):
            if int(embedded[name]) < 1:
                raise SLCConfigError(f"embedded.{name} must be a positive integer")
            embedded[name] = int(embedded[name])
        if embedded["mixing_beta"] is not None:
            beta = float(embedded["mixing_beta"])
            if not 0 < beta <= 1:
                raise SLCConfigError("embedded.mixing_beta must be in (0, 1]")
            embedded["mixing_beta"] = beta
        if embedded["mixtype"] is not None and embedded["mixtype"] not in ("linear", "broyden"):
            raise SLCConfigError("embedded.mixtype must be 'linear', 'broyden' or null (the host's)")
        embedded["local_radius"] = float(embedded["local_radius"])
        object.__setattr__(self, "embedded", embedded)

    # ------------------------------------------------------------------ helpers
    def zone_policy(self) -> ZonePolicy:
        return ZonePolicy(scf_radius=float(self.scf_radius), scf_shells=int(self.scf_shells))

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
            raise SLCConfigError(f"unsupported SLC config schema {schema!r} (expected {SLC_CONFIG_SCHEMA})")
        removed = sorted(set(payload) & set(_REMOVED))
        if removed:
            raise SLCConfigError("; ".join(f"{key}: {_REMOVED[key]}" for key in removed))
        known = {item.name for item in fields(cls)}
        unknown = sorted(set(payload) - known)
        if unknown:
            raise SLCConfigError("unknown SLC config keys: " + ", ".join(unknown))
        if "amplitudes" in payload and payload["amplitudes"] is not None:
            payload["amplitudes"] = tuple(payload["amplitudes"])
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
    "DEFAULT_EMBEDDED",
    "MODES",
    "SLCConfig",
    "SLCConfigError",
    "SLC_CONFIG_SCHEMA",
    "TEXTURES",
]
