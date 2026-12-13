"""The self-consistent zone around embedded sites.

The zone is the set of host sites, besides the impurity (or displaced) sites
themselves, that are made self-consistent.  It is given either as a radius
(``scf_radius``, Å) or as a number of neighbour shells (``scf_shells``), where
shell ``n`` holds every candidate at the ``n``-th distinct distance from the
nearest centre.  Empty spheres are never added.

Automatic expansion (:func:`zone_converged`) compares the outermost shell of a
converged run with the host: when its moments or charges still differ by more
than the tolerances, the next run adds one more shell.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable, Mapping, Sequence

Position = tuple[float, float, float]
SHELL_TOLERANCE_ALAT = 1.0e-5


class ZoneError(ValueError):
    """Raised when a zone cannot be built as requested."""


@dataclass(frozen=True)
class ZoneSite:
    position_alat: Position
    host_label: str
    shell: int
    distance_alat: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "position_alat": list(self.position_alat),
            "host_label": self.host_label,
            "shell": self.shell,
            "distance_alat": self.distance_alat,
        }


@dataclass(frozen=True)
class ZonePolicy:
    """How large the self-consistent zone is and whether it grows automatically.

    ``scf_radius`` (Å) and ``scf_shells`` are alternatives (both 0: only the
    centres).  With ``expand`` a converged run whose outermost shell differs
    from the host by more than ``moment_tolerance`` (μB) or
    ``charge_tolerance`` (e) is followed by a run with one more shell, up to
    ``max_shells``.
    """

    scf_radius: float = 0.0
    scf_shells: int = 0
    expand: bool = False
    max_shells: int = 4
    moment_tolerance: float = 0.01
    charge_tolerance: float = 0.005

    def __post_init__(self) -> None:
        if not math.isfinite(self.scf_radius) or self.scf_radius < 0:
            raise ZoneError("scf_radius must be finite and non-negative (Å)")
        if int(self.scf_shells) != self.scf_shells or self.scf_shells < 0:
            raise ZoneError("scf_shells must be a non-negative integer")
        if self.scf_radius > 0 and self.scf_shells > 0:
            raise ZoneError("give scf_radius or scf_shells, not both")
        if self.max_shells < 1:
            raise ZoneError("max_shells must be at least 1")
        if self.moment_tolerance <= 0 or self.charge_tolerance <= 0:
            raise ZoneError("expansion tolerances must be positive")

    def to_dict(self) -> dict[str, Any]:
        return {
            "scf_radius": self.scf_radius,
            "scf_shells": int(self.scf_shells),
            "expand": self.expand,
            "max_shells": int(self.max_shells),
            "moment_tolerance": self.moment_tolerance,
            "charge_tolerance": self.charge_tolerance,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any] | None) -> "ZonePolicy":
        return cls(**dict(data or {}))


def neighbour_shells(
    candidates: Sequence[tuple[Position, str]],
    centers: Sequence[Position],
    *,
    exclude: Callable[[str], bool] = lambda label: False,
) -> list[tuple[float, list[tuple[Position, str]]]]:
    """Candidates grouped by their distance (alat) to the nearest centre.

    Centres themselves and excluded labels are skipped.
    """

    if not centers:
        raise ZoneError("a zone needs at least one centre")
    scored: list[tuple[float, Position, str]] = []
    for position, label in candidates:
        distance = min(math.dist(position, center) for center in centers)
        if distance < SHELL_TOLERANCE_ALAT or exclude(label):
            continue
        scored.append((distance, tuple(float(value) for value in position), label))  # type: ignore[arg-type]
    scored.sort(key=lambda item: (item[0], item[1]))
    shells: list[tuple[float, list[tuple[Position, str]]]] = []
    for distance, position, label in scored:
        if shells and abs(distance - shells[-1][0]) <= SHELL_TOLERANCE_ALAT:
            shells[-1][1].append((position, label))
        else:
            shells.append((distance, [(position, label)]))
    return shells


def shells_within(shells: Sequence[tuple[float, Any]], radius_alat: float) -> int:
    """How many shells lie entirely within ``radius_alat``."""

    return sum(1 for distance, _ in shells if distance <= radius_alat + SHELL_TOLERANCE_ALAT)


def select_zone(
    candidates: Sequence[tuple[Position, str]],
    centers: Sequence[Position],
    *,
    shells_count: int,
    exclude: Callable[[str], bool] = lambda label: False,
) -> list[ZoneSite]:
    """The first ``shells_count`` neighbour shells around ``centers``."""

    if shells_count == 0:
        return []
    shells = neighbour_shells(candidates, centers, exclude=exclude)
    if len(shells) < shells_count:
        raise ZoneError(f"only {len(shells)} neighbour shells are available around the centres, {shells_count} requested")
    zone = []
    for number, (distance, members) in enumerate(shells[:shells_count], start=1):
        zone.extend(ZoneSite(position, label, number, distance) for position, label in members)
    return zone


def initial_shells(
    policy: ZonePolicy,
    candidates: Sequence[tuple[Position, str]],
    centers: Sequence[Position],
    *,
    alat: float,
    exclude: Callable[[str], bool] = lambda label: False,
) -> int:
    """Shell count of the first run for ``policy`` (radius converted to shells)."""

    if policy.scf_shells:
        return int(policy.scf_shells)
    if policy.scf_radius > 0:
        count = shells_within(neighbour_shells(candidates, centers, exclude=exclude), policy.scf_radius / alat)
        if count == 0:
            raise ZoneError("scf_radius selects no host sites; increase it")
        return count
    return 0


def zone_converged(
    outer: Sequence[Mapping[str, Any]],
    host_observables: Mapping[str, Mapping[str, Any]],
    policy: ZonePolicy,
) -> tuple[bool, dict[str, Any]]:
    """Whether the outermost shell has relaxed to the host.

    ``outer`` lists the outermost-shell sites of a run as mappings with
    ``host_label`` and the run's ``moment``/``charge_transfer``.  Sites whose
    host type has no reference values (frozen types of a surface host) are
    skipped; with nothing left to compare the zone is not converged.
    """

    if not outer:
        return False, {"reason": "no self-consistent shell yet"}
    worst_moment = 0.0
    worst_charge = 0.0
    compared = 0
    skipped: set[str] = set()
    for site in outer:
        reference = host_observables.get(site["host_label"])
        if reference is None:
            # e.g. frozen bulk types of a surface host: report.out lists only the
            # self-consistent types, so these sites have no host reference
            skipped.add(str(site["host_label"]))
            continue
        for key, tolerance_key in (("moment", "moment"), ("charge_transfer", "charge")):
            if key in site and key in reference:
                delta = abs(float(site[key]) - float(reference[key]))
                compared += 1
                if tolerance_key == "moment":
                    worst_moment = max(worst_moment, delta)
                else:
                    worst_charge = max(worst_charge, delta)
    if not compared:
        return False, {"reason": "no outer-shell moment or charge can be compared with the host",
                       "skipped_host_labels": sorted(skipped)}
    detail: dict[str, Any] = {"max_moment_deviation": worst_moment, "max_charge_deviation": worst_charge}
    if skipped:
        detail["skipped_host_labels"] = sorted(skipped)
    ok = worst_moment <= policy.moment_tolerance and worst_charge <= policy.charge_tolerance
    detail["reason"] = "outer shell matches the host" if ok else "outer shell still deviates from the host"
    return ok, detail


__all__ = [
    "SHELL_TOLERANCE_ALAT",
    "ZoneError",
    "ZonePolicy",
    "ZoneSite",
    "initial_shells",
    "neighbour_shells",
    "select_zone",
    "shells_within",
    "zone_converged",
]
