"""Converged host runs that impurity clusters are embedded in.

Host kinds (``&control calctype``) and the RS-LMTO pre-processing that embeds
a cluster (``calctype = 'I'``) in them:

=====  ==============================  ===========================
host   meaning                         impurity pre-processing
=====  ==============================  ===========================
``B``  bulk                            ``newclubulk``
``S``  surface (``buildsurf``)         ``newclusurf`` (rebuilds the
                                       surface from the inherited
                                       ``&lattice`` keys)
``L``  layered/interface               none upstream yet
                                       (``buildinterface`` has no
                                       cluster counterpart)
=====  ==============================  ===========================

Every solver setting of an embedded run is inherited from the host deck; only
the keys of the embedding itself are changed (see :mod:`.deck`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import f90nml

from ..core.hashing import hash_file
from .namelist import as_list, element_of, find_key, type_symbol
from .scf import OutputParseError, parse_site_observables, read_fermi

HOST_KINDS = {"B": "bulk", "S": "surface", "L": "layered"}
EMBED_PREPROCESSING = {"B": "newclubulk", "S": "newclusurf"}
CLUSTER_POSITION_TOLERANCE_ANGSTROM = 2.0e-4


class HostError(ValueError):
    """Raised when a directory is not a usable converged host."""


@dataclass(frozen=True)
class HostSite:
    """One site of the host's real-space cluster (``clust``)."""

    index: int
    position_alat: tuple[float, float, float]
    type_index: int
    label: str


@dataclass(frozen=True, eq=False)
class EmbeddingHost:
    """A converged bulk, surface or layered RS-LMTO run."""

    path: Path
    input_nml: f90nml.Namelist
    calctype: str
    labels: tuple[str, ...]
    alat: float
    fermi: float
    nsp: int
    type_files: Mapping[str, Path]
    files: Mapping[str, str]
    sites: tuple[HostSite, ...] | None
    observables: Mapping[str, Mapping[str, Any]]

    @property
    def kind(self) -> str:
        return HOST_KINDS[self.calctype]

    @property
    def soc(self) -> bool:
        """RS-LMTO: nsp 1 collinear, 2 collinear + SOC (axis z), 3 noncollinear, 4 noncollinear + SOC."""

        return self.nsp in (2, 4)

    @property
    def embed_preprocessing(self) -> str:
        try:
            return EMBED_PREPROCESSING[self.calctype]
        except KeyError:
            raise HostError(
                f"rslmtoasa has no impurity pre-processing for a {self.kind} host (calctype={self.calctype!r}): "
                "only 'newclubulk' (bulk) and 'newclusurf' (surface) exist; a layered host needs an upstream "
                "cluster route for 'buildinterface'"
            ) from None

    def lattice(self) -> Mapping[str, Any]:
        return self.input_nml.get("lattice", {})

    def symbol(self, label: str) -> str:
        return type_symbol(self.type_files[label].read_text(encoding="utf-8")) or label

    def element(self, label: str) -> str:
        return element_of(self.symbol(label))

    def is_empty_sphere(self, label: str) -> bool:
        """``&element atomic_number = 0`` or an ``ES`` symbol."""

        atom = f90nml.read(str(self.type_files[label]))
        element = atom.get("element", {})
        number = element.get("atomic_number")
        if number is not None:
            try:
                return int(number) == 0
            except (TypeError, ValueError):
                pass
        return self.symbol(label).strip().upper().startswith("ES")

    def ct(self) -> list[float]:
        values = [float(value) for value in as_list(self.lattice().get("ct"))] or [3.0]
        while len(values) < len(self.labels):
            values.append(values[-1])
        return values[: len(self.labels)]

    def site_at(self, position_alat: tuple[float, float, float]) -> HostSite:
        """The cluster site at ``position_alat`` (tolerance 2e-4 Å)."""

        if self.sites is None:
            raise HostError(f"the host has no clust file to locate sites in: {self.path}")
        distances = [math.dist(position_alat, site.position_alat) * self.alat for site in self.sites]
        matches = [site for site, distance in zip(self.sites, distances) if distance <= CLUSTER_POSITION_TOLERANCE_ANGSTROM]
        if not matches:
            raise HostError(
                f"position {tuple(round(value * self.alat, 6) for value in position_alat)} Å is not a site of the host "
                f"cluster (nearest {min(distances):.6g} Å)"
            )
        if len(matches) > 1:
            raise HostError("position matches several host sites; the selection is ambiguous")
        return matches[0]


def _cluster_sites(path: Path, labels: tuple[str, ...]) -> tuple[HostSite, ...]:
    """RS-LMTO ``clust``: records of five numbers (x, y, z in alat, type, flag)."""

    sites: list[HostSite] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        try:
            values = [float(value.replace("D", "E").replace("d", "e")) for value in fields]
        except ValueError:
            continue
        if len(values) % 5:
            raise HostError(f"unrecognized clust record in {path}: {line!r}")
        for offset in range(0, len(values), 5):
            x, y, z, typ, _ = values[offset:offset + 5]
            type_index = int(typ)
            if not 1 <= type_index <= len(labels):
                raise HostError(f"clust type {type_index} is outside the {len(labels)} host labels")
            sites.append(HostSite(len(sites), (x, y, z), type_index, labels[type_index - 1]))
    if not sites:
        raise HostError(f"host cluster file contains no sites: {path}")
    return tuple(sites)


def _self_consistent_labels(calctype: str, lattice: Mapping[str, Any], labels: tuple[str, ...]) -> tuple[str, ...]:
    """Labels whose atoms ``report.out`` lists, in order (RS-LMTO's ``nrec`` classes)."""

    if calctype == "B":
        return labels
    nlay = lattice.get(find_key(lattice, "nlay") or "nlay")
    if nlay is None:
        return ()
    return labels[len(labels) - int(nlay):]


def read_embedding_host(host_dir: str | Path) -> EmbeddingHost:
    """Read a converged host directory (``input.nml``, ``<label>_out.nml``,
    optionally ``lattice.nml``, ``clust``, ``fermi.out``, ``report.out``)."""

    host = Path(host_dir).expanduser().resolve()
    input_path = host / "input.nml"
    if not input_path.is_file():
        raise HostError(f"host input.nml is missing: {input_path}")
    input_nml = f90nml.read(str(input_path))
    for group in ("lattice", "atoms", "control"):
        if group not in input_nml:
            raise HostError(f"host input.nml has no &{group} group")
    lattice = input_nml["lattice"]
    alat = float(lattice.get("alat", 0.0))
    if not math.isfinite(alat) or alat <= 0:
        raise HostError("host &lattice must define a positive alat (Å)")
    calctype = str(input_nml["control"].get("calctype", "B")).strip().upper()
    if calctype not in HOST_KINDS:
        raise HostError(f"a host must be a bulk, surface or layered run (calctype B/S/L), found {calctype!r}")
    labels = tuple(str(value).strip() for value in as_list(input_nml["atoms"].get("label")))
    if not labels:
        raise HostError("host &atoms must list the type labels")
    ntype = lattice.get("ntype")
    if ntype is not None and int(ntype) != len(labels):
        raise HostError(f"host declares ntype={ntype} but lists {len(labels)} labels")
    files: dict[str, str] = {"input.nml": hash_file(input_path)}
    if (host / "lattice.nml").is_file():
        files["lattice.nml"] = hash_file(host / "lattice.nml")
    type_files: dict[str, Path] = {}
    for label in labels:
        for candidate in (host / f"{label}_out.nml", host / f"{label}.nml"):
            if candidate.is_file():
                type_files[label] = candidate
                files[candidate.name] = hash_file(candidate)
                break
        else:
            raise HostError(f"host type file for {label!r} is missing ({label}_out.nml)")
    try:
        fermi = read_fermi(host)
    except OutputParseError as exc:
        raise HostError(f"cannot determine the host Fermi energy: {exc}") from exc
    if (host / "fermi.out").is_file():
        files["fermi.out"] = hash_file(host / "fermi.out")
    sites = None
    if (host / "clust").is_file():
        sites = _cluster_sites(host / "clust", labels)
        files["clust"] = hash_file(host / "clust")
    observables: dict[str, Mapping[str, Any]] = {}
    per_atom = parse_site_observables(host / "report.out")
    scf_labels = _self_consistent_labels(calctype, lattice, labels)
    if per_atom and len(per_atom) == len(scf_labels):
        observables = {label: per_atom[number] for number, label in enumerate(scf_labels, start=1)}
    nsp = input_nml["control"].get("nsp")
    return EmbeddingHost(
        path=host,
        input_nml=input_nml,
        calctype=calctype,
        labels=labels,
        alat=alat,
        fermi=fermi,
        nsp=1 if nsp is None else int(nsp),
        type_files=type_files,
        files=dict(sorted(files.items())),
        sites=sites,
        observables=observables,
    )


__all__ = [
    "CLUSTER_POSITION_TOLERANCE_ANGSTROM",
    "EMBED_PREPROCESSING",
    "EmbeddingHost",
    "HOST_KINDS",
    "HostError",
    "HostSite",
    "read_embedding_host",
]
