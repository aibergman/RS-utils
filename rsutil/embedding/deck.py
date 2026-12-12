"""Inputs of an embedded-cluster run (``calctype = 'I'``).

The host deck is inherited unchanged except for the embedding keys:

* ``&lattice``: ``ntype``/``nclu`` (and caller size keys) first, the host's
  other keys, ``ct`` (each new type takes the ``ct`` of the host type at its
  site), ``r2``, ``inclu`` rows, then caller array keys;
* ``&atoms``: host labels followed by the new labels, ``database = './'``;
* ``&calculation``: ``pre_processing`` = ``newclubulk``/``newclusurf``;
* ``&control``: ``calctype = 'I'`` (+ ``keep_input``/``strict_out_names`` for
  stages, so inputs stay untouched and outputs are ``<label>_out.nml``);
* ``&energy``: the host Fermi level with ``fix_fermi = .true.``;
* ``&self nstep`` and ``&mix`` for the embedded SCF (``mixtype`` inherited
  unless given).

Solver settings (``nsp``, ``lld``, ``recur``, ``hoh``, ``ccor``, ...) are
never touched, so an embedded run always matches its host.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

from .host import EmbeddingHost, HostError
from .namelist import RawValue, fortran_scalar, group_items, patch_type_file, render_input, vector_text

MAX_LABEL = 8

#: &lattice keys an embedded deck sets itself; host values are dropped.
CONTROLLED_LATTICE = frozenset({
    "ntype", "nclu", "inclu", "ct", "r2", "njij", "ijpair", "njijk", "ijktrio", "pair_radius",
    "npair_pos", "pair_ri", "pair_rj", "ndisp", "disp_site", "disp_vec", "local_strux", "local_radius",
})
ROLE_KINDS = {"impurity": "I", "zone": "G", "displaced": "K"}


@dataclass(frozen=True)
class EmbeddedSite:
    """One self-consistent site of an embedded cluster (a new type)."""

    label: str
    host_label: str
    element: str
    position_alat: tuple[float, float, float]
    role: str
    shell: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "host_label": self.host_label,
            "element": self.element,
            "position_alat": list(self.position_alat),
            "role": self.role,
            "shell": self.shell,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "EmbeddedSite":
        return cls(
            label=str(data["label"]),
            host_label=str(data["host_label"]),
            element=str(data["element"]),
            position_alat=tuple(float(value) for value in data["position_alat"]),  # type: ignore[arg-type]
            role=str(data["role"]),
            shell=int(data.get("shell", 0)),
        )


def make_label(element: str, role: str, index: int, taken: set[str]) -> str:
    """``<El>-<K><nnn>`` (``K`` = I impurity, G zone, K displaced), ≤ 8 characters."""

    kind = ROLE_KINDS[role]
    for candidate in (f"{element}-{kind}{index:03d}", f"{element[:2]}{kind}{index:04d}", f"{kind}{index:05d}"):
        if len(candidate) <= MAX_LABEL and candidate.lower() not in taken:
            taken.add(candidate.lower())
            return candidate
    raise HostError("cannot build a unique type label within the RS-LMTO eight-character limit")


def round_alat(values: Sequence[float]) -> tuple[float, float, float]:
    return tuple(float(round(float(value), 12)) + 0.0 for value in values)  # type: ignore[return-value]


def lattice_items(
    host: EmbeddingHost,
    sites: Sequence[EmbeddedSite],
    *,
    size_items: Sequence[tuple[str, Any]] = (),
    array_items: Sequence[tuple[str, Any]] = (),
) -> list[tuple[str, Any]]:
    group = host.lattice()
    host_ct = host.ct()
    ct = host_ct + [host_ct[host.labels.index(site.host_label)] for site in sites]
    items: list[tuple[str, Any]] = [("ntype", len(host.labels) + len(sites)), ("nclu", len(sites)), *size_items]
    items.extend(group_items(group, drop=CONTROLLED_LATTICE))
    items.append(("ct", RawValue(", ".join(fortran_scalar(value) for value in ct))))
    if "r2" in {str(key).lower() for key in group}:
        items.append(("r2", float(group["r2"])))
    for number, site in enumerate(sites, start=1):
        items.append((f"inclu({number}, :)", RawValue(vector_text(site.position_alat))))
    items.extend(array_items)
    return items


def embedded_input(
    host: EmbeddingHost,
    sites: Sequence[EmbeddedSite],
    *,
    nstep: int,
    mixing_beta: float | None = None,
    mixtype: str | None = None,
    keep_input: bool = True,
    post_processing: str | None = None,
    pre_processing: str | None = None,
    size_items: Sequence[tuple[str, Any]] = (),
    array_items: Sequence[tuple[str, Any]] = (),
    control: Mapping[str, Any] | None = None,
    fermi: float | None = None,
) -> str:
    """``input.nml`` of an embedded run (see the module docstring).

    ``pre_processing`` overrides the host's embedding route (e.g. ``'none'``
    for frozen-parameter sECA runs).
    """

    if not sites:
        raise HostError("an embedded run needs at least one cluster site")
    labels = [site.label for site in sites]
    every = list(host.labels) + labels
    if len({label.lower() for label in every}) != len(every):
        raise HostError("embedded labels collide with each other or with host labels")
    if any(len(label) > MAX_LABEL for label in labels):
        raise HostError("embedded labels exceed the RS-LMTO eight-character limit")
    control_items: dict[str, Any] = {"calctype": "I"}
    if keep_input:
        control_items.update({"keep_input": True, "strict_out_names": True})
    control_items.update(control or {})
    mix: dict[str, Any] = {}
    if mixing_beta is not None:
        mix["beta"] = float(mixing_beta)
    if mixtype is not None:
        mix["mixtype"] = str(mixtype)
    overrides = {
        "calculation": {"pre_processing": pre_processing or host.embed_preprocessing, "post_processing": post_processing},
        "control": control_items,
        "self": {"nstep": int(nstep)},
        "mix": mix,
        "energy": {"fermi": float(host.fermi if fermi is None else fermi), "fix_fermi": True},
    }
    return render_input(
        host.input_nml,
        lattice_items=lattice_items(host, sites, size_items=size_items, array_items=array_items),
        labels=every,
        overrides=overrides,
    )


def type_files(
    host: EmbeddingHost,
    sites: Sequence[EmbeddedSite],
    *,
    sources: Mapping[str, Path] | None = None,
    host_sources: Mapping[str, Path] | None = None,
    mom: Sequence[float] | None = None,
) -> dict[str, str | Path]:
    """Type files of an embedded run: ``<host label>.nml`` from the host (or
    ``host_sources``) and ``<label>.nml`` for every site from ``sources[label]``
    (a parent run's ``_out``) or else the host type at the site; symbols are
    set to the labels and, with ``mom``, the moment direction."""

    files: dict[str, str | Path] = {}
    for label in host.labels:
        source = (host_sources or {}).get(label, host.type_files[label])
        files[f"{label}.nml"] = patch_type_file(source.read_text(encoding="utf-8"), symbol=label, mom=mom)
        for radial in host.path.glob(f"radial_ground_state_{label}_*.dat"):
            files[radial.name] = radial
    for site in sites:
        source = (sources or {}).get(site.label, host.type_files[site.host_label])
        files[f"{site.label}.nml"] = patch_type_file(source.read_text(encoding="utf-8"), symbol=site.label, mom=mom)
    return files


def inclu_positions(text: str) -> list[tuple[float, float, float]]:
    """``inclu`` rows of a rendered deck (for checks)."""

    rows = []
    for match in re.finditer(r"(?m)^inclu\((\d+), :\) = (.*)$", text):
        rows.append(tuple(float(value) for value in match.group(2).split(",")))
    return rows  # type: ignore[return-value]


__all__ = [
    "CONTROLLED_LATTICE",
    "EmbeddedSite",
    "MAX_LABEL",
    "embedded_input",
    "inclu_positions",
    "lattice_items",
    "make_label",
    "round_alat",
    "type_files",
]
