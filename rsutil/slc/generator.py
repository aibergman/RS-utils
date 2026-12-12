"""Stage generation for finite-displacement spin-lattice couplings.

The SLC stage follows the explicit-stage pattern of ``campaign exchange``
(``docs/SLC_DESIGN.md`` §1): ``prepare`` writes ``slc_manifest.json`` with the
symmetry plan and every planned job, ``advance`` materializes jobs whose
parents converged, ``render_slc_slurm`` writes a Slurm array for one phase, and
nothing is ever submitted, chained or retried automatically.

Phases::

    host_axis  bulk nsp=4 SCF per global spin axis (only with SOC)
    reference  equilibrium impurity run per (axis, site k), u = 0
    displaced  one run per (axis, k, direction, sign, amplitude), each copied
               from the converged reference of its own (axis, k)
"""

from __future__ import annotations

import json
import os
import platform
import re
import shlex
import shutil
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import f90nml
import numpy as np

from ..campaign.ht17 import (
    EXECUTION_SCHEMA_VERSION,
    _atomic_json,
    _atomic_write,
    _command_tokens,
    _executable_tokens,
    _job_name,
    _preamble_lines,
    _safe_directive,
)
from ..core.hashing import hash_file, scientific_hash
from .config import SLCConfig
from .parser import (
    SLC_MANIFEST_FILENAME,
    SLC_STAGE_SCHEMA,
    STATE_CONVERGED,
    is_usable,
    load_stage,
    read_fermi,
    stage_path,
    stage_status,
)
from .symmetry import (
    SLCCrystal,
    SymmetryPlan,
    build_symmetry_plan,
    sites_within,
    triple_keys,
)

PHASES = ("host_axis", "reference", "displaced")
SYMMETRY_FILENAME = "slc_symmetry.json"
RUN_LIST_FILENAME = "slc_run_list.tsv"
SCRIPT_FILENAME = "submit_array.sbatch"
MAX_PAIRS = 100000
MAX_LABEL = 8

#: &lattice keys the generator controls; host values are dropped.
_CONTROLLED_LATTICE = {
    "ntype", "nclu", "inclu", "ct", "njij", "ijpair", "njijk", "ijktrio", "pair_radius",
    "npair_pos", "pair_ri", "pair_rj", "ndisp", "disp_site", "disp_vec",
    "local_strux", "local_radius", "strux_backend", "r2",
}


class SLCStageError(RuntimeError):
    """Raised when an SLC stage cannot be prepared or advanced safely."""


# --------------------------------------------------------------------------- host
@dataclass(frozen=True, eq=False)
class HostCalculation:
    """A converged bulk host run (``calctype='B'``)."""

    path: Path
    input_nml: f90nml.Namelist
    lattice_nml: Mapping[str, Any] | None
    labels: tuple[str, ...]
    izp: tuple[int, ...]
    alat: float
    fermi: float
    nsp: int | None
    type_files: Mapping[str, Path]
    files: Mapping[str, str]
    crystal: SLCCrystal

    def type_symbol(self, label: str) -> str:
        return _type_symbol(self.type_files[label].read_text(encoding="utf-8")) or re.match(r"[A-Z][a-z]?", label).group(0)  # type: ignore[union-attr]


_BUILTIN_LATTICES = {
    "bcc": ([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]], [[0.0, 0.0, 0.0]]),
    "fcc": ([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]], [[0.0, 0.0, 0.0]]),
    "sc": ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[0.0, 0.0, 0.0]]),
}


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def _type_symbol(text: str) -> str | None:
    match = re.search(r"(?im)^\s*symbol\s*=\s*['\"]([^'\"]*)['\"]", text)
    return match.group(1).strip() if match else None


def _magnetic_signs_from_report(report: Path, izp: Sequence[int]) -> tuple[int, ...] | None:
    if not report.is_file():
        return None
    from ..export.uppasd import read_report_spin_moments

    moments = read_report_spin_moments(str(report))
    if not moments:
        return None
    signs = []
    for type_index in izp:
        moment = moments.get(int(type_index))
        if moment is None:
            return None
        signs.append(0 if abs(moment) < 1e-3 else (1 if moment > 0 else -1))
    return tuple(signs)


def read_host(host_dir: str | Path, *, magnetic_signs: Sequence[int] | None = None) -> HostCalculation:
    """Read a converged bulk host directory (``input.nml``, lattice, type files)."""

    host = Path(host_dir).expanduser().resolve()
    input_path = host / "input.nml"
    if not input_path.is_file():
        raise SLCStageError(f"host input.nml is missing: {input_path}")
    input_nml = f90nml.read(str(input_path))
    lattice_group = input_nml.get("lattice", {})
    alat = float(lattice_group.get("alat", 0.0))
    if alat <= 0:
        raise SLCStageError("host &lattice must define a positive alat (Å)")
    control = input_nml.get("control", {})
    calctype = str(control.get("calctype", "B")).strip().upper()
    if calctype != "B":
        raise SLCStageError(f"the SLC host must be a bulk calculation (calctype='B'), found {calctype!r}")
    labels = tuple(str(value).strip() for value in _as_list(input_nml.get("atoms", {}).get("label")))
    if not labels:
        raise SLCStageError("host &atoms must list the type labels")
    lattice_path = host / "lattice.nml"
    crystal_sym = str(lattice_group.get("crystal_sym", "file")).strip().lower()
    files: dict[str, str] = {"input.nml": hash_file(input_path)}
    if lattice_path.is_file():
        lattice_nml = f90nml.read(str(lattice_path))
        files["lattice.nml"] = hash_file(lattice_path)
        rows = np.asarray(lattice_nml["lattice"]["a"], dtype=float).reshape(3, 3)
        crd = np.asarray(lattice_nml["lattice"]["crd"], dtype=float).reshape(-1, 3)
        izp = tuple(int(value) for value in _as_list(lattice_nml["lattice"]["izp"]))
    elif crystal_sym in _BUILTIN_LATTICES:
        lattice_nml = None
        rows_list, crd_list = _BUILTIN_LATTICES[crystal_sym]
        rows, crd = np.asarray(rows_list), np.asarray(crd_list)
        izp = (1,)
    else:
        raise SLCStageError(f"host has no lattice.nml and crystal_sym={crystal_sym!r} is not a supported built-in")
    if len(izp) != len(crd) or any(value < 1 or value > len(labels) for value in izp):
        raise SLCStageError("lattice izp does not match the basis or the &atoms labels")
    type_files: dict[str, Path] = {}
    for label in labels:
        for candidate in (host / f"{label}_out.nml", host / f"{label}.nml"):
            if candidate.is_file():
                type_files[label] = candidate
                files[candidate.name] = hash_file(candidate)
                break
        else:
            raise SLCStageError(f"host type file for {label!r} is missing ({label}_out.nml)")
    signs = tuple(magnetic_signs) if magnetic_signs is not None else _magnetic_signs_from_report(host / "report.out", izp)
    if signs is None:
        signs = (1,) * len(izp)
    if len(signs) != len(izp):
        raise SLCStageError(f"magnetic_signs has {len(signs)} entries for {len(izp)} basis sites")
    crystal = SLCCrystal.from_alat_cartesian(rows, crd, alat=alat, species=izp, signs=signs, labels=[labels[t - 1] for t in izp])
    try:
        fermi = read_fermi(host)
    except Exception as exc:
        raise SLCStageError(f"cannot determine the host Fermi energy: {exc}") from exc
    nsp_value = control.get("nsp")
    return HostCalculation(
        path=host,
        input_nml=input_nml,
        lattice_nml=lattice_nml,
        labels=labels,
        izp=izp,
        alat=alat,
        fermi=fermi,
        nsp=None if nsp_value is None else int(nsp_value),
        type_files=type_files,
        files=dict(sorted(files.items())),
        crystal=crystal,
    )


# --------------------------------------------------------------------------- namelist text
def _fortran_scalar(value: Any) -> str:
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        text = repr(float(value))
        return text if any(char in text for char in ".eE") else text + ".0"
    if value is None:
        raise SLCStageError("cannot write None into a namelist")
    return "'" + str(value).replace("'", "''") + "'"


def _vector(values: Sequence[float]) -> str:
    return ", ".join(f"{float(value):.16e}" for value in values)


def render_group(name: str, items: Iterable[tuple[str, Any]]) -> str:
    """One namelist group with deterministic formatting.

    Values may be scalars, 1-D sequences, or pre-formatted ``RawValue`` strings.
    """

    lines = [f"&{name}"]
    for key, value in items:
        if isinstance(value, RawValue):
            lines.append(f"{key} = {value.text}")
        elif isinstance(value, (list, tuple)):
            if value and isinstance(value[0], (list, tuple)):
                for column, entry in enumerate(value, start=1):
                    lines.append(f"{key}(:, {column}) = " + ", ".join(_fortran_scalar(item) for item in entry))
            else:
                lines.append(f"{key} = " + ", ".join(_fortran_scalar(item) for item in value))
        else:
            lines.append(f"{key} = {_fortran_scalar(value)}")
    lines.append("/")
    return "\n".join(lines) + "\n"


@dataclass(frozen=True)
class RawValue:
    text: str


def _group_items(group: Mapping[str, Any], drop: Iterable[str] = ()) -> list[tuple[str, Any]]:
    dropped = {item.lower() for item in drop}
    return [(str(key).lower(), value) for key, value in group.items() if str(key).lower() not in dropped]


def _set(items: list[tuple[str, Any]], key: str, value: Any) -> None:
    for index, (name, _) in enumerate(items):
        if name == key:
            items[index] = (key, value)
            return
    items.append((key, value))


def render_input(
    host: HostCalculation,
    *,
    lattice_items: Sequence[tuple[str, Any]],
    labels: Sequence[str],
    overrides: Mapping[str, Mapping[str, Any]],
) -> str:
    """Render ``input.nml`` from the host input with overrides per group.

    ``&lattice`` is replaced by ``lattice_items`` (already in the required
    order: size keys first, see design §2.2).  ``&atoms`` gets ``labels``.
    """

    groups: list[tuple[str, list[tuple[str, Any]]]] = []
    for name, group in host.input_nml.items():
        name = str(name).lower()
        if name in ("lattice", "atoms"):
            continue
        groups.append((name, _group_items(group)))
    known = {name for name, _ in groups}
    for name in overrides:
        if name not in known and name not in ("lattice", "atoms"):
            groups.append((name, []))
    text = []
    atoms_items = _group_items(host.input_nml.get("atoms", {}), drop=("label", "database"))
    atoms_items.insert(0, ("database", "./"))
    atoms_items.append(("label", list(labels)))
    text.append(render_group("lattice", lattice_items))
    text.append(render_group("atoms", atoms_items))
    for name, items in groups:
        for key, value in overrides.get(name, {}).items():
            if value is None:
                items[:] = [item for item in items if item[0] != key]
            else:
                _set(items, key, value)
        text.append(render_group(name, items))
    return "".join(text)


def patch_type_file(text: str, *, symbol: str, mom: Sequence[float] | None = None) -> str:
    """Set ``&element symbol`` and (optionally) ``&par mom`` in a type file."""

    lines = text.splitlines()
    group = None
    seen_symbol = False
    seen_mom = False
    par_end = None
    output: list[str] = []
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("&"):
            group = stripped[1:].split()[0].lower() if len(stripped) > 1 else None
        elif stripped == "/":
            if group == "par":
                par_end = len(output)
            group = None
        if group == "element" and re.match(r"^\s*symbol\s*=", line, re.I):
            line = f" symbol = '{symbol}'"
            seen_symbol = True
        if group == "par" and mom is not None and re.match(r"^\s*mom\s*(\(.*?\))?\s*=", line, re.I):
            line = " mom = " + _vector(mom)
            seen_mom = True
        output.append(line)
    if not seen_symbol:
        raise SLCStageError("type file has no &element symbol assignment")
    if mom is not None and not seen_mom:
        if par_end is None:
            raise SLCStageError("type file has no &par group for the moment direction")
        output.insert(par_end, " mom = " + _vector(mom))
    return "\n".join(output) + "\n"


# --------------------------------------------------------------------------- plan helpers
def _impurity_label(element: str, site: int, number: int, taken: set[str]) -> str:
    for candidate in (f"{element}k{site}s{number}", f"{element[:1]}{site}_{number}", f"I{site}_{number}"):
        if len(candidate) <= MAX_LABEL and candidate.lower() not in taken:
            return candidate
    raise SLCStageError("cannot build a unique impurity label within the 8-character limit")


def _alat(vector: np.ndarray, alat: float) -> list[float]:
    return [float(round(value / alat, 14)) + 0.0 for value in vector]


def _family_payload(
    host: HostCalculation, config: SLCConfig, sqa_id: str, axis: Sequence[float], site: int
) -> tuple[dict[str, Any], dict[str, Any]]:
    crystal = host.crystal
    alat = host.alat
    keys = triple_keys(
        crystal,
        [site],
        pair_cutoff=config.pair_cutoff * alat,
        site_cutoff=config.site_cutoff * alat,
        include_onsite=config.include_onsite,
        both_orientations=False,
    )
    if not keys:
        raise SLCStageError(f"no pairs within the cutoffs around site {site}")
    if len(keys) > MAX_PAIRS:
        raise SLCStageError(f"{len(keys)} pairs exceed the RS-LMTO limit of {MAX_PAIRS}")
    pairs = []
    for key in keys:
        ri = crystal.cartesian(key[1], key[2:5])
        rj = crystal.cartesian(key[5], key[6:9])
        pairs.append(
            {
                "key": list(key),
                "ri_alat": _alat(ri, alat),
                "rj_alat": _alat(rj, alat),
                "r_ij_angstrom": float(np.linalg.norm(rj - ri)),
            }
        )
    center = crystal.cartesian(site)
    inclu = sites_within(crystal, center, config.eca_radius * alat) if config.mode == "ECA" else sites_within(crystal, center, 0.0)
    taken = {label.lower() for label in host.labels}
    impurities = []
    for number, (basis, translation, position) in enumerate(inclu):
        host_label = host.labels[host.izp[basis] - 1]
        element = re.match(r"[A-Z][a-z]?", host.type_symbol(host_label) or host_label)
        label = _impurity_label(element.group(0) if element else "X", site, number, taken)
        taken.add(label.lower())
        impurities.append(
            {
                "label": label,
                "host_label": host_label,
                "basis": basis,
                "translation": list(translation),
                "position_alat": _alat(position, alat),
            }
        )
    family_id = f"{sqa_id}-k{site}"
    pair_document = {
        "family_id": family_id,
        "sqa_id": sqa_id,
        "site": site,
        "alat": alat,
        "pair_cutoff_alat": config.pair_cutoff,
        "site_cutoff_alat": config.site_cutoff,
        "pairs": pairs,
    }
    family = {
        "family_id": family_id,
        "sqa_id": sqa_id,
        "axis": [float(value) for value in axis],
        "site": site,
        "site_id": f"k{site}",
        "disp_site_alat": _alat(center, alat),
        "inclu": impurities,
        "n_pairs": len(pairs),
    }
    return family, pair_document


def _check_hopping_shells(host: HostCalculation, config: SLCConfig, site: int) -> None:
    """A displacement must not move a neighbour across the hopping radius sqrt(r2)."""

    r2 = host.input_nml.get("lattice", {}).get("r2")
    if r2 is None:
        return
    radius = float(r2) ** 0.5
    u_max = max(config.amplitudes_alat(host.alat)) * host.alat
    center = host.crystal.cartesian(site)
    for _, _, position in sites_within(host.crystal, center, radius + 2 * u_max + 1e-6):
        distance = float(np.linalg.norm(position - center))
        if distance > 1e-8 and abs(distance - radius) <= u_max + 1e-6:
            raise SLCStageError(
                f"a neighbour of site {site} at {distance:.6f} Å is within the displacement amplitude of the hopping "
                f"radius sqrt(r2) = {radius:.6f} Å; choose r2 away from a neighbour shell"
            )


def _job_id(stage_id: str, payload: Mapping[str, Any]) -> str:
    return scientific_hash({"stage_id": stage_id, **payload})[:16]


def _software() -> dict[str, Any]:
    versions: dict[str, Any] = {"python": platform.python_version(), "numpy": np.__version__}
    try:
        import rsutil

        versions["rsutil"] = getattr(rsutil, "__version__", None)
    except Exception:  # pragma: no cover
        versions["rsutil"] = None
    try:
        import spglib

        versions["spglib"] = getattr(spglib, "__version__", None)
    except Exception:  # pragma: no cover
        versions["spglib"] = None
    versions["f90nml"] = getattr(f90nml, "__version__", None)
    return versions


def _now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


# --------------------------------------------------------------------------- prepare
@dataclass(frozen=True)
class SLCPreparation:
    stage_root: Path
    manifest_path: Path
    stage_id: str
    counts: Mapping[str, int]
    materialized: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "stage_root": str(self.stage_root),
            "manifest_path": str(self.manifest_path),
            "stage_id": self.stage_id,
            "counts": dict(self.counts),
            "materialized": list(self.materialized),
        }


def plan_stage(host_dir: str | Path, config: SLCConfig) -> tuple[HostCalculation, SymmetryPlan, dict[str, Any]]:
    """Build the host model, the symmetry plan and the in-memory manifest (no files)."""

    host = read_host(host_dir, magnetic_signs=config.magnetic_signs)
    if not config.soc and host.nsp not in (None, 1):
        raise SLCStageError(f"soc=False needs a collinear scalar-relativistic host (nsp=1), found nsp={host.nsp}")
    plan = build_symmetry_plan(
        host.crystal,
        soc=config.soc,
        symprec=config.symprec,
        mag_symprec=config.mag_symprec,
        sqa_axes=config.sqa_axes,
    )
    if config.soc and config.nsp == 2:
        if any(axis.sqa_id != "z" for axis in plan.axes):
            raise SLCStageError(
                "rslmto.nsp=2 fixes the spin axis to +z, but this crystal needs the axes "
                + ", ".join(axis.sqa_id for axis in plan.axes) + "; use nsp=4"
            )
        if host.nsp != 2:
            raise SLCStageError(f"rslmto.nsp=2 reuses the host directly, which must be an nsp=2 run (found nsp={host.nsp})")
    symmetry = plan.to_dict()
    stage_identity = {
        "schema": SLC_STAGE_SCHEMA,
        "host_files": host.files,
        "config": config.to_dict(),
        "symmetry_hash": scientific_hash(symmetry),
        "host_fermi": host.fermi,
    }
    stage_id = scientific_hash(stage_identity)[:16]
    amplitudes = config.amplitudes_alat(host.alat)
    families: list[dict[str, Any]] = []
    pair_documents: dict[str, dict[str, Any]] = {}
    jobs: list[dict[str, Any]] = []
    host_axis_jobs: dict[str, str] = {}
    for axis in plan.axes:
        if config.soc and config.nsp == 4 and axis.sqa_id not in config.reuse_host_axis:
            payload = {"phase": "host_axis", "sqa_id": axis.sqa_id}
            job_id = _job_id(stage_id, payload)
            host_axis_jobs[axis.sqa_id] = job_id
            jobs.append(
                {
                    "job_id": job_id,
                    "phase": "host_axis",
                    "sqa_id": axis.sqa_id,
                    "axis": list(axis.axis),
                    "path": f"jobs/host_axis/{axis.sqa_id}",
                    "parents": [],
                    "mode": "SCF",
                    "use_soc": True,
                    "nsp": 4,
                    "labels": list(host.labels),
                    "state": "planned",
                }
            )
    for site_spec in plan.sites:
        axis = plan.axis(site_spec.sqa_id)
        _check_hopping_shells(host, config, site_spec.site)
        family, pair_document = _family_payload(host, config, axis.sqa_id, axis.axis, site_spec.site)
        pair_documents[family["family_id"]] = pair_document
        parent = host_axis_jobs.get(axis.sqa_id)
        reference_payload = {"phase": "reference", "family_id": family["family_id"]}
        reference_id = _job_id(stage_id, reference_payload)
        jobs.append(
            {
                "job_id": reference_id,
                "phase": "reference",
                "family_id": family["family_id"],
                "sqa_id": axis.sqa_id,
                "axis": list(axis.axis),
                "site_k": site_spec.site,
                "path": f"jobs/reference/{axis.sqa_id}/k{site_spec.site}",
                "parents": [parent] if parent else [],
                "mode": config.mode,
                "pre_processing": "newclubulk",
                "use_soc": config.soc,
                "nsp": config.nsp,
                "u_alat": 0.0,
                "sign": 0,
                "disp_site_alat": family["disp_site_alat"],
                "disp_vec_alat": [0.0, 0.0, 0.0],
                "state": "planned",
            }
        )
        family["reference_job"] = reference_id
        families.append(family)
        for spec in site_spec.displacements:
            for amp_index, amplitude in enumerate(amplitudes):
                for sign in config.signs_for_displacement(spec.neg_u_equivalent):
                    payload = {
                        "phase": "displaced",
                        "family_id": family["family_id"],
                        "direction": list(spec.direction),
                        "u_alat": amplitude,
                        "sign": sign,
                        "mode": config.mode,
                    }
                    disp_vec = [sign * amplitude * value for value in spec.direction]
                    tag = ("p" if sign > 0 else "m") + f"a{amp_index}"
                    jobs.append(
                        {
                            "job_id": _job_id(stage_id, payload),
                            "phase": "displaced",
                            "family_id": family["family_id"],
                            "sqa_id": axis.sqa_id,
                            "axis": list(axis.axis),
                            "site_k": site_spec.site,
                            "disp_id": spec.disp_id,
                            "direction": list(spec.direction),
                            "neg_u_equivalent": spec.neg_u_equivalent,
                            "u_alat": amplitude,
                            "u_angstrom": amplitude * host.alat,
                            "amplitude_index": amp_index,
                            "sign": sign,
                            "path": f"jobs/displaced/{axis.sqa_id}/k{site_spec.site}/{spec.disp_id}/{tag}",
                            "parents": [reference_id],
                            "mode": config.mode,
                            "slc_mode": config.mode.lower(),
                            "pre_processing": "newclubulk" if config.mode == "ECA" else "none",
                            "use_soc": config.soc,
                            "nsp": config.nsp,
                            "disp_site_alat": family["disp_site_alat"],
                            "disp_vec_alat": [float(value) for value in disp_vec],
                            "state": "planned",
                        }
                    )
    manifest = {
        "schema_version": SLC_STAGE_SCHEMA,
        "stage_id": stage_id,
        "created_at": _now(),
        "software": _software(),
        "rslmto_commit_expected": config.rslmto_commit,
        "host": {
            "path": str(host.path),
            "files": dict(host.files),
            "alat_angstrom": host.alat,
            "fermi_ry": host.fermi,
            "nsp": host.nsp,
            "labels": list(host.labels),
            "izp": list(host.izp),
            "magnetic_signs": list(host.crystal.signs),
        },
        "config": config.to_dict(),
        "symmetry": {
            "file": SYMMETRY_FILENAME,
            "hash": scientific_hash(symmetry),
            "counts": plan.counts(),
            "space_group": dict(plan.space_group),
            "axes": [axis.to_dict() for axis in plan.axes],
            "sites": [site.to_dict() for site in plan.sites],
        },
        "families": families,
        "jobs": jobs,
    }
    manifest["_pair_documents"] = pair_documents
    manifest["_symmetry"] = symmetry
    return host, plan, manifest


def prepare_slc_stage(
    host_dir: str | Path, config: SLCConfig, destination: str | Path
) -> SLCPreparation:
    """Write the stage manifest and materialize every job that is ready."""

    host, _plan, manifest = plan_stage(host_dir, config)
    pair_documents = manifest.pop("_pair_documents")
    symmetry = manifest.pop("_symmetry")
    root = Path(destination).expanduser().resolve() / manifest["stage_id"]
    manifest_path = root / SLC_MANIFEST_FILENAME
    if manifest_path.is_file():
        existing, _ = load_stage(root)
        if existing.get("stage_id") != manifest["stage_id"]:
            raise SLCStageError(f"{root} holds a different SLC stage")
        materialized = advance_slc_stage(root)
        return SLCPreparation(root, manifest_path, manifest["stage_id"], _counts(existing), tuple(materialized))
    if root.exists() and any(root.iterdir()):
        raise SLCStageError(f"stage directory exists without an SLC manifest: {root}")
    root.mkdir(parents=True, exist_ok=True)
    _atomic_json(root / SYMMETRY_FILENAME, symmetry)
    for family in manifest["families"]:
        relative = f"pairs/{family['sqa_id']}/{family['site_id']}.json"
        path = root / relative
        _atomic_json(path, pair_documents[family["family_id"]])
        family["pairs_file"] = relative
        family["pairs_hash"] = hash_file(path)
    _atomic_json(manifest_path, manifest)
    materialized = advance_slc_stage(root, host=host)
    return SLCPreparation(root, manifest_path, manifest["stage_id"], _counts(manifest), tuple(materialized))


def _counts(manifest: Mapping[str, Any]) -> dict[str, int]:
    counts = {phase: 0 for phase in PHASES}
    for job in manifest["jobs"]:
        counts[job["phase"]] += 1
    return counts


# --------------------------------------------------------------------------- materialization
def _rslmto(config: Mapping[str, Any], key: str) -> Any:
    return config["rslmto"][key]


def _lattice_items(
    host: HostCalculation,
    *,
    config: Mapping[str, Any],
    family: Mapping[str, Any] | None,
    pairs: Mapping[str, Any] | None,
    disp_vec: Sequence[float] | None,
) -> list[tuple[str, Any]]:
    group = host.input_nml.get("lattice", {})
    host_ct = [float(value) for value in _as_list(group.get("ct"))] or [3.0]
    while len(host_ct) < len(host.labels):
        host_ct.append(host_ct[-1])
    impurities = list(family["inclu"]) if family else []
    ct = host_ct[: len(host.labels)] + [host_ct[host.labels.index(item["host_label"])] for item in impurities]
    items: list[tuple[str, Any]] = [("ntype", len(host.labels) + len(impurities))]
    if family is not None:
        items.append(("nclu", len(impurities)))
        items.append(("npair_pos", len(pairs["pairs"])))
    items.extend(_group_items(group, drop=_CONTROLLED_LATTICE))
    items.append(("strux_backend", str(config["rslmto"].get("strux_backend", "legacy"))))
    items.append(("ct", RawValue(", ".join(_fortran_scalar(value) for value in ct))))
    if "r2" in {str(key).lower() for key in group}:
        items.append(("r2", float(group["r2"])))
    if family is not None:
        for number, item in enumerate(impurities, start=1):
            items.append((f"inclu({number}, :)", RawValue(_vector(item["position_alat"]))))
        for number, entry in enumerate(pairs["pairs"], start=1):
            items.append((f"pair_ri({number}, :)", RawValue(_vector(entry["ri_alat"]))))
            items.append((f"pair_rj({number}, :)", RawValue(_vector(entry["rj_alat"]))))
        items.append(("ndisp", 1))
        items.append(("disp_site(1, :)", RawValue(_vector(family["disp_site_alat"]))))
        items.append(("disp_vec(1, :)", RawValue(_vector(disp_vec if disp_vec is not None else (0.0, 0.0, 0.0)))))
        items.append(("local_strux", "site"))
        items.append(("local_radius", float(config["rslmto"].get("local_radius", 0.0))))
    return items


def _common_control(config: Mapping[str, Any], nsp: int) -> dict[str, Any]:
    rslmto = config["rslmto"]
    control = {
        "nsp": nsp,
        "keep_input": True,
        "strict_out_names": True,
        "recur": str(rslmto["recur"]),
        "lld": int(rslmto["lld"]),
    }
    for key in ("intersite_mode", "exchange_integration"):
        if rslmto.get(key) is not None:
            control[key] = str(rslmto[key])
    return control


def _write_job(directory: Path, files: Mapping[str, str | Path]) -> dict[str, str]:
    """Atomically create ``directory`` with ``files`` (text or source paths)."""

    if directory.exists():
        raise SLCStageError(f"job directory already exists: {directory}")
    directory.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{directory.name}.", dir=directory.parent))
    try:
        hashes = {}
        for name, content in sorted(files.items()):
            target = staging / name
            if isinstance(content, Path):
                shutil.copyfile(content, target)
            else:
                target.write_text(content, encoding="utf-8")
            hashes[name] = hash_file(target)
        os.replace(staging, directory)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return hashes


def _host_from_manifest(manifest: Mapping[str, Any]) -> HostCalculation:
    host_info = manifest["host"]
    host = read_host(host_info["path"], magnetic_signs=host_info["magnetic_signs"])
    if host.files != host_info["files"]:
        raise SLCStageError("host files changed since the stage was prepared; prepare a new stage")
    return host


def _type_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def _materialize(
    root: Path,
    manifest: Mapping[str, Any],
    job: dict[str, Any],
    host: HostCalculation,
    families: Mapping[str, dict[str, Any]],
    jobs_by_id: Mapping[str, Mapping[str, Any]],
) -> None:
    config = manifest["config"]
    directory = stage_path(root, job["path"])
    files: dict[str, str | Path] = {}
    if host.path.joinpath("lattice.nml").is_file():
        files["lattice.nml"] = host.path / "lattice.nml"
    axis = job.get("axis") if job.get("use_soc") else None
    phase = job["phase"]
    staged_from: dict[str, str] = {}
    if phase == "host_axis":
        for label in host.labels:
            files[f"{label}.nml"] = patch_type_file(_type_text(host.type_files[label]), symbol=label, mom=axis)
        control = _common_control(config, 4)
        control["calctype"] = "B"
        overrides = {
            "control": control,
            "calculation": {"pre_processing": "bravais", "post_processing": None},
            "self": {"nstep": int(config["rslmto"]["nstep_host_axis"])},
            "mix": {"beta": float(config["rslmto"]["mix_beta"]), "mixtype": str(config["rslmto"]["mixtype"])},
            "hamiltonian": {"hoh": bool(config["rslmto"]["hoh"])},
            "energy": {"fermi": host.fermi},
        }
        files["input.nml"] = render_input(
            host,
            lattice_items=_lattice_items(host, config=config, family=None, pairs=None, disp_vec=None),
            labels=host.labels,
            overrides=overrides,
        )
    else:
        family = families[job["family_id"]]
        pairs = json.loads(stage_path(root, family["pairs_file"]).read_text(encoding="utf-8"))
        if phase == "reference":
            parent_dir = stage_path(root, jobs_by_id[job["parents"][0]]["path"]) if job["parents"] else None

            def host_type(label: str) -> Path:
                if parent_dir is None:
                    return host.type_files[label]
                return parent_dir / f"{label}_out.nml"

            fermi = read_fermi(parent_dir) if parent_dir is not None else host.fermi
            for label in host.labels:
                files[f"{label}.nml"] = patch_type_file(_type_text(host_type(label)), symbol=label, mom=axis)
            for item in family["inclu"]:
                files[f"{item['label']}.nml"] = patch_type_file(_type_text(host_type(item["host_label"])), symbol=item["label"], mom=axis)
            family["fermi_ry"] = fermi
            nstep = int(config["rslmto"]["nstep_eca"])
        else:
            reference = jobs_by_id[job["parents"][0]]
            reference_dir = stage_path(root, reference["path"])
            fermi = float(family["fermi_ry"])
            for label in host.labels:
                files[f"{label}.nml"] = reference_dir / f"{label}.nml"
            for item in family["inclu"]:
                source = reference_dir / f"{item['label']}_out.nml"
                files[f"{item['label']}.nml"] = source
                staged_from[f"{item['label']}.nml"] = hash_file(source)
            nstep = int(config["rslmto"]["nstep_eca"]) if job["mode"] == "ECA" else 1
        control = _common_control(config, int(job["nsp"]))
        control["calctype"] = "I"
        if phase == "displaced":
            control["slc_mode"] = job["slc_mode"]
            if job["mode"] == "ECA" and int(job["nsp"]) >= 3:
                control["density_policy"] = "constrained_spiral"
        calculation = {"pre_processing": job["pre_processing"], "post_processing": "exchange"}
        overrides = {
            "control": control,
            "calculation": calculation,
            "self": {"nstep": nstep},
            "mix": {"beta": float(config["rslmto"]["mix_beta"]), "mixtype": str(config["rslmto"]["mixtype"])},
            "hamiltonian": {"hoh": bool(config["rslmto"]["hoh"])},
            # pinned like rsutil.impurity: an explicit bulk fix_fermi = .false. must not leak in
            "energy": {"fermi": fermi, "fix_fermi": True},
        }
        labels = list(host.labels) + [item["label"] for item in family["inclu"]]
        files["input.nml"] = render_input(
            host,
            lattice_items=_lattice_items(host, config=config, family=family, pairs=pairs, disp_vec=job.get("disp_vec_alat")),
            labels=labels,
            overrides=overrides,
        )
    hashes = _write_job(directory, files)
    job["inputs"] = hashes
    if staged_from:
        job["staged_from_parent"] = staged_from
    job["state"] = "materialized"
    job["materialized_at"] = _now()


def advance_slc_stage(
    stage: str | Path, *, host: HostCalculation | None = None, accept_not_converged: bool = False
) -> list[str]:
    """Materialize every planned job whose parents are ``converged``.

    Returns the ids of newly materialized jobs.  Displaced jobs only ever copy
    the converged reference of their own (axis, k) family.  With
    ``accept_not_converged`` a parent whose outputs are valid but whose SCF
    ended ``converged=F`` is accepted too, provided its residual history passes
    ``parser.scf_acceptance`` (small and not diverging); the acceptance is recorded in the
    child job (``accepted_parents``) and therefore in the manifest.
    """

    manifest, root = load_stage(stage)
    host = host or _host_from_manifest(manifest)
    families = {family["family_id"]: family for family in manifest["families"]}
    jobs_by_id = {job["job_id"]: job for job in manifest["jobs"]}
    status = {item.job_id: item for item in stage_status(root)}
    created: list[str] = []
    for phase in PHASES:
        for job in manifest["jobs"]:
            if job["phase"] != phase or job["state"] != "planned":
                continue
            ready = all(parent in status and is_usable(status[parent], accept_not_converged) for parent in job["parents"])
            if not ready:
                continue
            accepted = {parent: status[parent].state for parent in job["parents"] if status[parent].state != STATE_CONVERGED}
            if accepted:
                job["accepted_parents"] = accepted
            _materialize(root, manifest, job, host, families, jobs_by_id)
            created.append(job["job_id"])
        if created:
            # persist after each phase; jobs of later phases wait for these to run
            _atomic_json(root / SLC_MANIFEST_FILENAME, manifest)
            status = {item.job_id: item for item in stage_status(root)}
    return created


# --------------------------------------------------------------------------- slurm
@dataclass(frozen=True)
class SLCSlurmRender:
    phase: str
    run_list_path: Path
    script_path: Path
    array_size: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "phase": self.phase,
            "run_list_path": str(self.run_list_path),
            "script_path": str(self.script_path),
            "array_size": self.array_size,
        }


_WRAPPER = r'''python - "$COMMAND_JSON" <<'PY'
import json
import os
import socket
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

execution_path = Path(os.environ["RSUTIL_EXECUTION_PATH"])
command = json.loads(sys.argv[1])
identity = {
    "slc_stage_id": os.environ.get("RSUTIL_SLC_STAGE_ID"),
    "job_id": os.environ.get("RSUTIL_SLC_JOB_ID"),
    "phase": os.environ.get("RSUTIL_SLC_PHASE"),
    "array_index": os.environ.get("RSUTIL_SLC_ARRAY_INDEX"),
}
slurm = {key: value for key, value in {
    "job_id": os.environ.get("SLURM_JOB_ID"),
    "array_job_id": os.environ.get("SLURM_ARRAY_JOB_ID"),
    "array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
}.items() if value is not None}
def atomic_record(payload):
    fd, name = tempfile.mkstemp(prefix="." + execution_path.name + ".", dir=str(execution_path.parent), text=True)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(payload, stream, indent=2, sort_keys=True)
            stream.write("\n")
        os.replace(name, execution_path)
    finally:
        if os.path.exists(name):
            os.unlink(name)
base = {
    "schema_version": "%(schema)s",
    "identity": identity,
    "slurm": slurm,
    "command": command,
    "cwd": os.getcwd(),
    "hostname": socket.gethostname(),
    "started_at": datetime.now(timezone.utc).isoformat(),
}
atomic_record({**base, "status": "running", "finished_at": None, "return_code": None, "signal": None})
try:
    with open("rslmto.log", "w", encoding="utf-8") as log:
        return_code = subprocess.run(command, cwd=os.getcwd(), stdout=log, stderr=subprocess.STDOUT, check=False).returncode
    error = None
except OSError as exc:
    return_code = 127
    error = {"type": exc.__class__.__name__, "message": str(exc)}
signal = -return_code if return_code < 0 else None
payload = {**base, "status": "success" if return_code == 0 else "failure",
           "finished_at": datetime.now(timezone.utc).isoformat(), "return_code": return_code, "signal": signal}
if error is not None:
    payload["error"] = error
atomic_record(payload)
raise SystemExit(return_code)
PY
'''


def render_slc_slurm(
    stage: str | Path,
    *,
    phase: str,
    executable: str | Path | Sequence[str],
    launcher: str | Sequence[str] | None = None,
    arguments: Sequence[str] = ("input.nml",),
    only_pending: bool = True,
    job_name: str | None = None,
    partition: str | None = None,
    account: str | None = None,
    time_limit: str | None = None,
    resources: Mapping[str, Any] | None = None,
    environment_preamble: str | Sequence[str] | None = None,
) -> SLCSlurmRender:
    """Render a Slurm array for the materialized jobs of one phase.

    With ``only_pending`` (default) converged jobs are skipped, so the same
    command produces the resubmission list after failures.
    """

    if phase not in PHASES:
        raise ValueError(f"phase must be one of {PHASES}")
    manifest, root = load_stage(stage)
    statuses = {item.job_id: item for item in stage_status(root, phase=phase)}
    jobs = [
        job for job in manifest["jobs"]
        if job["phase"] == phase and job["state"] == "materialized"
        and not (only_pending and statuses.get(job["job_id"]) is not None and statuses[job["job_id"]].converged)
    ]
    if not jobs:
        raise SLCStageError(f"no {'pending ' if only_pending else ''}materialized {phase} jobs to render")
    destination = root / "slurm" / phase
    run_list = destination / RUN_LIST_FILENAME
    script = destination / SCRIPT_FILENAME
    rows = ["array_index\tjob_id\tphase\tpath"]
    for index, job in enumerate(jobs):
        fields = [str(index), job["job_id"], phase, job["path"]]
        if any(any(char in value for char in "\t\r\n") for value in fields):
            raise SLCStageError("run-list fields cannot contain tabs or newlines")
        rows.append("\t".join(fields))
    _atomic_write(run_list, "\n".join(rows) + "\n")
    command = _command_tokens(launcher, required=False, name="launcher") + _executable_tokens(executable) + [str(item) for item in arguments]
    default_name = f"slc-{phase}-{str(manifest['stage_id'])[:8]}"
    directives = [
        f"#SBATCH --job-name={_job_name(job_name or default_name)}",
        f"#SBATCH --array=0-{len(jobs) - 1}",
    ]
    for option, value in (("partition", partition), ("account", account), ("time", time_limit)):
        if value is not None:
            directives.append(f"#SBATCH --{option}={_safe_directive(value, option)}")
    for key, value in (resources or {}).items():
        directives.append(f"#SBATCH --{str(key).replace('_', '-')}={_safe_directive(value, str(key))}")
    lines = ["#!/usr/bin/env bash", *directives, "set -euo pipefail", ""]
    preamble = _preamble_lines(environment_preamble)
    if preamble:
        lines.extend(["# User-supplied environment preamble", *preamble, ""])
    lines.extend(
        [
            f"STAGE_ROOT={shlex.quote(root.as_posix())}",
            f"RUN_LIST={shlex.quote(run_list.as_posix())}",
            'TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"',
            'IFS=$\'\\t\' read -r ARRAY_INDEX JOB_ID PHASE JOB_PATH < <(sed -n "$((TASK_ID + 2))p" "$RUN_LIST")',
            'if [[ -z "${JOB_PATH:-}" || "$ARRAY_INDEX" != "$TASK_ID" ]]; then echo "task $TASK_ID not in run list" >&2; exit 2; fi',
            'RUN_DIR="$STAGE_ROOT/$JOB_PATH"',
            'if [[ ! -d "$RUN_DIR" ]]; then echo "job directory missing: $RUN_DIR" >&2; exit 3; fi',
            "export RSUTIL_SLC_STAGE_ID=" + shlex.quote(str(manifest["stage_id"])),
            'export RSUTIL_SLC_JOB_ID="$JOB_ID"',
            'export RSUTIL_SLC_PHASE="$PHASE"',
            'export RSUTIL_SLC_ARRAY_INDEX="$ARRAY_INDEX"',
            'export RSUTIL_EXECUTION_PATH="$RUN_DIR/rsutil_execution.json"',
            'cd -- "$RUN_DIR"',
            f"COMMAND_JSON={shlex.quote(json.dumps(command, separators=(',', ':')))}",
            _WRAPPER % {"schema": EXECUTION_SCHEMA_VERSION},
        ]
    )
    _atomic_write(script, "\n".join(lines))
    script.chmod(script.stat().st_mode | 0o111)
    return SLCSlurmRender(phase, run_list, script, len(jobs))


__all__ = [
    "HostCalculation",
    "PHASES",
    "SLCPreparation",
    "SLCSlurmRender",
    "SLCStageError",
    "advance_slc_stage",
    "patch_type_file",
    "plan_stage",
    "prepare_slc_stage",
    "read_host",
    "render_group",
    "render_input",
    "render_slc_slurm",
]
