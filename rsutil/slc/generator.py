"""Stage generation for finite-displacement spin-lattice couplings.

The SLC stage follows the explicit-stage pattern of ``campaign exchange``
(``docs/SLC_DESIGN.md`` §1): ``prepare`` writes ``slc_manifest.json`` with the
symmetry plan and every planned job, ``advance`` materializes jobs whose
parents converged, ``render_slc_slurm`` writes a Slurm array for one phase, and
nothing is ever submitted, chained or retried automatically.

Phases::

    host_axis  bulk nsp=4 SCF per spin axis the host is not converged along
               (only with SOC, when more than one axis is needed or the host
               is nsp=4 along another axis)
    reference  equilibrium impurity run per (axis, site k), u = 0
    displaced  one run per (axis, k, direction, sign, amplitude), each copied
               from the converged reference of its own (axis, k)

The embedded runs are built by :mod:`rsutil.embedding` exactly like
:mod:`rsutil.impurity` runs: every solver setting is inherited from the host
deck (``nsp`` is changed only for derived nsp=4 axis hosts), and the
self-consistent zone of ECA runs is chosen by ``scf_radius``/``scf_shells``.
"""

from __future__ import annotations

import json
import os
import platform
import shutil
import tempfile
from dataclasses import dataclass, fields
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

import f90nml
import numpy as np

from ..campaign.ht17 import _atomic_json
from ..core.hashing import hash_file, scientific_hash
from ..embedding.deck import EmbeddedSite, embedded_input, make_label, round_alat, type_files
from ..embedding.host import EmbeddingHost, HostError, read_embedding_host
from ..embedding.namelist import (
    NamelistError,
    RawValue,
    as_list,
    group_items,
    patch_type_file,
    render_group,
    render_input,
    vector_text,
)
from ..embedding.stage import SlurmRender as SLCSlurmRender
from ..embedding.stage import StageError, render_array
from ..embedding.zone import ZoneError, initial_shells, neighbour_shells, select_zone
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
from .symmetry import SLCCrystal, SymmetryPlan, build_symmetry_plan, sites_within, triple_keys

PHASES = ("host_axis", "reference", "displaced")
SYMMETRY_FILENAME = "slc_symmetry.json"
MAX_PAIRS = 100000
AXIS_TOLERANCE = 1e-6


class SLCStageError(StageError):
    """Raised when an SLC stage cannot be prepared or advanced safely."""


# --------------------------------------------------------------------------- host
@dataclass(frozen=True, eq=False)
class HostCalculation(EmbeddingHost):
    """A converged bulk host run (``calctype='B'``) with its crystal."""

    lattice_nml: Mapping[str, Any] | None
    izp: tuple[int, ...]
    crystal: SLCCrystal
    moment_axis: tuple[float, float, float] | None

    def type_symbol(self, label: str) -> str:
        return self.symbol(label)


_BUILTIN_LATTICES = {
    "bcc": ([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]], [[0.0, 0.0, 0.0]]),
    "fcc": ([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]], [[0.0, 0.0, 0.0]]),
    "sc": ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [[0.0, 0.0, 0.0]]),
}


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


def _moment_axis(base: EmbeddingHost) -> tuple[float, float, float] | None:
    """Common direction (up to sign) of the host's ``&par mom``, if all agree."""

    axis = None
    for label in base.labels:
        mom = f90nml.read(str(base.type_files[label])).get("par", {}).get("mom")
        if mom is None:
            return None
        vector = np.asarray(as_list(mom), dtype=float)
        if vector.shape != (3,) or np.linalg.norm(vector) < 1e-12:
            continue
        vector = vector / np.linalg.norm(vector)
        if axis is None:
            axis = vector
        elif abs(abs(float(axis @ vector)) - 1.0) > AXIS_TOLERANCE:
            return None
    return None if axis is None else tuple(float(value) + 0.0 for value in axis)  # type: ignore[return-value]


def read_host(host_dir: str | Path, *, magnetic_signs: Sequence[int] | None = None) -> HostCalculation:
    """Read a converged bulk host directory (``input.nml``, lattice, type files)."""

    try:
        base = read_embedding_host(host_dir)
    except HostError as exc:
        raise SLCStageError(str(exc)) from exc
    if base.calctype != "B":
        raise SLCStageError(
            f"the SLC host must be a bulk calculation (calctype='B'), found a {base.kind} host; surface and layered "
            "SLC need layer-group symmetry, which rsutil.slc does not implement yet"
        )
    host = base.path
    crystal_sym = str(base.lattice().get("crystal_sym", "file")).strip().lower()
    lattice_path = host / "lattice.nml"
    if lattice_path.is_file():
        lattice_nml = f90nml.read(str(lattice_path))
        rows = np.asarray(lattice_nml["lattice"]["a"], dtype=float).reshape(3, 3)
        crd = np.asarray(lattice_nml["lattice"]["crd"], dtype=float).reshape(-1, 3)
        izp = tuple(int(value) for value in as_list(lattice_nml["lattice"]["izp"]))
    elif crystal_sym in _BUILTIN_LATTICES:
        lattice_nml = None
        rows_list, crd_list = _BUILTIN_LATTICES[crystal_sym]
        rows, crd = np.asarray(rows_list), np.asarray(crd_list)
        izp = (1,)
    else:
        raise SLCStageError(f"host has no lattice.nml and crystal_sym={crystal_sym!r} is not a supported built-in")
    labels = base.labels
    if len(izp) != len(crd) or any(value < 1 or value > len(labels) for value in izp):
        raise SLCStageError("lattice izp does not match the basis or the &atoms labels")
    signs = tuple(magnetic_signs) if magnetic_signs is not None else _magnetic_signs_from_report(host / "report.out", izp)
    if signs is None:
        signs = (1,) * len(izp)
    if len(signs) != len(izp):
        raise SLCStageError(f"magnetic_signs has {len(signs)} entries for {len(izp)} basis sites")
    crystal = SLCCrystal.from_alat_cartesian(rows, crd, alat=base.alat, species=izp, signs=signs, labels=[labels[t - 1] for t in izp])
    return HostCalculation(
        **{item.name: getattr(base, item.name) for item in fields(EmbeddingHost)},
        lattice_nml=lattice_nml,
        izp=izp,
        crystal=crystal,
        moment_axis=_moment_axis(base),
    )


# --------------------------------------------------------------------------- run settings per axis
def _parallel(a: Sequence[float], b: Sequence[float]) -> bool:
    return abs(abs(float(np.dot(a, b))) - 1.0) <= AXIS_TOLERANCE


def axis_runs(host: HostCalculation, plan: SymmetryPlan) -> dict[str, dict[str, Any]]:
    """``nsp`` and source of the host of every spin axis.

    The host's ``nsp`` decides SOC.  Without SOC (nsp 1 or 3) every run uses the
    host directly.  nsp=2 fixes the spin axis to +z: it serves when z is the
    only axis; otherwise every axis gets a derived nsp=4 bulk run.  An nsp=4
    host serves the axis it is converged along; other axes get derived runs.
    """

    runs: dict[str, dict[str, Any]] = {}
    for axis in plan.axes:
        if not host.soc:
            runs[axis.sqa_id] = {"nsp": host.nsp, "source": "host"}
        elif host.nsp == 2:
            only_z = all(_parallel(item.axis, (0.0, 0.0, 1.0)) for item in plan.axes)
            runs[axis.sqa_id] = {"nsp": 2, "source": "host"} if only_z else {"nsp": 4, "source": "host_axis"}
        else:
            own = host.moment_axis is not None and _parallel(axis.axis, host.moment_axis)
            runs[axis.sqa_id] = {"nsp": 4, "source": "host" if own else "host_axis"}
    return runs


# --------------------------------------------------------------------------- plan helpers
def _alat(vector: np.ndarray, alat: float) -> list[float]:
    return [float(round(value / alat, 14)) + 0.0 for value in vector]


def _zone_candidates(
    host: HostCalculation, center: np.ndarray, shells: int, radius: float
) -> list[tuple[tuple[float, float, float], str]]:
    """Lattice sites around ``center`` (Å): enough for ``shells`` shells and ``radius`` Å."""

    center_alat = tuple(_alat(center, host.alat))
    reach = max(radius, host.alat) * 1.05 + 1e-6
    while reach <= 50 * host.alat:
        candidates = [
            (tuple(_alat(position, host.alat)), host.labels[host.izp[basis] - 1])
            for basis, _translation, position in sites_within(host.crystal, center, reach)
        ]
        found = neighbour_shells(candidates, [center_alat], exclude=host.is_empty_sphere)  # type: ignore[list-item]
        if len(found) > shells and found[-1][0] * host.alat > radius:
            return candidates  # type: ignore[return-value]
        reach *= 1.5
    raise SLCStageError("cannot find enough neighbour shells for the self-consistent zone")


def _embedded_sites(host: HostCalculation, config: SLCConfig, site: int) -> list[EmbeddedSite]:
    """The displaced site (``<El>-K001``) and, for ECA, its zone (``<El>-G###``)."""

    center = host.crystal.cartesian(site)
    center_alat = round_alat(_alat(center, host.alat))
    label_k = host.labels[host.izp[site] - 1]
    taken = {label.lower() for label in host.labels}
    element = host.element(label_k)
    sites = [EmbeddedSite(make_label(element, "displaced", 1, taken), label_k, element, center_alat, "displaced")]
    policy = config.zone_policy()
    if config.mode != "ECA" or (policy.scf_radius == 0 and policy.scf_shells == 0):
        return sites
    candidates = _zone_candidates(host, center, policy.scf_shells, policy.scf_radius)
    try:
        shells = initial_shells(policy, candidates, [center_alat], alat=host.alat, exclude=host.is_empty_sphere)
        zone = select_zone(candidates, [center_alat], shells_count=shells, exclude=host.is_empty_sphere)
    except ZoneError as exc:
        raise SLCStageError(str(exc)) from exc
    for number, member in enumerate(zone, start=1):
        element = host.element(member.host_label)
        sites.append(
            EmbeddedSite(make_label(element, "zone", number, taken), member.host_label, element,
                         round_alat(member.position_alat), "zone", member.shell)
        )
    return sites


def _family_payload(
    host: HostCalculation, config: SLCConfig, sqa_id: str, axis: Sequence[float], site: int
) -> tuple[dict[str, Any], dict[str, Any]]:
    crystal = host.crystal
    alat = host.alat
    keys = triple_keys(
        crystal,
        [site],
        pair_cutoff=config.bond_cutoff,
        site_cutoff=config.displacement_cutoff,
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
    family_id = f"{sqa_id}-k{site}"
    pair_document = {
        "family_id": family_id,
        "sqa_id": sqa_id,
        "site": site,
        "alat": alat,
        "bond_cutoff_angstrom": config.bond_cutoff,
        "displacement_cutoff_angstrom": config.displacement_cutoff,
        "pairs": pairs,
    }
    inclu = [item.to_dict() for item in _embedded_sites(host, config, site)]
    family = {
        "family_id": family_id,
        "sqa_id": sqa_id,
        "axis": [float(value) for value in axis],
        "site": site,
        "site_id": f"k{site}",
        "disp_site_alat": _alat(center, alat),
        "inclu": inclu,
        "scf_shells": max([item["shell"] for item in inclu] + [0]),
        "n_pairs": len(pairs),
    }
    return family, pair_document


def _check_hopping_shells(host: HostCalculation, config: SLCConfig, site: int) -> None:
    """A displacement must not move a neighbour across the hopping radius sqrt(r2)."""

    r2 = host.lattice().get("r2")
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


def _inherited(host: EmbeddingHost) -> dict[str, Any]:
    """Solver settings the embedded runs inherit (recorded in the manifest)."""

    control = host.input_nml.get("control", {})
    keys = ("nsp", "lld", "recur", "intersite_mode", "exchange_integration")
    result = {name: control.get(name) for name in keys if control.get(name) is not None}
    result.update({str(name): value for name, value in host.input_nml.get("hamiltonian", {}).items()})
    backend = host.lattice().get("strux_backend")
    if backend is not None:
        result["strux_backend"] = backend
    return result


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
    soc = host.soc
    plan = build_symmetry_plan(
        host.crystal,
        soc=soc,
        symprec=config.symprec,
        mag_symprec=config.mag_symprec,
        sqa_axes=config.sqa_axes,
    )
    runs = axis_runs(host, plan)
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
        if runs[axis.sqa_id]["source"] == "host_axis":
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
        nsp = runs[axis.sqa_id]["nsp"]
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
                "pre_processing": host.embed_preprocessing,
                "use_soc": soc,
                "nsp": nsp,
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
                            "pre_processing": host.embed_preprocessing if config.mode == "ECA" else "none",
                            "use_soc": soc,
                            "nsp": nsp,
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
        "soc": soc,
        "host": {
            "path": str(host.path),
            "files": dict(host.files),
            "alat_angstrom": host.alat,
            "fermi_ry": host.fermi,
            "nsp": host.nsp,
            "moment_axis": None if host.moment_axis is None else list(host.moment_axis),
            "labels": list(host.labels),
            "izp": list(host.izp),
            "magnetic_signs": list(host.crystal.signs),
            "inherited": _inherited(host),
        },
        "axis_runs": runs,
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
    host_dir: str | Path, config: SLCConfig, destination: str | Path, *, seed_stage: str | Path | None = None
) -> SLCPreparation:
    """Write the stage manifest and materialize every job that is ready.

    ``seed_stage`` (optional) is a finished stage of the same host whose converged
    potentials start the SCF runs of this one (warm start): host-axis runs from
    the seed's host-axis outputs, reference runs site by site (matched by
    position) from the seed's reference outputs.  It changes only the starting
    point, so it is recorded but is not part of the stage identity.
    """

    host, _plan, manifest = plan_stage(host_dir, config)
    if seed_stage is not None:
        seed, seed_root = load_stage(seed_stage)
        if dict(seed["host"]["files"]) != dict(host.files):
            raise SLCStageError("the seed stage was prepared from a different host")
        manifest["seed"] = {"stage_root": str(seed_root), "stage_id": seed["stage_id"]}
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
def _slc_array_items(
    family: Mapping[str, Any], pairs: Mapping[str, Any], disp_vec: Sequence[float] | None, embedded: Mapping[str, Any]
) -> list[tuple[str, Any]]:
    items: list[tuple[str, Any]] = []
    for number, entry in enumerate(pairs["pairs"], start=1):
        items.append((f"pair_ri({number}, :)", RawValue(vector_text(entry["ri_alat"]))))
        items.append((f"pair_rj({number}, :)", RawValue(vector_text(entry["rj_alat"]))))
    items.append(("ndisp", 1))
    items.append(("disp_site(1, :)", RawValue(vector_text(family["disp_site_alat"]))))
    items.append(("disp_vec(1, :)", RawValue(vector_text(disp_vec if disp_vec is not None else (0.0, 0.0, 0.0)))))
    items.append(("local_strux", "site"))
    items.append(("local_radius", float(embedded["local_radius"])))
    return items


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
    if dict(host.files) != dict(host_info["files"]):
        raise SLCStageError("host files changed since the stage was prepared; prepare a new stage")
    return host


def _seed_sources(manifest: Mapping[str, Any], job: Mapping[str, Any]) -> dict[str, Path]:
    """Converged potentials of the seed stage for ``job`` (label → ``_out`` file)."""

    seed_info = manifest.get("seed")
    if not seed_info or job["phase"] not in ("host_axis", "reference"):
        return {}
    seed, seed_root = load_stage(seed_info["stage_root"])
    if seed["stage_id"] != seed_info["stage_id"]:
        raise SLCStageError(f"the seed stage at {seed_root} changed")
    match = next(
        (
            item for item in seed["jobs"]
            if item["phase"] == job["phase"] and item["state"] == "materialized"
            and item.get("sqa_id") == job.get("sqa_id") and item.get("family_id") == job.get("family_id")
        ),
        None,
    )
    if match is None:
        return {}
    seed_dir = stage_path(seed_root, match["path"])
    if job["phase"] == "host_axis":
        return {label: seed_dir / f"{label}_out.nml" for label in match["labels"] if (seed_dir / f"{label}_out.nml").is_file()}
    seed_family = next(item for item in seed["families"] if item["family_id"] == job["family_id"])
    family = next(item for item in manifest["families"] if item["family_id"] == job["family_id"])
    by_position = {
        tuple(round(value, 9) for value in item["position_alat"]): item["label"] for item in seed_family["inclu"]
    }
    sources: dict[str, Path] = {}
    for item in family["inclu"]:
        seed_label = by_position.get(tuple(round(value, 9) for value in item["position_alat"]))
        if seed_label is not None and (seed_dir / f"{seed_label}_out.nml").is_file():
            sources[item["label"]] = seed_dir / f"{seed_label}_out.nml"
    return sources


def _materialize(
    root: Path,
    manifest: Mapping[str, Any],
    job: dict[str, Any],
    host: HostCalculation,
    families: Mapping[str, dict[str, Any]],
    jobs_by_id: Mapping[str, Mapping[str, Any]],
) -> None:
    embedded = manifest["config"]["embedded"]
    directory = stage_path(root, job["path"])
    files: dict[str, str | Path] = {}
    if host.path.joinpath("lattice.nml").is_file():
        files["lattice.nml"] = host.path / "lattice.nml"
    axis = job.get("axis") if job.get("use_soc") else None
    phase = job["phase"]
    staged_from: dict[str, str] = {}
    try:
        seeded = _seed_sources(manifest, job)
        if seeded:
            job["seeded_from"] = {name: hash_file(path) for name, path in sorted(seeded.items())}
        if phase == "host_axis":
            for label in host.labels:
                source = seeded.get(label, host.type_files[label])
                files[f"{label}.nml"] = patch_type_file(source.read_text(encoding="utf-8"), symbol=label, mom=axis)
            overrides = {
                "control": {"calctype": "B", "nsp": 4, "keep_input": True, "strict_out_names": True},
                "calculation": {"pre_processing": "bravais", "post_processing": None},
                "self": {"nstep": int(embedded["host_axis_steps"])},
                "energy": {"fermi": host.fermi},
            }
            files["input.nml"] = render_input(
                host.input_nml, lattice_items=group_items(host.lattice()), labels=host.labels, overrides=overrides
            )
        else:
            family = families[job["family_id"]]
            pairs = json.loads(stage_path(root, family["pairs_file"]).read_text(encoding="utf-8"))
            sites = [EmbeddedSite.from_dict(item) for item in family["inclu"]]
            if phase == "reference":
                parent_dir = stage_path(root, jobs_by_id[job["parents"][0]]["path"]) if job["parents"] else None
                if parent_dir is None:
                    host_sources = dict(host.type_files)
                    fermi = host.fermi
                else:
                    host_sources = {label: parent_dir / f"{label}_out.nml" for label in host.labels}
                    fermi = read_fermi(parent_dir)
                sources = {site.label: seeded.get(site.label, host_sources[site.host_label]) for site in sites}
                family["fermi_ry"] = fermi
                nstep = int(embedded["self_steps"])
            else:
                reference_dir = stage_path(root, jobs_by_id[job["parents"][0]]["path"])
                fermi = float(family["fermi_ry"])
                host_sources = {label: reference_dir / f"{label}.nml" for label in host.labels}
                sources = {site.label: reference_dir / f"{site.label}_out.nml" for site in sites}
                staged_from = {f"{label}.nml": hash_file(path) for label, path in sources.items()}
                nstep = int(embedded["self_steps"]) if job["mode"] == "ECA" else 1
            files.update(type_files(host, sites, sources=sources, host_sources=host_sources, mom=axis))
            control: dict[str, Any] = {}
            if int(job["nsp"]) != host.nsp:
                control["nsp"] = int(job["nsp"])  # derived nsp=4 axis host
            for key in ("intersite_mode", "exchange_integration"):
                if embedded.get(key) is not None:
                    control[key] = str(embedded[key])
            if phase == "displaced":
                control["slc_mode"] = job["slc_mode"]
                if job["mode"] == "ECA" and int(job["nsp"]) >= 3:
                    control["density_policy"] = "constrained_spiral"
            files["input.nml"] = embedded_input(
                host,
                sites,
                nstep=nstep,
                mixing_beta=embedded.get("mixing_beta"),
                mixtype=embedded.get("mixtype"),
                keep_input=True,
                post_processing="exchange",
                pre_processing=job["pre_processing"],
                size_items=[("npair_pos", len(pairs["pairs"]))],
                array_items=_slc_array_items(family, pairs, job.get("disp_vec_alat"), embedded),
                control=control,
                fermi=fermi,
            )
    except (HostError, NamelistError) as exc:
        raise SLCStageError(str(exc)) from exc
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
    :func:`rsutil.embedding.scf.scf_acceptance` (small and not diverging); the
    acceptance is recorded in the child job (``accepted_parents``) and therefore
    in the manifest.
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
def render_slc_slurm(
    stage: str | Path,
    *,
    phase: str,
    executable: str | Path | Sequence[str],
    only_pending: bool = True,
    **options: Any,
) -> SLCSlurmRender:
    """Render a Slurm array for the materialized jobs of one phase.

    With ``only_pending`` (default) converged jobs are skipped, so the same
    command produces the resubmission list after failures.  ``options`` are
    those of :func:`rsutil.embedding.stage.render_array` (``launcher``,
    ``partition``, ``account``, ``time_limit``, ``resources``, ...).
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
    return render_array(root, stage_kind="slc", stage_id=str(manifest["stage_id"]), phase=phase, jobs=jobs, executable=executable, **options)


__all__ = [
    "HostCalculation",
    "PHASES",
    "SLCPreparation",
    "SLCSlurmRender",
    "SLCStageError",
    "advance_slc_stage",
    "axis_runs",
    "patch_type_file",
    "plan_stage",
    "prepare_slc_stage",
    "read_host",
    "render_group",
    "render_input",
    "render_slc_slurm",
]
