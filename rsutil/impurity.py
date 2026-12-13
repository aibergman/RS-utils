"""Embedded impurities in converged bulk or surface hosts.

Two entry points share one deck builder (:mod:`rsutil.embedding`):

* :func:`prepare_impurity` writes one run directory (``rsutil setup impurity``);
* the impurity *stage* (:func:`prepare_impurity_stage`, :func:`advance_impurity_stage`,
  :func:`impurity_stage_status`, :func:`render_impurity_slurm`,
  :func:`collect_impurity_stage`; ``rsutil impurity ...``) runs the same setup as
  an HT stage with execution evidence, convergence checks and optional automatic
  growth of the self-consistent zone.

Impurity sites are given as an XYZ file (Å, host Cartesian frame) and must be
sites of the host cluster (``clust``).  Every solver setting is inherited from
the host; the deck only changes the embedding keys (see
:mod:`rsutil.embedding.deck`).  Layered hosts (``calctype = 'L'``) are refused:
rslmtoasa has no cluster route for them yet.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

import f90nml

from .campaign.ht17 import _atomic_json
from .core.hashing import hash_file, scientific_hash
from .embedding.deck import EmbeddedSite, embedded_input, make_label, round_alat, type_files
from .embedding.host import EmbeddingHost, HostError, read_embedding_host
from .embedding.namelist import find_key
from .embedding.scf import parse_site_observables
from .embedding.stage import (
    STATE_CONVERGED,
    JobStatus,
    StageError,
    classify_run,
    is_usable,
    render_array,
    summarize_status,
)
from .embedding.zone import ZonePolicy, initial_shells, select_zone, zone_converged

IMPURITY_SETUP_SCHEMA = "rsutil-impurity-setup-v1"
IMPURITY_STAGE_SCHEMA = "rsutil-impurity-stage-v1"
IMPURITY_MANIFEST_FILENAME = "impurity_manifest.json"
IMPURITY_RESULTS_SCHEMA = "rsutil-impurity-results-v1"
STAGE_KIND = "impurity"


@dataclass(frozen=True)
class ImpuritySpec:
    """One bulk or surface impurity setup.

    ``scf_radius`` (Å) or ``scf_shells`` add host sites around the impurities
    to the self-consistent zone; with ``expand`` (stages only) the zone grows by
    one shell while its outermost shell still differs from the host by more than
    ``moment_tolerance`` (μB) or ``charge_tolerance`` (e), up to ``max_shells``.
    ``mixtype=None`` keeps the host's mixing scheme.
    """

    xyz: str | Path
    scf_radius: float = 0.0
    scf_shells: int = 0
    self_steps: int = 100
    mixing_beta: float = 0.1
    mixtype: str | None = None
    expand: bool = False
    max_shells: int = 4
    moment_tolerance: float = 0.01
    charge_tolerance: float = 0.005

    def __post_init__(self) -> None:
        if self.self_steps < 1:
            raise ValueError("self_steps must be a positive integer")
        if not math.isfinite(self.mixing_beta) or not 0 < self.mixing_beta <= 1:
            raise ValueError("mixing_beta must be in (0, 1]")
        if self.mixtype is not None and self.mixtype not in ("linear", "broyden"):
            raise ValueError("mixtype must be 'linear', 'broyden' or None (inherit the host's)")
        self.zone_policy()  # validates the zone settings

    def zone_policy(self) -> ZonePolicy:
        return ZonePolicy(
            scf_radius=float(self.scf_radius),
            scf_shells=int(self.scf_shells),
            expand=bool(self.expand),
            max_shells=int(self.max_shells),
            moment_tolerance=float(self.moment_tolerance),
            charge_tolerance=float(self.charge_tolerance),
        )

    def scf_dict(self) -> dict[str, Any]:
        return {"self_steps": int(self.self_steps), "mixing_beta": float(self.mixing_beta), "mixtype": self.mixtype}


# --------------------------------------------------------------------------- impurity sites
def _xyz_atoms(path: Path) -> list[tuple[str, tuple[float, float, float]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        raise ValueError(f"XYZ file is incomplete: {path}")
    try:
        count = int(lines[0].strip())
    except ValueError as exc:
        raise ValueError("XYZ file must start with the standard atom-count line") from exc
    if count < 1 or len(lines) < count + 2:
        raise ValueError(f"XYZ declares {count} atoms but does not contain that many coordinate rows")
    atoms: list[tuple[str, tuple[float, float, float]]] = []
    for row, line in enumerate(lines[2:2 + count], start=3):
        fields = line.split()
        if len(fields) < 4:
            raise ValueError(f"XYZ row {row} must contain an element and three coordinates")
        element = fields[0].strip()
        if not re.fullmatch(r"[A-Z][a-z]?", element):
            raise ValueError(f"XYZ row {row} must use a chemical element symbol, got {element!r}")
        try:
            xyz = tuple(float(value) for value in fields[1:4])
        except ValueError as exc:
            raise ValueError(f"invalid coordinates on XYZ row {row}") from exc
        if not all(math.isfinite(value) for value in xyz):
            raise ValueError(f"non-finite coordinates on XYZ row {row}")
        atoms.append((element, xyz))  # type: ignore[arg-type]
    return atoms


@dataclass(frozen=True)
class _Impurity:
    element: str
    position_alat: tuple[float, float, float]
    host_label: str


def _impurities(host: EmbeddingHost, xyz: Path) -> list[_Impurity]:
    if host.sites is None:
        raise FileNotFoundError(f"host cluster file is required to select impurity sites: {host.path / 'clust'}")
    result: list[_Impurity] = []
    seen: set[int] = set()
    for element, position in _xyz_atoms(xyz):
        site = host.site_at(tuple(value / host.alat for value in position))  # type: ignore[arg-type]
        if site.index in seen:
            raise ValueError("XYZ file selects the same host site more than once")
        seen.add(site.index)
        result.append(_Impurity(element, round_alat(site.position_alat), site.label))
    return result


def _zone_sites(host: EmbeddingHost, impurities: Sequence[_Impurity], shells: int) -> list[EmbeddedSite]:
    """Impurity sites (``<El>-I###``) followed by zone shells 1..n (``<El>-G###``)."""

    taken = {label.lower() for label in host.labels}
    sites = [
        EmbeddedSite(make_label(item.element, "impurity", number, taken), item.host_label, item.element, item.position_alat, "impurity")
        for number, item in enumerate(impurities, start=1)
    ]
    if shells:
        candidates = [(site.position_alat, site.label) for site in host.sites or ()]
        zone = select_zone(candidates, [item.position_alat for item in impurities], shells_count=shells, exclude=host.is_empty_sphere)
        for number, member in enumerate(zone, start=1):
            element = host.element(member.host_label)
            sites.append(
                EmbeddedSite(make_label(element, "zone", number, taken), member.host_label, element,
                             round_alat(member.position_alat), "zone", member.shell)
            )
    return sites


def _initial_shells(host: EmbeddingHost, impurities: Sequence[_Impurity], policy: ZonePolicy) -> int:
    candidates = [(site.position_alat, site.label) for site in host.sites or ()]
    return initial_shells(policy, candidates, [item.position_alat for item in impurities], alat=host.alat, exclude=host.is_empty_sphere)


# --------------------------------------------------------------------------- atomic seeds
def _generate_element_seed(element: str, work: Path, host_input: f90nml.Namelist, alat: float) -> Path:
    """Generate a neutral atomic seed using the existing Fortran setup worker."""
    from .core.contracts import SetupSpec
    from .setup_runner import FortranSetupRunner

    def _set(group: f90nml.Namelist, name: str, value: Any) -> None:
        group[find_key(group, name) or name] = value

    work.mkdir(parents=True, exist_ok=True)
    lattice_doc = f90nml.Namelist({
        "lattice": {
            "nbulk_bulk": 1, "ntot": 1, "nbas": 1, "nrec": 1,
            "a": [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            "crd": [[0.0], [0.0], [0.0]], "izp": [1], "no": [1],
            "iu": [1], "ib": [1], "irec": [1],
        }
    })
    lattice_path = work / "lattice.nml"
    lattice_doc.write(str(lattice_path), force=True)
    lines = lattice_path.read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if re.match(r"\s*&lattice\b", line, re.I))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip() == "/")
    dimensions = [line for line in lines[start + 1:end] if re.match(r"\s*(nbulk_bulk|ntot|nbas|nrec)\s*=", line, re.I)]
    lines = [line for line in lines if line not in dimensions]
    start = next(i for i, line in enumerate(lines) if re.match(r"\s*&lattice\b", line, re.I))
    lines[start + 1:start + 1] = dimensions
    lattice_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    input_doc = f90nml.Namelist(host_input)
    lattice_key = find_key(input_doc, "lattice")
    atoms_key = find_key(input_doc, "atoms")
    if lattice_key is None or atoms_key is None:
        raise ValueError("host input.nml must contain &lattice and &atoms groups")
    lattice = input_doc[lattice_key]
    _set(lattice, "crystal_sym", "file")
    _set(lattice, "alat", alat)
    _set(lattice, "ntype", 1)
    _set(lattice, "nlay", 0)
    _set(lattice, "nclu", 0)
    _set(lattice, "ct", [3.0])
    _set(lattice, "r2", 9.0)
    _set(input_doc[atoms_key], "label", [element])
    calc_key = find_key(input_doc, "calculation") or "calculation"
    if calc_key not in input_doc:
        input_doc[calc_key] = f90nml.Namelist()
    _set(input_doc[calc_key], "pre_processing", "bravais")
    control_key = find_key(input_doc, "control") or "control"
    if control_key not in input_doc:
        input_doc[control_key] = f90nml.Namelist()
    _set(input_doc[control_key], "calctype", "B")
    input_path = work / "input.nml"
    input_doc.write(str(input_path), force=True)
    run = work / "run"
    result = FortranSetupRunner().run(lattice_path, input_path, SetupSpec(empty_spheres=False), workspace=run)
    if not result.success:
        details = "; ".join(item.message for item in result.diagnostics)
        raise RuntimeError(f"could not generate {element} atomic seed with the setup worker: {details}")
    candidates = [run / f"{element}.nml", run / f"{element}_out.nml"]
    seed = next((candidate for candidate in candidates if candidate.is_file()), None)
    if seed is None:
        raise RuntimeError(f"setup worker did not generate an atom file for {element}")
    return seed


def _seed_sources(host: EmbeddingHost, impurities: Sequence[_Impurity], work: Path) -> dict[str, Path]:
    """Starting potential per impurity element: the host type at the site when the
    element matches, else a host type of that element, else a generated seed."""

    by_element: dict[str, Path] = {}
    for label in host.labels:
        by_element.setdefault(host.element(label).lower(), host.type_files[label])
    seeds: dict[str, Path] = {}
    for item in impurities:
        key = item.element.lower()
        if key in seeds or key in by_element:
            continue
        seeds[key] = _generate_element_seed(item.element, work / item.element, host.input_nml, host.alat)
    return {**by_element, **seeds}


def _site_sources(host: EmbeddingHost, sites: Sequence[EmbeddedSite], seeds: Mapping[str, Path]) -> dict[str, Path]:
    sources: dict[str, Path] = {}
    for site in sites:
        if site.role == "impurity" and site.element.lower() != host.element(site.host_label).lower():
            sources[site.label] = seeds[site.element.lower()]
    return sources


def _write_xyz_selection(path: Path, host: EmbeddingHost, sites: Sequence[EmbeddedSite]) -> None:
    rows = [str(len(sites)), "Generated by rsutil; self-consistent sites in the host Cartesian frame (Å)"]
    rows.extend(
        f"{site.element:<8s} " + " ".join(f"{value * host.alat: .12f}" for value in site.position_alat) for site in sites
    )
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def _write_files(directory: Path, files: Mapping[str, str | Path]) -> dict[str, str]:
    hashes = {}
    for name, content in sorted(files.items()):
        target = directory / name
        if isinstance(content, Path):
            shutil.copyfile(content, target)
        else:
            target.write_text(content, encoding="utf-8")
        hashes[name] = hash_file(target)
    return hashes


# --------------------------------------------------------------------------- one directory
def prepare_impurity(host_dir: str | Path, output_dir: str | Path, spec: ImpuritySpec) -> dict[str, Any]:
    """Write one impurity run directory (the zone of ``spec``, no expansion)."""

    output = Path(output_dir).expanduser().resolve()
    xyz_path = Path(spec.xyz).expanduser().resolve()
    if not Path(host_dir).expanduser().is_dir():
        raise FileNotFoundError(f"host directory does not exist: {host_dir}")
    if not xyz_path.is_file():
        raise FileNotFoundError(f"impurity XYZ file does not exist: {xyz_path}")
    if output.exists():
        raise FileExistsError(f"impurity output directory already exists: {output}")
    try:
        host = read_embedding_host(host_dir)
        preprocessing = host.embed_preprocessing
    except HostError as exc:
        raise ValueError(str(exc)) from exc
    impurities = _impurities(host, xyz_path)
    policy = spec.zone_policy()
    shells = _initial_shells(host, impurities, policy)
    sites = _zone_sites(host, impurities, shells)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{output.name}.impurity-", dir=output.parent))
    try:
        seeds = _seed_sources(host, impurities, temporary / ".rsutil-atomic-seeds")
        files: dict[str, str | Path] = dict(type_files(host, sites, sources=_site_sources(host, sites, seeds)))
        files["input.nml"] = embedded_input(
            host, sites, nstep=spec.self_steps, mixing_beta=spec.mixing_beta, mixtype=spec.mixtype, keep_input=False
        )
        if (host.path / "lattice.nml").is_file():
            files["lattice.nml"] = host.path / "lattice.nml"
        hashes = _write_files(temporary, files)
        shutil.rmtree(temporary / ".rsutil-atomic-seeds", ignore_errors=True)
        _write_xyz_selection(temporary / "impurity_sites.xyz", host, sites)
        manifest = {
            "schema_version": IMPURITY_SETUP_SCHEMA,
            "host_dir": str(host.path),
            "host_type": host.kind,
            "xyz_input": str(xyz_path),
            "scf_radius_angstrom": float(spec.scf_radius),
            "scf_shells": shells,
            "impurity_sites": len(impurities),
            "grown_host_sites": sum(1 for site in sites if site.role == "zone"),
            "nclu": len(sites),
            "fermi": host.fermi,
            "pre_processing": preprocessing,
            "ntype_host": len(host.labels),
            "ntype_impurity": len(host.labels) + len(sites),
            "host_labels": list(host.labels),
            "added_labels": [site.label for site in sites],
            "sites": [site.to_dict() for site in sites],
            "selected_coordinates_alat": [list(site.position_alat) for site in sites],
            "inherited_from_host": _inherited(host),
            "input_hashes": hashes,
        }
        (temporary / "impurity_setup.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(temporary, output)
    except Exception:
        shutil.rmtree(temporary, ignore_errors=True)
        raise
    return manifest


def _inherited(host: EmbeddingHost) -> dict[str, Any]:
    control = host.input_nml.get("control", {})
    hamiltonian = host.input_nml.get("hamiltonian", {})
    keys = {name: control.get(name) for name in ("nsp", "lld", "recur") if control.get(name) is not None}
    keys.update({name: hamiltonian.get(name) for name in hamiltonian})
    return keys


# --------------------------------------------------------------------------- stage
@dataclass(frozen=True)
class ImpurityPreparation:
    stage_root: Path
    manifest_path: Path
    stage_id: str
    materialized: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "stage_root": str(self.stage_root),
            "manifest_path": str(self.manifest_path),
            "stage_id": self.stage_id,
            "materialized": list(self.materialized),
        }


def _now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def load_impurity_stage(stage: str | Path) -> tuple[dict[str, Any], Path]:
    supplied = Path(stage).expanduser().resolve()
    path = supplied / IMPURITY_MANIFEST_FILENAME if supplied.is_dir() else supplied
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise StageError(f"cannot read impurity stage manifest {path}: {exc}") from exc
    if manifest.get("schema_version") != IMPURITY_STAGE_SCHEMA:
        raise StageError(f"{path} is not an impurity stage manifest")
    return manifest, path.parent


def _zone_job(stage_id: str, shells: int, parent: str | None, sites: Sequence[EmbeddedSite]) -> dict[str, Any]:
    return {
        "job_id": scientific_hash({"stage_id": stage_id, "phase": "zone", "shells": shells})[:16],
        "phase": "zone",
        "shells": shells,
        "path": f"jobs/zone/s{shells}",
        "parents": [parent] if parent else [],
        "sites": [site.to_dict() for site in sites],
        "state": "planned",
    }


def prepare_impurity_stage(host_dir: str | Path, spec: ImpuritySpec, destination: str | Path) -> ImpurityPreparation:
    """Create (or resume) an impurity stage under ``destination/<stage_id>``.

    The first zone run is materialized at once; later zone runs appear through
    :func:`advance_impurity_stage` when ``spec.expand`` is set.
    """

    xyz_path = Path(spec.xyz).expanduser().resolve()
    if not xyz_path.is_file():
        raise FileNotFoundError(f"impurity XYZ file does not exist: {xyz_path}")
    host = read_embedding_host(host_dir)
    _ = host.embed_preprocessing  # refuses layered hosts
    impurities = _impurities(host, xyz_path)
    policy = spec.zone_policy()
    shells = _initial_shells(host, impurities, policy)
    identity = {
        "schema": IMPURITY_STAGE_SCHEMA,
        "host_files": dict(host.files),
        "impurities": [[item.element, list(item.position_alat)] for item in impurities],
        "zone": policy.to_dict(),
        "scf": spec.scf_dict(),
    }
    stage_id = scientific_hash(identity)[:16]
    root = Path(destination).expanduser().resolve() / stage_id
    manifest_path = root / IMPURITY_MANIFEST_FILENAME
    if manifest_path.is_file():
        existing, _ = load_impurity_stage(root)
        if existing.get("stage_id") != stage_id:
            raise StageError(f"{root} holds a different impurity stage")
        return ImpurityPreparation(root, manifest_path, stage_id, tuple(advance_impurity_stage(root)))
    if root.exists() and any(root.iterdir()):
        raise StageError(f"stage directory exists without an impurity manifest: {root}")
    root.mkdir(parents=True, exist_ok=True)
    seeds_dir = root / "seeds"
    seeds = _seed_sources(host, impurities, root / ".seed-work")
    stored: dict[str, str] = {}
    for element, path in seeds.items():
        if path.is_relative_to(root / ".seed-work"):
            seeds_dir.mkdir(exist_ok=True)
            target = seeds_dir / f"{element}.nml"
            shutil.copyfile(path, target)
            stored[element] = target.relative_to(root).as_posix()
    shutil.rmtree(root / ".seed-work", ignore_errors=True)
    sites = _zone_sites(host, impurities, shells)
    manifest = {
        "schema_version": IMPURITY_STAGE_SCHEMA,
        "stage_id": stage_id,
        "created_at": _now(),
        "host": {
            "path": str(host.path),
            "kind": host.kind,
            "calctype": host.calctype,
            "files": dict(host.files),
            "alat_angstrom": host.alat,
            "fermi_ry": host.fermi,
            "nsp": host.nsp,
            "labels": list(host.labels),
            "observables": {label: dict(values) for label, values in host.observables.items()},
            "inherited": _inherited(host),
        },
        "xyz": {"path": str(xyz_path), "hash": hash_file(xyz_path)},
        "impurities": [{"element": item.element, "position_alat": list(item.position_alat), "host_label": item.host_label} for item in impurities],
        "zone_policy": policy.to_dict(),
        "scf": spec.scf_dict(),
        "generated_seeds": stored,
        "zone_history": [],
        "jobs": [_zone_job(stage_id, shells, None, sites)],
    }
    _atomic_json(manifest_path, manifest)
    return ImpurityPreparation(root, manifest_path, stage_id, tuple(advance_impurity_stage(root, host=host)))


def _host_for(manifest: Mapping[str, Any]) -> EmbeddingHost:
    host = read_embedding_host(manifest["host"]["path"])
    if dict(host.files) != dict(manifest["host"]["files"]):
        raise StageError("host files changed since the stage was prepared; prepare a new stage")
    return host


def _materialize(root: Path, manifest: Mapping[str, Any], job: dict[str, Any], host: EmbeddingHost) -> None:
    sites = [EmbeddedSite.from_dict(item) for item in job["sites"]]
    seeds = {element: root / path for element, path in manifest["generated_seeds"].items()}
    by_element = {host.element(label).lower(): host.type_files[label] for label in reversed(host.labels)}
    sources = _site_sources(host, sites, {**by_element, **seeds})
    staged_from: dict[str, str] = {}
    if job["parents"]:
        parent = next(item for item in manifest["jobs"] if item["job_id"] == job["parents"][0])
        parent_dir = root / parent["path"]
        for item in parent["sites"]:
            source = parent_dir / f"{item['label']}_out.nml"
            sources[item["label"]] = source
            staged_from[f"{item['label']}.nml"] = hash_file(source)
    scf = manifest["scf"]
    files: dict[str, str | Path] = dict(type_files(host, sites, sources=sources))
    files["input.nml"] = embedded_input(
        host, sites, nstep=scf["self_steps"], mixing_beta=scf["mixing_beta"], mixtype=scf["mixtype"], keep_input=True
    )
    if (host.path / "lattice.nml").is_file():
        files["lattice.nml"] = host.path / "lattice.nml"
    directory = root / job["path"]
    if directory.exists():
        raise StageError(f"job directory already exists: {directory}")
    directory.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{directory.name}.", dir=directory.parent))
    try:
        job["inputs"] = _write_files(staging, files)
        _write_xyz_selection(staging / "impurity_sites.xyz", host, sites)
        os.replace(staging, directory)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    if staged_from:
        job["staged_from_parent"] = staged_from
    job["state"] = "materialized"
    job["materialized_at"] = _now()


def _check_impurity_outputs(job: Mapping[str, Any]) -> Any:
    def check(job_dir: Path) -> tuple[list[str], dict[str, Any]]:
        problems: list[str] = []
        observables = parse_site_observables(job_dir / "report.out")
        for number, site in enumerate(job["sites"], start=1):
            if not (job_dir / f"{site['label']}_out.nml").is_file():
                problems.append(f"{site['label']}_out.nml is missing")
            values = observables.get(number, {})
            if "moment" in values and not math.isfinite(float(values["moment"])):
                problems.append(f"non-finite moment for {site['label']}")
        if len(observables) < len(job["sites"]):
            problems.append(f"report.out lists {len(observables)} atoms, expected {len(job['sites'])}")
        return problems, {}

    return check


def impurity_stage_status(stage: str | Path) -> list[JobStatus]:
    """Status of every zone run, from files only."""

    manifest, root = load_impurity_stage(stage)
    return [
        classify_run(
            root / job["path"],
            stage_id=manifest["stage_id"],
            job_id=job["job_id"],
            phase=job["phase"],
            path=job["path"],
            needs_scf=True,
            output_file="report.out",
            check_outputs=_check_impurity_outputs(job),
            materialized=job["state"] == "materialized",
        )
        for job in manifest["jobs"]
    ]


def _outer_shell(job: Mapping[str, Any], job_dir: Path) -> list[dict[str, Any]]:
    observables = parse_site_observables(job_dir / "report.out")
    shells = [site["shell"] for site in job["sites"] if site["role"] == "zone"]
    if not shells:
        return []
    outer = max(shells)
    return [
        {"label": site["label"], "host_label": site["host_label"], **observables.get(number, {})}
        for number, site in enumerate(job["sites"], start=1)
        if site["role"] == "zone" and site["shell"] == outer
    ]


def advance_impurity_stage(
    stage: str | Path, *, host: EmbeddingHost | None = None, accept_not_converged: bool = False
) -> list[str]:
    """Materialize planned runs; with zone expansion, plan the next shell when
    the newest usable run's outermost shell still differs from the host.

    Returns the ids of newly materialized jobs.
    """

    manifest, root = load_impurity_stage(stage)
    host = host or _host_for(manifest)
    policy = ZonePolicy.from_dict(manifest["zone_policy"])
    created: list[str] = []
    for job in manifest["jobs"]:
        if job["state"] == "planned":
            _materialize(root, manifest, job, host)
            created.append(job["job_id"])
    if not created and policy.expand and not manifest.get("final_job"):
        statuses = {item.job_id: item for item in impurity_stage_status(root)}
        newest = manifest["jobs"][-1]
        status = statuses[newest["job_id"]]
        if is_usable(status, accept_not_converged):
            evaluated = {entry["job_id"] for entry in manifest["zone_history"]}
            outer = _outer_shell(newest, root / newest["path"])
            converged, detail = zone_converged(outer, host.observables, policy)
            if newest["job_id"] not in evaluated:
                manifest["zone_history"].append(
                    {"job_id": newest["job_id"], "shells": newest["shells"], "converged": converged,
                     "accepted_not_converged": status.state != STATE_CONVERGED, **detail}
                )
            if converged:
                manifest["final_job"] = newest["job_id"]
            elif newest["shells"] >= policy.max_shells:
                manifest["final_job"] = newest["job_id"]
                manifest["zone_unconverged"] = True
            else:
                impurities = [_Impurity(item["element"], tuple(item["position_alat"]), item["host_label"]) for item in manifest["impurities"]]  # type: ignore[arg-type]
                sites = _zone_sites(host, impurities, newest["shells"] + 1)
                job = _zone_job(manifest["stage_id"], newest["shells"] + 1, newest["job_id"], sites)
                if status.state != STATE_CONVERGED:
                    job["accepted_parents"] = {newest["job_id"]: status.state}
                manifest["jobs"].append(job)
                _materialize(root, manifest, job, host)
                created.append(job["job_id"])
    elif not created and not policy.expand and not manifest.get("final_job"):
        status = impurity_stage_status(root)[-1]
        if is_usable(status, accept_not_converged):
            manifest["final_job"] = manifest["jobs"][-1]["job_id"]
    _atomic_json(root / IMPURITY_MANIFEST_FILENAME, manifest)
    return created


def render_impurity_slurm(stage: str | Path, *, executable: str | Path | Sequence[str], only_pending: bool = True, **options: Any):
    """Slurm array for the materialized zone runs (pending ones by default)."""

    manifest, root = load_impurity_stage(stage)
    statuses = {item.job_id: item for item in impurity_stage_status(root)}
    jobs = [
        job for job in manifest["jobs"]
        if job["state"] == "materialized" and not (only_pending and statuses[job["job_id"]].state in (STATE_CONVERGED, "not_converged"))
    ]
    if not jobs:
        raise StageError("no pending materialized impurity runs to render")
    return render_array(root, stage_kind=STAGE_KIND, stage_id=manifest["stage_id"], phase="zone", jobs=jobs, executable=executable, **options)


def collect_impurity_stage(
    stage: str | Path, *, accept_not_converged: bool = False, output: str | Path | None = None
) -> dict[str, Any]:
    """Per-site moments and charges of the final zone run, the zone history and
    the status of every run (written to ``output`` as JSON if given)."""

    manifest, root = load_impurity_stage(stage)
    statuses = impurity_stage_status(root)
    by_id = {item.job_id: item for item in statuses}
    final_id = manifest.get("final_job")
    if final_id is None:
        raise StageError("the stage has no final zone run yet (run the pending jobs and `advance`)")
    final = next(job for job in manifest["jobs"] if job["job_id"] == final_id)
    if not is_usable(by_id[final_id], accept_not_converged):
        raise StageError(f"the final zone run is {by_id[final_id].state}")
    observables = parse_site_observables(root / final["path"] / "report.out")
    host_obs = manifest["host"]["observables"]
    sites = []
    for number, site in enumerate(final["sites"], start=1):
        values = dict(observables.get(number, {}))
        reference = host_obs.get(site["host_label"], {})
        entry = {**site, **values}
        if site["role"] == "zone":
            for key in ("moment", "charge_transfer"):
                if key in values and key in reference:
                    entry[f"{key}_minus_host"] = float(values[key]) - float(reference[key])
        sites.append(entry)
    result = {
        "schema_version": IMPURITY_RESULTS_SCHEMA,
        "stage_id": manifest["stage_id"],
        "host": {key: manifest["host"][key] for key in ("path", "kind", "fermi_ry", "nsp", "inherited")},
        "final_job": final_id,
        "shells": final["shells"],
        "zone_converged": not manifest.get("zone_unconverged", False) if ZonePolicy.from_dict(manifest["zone_policy"]).expand else None,
        "zone_history": manifest["zone_history"],
        "accepted_not_converged": by_id[final_id].state != STATE_CONVERGED,
        "scf": by_id[final_id].details.get("scf"),
        "sites": sites,
        "status": summarize_status(statuses),
    }
    if output is not None:
        _atomic_json(Path(output), result)
    return result


__all__ = [
    "IMPURITY_MANIFEST_FILENAME",
    "ImpurityPreparation",
    "ImpuritySpec",
    "advance_impurity_stage",
    "collect_impurity_stage",
    "impurity_stage_status",
    "load_impurity_stage",
    "prepare_impurity",
    "prepare_impurity_stage",
    "render_impurity_slurm",
]
