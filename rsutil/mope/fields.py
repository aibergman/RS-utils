"""Constraining-field runs in RS-LMTO-ASA for a mope spin-configuration plan.

``prepare_fields_stage`` writes one noncollinear job per plan snapshot with a transverse
constraint on every magnetic site; ``collect_fields`` converts the finished jobs into the
keyword arguments of ``mope.codes.rslmto_asa.collect_rslmto_asa_arrays``.
"""

from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

import f90nml
import numpy as np

from ..core.errors import ParserError
from ..core.hashing import hash_file
from ..embedding.namelist import element_of, patch_type_file, render_group, type_symbol
from ..results.parser import parse_run
from .spiral import RY_TO_EV

SCHEMA = "rsutil-mope-fields-v1"
RY_TO_TESLA = 2.35051754997e5
_MANIFEST = "rsutil_mope_fields.json"
_OBSERVATIONS = "mope_observations.json"
_SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
_UNITS = {"spins": "unit", "moments": "mu_B", "constraint_fields": "T", "energy_ev": "eV"}
_CONVENTIONS = {
    "spins": "realized",
    "moments": "rslmto_asa sphere spin moment",
    "constraint_fields": "applied",
    "energy_ev": "physical_total_energy",
}


def _read_plan(path: Path) -> dict:
    try:
        import yaml  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ValueError("reading a mope plan needs PyYAML (pip install pyyaml)") from exc
    with np.load(path, allow_pickle=False) as archive:
        manifest = yaml.safe_load(str(archive["manifest"].item()))
        if manifest.get("format") != "mope-dataset" or manifest.get("version") != 1:
            raise ValueError(f"{path}: not a mope-dataset version 1 file")
        spins = {}
        for snapshot in manifest["snapshots"]:
            channels = snapshot["channels"]
            if "spins" not in channels:
                raise ValueError(f"{path}: snapshot {snapshot['id']!r} has no spins")
            if "displacements" in channels and np.any(np.asarray(archive[channels["displacements"]]) != 0.0):
                raise ValueError(f"{path}: snapshot {snapshot['id']!r} has nonzero displacements (fixed geometry only)")
            spins[str(snapshot["id"])] = np.asarray(archive[channels["spins"]], dtype=float)
        plan = {"species": list(manifest["species"]), "lattice": np.asarray(archive["lattice"], dtype=float),
                "fractional": np.asarray(archive["fractional"], dtype=float), "spins": spins}
    for snapshot_id, array in spins.items():
        if array.shape != (len(plan["species"]), 3):
            raise ValueError(f"{path}: spins of snapshot {snapshot_id!r} have shape {array.shape}")
        if not _SAFE_ID.fullmatch(snapshot_id):
            raise ValueError(f"{path}: snapshot id {snapshot_id!r} is not a safe directory name")
    if not spins:
        raise ValueError(f"{path}: no snapshots")
    return plan


def _as_array(value, shape) -> np.ndarray:
    return np.asarray(value, dtype=float).reshape(shape)


def _read_deck(deck: Path, plan: dict) -> tuple[list[str], list[int]]:
    """Check the deck against the plan; return the type labels and the plan site of each type."""

    input_nml = f90nml.read(str(deck / "input.nml"))
    lat_nml = f90nml.read(str(deck / "lattice.nml"))["lattice"]
    n = len(plan["species"])
    nsp = input_nml.get("control", {}).get("nsp")
    if nsp not in (3, 4):
        raise ValueError(f"constraining fields need a noncollinear deck (&control nsp = 3 or 4), got nsp = {nsp}")
    if "constraints" in input_nml:
        raise ValueError("the deck already has a &constraints group; prepare starts from an unconstrained deck")
    labels = [str(x) for x in np.atleast_1d(input_nml["atoms"]["label"])]
    ntype = input_nml["lattice"].get("ntype")
    if not (len(labels) == ntype == lat_nml.get("nrec") == n):
        raise ValueError(f"types, nrec and plan sites differ: {len(labels)} labels, ntype = {ntype}, nrec = {lat_nml.get('nrec')}, plan {n}")
    ones = list(range(1, n + 1))
    if list(np.atleast_1d(lat_nml["izp"])) != ones or list(np.atleast_1d(lat_nml["irec"])) != ones:
        raise ValueError("each site must be its own RS type and recursion site (izp(i) = irec(i) = i)")
    a = _as_array(lat_nml["a"], (3, 3))
    alat = float(input_nml["lattice"]["alat"])
    if np.abs(alat * a - plan["lattice"]).max() > 1e-4:
        raise ValueError("the deck lattice (alat * a, Angstrom) differs from the plan lattice by more than 1e-4")
    fractional = _as_array(lat_nml["crd"], (n, 3)) @ np.linalg.inv(a)
    diff = fractional[:, None, :] - plan["fractional"][None, :, :]
    diff -= np.round(diff)
    close = np.abs(diff).max(axis=2) < 1e-5
    if not (close.sum(axis=0) == 1).all() or not (close.sum(axis=1) == 1).all():
        raise ValueError("deck sites do not map one-to-one onto the plan sites (tolerance 1e-5 in fractional coordinates)")
    order = [int(j) for j in close.argmax(axis=1)]
    for label, site in zip(labels, order):
        if element_of(label) != plan["species"][site]:
            raise ValueError(f"type {label} is {element_of(label)} but plan site {site} is {plan['species'][site]}")
    return labels, order


def prepare_fields_stage(plan_path, deck_dir, output_dir) -> Path:
    """Write one constrained-field job per plan snapshot plus the stage manifest."""

    plan_path, deck, output = Path(plan_path), Path(deck_dir), Path(output_dir)
    if output.exists():
        raise ValueError(f"output directory {output} already exists")
    plan = _read_plan(plan_path)
    labels, order = _read_deck(deck, plan)
    n = len(labels)
    magnetic = [bool(np.any(spin)) for spin in next(iter(plan["spins"].values()))]
    for snapshot_id, spins in plan["spins"].items():
        if [bool(np.any(spin)) for spin in spins] != magnetic:
            raise ValueError(f"snapshot {snapshot_id!r} has a different set of magnetic sites")
    skip = {f"{label}.nml" for label in labels} | {"input.nml"}
    shared = [p for p in sorted(deck.glob("*.nml")) if p.name not in skip and not p.name.endswith("_out.nml")]
    deck_input = (deck / "input.nml").read_text(encoding="utf-8")
    jobs = []
    for snapshot_id, spins in plan["spins"].items():
        job = output / snapshot_id
        job.mkdir(parents=True)
        for path in shared:
            shutil.copy2(path, job / path.name)
        targets = []
        for label, site in zip(labels, order):
            out_file = deck / f"{label}_out.nml"
            text = (out_file if out_file.is_file() else deck / f"{label}.nml").read_text(encoding="utf-8")
            if np.any(spins[site]):
                text = patch_type_file(text, symbol=type_symbol(text) or "", mom=spins[site])
            (job / f"{label}.nml").write_text(text, encoding="utf-8")
            targets.append([float(x) for x in spins[site]])
        group = render_group("constraints", [("constraints_enable", True), ("constraints_i_cons", 3),
                                             ("constraints_diagnostics", True), ("constraints_mom_ref", targets)])
        (job / "input.nml").write_text(deck_input.rstrip("\n") + "\n" + group, encoding="utf-8")
        jobs.append({"id": snapshot_id, "dir": snapshot_id})
    meta = {
        "schema": SCHEMA,
        "plan": {"file": plan_path.name, "sha256": hash_file(plan_path)},
        "deck": {"input_sha256": hash_file(deck / "input.nml"), "lattice_sha256": hash_file(deck / "lattice.nml")},
        "labels": labels,
        "calculator_order": order,
        "n_sites": n,
        "magnetic": magnetic,
        "jobs": jobs,
    }
    (output / _MANIFEST).write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return output


def _read_diagnostics(path: Path, n: int) -> tuple[np.ndarray, np.ndarray | None, int]:
    """Rows (site order, 20 columns) of the last and the previous controller iteration, and the last iteration number."""

    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            values = line.split()
            if len(values) != 22:
                raise ValueError(f"{path}: expected 22 columns per row, got {len(values)}")
            rows.append([float(v) for v in values])
    if not rows:
        raise ValueError(f"{path}: no data rows")
    data = np.array(rows)

    def iteration(number: int) -> np.ndarray:
        block = data[data[:, 0] == number]
        if sorted(block[:, 1].astype(int)) != list(range(1, n + 1)):
            raise ValueError(f"{path}: iteration {number} does not have exactly one row for each site 1..{n}")
        return block[np.argsort(block[:, 1])][:, 2:]

    numbers = sorted(int(x) for x in set(data[:, 0]))
    previous = iteration(numbers[-2]) if len(numbers) > 1 else None
    return iteration(numbers[-1]), previous, numbers[-1]


def collect_fields(stage_dir, output_dir, *, field_sign) -> Path:
    """Convert the finished jobs of a fields stage into the mope adapter arguments."""

    stage, output = Path(stage_dir), Path(output_dir)
    if field_sign not in (1, -1):
        raise ValueError(f"field_sign must be 1 or -1, got {field_sign!r}")
    if output.exists():
        raise ValueError(f"output directory {output} already exists")
    meta = json.loads((stage / _MANIFEST).read_text(encoding="utf-8"))
    n, order, magnetic = meta["n_sites"], meta["calculator_order"], meta["magnetic"]
    results, bad = {}, []
    for job in meta["jobs"]:
        run = stage / job["dir"]
        try:
            result = parse_run(run)
        except ParserError as exc:
            raise ValueError(f"job {job['id']}: {exc}") from exc
        if result.converged is not True or result.total_energy is None:
            bad.append(job["id"])
        results[job["id"]] = result
    if bad:
        raise ValueError(f"SCF not converged (or no total energy) in jobs: {', '.join(bad)}")
    observations, job_info = {}, {}
    for job in meta["jobs"]:
        run = stage / job["dir"]
        last, previous, number = _read_diagnostics(run / "constraint_diagnostics.dat", n)
        spins, moments, fields = np.zeros((n, 3)), np.zeros(n), np.zeros((n, 3))
        for k in range(n):
            if not magnetic[order[k]]:
                continue
            direction, moment, b_ry = last[k, 3:6], last[k, 6], last[k, 11:14]
            if not moment > 0.0:
                raise ValueError(f"job {job['id']}: type {k + 1} is magnetic in the plan but its moment is {moment}")
            spins[k], moments[k], fields[k] = direction / np.linalg.norm(direction), moment, field_sign * RY_TO_TESLA * b_ry
        observations[job["id"]] = {
            "spins": spins.tolist(), "moments": moments.tolist(), "constraint_fields": fields.tolist(),
            "energy_ev": RY_TO_EV * float(results[job["id"]].total_energy.value),
        }
        job_info[job["id"]] = {
            "last_iteration": number,
            "rms_angle_max": float(last[:, 19].max()),
            "max_field_change_T": None if previous is None else float(RY_TO_TESLA * np.abs(last[:, 11:14] - previous[:, 11:14]).max()),
            "report_sha256": hash_file(run / "report.out"),
            "diagnostics_sha256": hash_file(run / "constraint_diagnostics.dat"),
        }
    provenance = {"schema": SCHEMA, "field_sign": field_sign, "ry2tesla": RY_TO_TESLA,
                  "plan_sha256": meta["plan"]["sha256"], "jobs": job_info}
    payload = {"observations": observations, "stable_site_ids": list(range(n)), "calculator_order": order,
               "units": dict(_UNITS), "conventions": dict(_CONVENTIONS), "provenance": provenance}
    output.mkdir(parents=True)
    path = output / _OBSERVATIONS
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def load_mope_observations(path) -> dict:
    """Read ``mope_observations.json`` as the keyword arguments of ``collect_rslmto_asa_arrays``."""

    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    payload["observations"] = {
        snapshot_id: {name: float(v) if name == "energy_ev" else np.asarray(v, dtype=float) for name, v in channels.items()}
        for snapshot_id, channels in payload["observations"].items()
    }
    return payload
