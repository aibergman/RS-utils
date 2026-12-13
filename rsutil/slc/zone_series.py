"""Convergence of ECA spin-lattice couplings with the size of the self-consistent zone.

A *zone series* is a directory holding one ECA stage per zone size
(``scf_shells = n0, n0 + 1, ...``) with otherwise identical settings.
:func:`advance_zone_series` drives the newest stage (materializing jobs whose
parents converged) and, once its tensor is complete, compares Γ with the
previous zone::

    δ = max |Γ(n) − Γ(n−1)| / max |Γ(n)|      (over the common keys)

When ``δ ≤ gamma_tolerance`` the series is converged and stage ``n`` is the
result; otherwise stage ``n + 1`` is prepared, warm-started from the converged
potentials of stage ``n`` (see ``prepare_slc_stage(seed_stage=...)``), up to
``max_shells``.  The criterion is on Γ itself because a displacement of
~0.01 alat changes moments by only ~1e-4 μB, so the moment criterion of
:mod:`rsutil.impurity` says nothing about Γ.

Nothing is submitted: render the pending jobs of the active stage with
:func:`render_zone_series_slurm` (or ``rsutil slc zone render-slurm``), run
them, and call ``advance`` again.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from ..campaign.ht17 import _atomic_json
from ..core.hashing import scientific_hash
from .config import SLCConfig
from .generator import PHASES, SLCStageError, advance_slc_stage, prepare_slc_stage, read_host, render_slc_slurm
from .parser import load_stage, stage_status, summarize_status
from .tensor import SLCIncompleteError, SLCTensor, pair_id

ZONE_SERIES_SCHEMA = "rsutil-slc-zone-series-v1"
ZONE_SERIES_FILENAME = "slc_zone_series.json"


@dataclass(frozen=True)
class ZoneSeriesPreparation:
    series_root: Path
    series_id: str
    active_stage: Path

    def to_dict(self) -> dict[str, Any]:
        return {"series_root": str(self.series_root), "series_id": self.series_id, "active_stage": str(self.active_stage)}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def load_zone_series(series: str | Path) -> tuple[dict[str, Any], Path]:
    supplied = Path(series).expanduser().resolve()
    path = supplied / ZONE_SERIES_FILENAME if supplied.is_dir() else supplied
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SLCStageError(f"cannot read zone-series manifest {path}: {exc}") from exc
    if manifest.get("schema_version") != ZONE_SERIES_SCHEMA:
        raise SLCStageError(f"{path} is not an SLC zone-series manifest")
    return manifest, path.parent


def compare_zone_tensors(previous: SLCTensor, current: SLCTensor) -> dict[str, Any]:
    """``δ = max|ΔΓ| / max|Γ(current)|`` on the common keys, with the worst key."""

    common = [key for key in current.keys if key in previous]
    if not common:
        raise SLCStageError("the zone stages share no Γ keys (cutoffs differ?)")
    difference = np.array([current[key] - previous[key] for key in common])
    values = np.array([current[key] for key in common])
    scale = float(np.nanmax(np.abs(values)))
    if not math.isfinite(scale) or scale == 0:
        raise SLCStageError("Γ of the current zone stage is zero or not finite")
    per_key = np.nanmax(np.abs(difference).reshape(len(common), -1), axis=1)
    worst = int(np.argmax(per_key))
    leading = int(np.argmax(np.nanmax(np.abs(values).reshape(len(common), -1), axis=1)))
    leading_index = np.unravel_index(int(np.nanargmax(np.abs(values[leading]))), values[leading].shape)
    return {
        "common_keys": len(common),
        "pairs": len({pair_id(key) for key in common}),
        "max_abs_change": float(per_key[worst]),
        "max_rel_change": float(per_key[worst]) / scale,
        "worst_key": list(common[worst]),
        "gamma_scale": scale,
        "leading_key": list(common[leading]),
        "leading_component": [int(index) for index in leading_index],
        "leading_value": float(values[leading][leading_index]),
        "leading_previous": float(previous[common[leading]][leading_index]),
    }


def prepare_zone_series(
    host_dir: str | Path,
    config: SLCConfig,
    destination: str | Path,
    *,
    gamma_tolerance: float = 0.02,
    max_shells: int = 3,
    warm_start: bool = True,
) -> ZoneSeriesPreparation:
    """Create (or resume) a zone series under ``destination/<series_id>``.

    ``config`` must be an ECA configuration with ``scf_shells`` (the first zone
    size, ≥ 0; ``scf_radius`` is not used in a series).
    """

    if config.mode != "ECA":
        raise SLCStageError("a zone series needs mode='ECA' (sECA has no self-consistent zone)")
    if config.scf_radius > 0:
        raise SLCStageError("give the first zone size as scf_shells in a zone series, not scf_radius")
    if not 0 < gamma_tolerance < 1:
        raise SLCStageError("gamma_tolerance must be in (0, 1)")
    if max_shells <= config.scf_shells:
        raise SLCStageError(f"max_shells ({max_shells}) must exceed the first zone size ({config.scf_shells})")
    host = read_host(host_dir, magnetic_signs=config.magnetic_signs)
    base = config.to_dict()
    base.pop("scf_shells")
    identity = {
        "schema": ZONE_SERIES_SCHEMA,
        "host_files": dict(host.files),
        "config": base,
        "first_shells": config.scf_shells,
        "gamma_tolerance": float(gamma_tolerance),
        "max_shells": int(max_shells),
    }
    series_id = scientific_hash(identity)[:16]
    root = Path(destination).expanduser().resolve() / series_id
    path = root / ZONE_SERIES_FILENAME
    if path.is_file():
        manifest, _ = load_zone_series(root)
        if manifest["series_id"] != series_id:
            raise SLCStageError(f"{root} holds a different zone series")
        return ZoneSeriesPreparation(root, series_id, Path(manifest["members"][-1]["stage_root"]))
    if root.exists() and any(root.iterdir()):
        raise SLCStageError(f"directory exists without a zone-series manifest: {root}")
    root.mkdir(parents=True, exist_ok=True)
    stage = prepare_slc_stage(host_dir, config, root / "stages")
    manifest = {
        "schema_version": ZONE_SERIES_SCHEMA,
        "series_id": series_id,
        "created_at": _now(),
        "host_path": str(host.path),
        "config": config.to_dict(),
        "gamma_tolerance": float(gamma_tolerance),
        "max_shells": int(max_shells),
        "warm_start": bool(warm_start),
        "members": [{"scf_shells": config.scf_shells, "stage_id": stage.stage_id, "stage_root": str(stage.stage_root), "seed": None}],
        "history": [],
        "final_stage": None,
        "converged": None,
    }
    _atomic_json(path, manifest)
    return ZoneSeriesPreparation(root, series_id, stage.stage_root)


def _tensor(stage_root: str | Path, accept_not_converged: bool) -> SLCTensor | None:
    try:
        return SLCTensor.from_stage(stage_root, accept_not_converged=accept_not_converged)
    except SLCIncompleteError:
        return None


def advance_zone_series(series: str | Path, *, accept_not_converged: bool = False) -> dict[str, Any]:
    """Advance the active stage; when it is complete compare Γ with the previous
    zone and either finish the series or prepare the next zone.

    Returns ``{"action": ..., "active_stage": ..., ...}`` where ``action`` is
    ``"materialized"``, ``"waiting"``, ``"next_zone"``, ``"converged"``,
    ``"max_shells"`` or ``"finished"``.
    """

    manifest, root = load_zone_series(series)
    if manifest["final_stage"] is not None:
        return {"action": "finished", "final_stage": manifest["final_stage"], "converged": manifest["converged"]}
    member = manifest["members"][-1]
    created = advance_slc_stage(member["stage_root"], accept_not_converged=accept_not_converged)
    if created:
        return {"action": "materialized", "active_stage": member["stage_root"], "jobs": len(created)}
    tensor = _tensor(member["stage_root"], accept_not_converged)
    if tensor is None:
        return {"action": "waiting", "active_stage": member["stage_root"]}
    report = tensor.validate()
    entry: dict[str, Any] = {
        "scf_shells": member["scf_shells"],
        "stage_id": member["stage_id"],
        "validation_passed": report.passed,
        "accepted_not_converged": len(tensor.diagnostics.get("accepted_not_converged", [])),
    }
    if not any(item["stage_id"] == member["stage_id"] for item in manifest["history"]):
        if len(manifest["members"]) > 1:
            previous = _tensor(manifest["members"][-2]["stage_root"], accept_not_converged)
            if previous is None:
                raise SLCStageError("the previous zone stage is no longer complete")
            entry.update(compare_zone_tensors(previous, tensor))
            entry["converged"] = entry["max_rel_change"] <= manifest["gamma_tolerance"]
        else:
            entry["converged"] = False
            entry["note"] = "first zone: nothing to compare with yet"
        manifest["history"].append(entry)
    entry = next(item for item in manifest["history"] if item["stage_id"] == member["stage_id"])
    if entry["converged"]:
        manifest["final_stage"] = member["stage_root"]
        manifest["converged"] = True
        action = "converged"
    elif member["scf_shells"] >= manifest["max_shells"]:
        manifest["final_stage"] = member["stage_root"]
        manifest["converged"] = False
        action = "max_shells"
    else:
        config = replace(SLCConfig.from_dict(manifest["config"]), scf_shells=member["scf_shells"] + 1)
        seed = member["stage_root"] if manifest["warm_start"] else None
        stage = prepare_slc_stage(manifest["host_path"], config, root / "stages", seed_stage=seed)
        manifest["members"].append(
            {"scf_shells": config.scf_shells, "stage_id": stage.stage_id, "stage_root": str(stage.stage_root), "seed": seed}
        )
        action = "next_zone"
    _atomic_json(root / ZONE_SERIES_FILENAME, manifest)
    result = {"action": action, "active_stage": manifest["members"][-1]["stage_root"], "last": entry}
    if manifest["final_stage"] is not None:
        result["final_stage"] = manifest["final_stage"]
    return result


def zone_series_status(series: str | Path) -> dict[str, Any]:
    """Per-member job summaries, the convergence history and the active stage."""

    manifest, _root = load_zone_series(series)
    members = []
    for member in manifest["members"]:
        statuses = stage_status(member["stage_root"])
        pending = [
            phase for phase in PHASES
            if any(item.phase == phase and item.state in ("missing", "running", "failed", "invalid") for item in statuses)
        ]
        members.append({**member, "summary": summarize_status(statuses), "pending_phases": pending})
    return {
        "series_id": manifest["series_id"],
        "gamma_tolerance": manifest["gamma_tolerance"],
        "max_shells": manifest["max_shells"],
        "members": members,
        "history": manifest["history"],
        "final_stage": manifest["final_stage"],
        "converged": manifest["converged"],
    }


def render_zone_series_slurm(
    series: str | Path, *, executable: str | Path, phase: str | None = None, **options: Any
):
    """Slurm array for the active stage: ``phase`` or the first phase with
    pending materialized jobs."""

    manifest, _root = load_zone_series(series)
    if manifest["final_stage"] is not None:
        raise SLCStageError("the zone series is finished; nothing to render")
    stage_root = manifest["members"][-1]["stage_root"]
    phases = [phase] if phase else list(PHASES)
    for candidate in phases:
        stage, _ = load_stage(stage_root)
        if not any(job["phase"] == candidate and job["state"] == "materialized" for job in stage["jobs"]):
            continue
        try:
            return render_slc_slurm(stage_root, phase=candidate, executable=executable, **options)
        except SLCStageError:
            continue
    raise SLCStageError(f"no pending jobs to render in the active stage {stage_root} (run `advance`)")


def collect_zone_series(
    series: str | Path, *, accept_not_converged: bool = False, output: str | Path | None = None
) -> tuple[SLCTensor, dict[str, Any]]:
    """The tensor of the final stage and the convergence table (written to
    ``output`` as JSON if given)."""

    manifest, _root = load_zone_series(series)
    if manifest["final_stage"] is None:
        raise SLCStageError("the zone series has no final stage yet (run the pending jobs and `advance`)")
    tensor = SLCTensor.from_stage(manifest["final_stage"], accept_not_converged=accept_not_converged)
    tensor.diagnostics["zone_series"] = {
        "series_id": manifest["series_id"],
        "converged": manifest["converged"],
        "gamma_tolerance": manifest["gamma_tolerance"],
        "history": manifest["history"],
    }
    summary = {
        "series_id": manifest["series_id"],
        "final_stage": manifest["final_stage"],
        "final_scf_shells": next(item["scf_shells"] for item in manifest["members"] if item["stage_root"] == manifest["final_stage"]),
        "converged": manifest["converged"],
        "gamma_tolerance": manifest["gamma_tolerance"],
        "history": manifest["history"],
    }
    if output is not None:
        _atomic_json(Path(output), summary)
    return tensor, summary


__all__ = [
    "ZONE_SERIES_FILENAME",
    "ZoneSeriesPreparation",
    "advance_zone_series",
    "collect_zone_series",
    "compare_zone_tensors",
    "load_zone_series",
    "prepare_zone_series",
    "render_zone_series_slurm",
    "zone_series_status",
]
