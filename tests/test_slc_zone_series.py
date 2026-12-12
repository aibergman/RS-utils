"""ECA zone series: Γ convergence with the number of self-consistent shells."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from rsutil.core.hashing import hash_file
from rsutil.slc import SLCConfig
from rsutil.slc.generator import SLCStageError, read_host
from rsutil.slc.parser import load_stage, stage_path
from rsutil.slc.zone_series import (
    advance_zone_series,
    collect_zone_series,
    load_zone_series,
    prepare_zone_series,
    render_zone_series_slurm,
    zone_series_status,
)

from .slc_fake import A_FE, TensorModel, run_phase, write_bcc_fe_host


def _config(**overrides):
    values = {"mode": "ECA", "scf_shells": 1, "bond_cutoff": 1.0 * A_FE, "displacement_cutoff": 0.9 * A_FE}
    values.update(overrides)
    return SLCConfig(**values)


def _scale(shells: int) -> float:
    """Γ of the fake code grows towards 1 with the zone: 1.05, 1.005, 1.0005, ..."""

    return 1.0 + 0.5 * 0.1 ** shells


def _run_active(series: Path, host: Path) -> dict:
    """Run the active stage's pending phases with the fake code and advance."""

    manifest, _ = load_zone_series(series)
    member = manifest["members"][-1]
    crystal = read_host(host).crystal
    result = None
    for phase in ("host_axis", "reference", "displaced"):
        run_phase(Path(member["stage_root"]), phase, TensorModel(), crystal, scale=_scale(member["scf_shells"]))
        result = advance_zone_series(series)
    return result


@pytest.fixture()
def host(tmp_path):
    return write_bcc_fe_host(tmp_path / "host")


def test_series_grows_the_zone_until_gamma_is_converged(host, tmp_path):
    prep = prepare_zone_series(host, _config(), tmp_path / "series", gamma_tolerance=0.02, max_shells=4)
    again = prepare_zone_series(host, _config(), tmp_path / "series", gamma_tolerance=0.02, max_shells=4)
    assert again.series_id == prep.series_id  # idempotent
    render = render_zone_series_slurm(prep.series_root, executable="/opt/rslmto.x")
    assert render.phase == "reference" and render.array_size == 1
    actions = [_run_active(prep.series_root, host)["action"] for _ in range(3)]
    assert actions == ["next_zone", "next_zone", "converged"]
    manifest, _ = load_zone_series(prep.series_root)
    history = manifest["history"]
    assert [item["scf_shells"] for item in history] == [1, 2, 3]
    assert history[1]["max_rel_change"] == pytest.approx((1.05 - 1.005) / 1.005, rel=1e-6)
    assert history[2]["max_rel_change"] == pytest.approx((1.005 - 1.0005) / 1.0005, rel=1e-6)
    assert history[2]["leading_value"] / history[2]["leading_previous"] == pytest.approx(1.0005 / 1.005)
    assert advance_zone_series(prep.series_root)["action"] == "finished"
    tensor, summary = collect_zone_series(prep.series_root, output=tmp_path / "zone.json")
    assert summary["final_scf_shells"] == 3 and summary["converged"] is True
    assert tensor.diagnostics["zone_series"]["converged"] is True
    assert json.loads((tmp_path / "zone.json").read_text())["final_stage"] == summary["final_stage"]
    status = zone_series_status(prep.series_root)
    assert [member["scf_shells"] for member in status["members"]] == [1, 2, 3]
    assert all(not member["pending_phases"] for member in status["members"])
    with pytest.raises(SLCStageError, match="finished"):
        render_zone_series_slurm(prep.series_root, executable="/opt/rslmto.x")


def test_next_zone_is_warm_started_from_the_previous_one(host, tmp_path):
    prep = prepare_zone_series(host, _config(), tmp_path / "series", max_shells=3)
    assert _run_active(prep.series_root, host)["action"] == "next_zone"
    manifest, _ = load_zone_series(prep.series_root)
    first, second = manifest["members"]
    assert second["seed"] == first["stage_root"] and second["scf_shells"] == 2
    seed, seed_root = load_stage(first["stage_root"])
    stage, root = load_stage(second["stage_root"])
    reference = next(job for job in stage["jobs"] if job["phase"] == "reference")
    seed_reference = next(job for job in seed["jobs"] if job["phase"] == "reference")
    family = stage["families"][0]
    assert len(family["inclu"]) == 1 + 8 + 6
    # the 9 sites of the one-shell zone start from its converged potentials; the new shell from the host
    assert len(reference["seeded_from"]) == 9
    seed_dir = stage_path(seed_root, seed_reference["path"])
    seed_hashes = {hash_file(seed_dir / f"{item['label']}_out.nml") for item in seed["families"][0]["inclu"]}
    assert set(reference["seeded_from"].values()) <= seed_hashes
    # the seed is provenance, not identity: the same zone prepared cold is the same stage
    assert stage["seed"]["stage_id"] == seed["stage_id"]


def test_series_stops_at_max_shells_without_convergence(host, tmp_path):
    prep = prepare_zone_series(host, _config(), tmp_path / "series", gamma_tolerance=1e-6, max_shells=2)
    assert _run_active(prep.series_root, host)["action"] == "next_zone"
    result = _run_active(prep.series_root, host)
    assert result["action"] == "max_shells" and result["last"]["converged"] is False
    _tensor, summary = collect_zone_series(prep.series_root)
    assert summary["converged"] is False and summary["final_scf_shells"] == 2


def test_series_waits_for_incomplete_stages_and_validates_its_inputs(host, tmp_path):
    prep = prepare_zone_series(host, _config(), tmp_path / "series")
    assert advance_zone_series(prep.series_root)["action"] == "waiting"
    with pytest.raises(SLCStageError, match="no final stage"):
        collect_zone_series(prep.series_root)
    with pytest.raises(SLCStageError, match="mode='ECA'"):
        prepare_zone_series(host, SLCConfig(), tmp_path / "other")
    with pytest.raises(SLCStageError, match="scf_shells"):
        prepare_zone_series(host, _config(scf_shells=0, scf_radius=2.5), tmp_path / "other")
    with pytest.raises(SLCStageError, match="max_shells"):
        prepare_zone_series(host, _config(scf_shells=3), tmp_path / "other", max_shells=3)


def test_cli_zone_series(host, tmp_path):
    from .conftest import run_rsutil

    config = tmp_path / "eca.json"
    config.write_text(json.dumps({"mode": "ECA", "scf_shells": 1, "bond_cutoff": A_FE, "displacement_cutoff": 0.9 * A_FE}))
    result = run_rsutil(tmp_path, "slc", "zone", "prepare", str(host), "--config", str(config), "--destination", "series",
                        "--gamma-tolerance", "0.02", "--max-shells", "4")
    assert result.returncode == 0, result.stderr
    series = next((tmp_path / "series").iterdir())
    rendered = run_rsutil(tmp_path, "slc", "zone", "render-slurm", str(series), "--executable", "/opt/rslmto.x")
    assert rendered.returncode == 0 and "reference: 1 task(s)" in rendered.stdout
    for _ in range(3):
        manifest, _ = load_zone_series(series)
        member = manifest["members"][-1]
        crystal = read_host(host).crystal
        for phase in ("reference", "displaced"):
            run_phase(Path(member["stage_root"]), phase, TensorModel(), crystal, scale=_scale(member["scf_shells"]))
            assert run_rsutil(tmp_path, "slc", "zone", "advance", str(series)).returncode == 0
    status = run_rsutil(tmp_path, "slc", "zone", "status", str(series))
    assert "shells 3: δ = 0.004498 (tolerance 0.02) converged" in status.stdout
    collected = run_rsutil(tmp_path, "slc", "zone", "collect", str(series), "--output", "gamma.h5", "--summary", "zone.json")
    assert collected.returncode == 0, collected.stderr
    assert (tmp_path / "gamma.h5").is_file() and json.loads((tmp_path / "zone.json").read_text())["final_scf_shells"] == 3
