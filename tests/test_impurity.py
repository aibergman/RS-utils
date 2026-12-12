"""Impurity setup and impurity stages on fake bulk, surface and layered hosts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from rsutil import impurity as imp
from rsutil.embedding import read_embedding_host
from rsutil.impurity import (
    ImpuritySpec,
    advance_impurity_stage,
    collect_impurity_stage,
    impurity_stage_status,
    load_impurity_stage,
    prepare_impurity,
    prepare_impurity_stage,
    render_impurity_slurm,
)

from .impurity_fake import deck_value, run_pending, write_host, write_xyz


@pytest.fixture()
def bulk(tmp_path):
    return write_host(tmp_path / "bulk", "B")


@pytest.fixture()
def xyz(tmp_path):
    return write_xyz(tmp_path / "imp.xyz", [("Fe", (0.0, 0.0, 0.0))])


def test_single_directory_inherits_every_host_setting(bulk, xyz, tmp_path):
    manifest = prepare_impurity(bulk, tmp_path / "run", ImpuritySpec(xyz=xyz, scf_shells=1, mixing_beta=0.05, mixtype="linear"))
    deck = (tmp_path / "run" / "input.nml").read_text()
    assert manifest["nclu"] == 9 and manifest["scf_shells"] == 1 and manifest["grown_host_sites"] == 8
    assert deck_value(deck, "calctype") == "'I'" and deck_value(deck, "pre_processing") == "'newclubulk'"
    # solver settings come from the host, untouched
    assert deck_value(deck, "lld") == "20" and deck_value(deck, "recur") == "'block'" and deck_value(deck, "nsp") == "1"
    assert deck_value(deck, "fix_fermi") == ".true." and deck_value(deck, "fermi") == "-0.069559"
    assert deck_value(deck, "beta") == "0.05" and deck_value(deck, "mixtype") == "'linear'"
    assert deck_value(deck, "nclu") == "9" and deck_value(deck, "ntype") == "10"
    assert deck.index("ntype =") < deck.index("ct =") < deck.index("inclu(1, :)")
    labels = deck_value(deck, "label")
    assert labels.startswith("'Fe', 'Fe-I001', 'Fe-G001'")
    assert "keep_input" not in deck  # one directory: rslmto may overwrite its inputs as before
    for label in ["Fe", "Fe-I001", *[f"Fe-G{n:03d}" for n in range(1, 9)]]:
        assert f"symbol = '{label}'" in (tmp_path / "run" / f"{label}.nml").read_text()
    with pytest.raises(FileExistsError):
        prepare_impurity(bulk, tmp_path / "run", ImpuritySpec(xyz=xyz))


def test_radius_and_shells_select_the_same_zone(bulk, xyz, tmp_path):
    by_radius = prepare_impurity(bulk, tmp_path / "r", ImpuritySpec(xyz=xyz, scf_radius=1.01 * 2.8612))
    by_shells = prepare_impurity(bulk, tmp_path / "s", ImpuritySpec(xyz=xyz, scf_shells=2))
    assert by_radius["scf_shells"] == by_shells["scf_shells"] == 2
    assert by_radius["selected_coordinates_alat"] == by_shells["selected_coordinates_alat"]
    assert by_radius["nclu"] == 1 + 8 + 6
    with pytest.raises(ValueError, match="not both"):
        ImpuritySpec(xyz=xyz, scf_radius=3.0, scf_shells=1)


def test_surface_host_uses_newclusurf_and_skips_empty_spheres(tmp_path, xyz):
    surface = write_host(tmp_path / "surface", "S")
    host = read_embedding_host(surface)
    assert host.kind == "surface" and host.embed_preprocessing == "newclusurf"
    assert set(host.observables) == {"Fe-S", "ES"}  # report.out lists the nlay self-consistent types
    manifest = prepare_impurity(surface, tmp_path / "run", ImpuritySpec(xyz=xyz, scf_shells=1))
    deck = (tmp_path / "run" / "input.nml").read_text()
    assert deck_value(deck, "pre_processing") == "'newclusurf'" and deck_value(deck, "nlay") == "2"
    assert deck_value(deck, "surftype") == "'001'"
    # nearest non-ES neighbours of a surface site lie in the layer below (the vacuum layer is ES)
    zone = [site for site in manifest["sites"] if site["role"] == "zone"]
    assert zone and all(site["host_label"] == "Fe" and site["position_alat"][2] < 0 for site in zone)


def test_layered_host_is_read_but_refused_for_embedding(tmp_path, xyz):
    layered = write_host(tmp_path / "layered", "L")
    host = read_embedding_host(layered)
    assert host.kind == "layered"
    with pytest.raises(ValueError, match="no impurity pre-processing for a layered host"):
        prepare_impurity(layered, tmp_path / "run", ImpuritySpec(xyz=xyz))
    with pytest.raises(ValueError, match="buildinterface"):
        prepare_impurity_stage(layered, ImpuritySpec(xyz=xyz), tmp_path / "stage")


def test_foreign_element_gets_a_generated_seed(bulk, tmp_path, monkeypatch):
    calls = []

    def fake_seed(element, work, host_input, alat):
        calls.append(element)
        work.mkdir(parents=True, exist_ok=True)
        seed = work / f"{element}.nml"
        seed.write_text("&element\n symbol = 'Co'\n atomic_number = 27.0\n/\n&par\n lmax = 2\n/\n")
        return seed

    monkeypatch.setattr(imp, "_generate_element_seed", fake_seed)
    cobalt = write_xyz(tmp_path / "co.xyz", [("Co", (0.0, 0.0, 0.0))])
    prep = prepare_impurity_stage(bulk, ImpuritySpec(xyz=cobalt, scf_shells=1), tmp_path / "stage")
    manifest, root = load_impurity_stage(prep.stage_root)
    assert calls == ["Co"] and manifest["generated_seeds"] == {"co": "seeds/co.nml"}
    job_dir = root / manifest["jobs"][0]["path"]
    assert "atomic_number = 27.0" in (job_dir / "Co-I001.nml").read_text()
    assert "atomic_number = 26" in (job_dir / "Fe-G001.nml").read_text()  # zone sites start from the host


def test_stage_expands_the_zone_until_the_outer_shell_matches_the_host(bulk, xyz, tmp_path):
    spec = ImpuritySpec(xyz=xyz, expand=True, max_shells=4, mixing_beta=0.09, mixtype="linear")
    prep = prepare_impurity_stage(bulk, spec, tmp_path / "stage")
    assert prepare_impurity_stage(bulk, spec, tmp_path / "stage").stage_id == prep.stage_id  # idempotent
    root = prep.stage_root
    deck = (root / "jobs/zone/s0/input.nml").read_text()
    assert deck_value(deck, "keep_input") == ".true." and deck_value(deck, "nclu") == "1"
    for expected_shells in (1, 2):
        assert run_pending(root) == 1
        created = advance_impurity_stage(root)
        assert len(created) == 1
        manifest, _ = load_impurity_stage(root)
        assert manifest["jobs"][-1]["shells"] == expected_shells
    run_pending(root)
    assert advance_impurity_stage(root) == []
    manifest, _ = load_impurity_stage(root)
    history = manifest["zone_history"]
    assert [entry["shells"] for entry in history] == [0, 1, 2]
    assert [entry["converged"] for entry in history] == [False, False, True]
    assert history[1]["max_moment_deviation"] > 0.01 > history[2]["max_moment_deviation"]
    second = manifest["jobs"][2]
    # shells 0..1 restart from the previous run's potentials; the new shell starts from the host
    assert set(second["staged_from_parent"]) == {"Fe-I001.nml", *[f"Fe-G{n:03d}.nml" for n in range(1, 9)]}
    result = collect_impurity_stage(root, output=tmp_path / "result.json")
    assert result["shells"] == 2 and result["zone_converged"] is True
    assert len(result["sites"]) == 1 + 8 + 6
    outer = [site for site in result["sites"] if site.get("shell") == 2]
    assert all(abs(site["moment_minus_host"]) < 0.01 for site in outer)
    assert json.loads((tmp_path / "result.json").read_text())["final_job"] == result["final_job"]


def test_expansion_stops_at_max_shells_and_reports_it(bulk, xyz, tmp_path):
    prep = prepare_impurity_stage(bulk, ImpuritySpec(xyz=xyz, scf_shells=1, expand=True, max_shells=1), tmp_path / "stage")
    run_pending(prep.stage_root)
    assert advance_impurity_stage(prep.stage_root) == []
    result = collect_impurity_stage(prep.stage_root)
    assert result["shells"] == 1 and result["zone_converged"] is False


def test_diverging_run_never_drives_expansion(bulk, xyz, tmp_path):
    prep = prepare_impurity_stage(bulk, ImpuritySpec(xyz=xyz, expand=True), tmp_path / "stage")
    run_pending(prep.stage_root, converged=False, scf_diffs=(1.6e-4, 1.2e-5, 5.1e-3))
    status = impurity_stage_status(prep.stage_root)[0]
    assert status.state == "not_converged" and status.details["scf"]["acceptable"] is False
    assert advance_impurity_stage(prep.stage_root, accept_not_converged=True) == []
    with pytest.raises(Exception, match="no final zone run"):
        collect_impurity_stage(prep.stage_root, accept_not_converged=True)


def test_slurm_array_for_pending_zone_runs(bulk, xyz, tmp_path):
    prep = prepare_impurity_stage(bulk, ImpuritySpec(xyz=xyz, scf_shells=1), tmp_path / "stage")
    render = render_impurity_slurm(prep.stage_root, executable="/opt/rslmto.x", partition="main", time_limit="01:00:00")
    script = render.script_path.read_text()
    assert render.array_size == 1 and "#SBATCH --array=0-0" in script
    assert "RSUTIL_STAGE_KIND=impurity" in script and "rslmto.log" in script
    run_pending(prep.stage_root)
    with pytest.raises(Exception, match="no pending"):
        render_impurity_slurm(prep.stage_root, executable="/opt/rslmto.x")
    assert advance_impurity_stage(prep.stage_root) == []
    assert collect_impurity_stage(prep.stage_root)["zone_converged"] is None  # no expansion requested


def test_host_change_is_detected(bulk, xyz, tmp_path):
    prep = prepare_impurity_stage(bulk, ImpuritySpec(xyz=xyz, expand=True), tmp_path / "stage")
    run_pending(prep.stage_root)
    (Path(bulk) / "Fe_out.nml").write_text((Path(bulk) / "Fe_out.nml").read_text() + "\n")
    with pytest.raises(Exception, match="host files changed"):
        advance_impurity_stage(prep.stage_root)


def test_cli_stage_end_to_end(bulk, xyz, tmp_path):
    from .conftest import run_rsutil

    result = run_rsutil(tmp_path, "impurity", "prepare", str(bulk), "--xyz", str(xyz), "--destination", "stage",
                        "--expand", "--mixtype", "linear", "--mixing-beta", "0.09")
    assert result.returncode == 0, result.stderr
    stage = next((tmp_path / "stage").iterdir())
    for _ in range(3):
        run_pending(stage)
        assert run_rsutil(tmp_path, "impurity", "advance", str(stage)).returncode == 0
    advanced = run_rsutil(tmp_path, "impurity", "advance", str(stage))
    assert "shells 2: converged" in advanced.stdout and "final zone run" in advanced.stdout
    status = run_rsutil(tmp_path, "impurity", "status", str(stage))
    assert "zone: converged 3" in status.stdout
    collected = run_rsutil(tmp_path, "impurity", "collect", str(stage), "--output", "result.json")
    assert collected.returncode == 0, collected.stderr
    assert "final zone: 2 shell(s), zone converged: True" in collected.stdout
    single = run_rsutil(tmp_path, "setup", "impurity", "--host", str(bulk), "--xyz", str(xyz), "--output", "one", "--scf-shells", "1")
    assert single.returncode == 0, single.stderr
    assert "(1 shell(s))" in single.stdout
