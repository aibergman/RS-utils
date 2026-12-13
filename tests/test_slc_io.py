"""Stage generation, manifest provenance and output parsing of the SLC workflow."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("spglib")

from rsutil.core.hashing import hash_file
from rsutil.slc.config import SLCConfig
from rsutil.slc.generator import (
    SLCStageError,
    advance_slc_stage,
    patch_type_file,
    prepare_slc_stage,
    read_host,
    render_slc_slurm,
)
from rsutil.slc.parser import (
    collect_measurements,
    load_stage,
    parse_cluster_map,
    parse_jtens,
    parse_report_status,
    stage_path,
    stage_status,
    summarize_status,
)

from .slc_fake import TensorModel, run_fake_job, run_phase, write_bcc_fe_host, write_execution

A = 2.8612


def _config(**overrides):
    values = {"bond_cutoff": 1.0 * A, "displacement_cutoff": 0.9 * A}
    values.update(overrides)
    return SLCConfig(**values)


def _keys(text: str) -> list[str]:
    return [line.split("=")[0].strip() for line in text.splitlines() if "=" in line]


def _value(text: str, key: str) -> str:
    match = re.search(rf"(?m)^{re.escape(key)}\s*=\s*(.*)$", text)
    assert match, key
    return match.group(1).strip()


@pytest.fixture()
def host(tmp_path: Path) -> Path:
    return write_bcc_fe_host(tmp_path / "host")


@pytest.fixture()
def soc_host(tmp_path: Path) -> Path:
    """nsp=4 (noncollinear + SOC) host without a stored moment direction."""

    return write_bcc_fe_host(tmp_path / "soc-host", nsp=4)


def _run_all(stage: Path, host: Path, model=None, **kwargs) -> None:
    crystal = read_host(host).crystal
    model = model or TensorModel()
    for phase in ("host_axis", "reference", "displaced"):
        run_phase(stage, phase, model, crystal, **kwargs)
        advance_slc_stage(stage)


# --------------------------------------------------------------------------- generation
def test_prepare_without_soc_writes_reference_deck_and_plans_displacements(host, tmp_path):
    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    assert prep.counts == {"host_axis": 0, "reference": 1, "displaced": 2}
    manifest, root = load_stage(prep.stage_root)
    reference = next(job for job in manifest["jobs"] if job["phase"] == "reference")
    assert reference["state"] == "materialized"
    assert all(job["state"] == "planned" for job in manifest["jobs"] if job["phase"] == "displaced")
    deck = (stage_path(root, reference["path"]) / "input.nml").read_text()
    keys = _keys(deck)
    # size keys precede the arrays that depend on them (old rslmto ordering trap)
    for size, array in (("ntype", "ct"), ("nclu", "inclu(1, :)"), ("npair_pos", "pair_ri(1, :)")):
        assert keys.index(size) < keys.index(array)
    family = manifest["families"][0]
    assert _value(deck, "npair_pos") == str(family["n_pairs"]) == str(sum(key.startswith("pair_ri(") for key in keys))
    assert _value(deck, "calctype") == "'I'"
    assert _value(deck, "nsp") == "1"
    assert _value(deck, "pre_processing") == "'newclubulk'"
    assert _value(deck, "post_processing") == "'exchange'"
    assert _value(deck, "local_strux") == "'site'"
    assert _value(deck, "keep_input") == ".true."
    assert _value(deck, "strict_out_names") == ".true."
    # solver settings are the host's, untouched
    assert _value(deck, "recur") == "'block'" and _value(deck, "lld") == "20"
    assert "hoh" not in deck and "intersite_mode" not in deck
    assert manifest["host"]["inherited"] == {"nsp": 1, "lld": 20, "recur": "block"}
    assert _value(deck, "ndisp") == "1"
    assert np.allclose([float(v) for v in _value(deck, "disp_vec(1, :)").split(",")], 0.0)
    assert float(_value(deck, "fermi")) == pytest.approx(-0.069559)
    assert _value(deck, "fix_fermi") == ".true."
    assert _value(deck, "label") == "'Fe', 'Fe-K001'"
    impurity = (stage_path(root, reference["path"]) / "Fe-K001.nml").read_text()
    assert "symbol = 'Fe-K001'" in impurity
    assert "mom" not in impurity  # without SOC the spin axis is not touched
    assert reference["inputs"]["input.nml"] == hash_file(stage_path(root, reference["path"]) / "input.nml")


def test_manifest_records_provenance_and_symmetry(host, tmp_path):
    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    manifest, root = load_stage(prep.stage_root)
    assert manifest["software"]["rsutil"]
    assert manifest["software"]["spglib"]
    assert manifest["host"]["files"]["input.nml"] == hash_file(host / "input.nml")
    assert manifest["host"]["files"]["Fe_out.nml"] == hash_file(host / "Fe_out.nml")
    assert manifest["symmetry"]["counts"] == {"sqa_axes": 1, "irreducible_sites": 1, "displacements": 1}
    symmetry = json.loads((root / "slc_symmetry.json").read_text())
    assert symmetry["space_group"]["number"] == 229
    assert symmetry["sites"][0]["displacements"][0]["direction"] == [1.0, 0.0, 0.0]
    for job in manifest["jobs"]:
        if job["phase"] == "displaced":
            for field in ("sqa_id", "site_k", "direction", "u_alat", "mode", "use_soc", "sign"):
                assert field in job
    family = manifest["families"][0]
    assert family["pairs_hash"] == hash_file(root / family["pairs_file"])
    # manifests are relocatable: job paths are relative
    assert all(not Path(job["path"]).is_absolute() for job in manifest["jobs"])
    # round trip of the configuration stored in the manifest
    assert SLCConfig.from_dict(manifest["config"]).identity_hash() == _config().identity_hash()


def test_prepare_is_idempotent_and_identity_follows_science(host, tmp_path):
    first = prepare_slc_stage(host, _config(), tmp_path / "slc")
    again = prepare_slc_stage(host, _config(), tmp_path / "slc")
    assert again.stage_id == first.stage_id
    other = prepare_slc_stage(host, _config(amplitudes=(0.02,)), tmp_path / "slc")
    assert other.stage_id != first.stage_id
    assert prepare_slc_stage(host, _config(embedded={"mixing_beta": 0.05}), tmp_path / "slc").stage_id != first.stage_id


def test_displaced_jobs_branch_independently_from_the_reference(host, tmp_path):
    prep = prepare_slc_stage(host, _config(amplitudes=(0.005, 0.01, 0.015)), tmp_path / "slc")
    crystal = read_host(host).crystal
    assert advance_slc_stage(prep.stage_root) == []  # reference has not run
    run_phase(prep.stage_root, "reference", TensorModel(), crystal)
    created = advance_slc_stage(prep.stage_root)
    manifest, root = load_stage(prep.stage_root)
    displaced = [job for job in manifest["jobs"] if job["phase"] == "displaced"]
    assert len(created) == len(displaced) == 6  # linearity audit: 3 amplitudes x (+u, -u)
    reference = next(job for job in manifest["jobs"] if job["phase"] == "reference")
    reference_dir = stage_path(root, reference["path"])
    reference_deck = (reference_dir / "input.nml").read_text().splitlines()
    for job in displaced:
        assert job["parents"] == [reference["job_id"]]
        assert job["staged_from_parent"]["Fe-K001.nml"] == hash_file(reference_dir / "Fe-K001_out.nml")
        deck = (stage_path(root, job["path"]) / "input.nml").read_text()
        vector = np.array([float(v) for v in _value(deck, "disp_vec(1, :)").split(",")])
        assert np.allclose(vector, job["sign"] * job["u_alat"] * np.array([1.0, 0.0, 0.0]))
        changed = {line.split("=")[0].strip() for line in set(deck.splitlines()) ^ set(reference_deck)}
        # identical cluster, pairs, contour, recursion: only the displacement and the mode differ
        assert changed == {"disp_vec(1, :)", "slc_mode", "pre_processing", "nstep"}
        assert _value(deck, "fix_fermi") == ".true."
    assert sorted({job["u_alat"] for job in displaced}) == [0.005, 0.01, 0.015]


def test_neg_u_symmetry_option_halves_the_runs(host, tmp_path):
    prep = prepare_slc_stage(host, _config(use_neg_u_symmetry=True), tmp_path / "slc")
    assert prep.counts["displaced"] == 1  # inversion makes -u equivalent for bcc Fe
    one_sided = prepare_slc_stage(host, _config(one_sided=True), tmp_path / "slc")
    assert one_sided.counts["displaced"] == 1


def test_soc_stage_converges_host_axes_first_and_sets_the_spin_axis(soc_host, tmp_path):
    host = soc_host
    prep = prepare_slc_stage(host, _config(mode="ECA", scf_shells=1), tmp_path / "slc")
    assert prep.counts == {"host_axis": 1, "reference": 1, "displaced": 4}
    manifest, root = load_stage(prep.stage_root)
    host_axis = next(job for job in manifest["jobs"] if job["phase"] == "host_axis")
    assert host_axis["state"] == "materialized"
    assert all(job["state"] == "planned" for job in manifest["jobs"] if job["phase"] != "host_axis")
    deck = (stage_path(root, host_axis["path"]) / "input.nml").read_text()
    assert _value(deck, "calctype") == "'B'" and _value(deck, "nsp") == "4"
    assert "mom = 0.0000000000000000e+00, 0.0000000000000000e+00, 1.0000000000000000e+00" in (
        stage_path(root, host_axis["path"]) / "Fe.nml"
    ).read_text()
    run_phase(prep.stage_root, "host_axis", TensorModel(), read_host(host).crystal)
    advance_slc_stage(prep.stage_root)
    manifest, root = load_stage(prep.stage_root)
    reference = next(job for job in manifest["jobs"] if job["phase"] == "reference")
    assert reference["state"] == "materialized"
    family = manifest["families"][0]
    assert len(family["inclu"]) == 9 and family["scf_shells"] == 1  # ECA: displaced site + 8 nearest neighbours
    assert [item["role"] for item in family["inclu"]] == ["displaced"] + ["zone"] * 8
    assert family["fermi_ry"] == pytest.approx(-0.0696)  # taken from the host_axis fermi.out
    run_phase(prep.stage_root, "reference", TensorModel(), read_host(host).crystal)
    advance_slc_stage(prep.stage_root)
    manifest, root = load_stage(prep.stage_root)
    eca = next(job for job in manifest["jobs"] if job["phase"] == "displaced")
    deck = (stage_path(root, eca["path"]) / "input.nml").read_text()
    assert _value(deck, "slc_mode") == "'eca'"
    assert _value(deck, "density_policy") == "'constrained_spiral'"
    assert _value(deck, "pre_processing") == "'newclubulk'"
    assert {tuple(job["direction"]) for job in manifest["jobs"] if job["phase"] == "displaced"} == {(1.0, 0.0, 0.0), (0.0, 0.0, 1.0)}


def test_hopping_radius_guard(tmp_path):
    host = write_bcc_fe_host(tmp_path / "host", r2=(2.8612 * 0.866)**2)  # sqrt(r2) on the first shell
    with pytest.raises(SLCStageError, match="hopping radius"):
        prepare_slc_stage(host, _config(), tmp_path / "slc")


def test_patch_type_file_inserts_mom_and_renames_symbol():
    text = "&element\n symbol = 'Fe'\n/\n&par\n lmax = 2\n/\n"
    patched = patch_type_file(text, symbol="Fe-x", mom=(1.0, 0.0, 0.0))
    assert "symbol = 'Fe-x'" in patched
    assert patched.index("mom =") < patched.rindex("/")
    assert patch_type_file(patched, symbol="Fe-x", mom=(0, 1, 0)).count("mom =") == 1


# --------------------------------------------------------------------------- parsing
def test_parser_reads_fake_outputs_exactly(soc_host, tmp_path):
    host = soc_host
    model = TensorModel()
    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    _run_all(prep.stage_root, host, model)
    manifest, root = load_stage(prep.stage_root)
    job = next(job for job in manifest["jobs"] if job["phase"] == "displaced" and job["sign"] > 0)
    jtens = parse_jtens(stage_path(root, job["path"]) / "jtens.out")
    assert jtens.header["nsp"] == 4 and jtens.header["soc"] is True and jtens.header["nmax"] == 609
    assert jtens.spin_axis == (0.0, 0.0, 1.0)
    assert np.isnan(jtens.T[:, 2, :]).all() and np.isnan(jtens.T[:, :, 2]).all()
    assert np.isfinite(jtens.T[:, :2, :2]).all()
    assert np.isnan(jtens.D[:, :2]).all() and np.isfinite(jtens.D[:, 2]).all()
    cluster = parse_cluster_map(stage_path(root, job["path"]) / "cluster_map.out")
    displaced = [site for site in cluster if site.is_displaced]
    assert len(displaced) == 1 and np.allclose(np.subtract(displaced[0].cr, displaced[0].cr_eq), job["disp_vec_alat"])
    report = parse_report_status(stage_path(root, job["path"]) / "report.out")
    assert report["finished"] and report["slc_mode"] == "seca" and report["converged"] is None
    series, statuses = collect_measurements(prep.stage_root)
    assert {item.state for item in statuses} == {"converged"}
    assert [(item.disp_id, list(item.u_alat)) for item in series] == [("d0", [-0.01, 0.0, 0.01]), ("d1", [-0.01, 0.0, 0.01])]
    first = series[0]
    point = list(first.u_alat).index(0.01)
    np.testing.assert_allclose(first.T[:, point, :2, :2], jtens.T[:, :2, :2], rtol=0, atol=0)


def test_status_reports_cover_hT_resubmission_states(host, tmp_path):
    prep = prepare_slc_stage(host, _config(amplitudes=(0.005, 0.01, 0.015)), tmp_path / "slc")
    crystal = read_host(host).crystal
    run_phase(prep.stage_root, "reference", TensorModel(), crystal)
    advance_slc_stage(prep.stage_root)
    manifest, root = load_stage(prep.stage_root)
    displaced = [job for job in manifest["jobs"] if job["phase"] == "displaced"]
    model = TensorModel()
    run_fake_job(root, manifest, displaced[0], model, crystal=crystal)                       # converged
    run_fake_job(root, manifest, displaced[1], model, crystal=crystal, return_code=1)        # failed (exit)
    run_fake_job(root, manifest, displaced[2], model, crystal=crystal, finished=False)       # failed (no status line)
    run_fake_job(root, manifest, displaced[3], model, crystal=crystal, drop_last_pair=True)  # invalid (pair count)
    write_execution(stage_path(root, displaced[4]["path"]), manifest["stage_id"], displaced[4]["job_id"], status="running", return_code=None)
    states = {item.job_id: item.state for item in stage_status(prep.stage_root, phase="displaced")}
    assert [states[job["job_id"]] for job in displaced] == ["converged", "failed", "failed", "invalid", "running", "missing"]
    summary = summarize_status(stage_status(prep.stage_root))
    assert summary["displaced"]["converged"] == 1 and summary["reference"]["converged"] == 1
    render = render_slc_slurm(prep.stage_root, phase="displaced", executable="/opt/rslmto/rslmto.x", launcher="srun", time_limit="01:00:00")
    assert render.array_size == 5  # converged jobs are not resubmitted
    rows = render.run_list_path.read_text().splitlines()
    assert rows[0] == "array_index\tjob_id\tphase\tpath" and len(rows) == 6
    script = render.script_path.read_text()
    assert "#SBATCH --array=0-4" in script and "RSUTIL_JOB_ID" in script and "RSUTIL_STAGE_KIND=slc" in script and '"srun","/opt/rslmto/rslmto.x","input.nml"' in script
    # a not-converged ECA run is reported as such
    eca = prepare_slc_stage(host, _config(mode="ECA"), tmp_path / "eca")
    run_phase(eca.stage_root, "reference", TensorModel(), crystal)
    advance_slc_stage(eca.stage_root)
    manifest, root = load_stage(eca.stage_root)
    job = next(job for job in manifest["jobs"] if job["phase"] == "displaced")
    run_fake_job(root, manifest, job, model, crystal=crystal, converged=False)
    assert {item.job_id: item.state for item in stage_status(eca.stage_root)}[job["job_id"]] == "not_converged"


def test_wrong_execution_identity_is_not_trusted(host, tmp_path):
    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    crystal = read_host(host).crystal
    run_phase(prep.stage_root, "reference", TensorModel(), crystal)
    manifest, root = load_stage(prep.stage_root)
    reference = next(job for job in manifest["jobs"] if job["phase"] == "reference")
    write_execution(stage_path(root, reference["path"]), "another-stage", reference["job_id"])
    status = {item.job_id: item for item in stage_status(prep.stage_root)}[reference["job_id"]]
    assert status.state == "running" and "different job" in status.messages[0]


# --------------------------------------------------------------------------- execution + CLI
def test_rendered_slurm_wrapper_writes_evidence_accepted_by_status(soc_host, tmp_path):
    import os
    import subprocess

    host = soc_host
    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    executable = tmp_path / "fake-rslmto.sh"
    executable.write_text(
        "#!/usr/bin/env bash\n"
        "set -e\n"
        "cp Fe.nml Fe_out.nml\n"
        "printf '# fermi (Ry)\\n -6.96E-02\\n' > fermi.out\n"
        "echo 'rslmto finished: status=ok slc_mode=none converged=T' > report.out\n"
    )
    executable.chmod(0o755)
    render = render_slc_slurm(prep.stage_root, phase="host_axis", executable=str(executable))
    environment = {**os.environ, "SLURM_ARRAY_TASK_ID": "0"}
    completed = subprocess.run(["bash", str(render.script_path)], env=environment, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    (status,) = stage_status(prep.stage_root, phase="host_axis")
    assert status.state == "converged" and status.details["fermi"] == pytest.approx(-0.0696)
    manifest, root = load_stage(prep.stage_root)
    evidence = json.loads((stage_path(root, manifest["jobs"][0]["path"]) / "rsutil_execution.json").read_text())
    assert evidence["identity"]["stage_id"] == manifest["stage_id"] and evidence["identity"]["stage_kind"] == "slc"
    assert evidence["return_code"] == 0
    assert advance_slc_stage(prep.stage_root)  # the references can now be materialized


def test_cli_collect_end_to_end(host, tmp_path):
    from .conftest import run_rsutil

    config = tmp_path / "slc.json"
    config.write_text(json.dumps({"bond_cutoff": 1.0 * A, "displacement_cutoff": 1.2 * A, "amplitudes": [1e-4]}))
    result = run_rsutil(tmp_path, "slc", "prepare", str(host), "--config", str(config), "--destination", "stage")
    assert result.returncode == 0, result.stderr
    stage = next((tmp_path / "stage").iterdir())
    crystal = read_host(host).crystal
    for phase in ("reference", "displaced"):
        run_phase(stage, phase, TensorModel(), crystal)
        assert run_rsutil(tmp_path, "slc", "advance", str(stage)).returncode == 0
    result = run_rsutil(tmp_path, "slc", "collect", str(stage), "--output", "slc.h5", "--report", "report.txt", "--uppasd", "uppasd")
    assert result.returncode == 0, result.stderr
    assert "PASSED" in result.stdout
    assert (tmp_path / "slc.h5").is_file() and (tmp_path / "uppasd" / "mmlfile").is_file()
    status = run_rsutil(tmp_path, "slc", "status", str(stage))
    assert "displaced: converged 2" in status.stdout


def test_soc_and_spin_axis_runs_follow_the_host(tmp_path):
    """nsp=2 (SOC, axis z) serves a z-only plan directly; other axes need derived nsp=4
    hosts; an nsp=4 host is reused for the axis it is converged along."""

    nsp2 = write_bcc_fe_host(tmp_path / "nsp2", nsp=2)
    prep = prepare_slc_stage(nsp2, _config(), tmp_path / "a")
    assert prep.counts == {"host_axis": 0, "reference": 1, "displaced": 4}
    manifest, root = load_stage(prep.stage_root)
    assert manifest["soc"] is True and manifest["axis_runs"] == {"z": {"nsp": 2, "source": "host"}}
    deck = (stage_path(root, manifest["jobs"][0]["path"]) / "input.nml").read_text()
    assert _value(deck, "nsp") == "2" and _value(deck, "recur") == "'block'"
    # forcing an x axis (moments along x need nsp > 2) derives nsp=4 hosts for every axis
    two_axes = prepare_slc_stage(nsp2, _config(sqa_axes=((0, 0, 1), (1, 0, 0))), tmp_path / "b")
    manifest, root = load_stage(two_axes.stage_root)
    assert {run["source"] for run in manifest["axis_runs"].values()} == {"host_axis"}
    assert two_axes.counts["host_axis"] == 2
    host_axis = next(job for job in manifest["jobs"] if job["phase"] == "host_axis" and job["sqa_id"] != "z")
    files = stage_path(root, host_axis["path"])
    assert _value((files / "input.nml").read_text(), "nsp") == "4"
    assert "mom = 1.0000000000000000e+00, 0.0000000000000000e+00, 0.0000000000000000e+00" in (files / "Fe.nml").read_text()
    # an nsp=4 host converged along z is reused for z
    along_z = write_bcc_fe_host(tmp_path / "nsp4z", nsp=4, mom=(0.0, 0.0, 1.0))
    assert prepare_slc_stage(along_z, _config(), tmp_path / "c").counts["host_axis"] == 0
    # scalar-relativistic host: no SOC
    assert load_stage(prepare_slc_stage(write_bcc_fe_host(tmp_path / "nsp1"), _config(), tmp_path / "d").stage_root)[0]["soc"] is False


def test_removed_config_keys_explain_themselves():
    from rsutil.slc.config import SLCConfigError

    for key, value, hint in (
        ("soc", True, "follows the host's nsp"),
        ("rslmto", {"lld": 20}, "inherited from the host"),
        ("pair_cutoff", 1.0, "bond_cutoff"),
        ("eca_radius", 0.9, "scf_radius"),
    ):
        with pytest.raises(SLCConfigError, match=hint):
            SLCConfig.from_dict({key: value})
    with pytest.raises(SLCConfigError, match="inherited from the host"):
        SLCConfig(embedded={"lld": 20})
    with pytest.raises(SLCConfigError, match="mode='ECA'"):
        SLCConfig(scf_shells=1)
    with pytest.raises(NotImplementedError):
        SLCConfig(texture="spiral")


def test_not_converged_parent_blocks_advance_unless_explicitly_accepted(host, tmp_path):
    prep = prepare_slc_stage(host, _config(mode="ECA", scf_radius=0.9 * A), tmp_path / "slc")
    crystal = read_host(host).crystal
    run_phase(prep.stage_root, "reference", TensorModel(), crystal, converged=False)
    assert advance_slc_stage(prep.stage_root) == []
    created = advance_slc_stage(prep.stage_root, accept_not_converged=True)
    manifest, _ = load_stage(prep.stage_root)
    reference = next(job for job in manifest["jobs"] if job["phase"] == "reference")
    displaced = [job for job in manifest["jobs"] if job["phase"] == "displaced"]
    assert len(created) == len(displaced) == 2
    assert all(job["accepted_parents"] == {reference["job_id"]: "not_converged"} for job in displaced)
    run_phase(prep.stage_root, "displaced", TensorModel(), crystal, converged=False)
    from rsutil.slc.tensor import SLCIncompleteError, SLCTensor

    with pytest.raises(SLCIncompleteError):
        SLCTensor.from_stage(prep.stage_root)
    tensor = SLCTensor.from_stage(prep.stage_root, accept_not_converged=True)
    assert len(tensor.diagnostics["accepted_not_converged"]) == 3


def test_diverging_scf_is_never_accepted(host, tmp_path):
    """bcc Fe ECA with bd217c7: the residual fell to ~1e-5 and then grew to ~5e-3
    within 40 steps; such runs must not be accepted even when explicitly asked."""

    from rsutil.slc.parser import ACCEPT_MAX_SCF_DIFF, parse_scf_history, scf_acceptance
    from rsutil.slc.tensor import SLCIncompleteError, SLCTensor

    diverging = (1.6e-4, 2.0e-5, 1.2e-5, 2.2e-4, 5.1e-3)
    prep = prepare_slc_stage(host, _config(mode="ECA", scf_radius=0.9 * A), tmp_path / "slc")
    crystal = read_host(host).crystal
    run_phase(prep.stage_root, "reference", TensorModel(), crystal, converged=False, scf_diffs=diverging)
    reference = next(item for item in stage_status(prep.stage_root) if item.phase == "reference")
    assert reference.state == "not_converged" and reference.details["scf"]["acceptable"] is False
    assert reference.details["scf"]["final_diff"] == pytest.approx(5.1e-3)
    assert any("exceeds" in message for message in reference.messages)
    assert advance_slc_stage(prep.stage_root, accept_not_converged=True) == []

    # small but growing residual: refused as diverging; small and settled: accepted
    ok, reason = scf_acceptance({"final_diff": 5e-7, "min_diff": 1e-9, "growth": 500.0})
    assert not ok and "diverging" in reason
    assert scf_acceptance({"final_diff": 2.15e-8, "min_diff": 9.2e-9, "growth": 2.3})[0]
    assert scf_acceptance(None)[0] is False and ACCEPT_MAX_SCF_DIFF == 1e-6

    # acceptable reference, diverging displaced runs: the tensor refuses them
    run_phase(prep.stage_root, "reference", TensorModel(), crystal, converged=False, rerun=True)
    assert len(advance_slc_stage(prep.stage_root, accept_not_converged=True)) == 2
    run_phase(prep.stage_root, "displaced", TensorModel(), crystal, converged=False, scf_diffs=diverging)
    with pytest.raises(SLCIncompleteError):
        SLCTensor.from_stage(prep.stage_root, accept_not_converged=True)
    job_dir = prep.stage_root / next(item.path for item in stage_status(prep.stage_root) if item.phase == "displaced")
    assert parse_scf_history(job_dir)["growth"] == pytest.approx(5.1e-3 / 1.2e-5)


@pytest.mark.parametrize("columns, state", [("cr_eq", "converged"), ("cr", "converged"), ("bad", "invalid")])
def test_jtens_equilibrium_columns_are_cross_checked(host, tmp_path, columns, state):
    """rslmtoasa de174af writes cr_eq into jtens.out columns 12-17; bd217c7 wrote cr.
    Both are accepted (cluster_map.out is authoritative); anything else is invalid."""

    prep = prepare_slc_stage(host, _config(), tmp_path / "slc")
    crystal = read_host(host).crystal
    run_phase(prep.stage_root, "reference", TensorModel(), crystal)
    advance_slc_stage(prep.stage_root)
    run_phase(prep.stage_root, "displaced", TensorModel(), crystal, eq_columns=columns)
    displaced = [item for item in stage_status(prep.stage_root) if item.phase == "displaced"]
    assert displaced and {item.state for item in displaced} == {state}
    if state == "converged":
        assert {item.details["jtens_eq_columns"] for item in displaced} == {columns}
        manifest, root = load_stage(prep.stage_root)
        job = next(job for job in manifest["jobs"] if job["phase"] == "displaced")
        parsed = parse_jtens(stage_path(root, job["path"]) / "jtens.out")
        moved = np.any(np.abs(parsed.r_i - parsed.r_i_eq) > 1e-9)
        assert moved == (columns == "cr_eq")  # the old binaries hide the displacement in 12-17
    else:
        assert any("columns 12-17" in message for item in displaced for message in item.messages)
