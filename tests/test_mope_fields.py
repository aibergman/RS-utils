"""Tests for ``rsutil mope fields``; expected values are closed forms written here."""

import json
import sys

import f90nml
import numpy as np
import pytest
import yaml

from rsutil.cli import main
from rsutil.mope import collect_fields, load_mope_observations, prepare_fields_stage

ALAT = 2.87
RY2T = 2.35051754997e5
RY2EV = 13.605693122994

TYPE = " &element\n symbol = '{el}'\n /\n &par\n mom = {mom}\n marker = {marker}\n /\n"


def make_case(tmp, species, fractional, order, spins, displacement=0.0, nsp=4, extra_input="", alat=ALAT):
    """Plan file plus deck; deck type k (0-based) sits on plan site ``order[k]``."""

    n = len(species)
    frac = np.array(fractional, dtype=float)
    snapshots, arrays = [], {"lattice": ALAT * np.eye(3), "fractional": frac}
    for i, snapshot_spins in enumerate(spins):
        arrays[f"snapshot_{i}_displacements"] = np.full((n, 3), displacement)
        arrays[f"snapshot_{i}_spins"] = np.array(snapshot_spins, dtype=float)
        snapshots.append({"id": f"s{i}", "channels": {"displacements": f"snapshot_{i}_displacements", "spins": f"snapshot_{i}_spins"}})
    manifest = {"format": "mope-dataset", "version": 1, "species": species, "site_classes": list(range(n)),
                "metadata": {"strategy": "test"}, "snapshots": snapshots}
    plan = tmp / "plan.npz"
    np.savez(plan, manifest=np.array(yaml.safe_dump(manifest)), **arrays)

    deck = tmp / "deck"
    deck.mkdir()
    labels = [f"{species[j]}{k + 1}" for k, j in enumerate(order)]
    lattice = "&lattice\n" + "".join(f"a(:,{i + 1}) = {', '.join(str(float(x)) for x in row)}\n" for i, row in enumerate(np.eye(3)))
    lattice += "".join(f"crd(:,{k + 1}) = {', '.join(repr(float(x)) for x in frac[j])}\n" for k, j in enumerate(order))
    lattice += "".join(f"izp({k + 1}) = {k + 1}\nirec({k + 1}) = {k + 1}\n" for k in range(n)) + f"nrec = {n}\nntot = {n}\n/\n"
    (deck / "lattice.nml").write_text(lattice)
    (deck / "input.nml").write_text(
        f"&lattice\nalat = {alat}\nntype = {n}\n/\n&atoms\n" + "".join(f"label({k + 1}) = '{lab}'\n" for k, lab in enumerate(labels))
        + f"/\n&control\nnsp = {nsp}\n/\n" + extra_input)
    for k, lab in enumerate(labels):
        el = species[order[k]]
        (deck / f"{lab}.nml").write_text(TYPE.format(el=el, mom="1.0, 2.0, 3.0", marker=1.0))
    (deck / f"{labels[0]}_out.nml").write_text(TYPE.format(el=species[order[0]], mom="5.0, 5.0, 5.0", marker=2.0))
    (deck / "extra.nml").write_text("&extra\nx = 1\n/\n")
    return plan, deck, labels


FE2 = dict(species=["Fe", "Fe"], fractional=[[0, 0, 0], [.5, .5, .5]], order=[1, 0],
           spins=[[[0.6, 0, 0.8], [0, 1, 0]], [[0, 1, 0], [0.8, 0, 0.6]]])
# plan site 1 is nonmagnetic (O); deck types are plan sites 2, 0, 1
FE_O = dict(species=["Fe", "O", "Fe"], fractional=[[0, 0, 0], [.5, .5, 0], [.5, .5, .5]], order=[2, 0, 1],
            spins=[[[0.6, 0, 0.8], [0, 0, 0], [0, 1, 0]], [[0, 1, 0], [0, 0, 0], [0.8, 0, 0.6]]])


def test_prepare_two_sites(tmp_path):
    plan, deck, labels = make_case(tmp_path, **FE2)
    stage = prepare_fields_stage(plan, deck, tmp_path / "stage")
    meta = json.loads((stage / "rsutil_mope_fields.json").read_text())
    assert meta["calculator_order"] == [1, 0] and meta["labels"] == ["Fe1", "Fe2"] and meta["magnetic"] == [True, True]
    assert [j["id"] for j in meta["jobs"]] == ["s0", "s1"]
    for i, (job, expected) in enumerate(zip(["s0", "s1"], FE2["spins"])):
        moms = [np.array(f90nml.read(str(stage / job / f"{lab}.nml"))["par"]["mom"]) for lab in labels]
        assert np.allclose(moms[0], expected[1]) and np.allclose(moms[1], expected[0])  # type k holds plan site order[k]
        assert f90nml.read(str(stage / job / "Fe1.nml"))["par"]["marker"] == 2.0  # source is Fe1_out.nml
        assert f90nml.read(str(stage / job / "Fe2.nml"))["par"]["marker"] == 1.0
        assert not list(stage.glob(f"{job}/*_out.nml")) and (stage / job / "extra.nml").is_file()
        con = f90nml.read(str(stage / job / "input.nml"))["constraints"]
        assert con["constraints_enable"] is True and con["constraints_i_cons"] == 3 and con["constraints_diagnostics"] is True
        ref = con["constraints_mom_ref"]  # f90nml: entry i is column i of constraints_mom_ref(3, nrec) = target of type i
        assert np.allclose(ref[0], expected[1]) and np.allclose(ref[1], expected[0])
        assert "constraints_tolerance" not in con
    assert f90nml.read(str(stage / "s0" / "input.nml"))["control"]["nsp"] == 4


def test_prepare_nonmagnetic_site(tmp_path):
    plan, deck, labels = make_case(tmp_path, **FE_O)
    stage = prepare_fields_stage(plan, deck, tmp_path / "stage")
    meta = json.loads((stage / "rsutil_mope_fields.json").read_text())
    assert meta["calculator_order"] == [2, 0, 1] and meta["magnetic"] == [True, False, True]
    assert f90nml.read(str(stage / "s0" / "O3.nml"))["par"]["mom"] == [1.0, 2.0, 3.0]  # unchanged source mom
    ref = f90nml.read(str(stage / "s0" / "input.nml"))["constraints"]["constraints_mom_ref"]
    assert ref[0] == [0, 1, 0] and ref[1] == [0.6, 0, 0.8] and ref[2] == [0, 0, 0]  # the O type (3) is unconstrained


@pytest.mark.parametrize("case, kwargs, message", [
    ("nsp", dict(nsp=2), "nsp"),
    ("constraints", dict(extra_input="&constraints\nconstraints_enable = .true.\n/\n"), "&constraints"),
    ("lattice", dict(alat=2.9), "lattice"),
    ("displacement", dict(displacement=0.01), "displacements"),
])
def test_prepare_refusals(tmp_path, case, kwargs, message):
    plan, deck, _ = make_case(tmp_path, **FE2, **kwargs)
    with pytest.raises(ValueError, match=message):
        prepare_fields_stage(plan, deck, tmp_path / "stage")
    assert not (tmp_path / "stage").exists()


def test_prepare_unmappable_and_species(tmp_path):
    plan, deck, _ = make_case(tmp_path, **FE2)
    text = (deck / "lattice.nml").read_text().replace("crd(:,2) = 0.0, 0.0, 0.0", "crd(:,2) = 0.0, 0.0, 0.1")
    (deck / "lattice.nml").write_text(text)
    with pytest.raises(ValueError, match="one-to-one"):
        prepare_fields_stage(plan, deck, tmp_path / "stage")
    (tmp_path / "b").mkdir()
    plan, deck, _ = make_case(tmp_path / "b", **{**FE2, "species": ["Fe", "Co"]})
    (deck / "input.nml").write_text((deck / "input.nml").read_text().replace("'Co1'", "'Fe1'"))  # type 1 is plan site 1 (Co)
    with pytest.raises(ValueError, match="plan site"):
        prepare_fields_stage(plan, deck, tmp_path / "stage")


def test_prepare_existing_output(tmp_path):
    plan, deck, _ = make_case(tmp_path, **FE2)
    (tmp_path / "stage").mkdir()
    with pytest.raises(ValueError, match="already exists"):
        prepare_fields_stage(plan, deck, tmp_path / "stage")


DIAG_HEADER = "# frame=active_spin_frame; field_units=Ry; angle_units=rad\n# iteration site target_x ...\n"


def write_diag(path, iterations):
    """``iterations``: {iteration: {site: (actual, magnitude, B)}} in the real (2i8,20(1x,es20.12)) format."""

    lines = [DIAG_HEADER.rstrip("\n")]
    for it, sites in iterations.items():
        for site, (actual, magnitude, b) in sites.items():
            values = list(actual) + list(actual) + [magnitude, 0.0, 0.0, 0.0, 0.0, *b, np.linalg.norm(b), 0.0, 0.0, 0.0, 0.0, 0.01 * it]
            assert len(values) == 20
            lines.append(f"{it:8d}{site:8d}" + "".join(f" {v:20.12E}" for v in values))
    path.write_text("\n".join(lines) + "\n")


# per snapshot, per type (1-based): (actual direction before normalising, moment, B_last in Ry, B_previous in Ry)
B = {1: ([0.0, 2.0, 0.0], 2.1, [1e-3, -2e-3, 3e-4], [1.1e-3, -2e-3, 3e-4]),
     2: ([1.2, 0.0, 1.6], 1.9, [-4e-4, 5e-4, 6e-4], [-4e-4, 5e-4, 6.5e-4]),
     3: ([0.0, 0.0, 1.0], 0.2, [7e-4, 8e-4, 9e-4], [7e-4, 8e-4, 9e-4])}


def finish(stage, n_types, energies, converged=True, drop_site=None):
    for j, job in enumerate(sorted(p for p in stage.iterdir() if p.is_dir())):
        (job / "report.out").write_text(f"Fermi energy: -0.1\nTotal energy of system: {energies[j]!r}\n")
        (job / "out.scf").write_text("Converged!\n" if converged else "Not converged!\n")
        first = {s: (B[s][0], B[s][1], B[s][3]) for s in range(1, n_types + 1)}
        last = {s: (B[s][0], B[s][1], B[s][2]) for s in range(1, n_types + 1) if s != drop_site}
        write_diag(job / "constraint_diagnostics.dat", {3: first, 7: last})


def test_collect_two_sites(tmp_path):
    plan, deck, _ = make_case(tmp_path, **FE2)
    stage = prepare_fields_stage(plan, deck, tmp_path / "stage")
    energies = [-123.456, -123.5]
    finish(stage, 2, energies)
    for sign in (1, -1):
        path = collect_fields(stage, tmp_path / f"obs{sign}", field_sign=sign)
        obs = load_mope_observations(path)
        assert obs["calculator_order"] == [1, 0] and obs["stable_site_ids"] == [0, 1]
        assert obs["units"] == {"spins": "unit", "moments": "mu_B", "constraint_fields": "T", "energy_ev": "eV"}
        for j, sid in enumerate(["s0", "s1"]):
            o = obs["observations"][sid]
            assert o["energy_ev"] == pytest.approx(RY2EV * energies[j], rel=1e-14) and isinstance(o["energy_ev"], float)
            assert np.allclose(o["spins"], [[0, 1, 0], [0.6, 0, 0.8]], atol=1e-14)
            assert np.allclose(o["moments"], [2.1, 1.9])
            assert np.allclose(o["constraint_fields"], sign * RY2T * np.array([[1e-3, -2e-3, 3e-4], [-4e-4, 5e-4, 6e-4]]), rtol=1e-12)
        info = obs["provenance"]["jobs"]["s0"]
        assert obs["provenance"]["field_sign"] == sign and info["last_iteration"] == 7
        assert info["rms_angle_max"] == pytest.approx(0.07)
        assert info["max_field_change_T"] == pytest.approx(RY2T * 1e-4, rel=1e-9)  # type 1, Bx: 1.1e-3 -> 1e-3
        assert len(info["report_sha256"]) == 64 and len(obs["provenance"]["plan_sha256"]) == 64


def test_collect_nonmagnetic_site(tmp_path):
    plan, deck, _ = make_case(tmp_path, **FE_O)
    stage = prepare_fields_stage(plan, deck, tmp_path / "stage")
    finish(stage, 3, [-1.0, -2.0])
    obs = load_mope_observations(collect_fields(stage, tmp_path / "obs", field_sign=1))
    o = obs["observations"]["s1"]
    assert np.allclose(o["spins"][2], 0) and o["moments"][2] == 0 and np.allclose(o["constraint_fields"][2], 0)  # type 3 is the O site
    assert o["moments"][:2] == pytest.approx([2.1, 1.9]) and np.allclose(o["spins"][:2], [[0, 1, 0], [0.6, 0, 0.8]])
    assert np.allclose(o["constraint_fields"][1], RY2T * np.array([-4e-4, 5e-4, 6e-4]))


def test_collect_refusals(tmp_path):
    plan, deck, _ = make_case(tmp_path, **FE2)
    stage = prepare_fields_stage(plan, deck, tmp_path / "stage")
    finish(stage, 2, [-1.0, -2.0])
    for sign in (0, 2, None):
        with pytest.raises(ValueError, match="field_sign"):
            collect_fields(stage, tmp_path / "o", field_sign=sign)
    (stage / "s1" / "out.scf").write_text("Not converged!\n")
    with pytest.raises(ValueError, match="s1"):
        collect_fields(stage, tmp_path / "o", field_sign=1)
    assert not (tmp_path / "o").exists()
    finish(stage, 2, [-1.0, -2.0], drop_site=2)
    with pytest.raises(ValueError, match="exactly one row"):
        collect_fields(stage, tmp_path / "o", field_sign=1)
    finish(stage, 2, [-1.0, -2.0])
    (tmp_path / "o").mkdir()
    with pytest.raises(ValueError, match="already exists"):
        collect_fields(stage, tmp_path / "o", field_sign=1)


def test_cli_fields(tmp_path, monkeypatch, capsys):
    plan, deck, _ = make_case(tmp_path, **FE2)
    stage = tmp_path / "stage"
    monkeypatch.setattr(sys, "argv", ["rsutil", "mope", "fields", "prepare", str(plan), "--deck", str(deck), "--output", str(stage)])
    assert main() == 0 and (stage / "s0" / "input.nml").is_file()
    assert main() == 1 and "ERROR" in capsys.readouterr().err
    finish(stage, 2, [-1.0, -2.0])
    argv = ["rsutil", "mope", "fields", "collect", str(stage), "--output", str(tmp_path / "obs")]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit):  # --field-sign is required
        main()
    monkeypatch.setattr(sys, "argv", argv + ["--field-sign", "-1"])
    assert main() == 0 and (tmp_path / "obs" / "mope_observations.json").is_file()
