"""Tests for ``rsutil mope spiral``; expected values are closed forms written here."""

import json
import re
import sys

import f90nml
import numpy as np
import pytest

from rsutil.cli import main
from rsutil.mope.spiral import collect_spiral, prepare_spiral_deck, read_mope_qpoints, write_rs_qfile

REAL_DECK = """&calculation
pre_processing = 'none'
post_processing = 'frozen_magnon'
verbose = T
/
&lattice
rc = 080 ! radius cut. We could think about setting a default
alat = 2.86120 ! lattice parapeter
crystal_sym = 'bcc' ! options are bcc, fcc and hcp so far.
wav = 1.40880
ntype = 1
ct(1) = 3.0d0
r2 = 9.00d0
/
&atoms
database = './'
label(1) = 'Fe'
/
&self
nstep = 3
/
&energy
fermi = -0.042265
energy_min = -2.0
energy_max = 0.8
channels_ldos = 2500
/
&control
calctype = 'B'
nsp = 4
lld = 20
recur = 'block'
/
&mix
beta = 0.01
mixtype = 'broyden'
/
&hamiltonian
hoh = .false.
theta_ss = 90.0
/
&frozen_magnon
mode = 'mft'
branch_mode = 'auto'
theta_probe = 20.0
active_moment_threshold = 1.0d-6
q_file = 'q_points.dat'
q_coordinates = 'cartesian'
/
"""  # rslmtoasa tests/scf/cases/frozen_magnon/bccFe_auto/input.nml, verbatim
A = np.array([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]])  # rows = bcc primitive vectors (alat)
LATTICE = "&lattice\nalat = 2.8612\na(:,1) = -.5, .5, .5\na(:,2) = .5, -.5, .5\na(:,3) = .5, .5, -.5\nntype = 1\n/\n"
INPUT = (
    "&calculation\npost_processing = 'none'\n/\n" + LATTICE
    + "&control\nnsp = {nsp}\n/\n&hamiltonian\nhoh = .false.\n/\n&mix\nbeta = 0.01\n/\n"
)
QRED = np.array([[0, 0, 0], [0.5, 0, 0], [0, 1 / 3, 0], [0.25, 0.25, 0], [0.1, 0.2, 0.3], [0.5, 0.5, 0.5]])
J1, M = 2.5e-3, 2.2
CUBE = np.array([[sx, sy, sz] for sx in (-.5, .5) for sy in (-.5, .5) for sz in (-.5, .5)])


def make_source(path, nsp=3):
    path.mkdir()
    (path / "input.nml").write_text(INPUT.format(nsp=nsp))
    (path / "Fe.nml").write_text("&type\nlabel = 'Fe'\n/\n")
    return path


def make_run(path, theta_deg, mode="mft", nrec=1, swap=False, shuffle_q=False, direct=True, lat=A, nbrs=CUBE, lattice_text=LATTICE):
    """A finished run: E = (sin^2/2) J1 sum_R [1 - cos(2 pi q.R)] over the 8 bcc NN vectors R."""
    path.mkdir()
    sin2 = np.sin(np.radians(theta_deg)) ** 2
    qcart = QRED @ np.linalg.inv(lat).T  # q_cart = transpose(inv(A_cols)) q_red, A_cols = lat.T
    de = sin2 / 2 * J1 * (1 - np.cos(2 * np.pi * qcart @ nbrs.T)).sum(axis=1)
    if mode == "scf":  # eband is junk, etot carries the energy
        etot, eband = -3.0 + de, -1.9 + 0.01 * np.arange(len(de))
    else:  # etot is a constant copy of the reference
        etot, eband = np.full(len(de), -3.0), -1.9 + de
    if swap:
        etot, eband = eband, etot
    omega = 4 * de / (M * sin2)
    lines = ["# frozen magnon", f"# Number of sublattices (nrec): {nrec}"]
    for i in range(len(de)):
        mt = "".join(f"{M:16.8E}" for _ in range(nrec))
        lines.append("".join(f"{v:12.6f}" for v in qcart[i]) + f"{etot[i]:16.8E}{eband[i]:16.8E}{mt}{omega[i]:16.8E}")
    (path / "frozen_magnon.dat").write_text("\n".join(lines) + "\n")
    order = list(reversed(range(len(de)))) if shuffle_q else list(range(len(de)))
    write_rs_qfile((QRED if direct else qcart)[order], path / "q.dat")
    fm = f"&frozen_magnon\nmode = '{mode}'\nq_file = 'q.dat'\nq_coordinates = '{'direct' if direct else 'cartesian'}'\n/\n"
    nml = INPUT.format(nsp=3).replace(LATTICE, lattice_text).replace("&mix", fm + "&mix").replace("&hamiltonian\n", f"&hamiltonian\ntheta_ss = {theta_deg}\n")
    (path / "input.nml").write_text(nml)
    return path, de


def test_qfile_round_trip_is_exact(tmp_path):
    q = np.array([[0.0, 0, 0], [1 / 3, -2 / 3, 0.1]])
    write_rs_qfile(q, tmp_path / "q.dat")
    assert (tmp_path / "q.dat").read_text().splitlines()[0] == "2"
    assert np.array_equal(np.loadtxt(tmp_path / "q.dat", skiprows=1), q)
    (tmp_path / "m.txt").write_text("# comment\n0 0 0\n0.5 0 0 # tail\n\n")
    assert np.array_equal(read_mope_qpoints(tmp_path / "m.txt"), [[0, 0, 0], [0.5, 0, 0]])


def test_prepare_patches_deck(tmp_path):
    src = make_source(tmp_path / "src")
    out = prepare_spiral_deck(src, QRED, tmp_path / "run", theta_ss_deg=30.0, mode="mft")
    nml = f90nml.read(str(out / "input.nml"))
    assert nml["calculation"]["post_processing"] == "frozen_magnon"
    assert nml["hamiltonian"]["theta_ss"] == 30.0 and nml["hamiltonian"]["hoh"] is False
    assert dict(nml["frozen_magnon"]) == {
        "mode": "mft", "branch_mode": "acoustic", "q_file": "qpoints_rs.dat", "q_coordinates": "direct"}
    assert dict(nml["mix"]) == {"beta": 0.01}
    assert (out / "Fe.nml").read_text() == (src / "Fe.nml").read_text()
    assert "frozen_magnon" not in f90nml.read(str(src / "input.nml"))
    assert np.array_equal(np.loadtxt(out / "qpoints_rs.dat", skiprows=1), QRED)


def test_prepare_overrides_existing_frozen_magnon_group(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    (src / "input.nml").write_text(REAL_DECK)
    out = prepare_spiral_deck(src, QRED, tmp_path / "run", theta_ss_deg=45.0)
    nml = f90nml.read(str(out / "input.nml"))
    assert nml["frozen_magnon"]["mode"] == "scf" and nml["frozen_magnon"]["branch_mode"] == "acoustic"
    assert nml["frozen_magnon"]["theta_probe"] == 20.0 and nml["hamiltonian"]["theta_ss"] == 45.0


def test_prepare_rejections(tmp_path):
    src, bad = make_source(tmp_path / "src"), make_source(tmp_path / "collinear", nsp=2)
    with pytest.raises(ValueError, match="nsp"):
        prepare_spiral_deck(bad, QRED, tmp_path / "o1", theta_ss_deg=30.0)
    with pytest.raises(ValueError, match="0, 0, 0"):
        prepare_spiral_deck(src, QRED[1:], tmp_path / "o2", theta_ss_deg=30.0)
    for theta in (0.0, 180.0):
        with pytest.raises(ValueError, match="theta_ss"):
            prepare_spiral_deck(src, QRED, tmp_path / "o3", theta_ss_deg=theta)
    prepare_spiral_deck(src, QRED, tmp_path / "o4", theta_ss_deg=30.0)
    with pytest.raises(FileExistsError):
        prepare_spiral_deck(src, QRED, tmp_path / "o4", theta_ss_deg=30.0)
    assert not (tmp_path / "o1").exists() and not (tmp_path / "o2").exists()


@pytest.mark.parametrize("theta,scale", [(90.0, 0.5), (30.0, 0.125)])
@pytest.mark.parametrize("mode", ["mft", "scf"])
def test_collect_matches_closed_form(tmp_path, theta, scale, mode):
    run, de = make_run(tmp_path / "run", theta, mode=mode)
    info = collect_spiral(run, tmp_path / "out", shells=3)
    rows = np.loadtxt(tmp_path / "out" / "frozen_magnon_energies.txt")
    assert np.allclose(rows[:, :3], QRED, atol=1e-12, rtol=0)
    # the dat keeps 9 significant digits of an energy of 2-3 Ry: dE good to ~1e-8 Ry = 1e-5 mRy
    assert np.allclose(rows[:, 3], 1000 * de, atol=2e-5, rtol=0)
    assert info["energy_scale"] == pytest.approx(scale)
    meta = json.loads((tmp_path / "out" / "rsutil_mope_spiral.json").read_text())
    assert meta["schema"] == "rsutil-mope-spiral-v1" and meta["mode"] == mode and meta["nrec"] == 1
    assert meta["energy_scale"] == pytest.approx(scale) and f"--fm-energy-scale {scale}" in meta["mope_command"]
    assert set(meta["sources"]) == {"input.nml", "q.dat", "frozen_magnon.dat"}
    text = (tmp_path / "out" / "frozen_magnon_vectors.yaml").read_text()
    assert "numbers: [1]" in text
    vecs = [list(map(int, m.split(","))) for m in re.findall(r"r: \[([^\]]*)\]", text)]
    assert np.allclose(sorted(np.linalg.norm(np.array(vecs) @ A, axis=1)), [np.sqrt(3) / 2, 1.0, np.sqrt(2)])


def test_collect_cartesian_q_file_and_units(tmp_path):
    run, de = make_run(tmp_path / "run", 90.0, direct=False)
    collect_spiral(run, tmp_path / "out", energy_unit="meV")
    rows = np.loadtxt(tmp_path / "out" / "frozen_magnon_energies.txt")
    assert np.allclose(rows[:, :3], QRED, atol=1e-12, rtol=0)  # cartesian input converted back to reduced
    assert np.allclose(rows[:, 3], de * 13605.693122994, atol=2e-4, rtol=0)


@pytest.mark.parametrize("kwargs,match", [
    ({"nrec": 2}, "multi-sublattice"),
    ({"swap": True}, "inconsistent"),
    ({"shuffle_q": True}, "do not match"),
])
def test_collect_rejects_bad_runs(tmp_path, kwargs, match):
    run, _ = make_run(tmp_path / "run", 90.0, **kwargs)
    with pytest.raises(ValueError, match=match):
        collect_spiral(run, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_collect_rejects_first_row_not_gamma(tmp_path):
    run, _ = make_run(tmp_path / "run", 90.0)
    lines = (run / "frozen_magnon.dat").read_text().splitlines()
    (run / "frozen_magnon.dat").write_text("\n".join(lines[:2] + lines[3:] + [lines[2]]) + "\n")
    write_rs_qfile(np.vstack([QRED[1:], QRED[:1]]), run / "q.dat")
    with pytest.raises(ValueError, match="Gamma"):
        collect_spiral(run, tmp_path / "out")


def test_cli_prepare_and_collect(tmp_path, monkeypatch, capsys):
    src = make_source(tmp_path / "src")
    (tmp_path / "q.txt").write_text("# setup\n" + "\n".join(" ".join(map(repr, q)) for q in QRED.tolist()))
    argv = ["rsutil", "mope", "spiral", "prepare", str(src), "--qpoints", str(tmp_path / "q.txt"),
            "--output", str(tmp_path / "run"), "--theta-ss", "30"]
    monkeypatch.setattr(sys, "argv", argv)
    assert main() == 0 and (tmp_path / "run" / "qpoints_rs.dat").is_file()
    assert main() == 1 and "ERROR" in capsys.readouterr().err  # existing output directory
    run, _ = make_run(tmp_path / "fin", 30.0)
    monkeypatch.setattr(sys, "argv", ["rsutil", "mope", "spiral", "collect", str(run), "--output", str(tmp_path / "out"),
                                      "--energy-unit", "Ry", "--shells", "2"])
    assert main() == 0 and (tmp_path / "out" / "frozen_magnon_energies.txt").is_file()


def test_collect_hexagonal_lattice_not_symmetric(tmp_path):
    """The bcc matrix is symmetric; this one is not, so a transposed a(:,i) would be caught."""
    h = 0.8660254037844386
    hexa = np.array([[1, 0, 0], [-0.5, h, 0], [0, 0, 1.6]])
    text = "&lattice\nalat = 3.0\na(:,1) = 1, 0, 0\na(:,2) = -0.5, 0.8660254037844386, 0\na(:,3) = 0, 0, 1.6\n/\n"
    nbrs = np.array([[1, 0, 0], [-1, 0, 0], [-0.5, h, 0], [0.5, -h, 0], [0.5, h, 0], [-0.5, -h, 0]])
    run, de = make_run(tmp_path / "run", 90.0, direct=False, lat=hexa, nbrs=nbrs, lattice_text=text)
    collect_spiral(run, tmp_path / "out", shells=3)
    rows = np.loadtxt(tmp_path / "out" / "frozen_magnon_energies.txt")
    qcart = np.loadtxt(run / "q.dat", skiprows=1)
    expected = np.array([[sum(hexa[i][k] * q[k] for k in range(3)) for i in range(3)] for q in qcart])
    assert np.allclose(rows[:, :3], expected, atol=1e-12, rtol=0)
    assert np.allclose(rows[:, 3], 1000 * de, atol=2e-5, rtol=0)
    text = (tmp_path / "out" / "frozen_magnon_vectors.yaml").read_text()
    vecs = [list(map(int, m.split(","))) for m in re.findall(r"r: \[([^\]]*)\]", text)]
    assert np.allclose(np.linalg.norm(np.array(vecs) @ hexa, axis=1), [1.0, 1.6, np.sqrt(3)])
