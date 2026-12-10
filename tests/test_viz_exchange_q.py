"""Lattice Fourier transforms J(q) and alpha(q) (rsutil viz exchange-q)."""

from __future__ import annotations

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("matplotlib")
pytest.importorskip("pymatgen")
import matplotlib

matplotlib.use("Agg")

from rsutil.viz._common import RunInputs, origin_dirs
from rsutil.viz.exchange_tables import (
    MRY_TO_KELVIN,
    load_damping_pairs,
    load_exchange_pairs,
)
from rsutil.viz.plot_exchange_q import (
    add_plot_exchange_q_arguments,
    damping_branches,
    dmi_branches,
    high_symmetry_path,
    lattice_fourier,
    plot_exchange_q,
    site_couplings,
)

AXES = [np.array(v, dtype=float) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
BCC_NN = [0.5 * np.array(v, dtype=float) for v in product((-1, 1), repeat=3)]


def _write_namelists(directory: Path, basis, types, labels) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    lines = ["&lattice", "a(:, 1) = 1.0, 0.0, 0.0", "a(:, 2) = 0.0, 1.0, 0.0", "a(:, 3) = 0.0, 0.0, 1.0"]
    lines += [f"crd(:, {k}) = {x}, {y}, {z}" for k, (x, y, z) in enumerate(basis, start=1)]
    lines += [f"izp({k}) = {t}" for k, t in enumerate(types, start=1)]
    n = len(basis)
    lines += [f"nbulk_bulk = {n}", f"ntot = {n}", f"nbas = {n}", f"nrec = {n}"]
    lines += [f"irec({k}) = {k}" for k in range(1, n + 1)] + ["/"]
    (directory / "lattice.nml").write_text("\n".join(lines) + "\n", encoding="utf-8")
    atoms = "".join(f"label({k}) = '{label}'\n" for k, label in enumerate(labels, start=1))
    (directory / "input.nml").write_text(f"&lattice\nalat = 2.87\n/\n&atoms\n{atoms}/\n", encoding="utf-8")


def _jij(type_i: int, shells) -> str:
    rows = []
    for type_j, vectors, value in shells:
        for v in vectors:
            rows.append(f"{type_i} {type_j} {v[0]:.6f} {v[1]:.6f} {v[2]:.6f} {value:.6f} {np.linalg.norm(v):.6f}")
    return "\n".join(rows) + "\n"


def _damping(shells, onsite=None) -> str:
    rows = ["#  i j alpha: xx xy xz yx yy yz zx zy zz transverse dist rij"]
    if onsite is not None:
        rows.append("1 1 " + " ".join([f"{onsite:.6e}"] * 10) + " 0.0 0.0 0.0 0.0")
    for index, (vectors, value) in enumerate(shells):
        for k, v in enumerate(vectors, start=2):
            tensor = value if isinstance(value, np.ndarray) else np.eye(3) * value
            transverse = 0.5 * (tensor[0, 0] + tensor[1, 1])
            numbers = " ".join(f"{x:.6e}" for x in tensor.ravel())
            rows.append(f"1 {k} {numbers} {transverse:.6e} {np.linalg.norm(v):.6f} {-v[0]} {-v[1]} {-v[2]}")
    return "\n".join(rows) + "\n"


def _dij(type_i: int, pairs) -> str:
    rows = []
    for type_j, vector, d in pairs:
        rows.append(f"{type_i} {type_j} {vector[0]:.6f} {vector[1]:.6f} {vector[2]:.6f} "
                    f"{d[0]:.6f} {d[1]:.6f} {d[2]:.6f} {np.linalg.norm(vector):.6f}")
    return "\n".join(rows) + "\n"


def _single_site(root: Path, shells, damping=None, onsite=None) -> Path:
    _write_namelists(root, [(0, 0, 0)], [1], ["Fe"])
    atom = root / "Atom_1"
    _write_namelists(atom, [(0, 0, 0)], [1], ["Fe"])
    (atom / "jijso.out").write_text(_jij(1, shells), encoding="utf-8")
    if damping is not None:
        (atom / "alldampings.out").write_text(_damping(damping, onsite), encoding="utf-8")
    return root


def _couplings(root: Path, quantity: str = "J", **kwargs):
    origins = origin_dirs(root)
    inputs = RunInputs.find(origins[0][1])
    rows = load_damping_pairs(origins) if quantity == "alpha" else load_exchange_pairs(origins)
    return site_couplings(rows, inputs, quantity, **kwargs), inputs


def _eig(couplings, q):
    return np.linalg.eigvalsh(lattice_fourier(couplings, np.array([q], dtype=float)))[0]


def test_simple_cubic_matches_analytic_transform_from_reduced_list(tmp_path):
    # One representative per orbit of the m || z site group: unfolding must
    # rebuild 6 nearest and 12 next-nearest neighbors.
    root = _single_site(tmp_path / "sc", [
        (1, [np.array([1.0, 0, 0]), np.array([0, 0, 1.0])], 1.0),
        (1, [np.array([1.0, 1, 0]), np.array([1.0, 0, 1])], 0.5),
    ])
    couplings, _ = _couplings(root)
    assert len(couplings.terms[0]) == 18
    expected = {(0, 0, 0): 12.0, (0, 0.5, 0): 0.0, (0.5, 0.5, 0): -4.0, (0.5, 0.5, 0.5): 0.0}
    for q, value in expected.items():
        assert _eig(couplings, q) == pytest.approx([value], abs=1e-9)
    # J(q) = 2 J1 sum cos(2 pi q_a) + 4 J2 sum_{a<b} cos(2 pi q_a) cos(2 pi q_b)
    q = np.array([0.13, 0.27, 0.41])
    c = np.cos(2 * np.pi * q)
    analytic = 2 * c.sum() + 2.0 * (c[0] * c[1] + c[0] * c[2] + c[1] * c[2])
    assert _eig(couplings, q) == pytest.approx([analytic], abs=1e-9)


def test_equivalent_site_without_origin_folder_uses_space_group(tmp_path):
    # bcc in its two-site cubic cell, only Atom_1 computed: Gamma of the
    # folded zone holds J_bcc(Gamma) = 8 J1 + 6 J2 and J_bcc(H) = -8 J1 + 6 J2.
    root = tmp_path / "bcc"
    basis = [(0, 0, 0), (0.5, 0.5, 0.5)]
    _write_namelists(root, basis, [1, 1], ["Fe"])
    _write_namelists(root / "Atom_1", basis, [1, 1], ["Fe"])
    (root / "Atom_1" / "jijso.out").write_text(_jij(1, [(1, BCC_NN, 1.0), (1, AXES, 0.3)]), encoding="utf-8")
    couplings, _ = _couplings(root)
    assert couplings.sites == [0, 1]
    assert not couplings.notes
    assert _eig(couplings, (0, 0, 0)) == pytest.approx([-6.2, 9.8], abs=1e-9)


def test_two_sublattice_matrix_at_gamma(tmp_path):
    root = tmp_path / "b2"
    basis = [(0, 0, 0), (0.5, 0.5, 0.5)]
    _write_namelists(root, basis, [1, 2], ["Fe", "Co"])
    for index, (type_i, shells) in enumerate(((1, [(2, BCC_NN, 1.2), (1, AXES, 0.4)]),
                                              (2, [(1, BCC_NN, 1.2), (2, AXES, -0.2)])), start=1):
        atom = root / f"Atom_{index}"
        _write_namelists(atom, basis, [1, 2], ["Fe", "Co"])
        (atom / "jijso.out").write_text(_jij(type_i, shells), encoding="utf-8")
    couplings, _ = _couplings(root)
    expected = np.linalg.eigvalsh(np.array([[6 * 0.4, 8 * 1.2], [8 * 1.2, 6 * -0.2]]))
    assert _eig(couplings, (0, 0, 0)) == pytest.approx(expected, abs=1e-9)


def test_moment_normalized_damping_has_real_branches(tmp_path):
    # alldampings.out divides alpha_ij by the origin moment, so the sublattice
    # matrix is m^-1 K with K symmetric: the raw matrix must be diagonalized.
    root = tmp_path / "b2"
    basis = [(0, 0, 0), (0.5, 0.5, 0.5)]
    _write_namelists(root, basis, [1, 2], ["Fe", "Co"])
    moments = {1: 2.5, 2: 0.5}
    k_offsite, k_onsite = 4e-3, {1: 5e-3, 2: 2e-3}
    for index in (1, 2):
        atom = root / f"Atom_{index}"
        _write_namelists(atom, basis, [1, 2], ["Fe", "Co"])
        (atom / "alldampings.out").write_text(
            _damping([(BCC_NN, k_offsite / 8 / moments[index])], onsite=k_onsite[index] / moments[index]),
            encoding="utf-8")
        (atom / "jijso.out").write_text(_jij(index, [(3 - index, BCC_NN, 1.0)]), encoding="utf-8")
    exchange, inputs = _couplings(root)
    couplings = site_couplings(load_damping_pairs(origin_dirs(root)), inputs, "alpha",
                               origin_sites=exchange.origin_sites)
    assert couplings.sites == [0, 1] and couplings.onsite
    branches, imaginary = damping_branches(couplings, np.zeros((1, 3)))
    matrix = np.diag([1 / moments[1], 1 / moments[2]]) @ np.array(
        [[k_onsite[1], k_offsite], [k_offsite, k_onsite[2]]])
    assert imaginary < 1e-12
    assert branches[0] == pytest.approx(np.sort(np.linalg.eigvals(matrix).real), rel=1e-6)


def test_damping_tensor_components_rotate_with_the_shell(tmp_path):
    tensor = np.diag([1e-3, 3e-3, 5e-3])
    root = _single_site(tmp_path / "sc", [(1, AXES, 1.0)],
                        damping=[([np.array([1.0, 0, 0])], tensor)], onsite=2e-3)
    origins = origin_dirs(root)
    inputs = RunInputs.find(origins[0][1])
    rows = load_damping_pairs(origins, "xx")
    couplings = site_couplings(rows, inputs, "alpha", component="xx")
    # (1,0,0) and its images +-x, +-y around z: xx is 1e-3 along x, 3e-3 along y.
    alpha_gamma = damping_branches(couplings, np.zeros((1, 3)))[0][0, 0]
    assert alpha_gamma == pytest.approx(2e-3 + 2 * 1e-3 + 2 * 3e-3, rel=1e-6)


def test_path_follows_seekpath_and_custom_points(tmp_path):
    root = _single_site(tmp_path / "sc", [(1, AXES, 1.0)])
    inputs = RunInputs.find(root / "Atom_1")
    path = high_symmetry_path(inputs, npoints=120)
    assert path.labels[0] == r"$\Gamma$" and "X|R" in path.labels
    assert len(path.pieces) == 2
    custom = high_symmetry_path(inputs, ["G", "X", "|", "M", "R"], npoints=60)
    assert len(custom.pieces) == 2
    assert np.allclose(custom.fractional[0], 0) and np.allclose(custom.fractional[-1], 0.5)
    with pytest.raises(ValueError, match="unknown q point"):
        high_symmetry_path(inputs, ["GAMMA", "Q"])


def _args(folder: Path, *extra: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    add_plot_exchange_q_arguments(parser)
    return parser.parse_args([str(folder), "--dpi", "40", "--npoints", "80", *extra])


def test_cli_writes_figure_data_and_mean_field_tc(tmp_path, capsys):
    root = _single_site(tmp_path / "sc", [(1, AXES, 1.0), (1, [v for v in product((-1, 0, 1), repeat=3)
                                                              if sum(map(abs, v)) == 2], 0.5)],
                        damping=[(AXES, 1e-5)], onsite=2e-3)
    assert plot_exchange_q(_args(root, "--save-data")) == 0
    output = capsys.readouterr().out
    assert (root / "exchange_q.png").is_file()
    assert f"mean-field T_c = {2 / 3 * 12 * MRY_TO_KELVIN:.0f} K" in output
    assert "alpha_transverse(Gamma) = 0.00206" in output
    data = np.loadtxt(root / "exchange_q.dat")
    assert data.shape[1] == 6 and data[0, 4] == pytest.approx(12.0)


def test_cli_reports_maximum_away_from_gamma(tmp_path, capsys):
    root = _single_site(tmp_path / "afm", [(1, AXES, -1.0)])
    assert plot_exchange_q(_args(root, "--observables", "jij")) == 0
    output = capsys.readouterr().out
    assert "maximum 6.000 mRy at R" in output
    assert "T_c" not in output


def _neel_film(root: Path, d: float = 0.3) -> Path:
    # Fe on a square net with Pt above it: Fe has C4v site symmetry, so
    # Neel-type DMI D_0R = d (z x R) survives.  Only (1,0,0) is printed.
    basis = [(0, 0, 0), (0, 0, 0.3)]
    _write_namelists(root, basis, [1, 2], ["Fe", "Pt"])
    atom = root / "Atom_1"
    _write_namelists(atom, basis, [1, 2], ["Fe", "Pt"])
    (atom / "jijso.out").write_text(_jij(1, [(1, AXES[:4], 1.0)]), encoding="utf-8")
    (atom / "dijso.out").write_text(_dij(1, [(1, np.array([1.0, 0, 0]), (0.0, d, 0.0))]), encoding="utf-8")
    return root


def test_dmi_transform_of_neel_couplings_matches_analytic(tmp_path):
    root = _neel_film(tmp_path / "film")
    couplings, _ = _couplings(root, "D")
    assert couplings.sites == [0] and len(couplings.terms[0]) == 4
    q = np.array([[0.13, 0.27, 0.0], [0.25, 0.0, 0.0], [0.0, 0.0, 0.0]])
    phase = 2 * np.pi * q
    assert dmi_branches(couplings, q, "y")[:, 0] == pytest.approx(0.6 * np.sin(phase[:, 0]), abs=1e-9)
    assert dmi_branches(couplings, q, "x")[:, 0] == pytest.approx(-0.6 * np.sin(phase[:, 1]), abs=1e-9)
    assert dmi_branches(couplings, q, "z")[:, 0] == pytest.approx(0.0, abs=1e-12)
    # D(q) is odd in q
    assert dmi_branches(couplings, -q, "y")[:, 0] == pytest.approx(-0.6 * np.sin(phase[:, 0]), abs=1e-9)


def test_dmi_cancels_with_inversion_symmetry(tmp_path, capsys):
    root = _single_site(tmp_path / "sc", [(1, AXES, 1.0)])
    (root / "Atom_1" / "dijso.out").write_text(
        _dij(1, [(1, np.array([1.0, 0, 0]), (0.0, 0.2, 0.0))]), encoding="utf-8")
    couplings, _ = _couplings(root, "D")
    q = np.array([[0.13, 0.27, 0.41]])
    for component in "xyz":
        assert dmi_branches(couplings, q, component)[0, 0] == pytest.approx(0.0, abs=1e-12)
    assert plot_exchange_q(_args(root, "--observables", "dmi")) == 0
    assert "D(q) negligible on this path" in capsys.readouterr().out


def test_cli_writes_dmi_columns(tmp_path, capsys):
    root = _neel_film(tmp_path / "film")
    assert plot_exchange_q(_args(root, "--observables", "jij", "dmi", "--dmi-component", "x", "y",
                                 "--save-data")) == 0
    assert "largest |D^" in capsys.readouterr().out
    header = (root / "exchange_q.dat").read_text().splitlines()[0].split()
    assert header[-2:] == ["Dx(mRy)_1", "Dy(mRy)_1"]
