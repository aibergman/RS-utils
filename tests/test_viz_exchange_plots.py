"""Exchange, DMI and damping plots built on rsutil.viz.exchange_tables."""

from __future__ import annotations

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("matplotlib")
import matplotlib

matplotlib.use("Agg")

from rsutil.viz._common import origin_dirs
from rsutil.viz.exchange_tables import (
    MRY_TO_KELVIN,
    load_damping_pairs,
    load_exchange_pairs,
    mean_field_tc,
    site_sums,
)
from rsutil.viz.plot_exchange import add_plot_exchange_arguments, damping_groups, plot_exchange
from rsutil.viz.plot_exchange_compare import add_plot_exchange_compare_arguments, plot_exchange_compare
from rsutil.viz.plot_exchange_map import (
    add_plot_exchange_map_arguments,
    plot_exchange_map,
    site_operations,
    unfold,
)
from rsutil.viz.plot_schematic import add_plot_schematic_arguments, plot_schematic
from rsutil.viz._common import RunInputs


J1, J2 = 1.0, 0.5
NN = [np.array(v, dtype=float) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
NNN = [np.array(v, dtype=float) for v in product((-1, 0, 1), repeat=3) if sum(abs(x) for x in v) == 2]


def _namelists(directory: Path) -> None:
    (directory / "lattice.nml").write_text(
        "&lattice\n"
        "a(:, 1) = 1.0, 0.0, 0.0\n"
        "a(:, 2) = 0.0, 1.0, 0.0\n"
        "a(:, 3) = 0.0, 0.0, 1.0\n"
        "crd(:, 1) = 0.0, 0.0, 0.0\n"
        "izp(1) = 1\n"
        "nbulk_bulk = 1\nntot = 1\nnbas = 1\nnrec = 1\nirec(1) = 1\n"
        "/\n",
        encoding="utf-8",
    )
    (directory / "input.nml").write_text(
        "&lattice\nalat = 2.87\n/\n&atoms\nlabel(1) = 'Fe'\n/\n", encoding="utf-8"
    )


def _jij_rows(vectors, value, *, d_scale=0.0):
    jij, dij = [], []
    for vector in vectors:
        r = float(np.linalg.norm(vector))
        jij.append(f"1 1 {vector[0]:.6f} {vector[1]:.6f} {vector[2]:.6f} {value:.6f} {r:.6f}")
        dij.append(f"1 1 {vector[0]:.6f} {vector[1]:.6f} {vector[2]:.6f} 0.0 0.0 {d_scale:.6f} {r:.6f}")
    return jij, dij


@pytest.fixture()
def calc(tmp_path: Path) -> Path:
    root = tmp_path / "calc"
    root.mkdir()
    _namelists(root)
    for name, scale in (("Atom_1", 1.0), ("Atom_1_lp", 3.0)):
        atom = root / name
        atom.mkdir()
        _namelists(atom)
        j1, d1 = _jij_rows(NN, J1 * scale, d_scale=0.01)
        j2, d2 = _jij_rows(NNN, J2 * scale)
        onsite = "1 1 0.0 0.0 0.0 25.0 0.0"
        (atom / "jijso.out").write_text("\n".join([onsite, *j1, *j2]) + "\n", encoding="utf-8")
        (atom / "dijso.out").write_text("\n".join([*d1, *d2]) + "\n", encoding="utf-8")
        damping = ["#  i j alpha: xx xy xz yx yy yz zx zy zz transverse dist rij"]
        damping.append("1 1 " + " ".join(["2.0E-03"] * 10) + " 0.0 0.0 0.0 0.0")
        for index, vector in enumerate(NN, start=2):
            damping.append(f"1 {index} " + " ".join(["1.0E-05"] * 10)
                           + f" 1.0 {-vector[0]} {-vector[1]} {-vector[2]}")
        (atom / "alldampings.out").write_text("\n".join(damping) + "\n", encoding="utf-8")
    return root


def _args(add_arguments, *argv):
    parser = argparse.ArgumentParser()
    add_arguments(parser)
    return parser.parse_args([str(value) for value in argv])


def test_origin_dirs_skip_variant_folders_and_sort_numerically(tmp_path: Path) -> None:
    for name in ("Atom_10", "Atom_2", "Atom_1", "Atom_1_lp", "Atom_1_oneshot"):
        (tmp_path / name).mkdir()
    assert [name for name, _ in origin_dirs(tmp_path)] == ["Atom_1", "Atom_2", "Atom_10"]


def test_site_sum_and_mean_field_tc(calc: Path) -> None:
    rows = load_exchange_pairs(origin_dirs(calc))
    assert {row.origin for row in rows} == {"Atom_1"}
    assert all(not row.onsite for row in rows)
    assert all(row.D is not None for row in rows)
    j0 = site_sums(rows, "J")["Atom_1"]
    assert j0 == pytest.approx(6 * J1 + 12 * J2)
    tc, matrix, labels = mean_field_tc(rows)
    assert labels == ["Fe"]
    assert tc == pytest.approx(2.0 / 3.0 * j0 * MRY_TO_KELVIN)


def test_pair_damping_view_excludes_onsite_and_cumulative_keeps_it(calc: Path) -> None:
    rows = load_damping_pairs(origin_dirs(calc))
    pairs, cumulative, onsite = damping_groups(rows, "total", include_onsite=True)
    assert onsite == {"Fe": pytest.approx(2.0e-3)}
    assert sum(len(points) for points in pairs.values()) == 6
    total = sum(value * weight for points in cumulative.values() for _, value, weight in points)
    assert total == pytest.approx(2.0e-3 + 6 * 1.0e-5)


def test_plot_exchange_writes_jij_dmi_and_damping_figures(calc: Path, tmp_path: Path) -> None:
    out = tmp_path / "plots"
    assert plot_exchange(_args(add_plot_exchange_arguments, calc, "--output-prefix", out / "fe", "--dpi", 50)) == 0
    for name in ("Jij_pairs", "Jij_cumulative", "Dij_pairs", "alpha_pairs", "alpha_cumulative"):
        assert (out / f"fe_{name}.png").stat().st_size > 0


def test_unfold_completes_shells_from_representatives(calc: Path) -> None:
    # With m along z the cubic group reduces to 4/mmm: x and z bonds are
    # different orbits, so one representative of each is needed.
    representatives = [(1, 0, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1)]
    rows = [row for row in load_exchange_pairs(origin_dirs(calc))
            if any(np.allclose(row.displacement, vector) for vector in representatives)]
    assert len(rows) == 4
    operations = site_operations(RunInputs(calc), 0, (0.0, 0.0, 1.0))
    assert len(operations) == 16
    assert len(site_operations(RunInputs(calc), 0, (1.0, 1.0, 1.0))) == 12  # -3m about [111]
    full = unfold(rows, operations)
    distances = sorted(round(float(np.linalg.norm(row.displacement)), 3) for row in full)
    assert distances.count(1.0) == 6
    assert distances.count(1.414) == 12
    assert all(row.J == pytest.approx(J1) for row in full if round(row.distance, 3) == 1.0)
    assert all(np.linalg.norm(row.D) == pytest.approx(0.01) for row in full if round(row.distance, 3) == 1.0)


def test_exchange_map_and_schematic_and_compare_render(calc: Path, tmp_path: Path) -> None:
    out = tmp_path / "plots"
    assert plot_exchange_map(_args(add_plot_exchange_map_arguments, calc, "--output-prefix", out / "m", "--dpi", 50)) == 0
    assert (out / "m_exchange_map_Atom_1.png").is_file()
    assert plot_schematic(_args(add_plot_schematic_arguments, calc, "--output-prefix", out / "s", "--dpi", 50)) == 0
    assert (out / "s_structure.png").is_file()
    assert (out / "s_structure_exchange.png").is_file()
    target = out / "compare.png"
    assert plot_exchange_compare(_args(
        add_plot_exchange_compare_arguments, calc / "Atom_1", calc / "Atom_1_lp", "--output", target, "--dpi", 50,
    )) == 0
    assert target.is_file()
