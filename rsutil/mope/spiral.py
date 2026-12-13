"""Convert between mope frozen-magnon fit inputs and RS-LMTO-ASA ``frozen_magnon`` runs."""

from __future__ import annotations

import itertools
import json
import re
import shutil
from pathlib import Path

import f90nml
import numpy as np

from ..core.hashing import hash_file

RY_TO_EV = 13.605693122994
_UNIT_FACTORS = {"Ry": 1.0, "mRy": 1000.0, "eV": RY_TO_EV, "meV": 1000.0 * RY_TO_EV}
_ETOT_MODES = {"scf"}
_EBAND_MODES = {"mft", "mft_constrained", "corrected_mft"}
_SHELL_TOL = 1e-6


def read_mope_qpoints(path: str | Path) -> np.ndarray:
    """Read ``qx qy qz`` rows (reduced reciprocal coordinates; ``#`` comments allowed)."""

    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].split()
        if not line:
            continue
        if len(line) != 3:
            raise ValueError(f"{path}: expected 'qx qy qz', got {' '.join(line)!r}")
        rows.append([float(value) for value in line])
    if not rows:
        raise ValueError(f"{path}: no q points")
    return np.array(rows)


def write_rs_qfile(qpoints, path: str | Path) -> None:
    """Write an RS q file: the point count, then one ``qx qy qz`` row per point."""

    qpoints = np.asarray(qpoints, dtype=float)
    lines = [str(len(qpoints))] + ["  ".join(f"{value:.16g}" for value in row) for row in qpoints]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def prepare_spiral_deck(source_dir, qpoints, output_dir, *, theta_ss_deg, mode="scf") -> Path:
    """Copy a noncollinear deck and turn it into a ``frozen_magnon`` run on ``qpoints``."""

    source_dir, output_dir = Path(source_dir), Path(output_dir)
    qpoints = np.asarray(qpoints, dtype=float)
    if not 0.0 < theta_ss_deg < 180.0:
        raise ValueError(f"theta_ss must lie in (0, 180) degrees, got {theta_ss_deg}")
    if mode not in ("scf", "mft"):
        raise ValueError(f"mode must be 'scf' or 'mft', got {mode!r}")
    if qpoints.ndim != 2 or qpoints.shape[1] != 3 or len(qpoints) == 0:
        raise ValueError("qpoints must have shape (N, 3)")
    if np.any(qpoints[0] != 0.0):
        raise ValueError("the first q point must be exactly (0, 0, 0): it is the reference")
    input_path = source_dir / "input.nml"
    nsp = f90nml.read(str(input_path)).get("control", {}).get("nsp")
    if nsp not in (3, 4):
        raise ValueError(f"frozen_magnon needs a noncollinear deck (&control nsp = 3 or 4), got nsp = {nsp}")

    output_dir.mkdir(parents=True)
    for nml in sorted(source_dir.glob("*.nml")):
        shutil.copy2(nml, output_dir / nml.name)
    write_rs_qfile(qpoints, output_dir / "qpoints_rs.dat")
    patch = {
        "calculation": {"post_processing": "frozen_magnon"},
        "hamiltonian": {"theta_ss": float(theta_ss_deg)},
        "frozen_magnon": {
            "mode": mode,
            "branch_mode": "acoustic",
            "q_file": "qpoints_rs.dat",
            "q_coordinates": "direct",
        },
    }
    f90nml.patch(str(input_path), patch, str(output_dir / "input.nml"))
    return output_dir


def _lattice_vectors(run_dir: Path, input_nml) -> np.ndarray:
    """Lattice vectors (rows, alat units) from ``lattice.nml`` or the ``&lattice`` group of ``input.nml``."""

    groups = [input_nml]
    if (run_dir / "lattice.nml").is_file():
        groups.insert(0, f90nml.read(str(run_dir / "lattice.nml")))
    for nml in groups:
        a = nml.get("lattice", {}).get("a")
        if a is not None:
            return np.asarray(a, dtype=float).reshape(3, 3)
    raise ValueError("the deck has no explicit lattice vectors; set a(:,1), a(:,2), a(:,3) in &lattice (crystal_sym alone is not enough)")


def _read_dat(path: Path) -> tuple[int, np.ndarray]:
    nrec, rows = None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            match = re.fullmatch(r"#\s*Number of sublattices \(nrec\):\s*(\d+)\s*", line)
            if match:
                nrec = int(match.group(1))
        elif line.strip():
            rows.append([float(value) for value in line.split()])
    if nrec is None:
        raise ValueError(f"{path}: no '# Number of sublattices (nrec): N' header")
    if nrec != 1:
        raise ValueError(
            f"{path}: nrec = {nrec}; multi-sublattice spirals are not supported "
            "(the rslmtoasa acoustic-branch ansatz is an open upstream question)"
        )
    if not rows:
        raise ValueError(f"{path}: no data rows")
    data = np.array(rows)
    if data.ndim != 2 or data.shape[1] != 3 + 2 + nrec + 1:
        raise ValueError(f"{path}: expected {3 + 2 + nrec + 1} columns per row")
    return nrec, data


def _shell_representatives(lattice: np.ndarray, shells: int) -> list[list[int]]:
    """One integer translation per distance shell of nonzero lattice translations."""

    def enumerate_shells(span: int) -> list[tuple[float, list[int]]]:
        found = []
        for n in itertools.product(range(-span, span + 1), repeat=3):
            length = float(np.linalg.norm(np.array(n) @ lattice))
            if length > 1e-9:
                found.append((length, n))
        found.sort(key=lambda item: item[0])
        groups: list[list[tuple[float, tuple]]] = []
        for item in found:
            if groups and item[0] - groups[-1][0][0] <= _SHELL_TOL:
                groups[-1].append(item)
            else:
                groups.append([item])
        return [
            (group[0][0], list(min((m for _, m in group), key=lambda m: (sum(map(abs, m)), tuple(-v for v in m)))))
            for group in groups
        ]

    span = 2
    previous = enumerate_shells(span)
    while True:
        span += 1
        current = enumerate_shells(span)
        if len(current) >= shells and all(
            abs(a[0] - b[0]) <= _SHELL_TOL and a[1] == b[1] for a, b in zip(previous[:shells], current[:shells])
        ):
            return [n for _, n in current[:shells]]
        previous = current


def _write_vectors_yaml(path: Path, lattice: np.ndarray, vectors: list[list[int]]) -> None:
    lines = [
        "cell:",
        "  lattice:",
        *[f"    - [{', '.join(repr(float(v)) for v in row)}]" for row in lattice],
        "  positions:",
        "    - [0.0, 0.0, 0.0]",
        "  numbers: [1]",
        "symprec: 1.0e-5",
        "vectors:",
        *[f"  - {{label: J{i}, r: [{', '.join(map(str, n))}]}}" for i, n in enumerate(vectors, 1)],
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def collect_spiral(run_dir, output_dir, *, energy_unit="mRy", shells=3) -> dict:
    """Write the mope fit inputs (energies, vectors, metadata) for a finished ``frozen_magnon`` run."""

    run_dir, output_dir = Path(run_dir), Path(output_dir)
    if energy_unit not in _UNIT_FACTORS:
        raise ValueError(f"energy_unit must be one of {sorted(_UNIT_FACTORS)}, got {energy_unit!r}")
    if shells < 1:
        raise ValueError("shells must be at least 1")
    input_nml = f90nml.read(str(run_dir / "input.nml"))
    fm = input_nml.get("frozen_magnon", {})
    mode = str(fm.get("mode", "mft")).lower()
    if mode not in _ETOT_MODES | _EBAND_MODES:
        raise ValueError(f"unsupported frozen_magnon mode {mode!r}")
    theta_deg = float(input_nml.get("hamiltonian", {}).get("theta_ss", 0.0))
    if not 0.0 < theta_deg < 180.0:
        raise ValueError(f"theta_ss must lie in (0, 180) degrees, got {theta_deg}")
    sin2 = float(np.sin(np.radians(theta_deg)) ** 2)
    lattice = _lattice_vectors(run_dir, input_nml)

    q_path = run_dir / str(fm.get("q_file", ""))
    if "q_file" not in fm or not q_path.is_file():
        raise ValueError(f"q_file {fm.get('q_file')!r} not found in {run_dir}")
    q_lines = [line.split() for line in q_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    q_in = np.array([[float(v) for v in row[:3]] for row in q_lines[1:]])
    q_red = q_in if str(fm.get("q_coordinates", "cartesian")).lower() == "direct" else q_in @ lattice.T
    dat_path = run_dir / str(fm.get("output_file", "frozen_magnon.dat"))
    nrec, data = _read_dat(dat_path)
    if len(data) != len(q_red) or len(q_red) != int(q_lines[0][0]):
        raise ValueError(f"{dat_path} has {len(data)} rows but {q_path} lists {len(q_red)} q points")
    tol = 1e-5 * (1.0 + np.abs(lattice).max())
    if np.abs(data[:, :3] @ lattice.T - q_red).max() > tol:
        raise ValueError(f"q points printed in {dat_path} do not match {q_path} (wrong file or ordering)")
    if np.abs(q_red[0]).max() > 1e-12:
        raise ValueError("the first q point must be Gamma (the reference row)")

    column = 3 if mode in _ETOT_MODES else 4
    delta = data[:, column] - data[0, column]
    expected = data[:, -1] * data[0, 5 : 5 + nrec].sum() * sin2 / 4.0
    # ES16.8E3 rounds each printed value to 9 significant digits (relative 5e-9): two energies in delta, three factors in expected
    tol = 5e-9 * (np.abs(data[:, column]) + abs(data[0, column])) + 5e-9 * 3 * np.abs(expected) + 1e-12
    if np.any(np.abs(delta - expected) > tol):
        raise ValueError(f"omega in {dat_path} is inconsistent with the {'etot' if column == 3 else 'eband'} differences (wrong mode?)")

    output_dir.mkdir(parents=True)
    energies = delta * _UNIT_FACTORS[energy_unit]
    with open(output_dir / "frozen_magnon_energies.txt", "w", encoding="utf-8") as handle:
        handle.write(f"# qx qy qz E ({energy_unit} per cell, relative to the first row)\n")
        for q, e in zip(q_red, energies):
            handle.write(f"{q[0]:.12f} {q[1]:.12f} {q[2]:.12f} {e:.12e}\n")
    _write_vectors_yaml(output_dir / "frozen_magnon_vectors.yaml", lattice, _shell_representatives(lattice, shells))

    scale = sin2 / 2.0
    command = (
        "mope --fm --fm-mode fit --fm-energy-file frozen_magnon_energies.txt "
        f"--fm-vector-file frozen_magnon_vectors.yaml --fm-energy-scale {scale:.12g}"
    )
    sources = [run_dir / "input.nml", q_path, dat_path]
    meta = {
        "schema": "rsutil-mope-spiral-v1",
        "sources": {p.name: {"sha256": hash_file(p)} for p in sources},
        "mode": mode,
        "theta_ss_deg": theta_deg,
        "nrec": nrec,
        "n_q": len(q_red),
        "energy_unit": energy_unit,
        "energy_scale": scale,
        "pair_convention": f"E = -sum_pairs J_ij e_i.e_j, each pair once; J in {energy_unit}",
        "mope_command": command,
    }
    (output_dir / "rsutil_mope_spiral.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return {"output_dir": output_dir, "n_q": len(q_red), "energy_scale": scale, "mope_command": command}
