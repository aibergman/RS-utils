"""Fake RS-LMTO hosts and impurity runs for the impurity-stage tests.

Hosts: bcc Fe bulk (``B``), a two-layer Fe surface with an empty-sphere layer
(``S``) and a layered host (``L``), each with ``clust``, ``report.out`` and
type files.  Runs: the moment of a self-consistent site is the host moment
plus ``amplitude·exp(-r/decay)`` with ``r`` its distance (alat) to the nearest
impurity, so the outermost shell relaxes to the host as the zone grows.
"""

from __future__ import annotations

import itertools
import json
import math
import re
from pathlib import Path
from typing import Sequence

from rsutil.campaign.ht17 import EXECUTION_SCHEMA_VERSION

from .slc_fake import A_FE, HOST_INPUT, HOST_LATTICE, TYPE_FILE

HOST_MOMENT = 2.2
HOST_CHARGE = 0.0

ES_TYPE_FILE = """&element
 symbol = 'ES'
 atomic_number = 0.0
 core = 0.0
 valence = 0.2
/
&par
 lmax = 2
 ws_r = 2.6621999999999999
/
"""


def _bcc_positions(radius: float) -> list[tuple[float, float, float]]:
    n = int(math.ceil(radius)) + 1
    sites = []
    for i, j, k in itertools.product(range(-n, n + 1), repeat=3):
        for shift in ((0.0, 0.0, 0.0), (0.5, 0.5, 0.5)):
            position = (i + shift[0], j + shift[1], k + shift[2])
            if math.dist(position, (0.0, 0.0, 0.0)) <= radius + 1e-9:
                sites.append(position)
    return sites


def _clust(rows: Sequence[tuple[tuple[float, float, float], int]]) -> str:
    return "\n".join(f"{x: .10f} {y: .10f} {z: .10f} {t:d} 1" for (x, y, z), t in rows) + "\n"


def write_host(path: Path, kind: str = "B", *, nsp: int = 1, radius: float = 3.0) -> Path:
    """A converged host directory of ``kind`` B, S or L."""

    path.mkdir(parents=True, exist_ok=True)
    (path / "fermi.out").write_text("# fermi (Ry)\n -6.9559000000000000E-02\n")
    if kind == "B":
        (path / "input.nml").write_text(HOST_INPUT.format(alat=A_FE, r2=9.0, nsp=nsp))
        (path / "lattice.nml").write_text(HOST_LATTICE)
        (path / "Fe_out.nml").write_text(TYPE_FILE)
        (path / "clust").write_text(_clust([(position, 1) for position in _bcc_positions(radius)]))
        (path / "report.out").write_text(
            f"Spin moment of atom   1:  {HOST_MOMENT:.6f}\nCharge transfer at atom   1:  {HOST_CHARGE:.6f}\n"
        )
        return path
    calctype = kind
    deck = HOST_INPUT.format(alat=A_FE, r2=9.0, nsp=nsp).replace("calctype = 'B'", f"calctype = '{calctype}'")
    deck = deck.replace("ntype = 1", "ntype = 3\nnlay = 2\nsurftype = '001'").replace("label = 'Fe'", "label = 'Fe', 'Fe-S', 'ES'")
    deck = deck.replace("ct = 3.0", "ct = 3.0, 3.0, 3.0")
    (path / "input.nml").write_text(deck)
    (path / "Fe_out.nml").write_text(TYPE_FILE)
    (path / "Fe-S_out.nml").write_text(TYPE_FILE.replace("symbol = 'Fe'", "symbol = 'Fe-S'"))
    (path / "ES_out.nml").write_text(ES_TYPE_FILE)
    rows = []
    for position in _bcc_positions(radius):
        z = position[2]
        if z > 0.5 + 1e-9:
            continue
        rows.append((position, 3 if z > 1e-9 else (2 if abs(z) < 1e-9 else 1)))
    (path / "clust").write_text(_clust(rows))
    (path / "report.out").write_text(
        f"Spin moment of atom   1:  {HOST_MOMENT + 0.4:.6f}\nCharge transfer at atom   1:  0.050000\n"
        "Spin moment of atom   2:  0.010000\nCharge transfer at atom   2: -0.050000\n"
    )
    return path


def write_xyz(path: Path, atoms: Sequence[tuple[str, tuple[float, float, float]]]) -> Path:
    rows = [str(len(atoms)), "test impurities (Å)"]
    rows += [f"{element} {x * A_FE:.10f} {y * A_FE:.10f} {z * A_FE:.10f}" for element, (x, y, z) in atoms]
    path.write_text("\n".join(rows) + "\n")
    return path


def run_fake_impurity(
    stage_root: Path,
    stage_id: str,
    job: dict,
    *,
    amplitude: float = 3.2e3,
    decay: float = 0.0748,
    converged: bool = True,
    scf_diffs: Sequence[float] | None = None,
) -> Path:
    """Write the outputs of one zone run; δm(0.866) ≈ 0.03 μB, δm(1.0) ≈ 0.005 μB."""

    job_dir = stage_root / job["path"]
    sites = job["sites"]
    centers = [site["position_alat"] for site in sites if site["role"] == "impurity"]
    lines = []
    for number, site in enumerate(sites, start=1):
        r = min(math.dist(site["position_alat"], center) for center in centers)
        delta = amplitude * math.exp(-r / decay) if site["role"] == "zone" else 0.8
        lines.append(f"Spin moment of atom {number:3d}:  {HOST_MOMENT + delta:.6f}")
        lines.append(f"Charge transfer at atom {number:3d}:  {HOST_CHARGE + delta / 10:.6f}")
        source = job_dir / f"{site['label']}.nml"
        (job_dir / f"{site['label']}_out.nml").write_text(source.read_text())
    if scf_diffs is None:
        scf_diffs = (1e-4, 4e-9) if converged else (1e-4, 3e-8, 2e-8)
    lines.append(f"Total RMS Diff: {scf_diffs[-1]:10.6f}")
    lines.append(f"rslmto finished: status=ok slc_mode=none converged={'T' if converged else 'F'}")
    (job_dir / "report.out").write_text("\n".join(lines) + "\n")
    log = [f"<info> Not converged! Diff= {value:12.10f}" for value in scf_diffs[:-1]]
    log.append(f"<info> {'Converged!' if converged else 'Not converged! Diff= '}{scf_diffs[-1]:12.10f}")
    (job_dir / "rslmto.log").write_text("\n".join(log) + "\n")
    evidence = {
        "schema_version": EXECUTION_SCHEMA_VERSION,
        "identity": {"stage_kind": "impurity", "stage_id": stage_id, "job_id": job["job_id"], "phase": "zone", "array_index": "0"},
        "command": ["rslmto.x", "input.nml"],
        "status": "success",
        "return_code": 0,
        "signal": None,
    }
    (job_dir / "rsutil_execution.json").write_text(json.dumps(evidence))
    return job_dir


def run_pending(stage_root: Path, **kwargs) -> int:
    manifest = json.loads((stage_root / "impurity_manifest.json").read_text())
    count = 0
    for job in manifest["jobs"]:
        if job["state"] == "materialized" and not (stage_root / job["path"] / "report.out").exists():
            run_fake_impurity(stage_root, manifest["stage_id"], job, **kwargs)
            count += 1
    return count


def deck_value(text: str, key: str) -> str:
    match = re.search(rf"(?m)^{re.escape(key)}\s*=\s*(.*)$", text)
    assert match, key
    return match.group(1).strip()
