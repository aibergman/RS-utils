"""A stand-in for RS-LMTO-ASA used by the SLC tests.

It writes the files the real code writes for the SLC workflow (``jtens.out``,
``cluster_map.out``, ``report.out``, ``fermi.out``, ``<label>_out.nml``,
``rsutil_execution.json``) from an analytic, symmetry-consistent model of the
exchange tensor of the displaced cluster:

* Heisenberg ``J(r) = J0 exp(-(r - r0)/λ)`` of the bond length;
* a three-site Lévy-Fert-like DM vector ``D_ij = λ_D Σ_l w(a) w(b) (a × b)``
  with ``a = r_i - r_l``, ``b = r_j - r_l`` and Gaussian weights; it vanishes
  for a centrosymmetric perfect lattice and becomes finite when a site moves;
* a pseudo-dipolar traceless ``A_ij = α e^{-r/ξ} (r̂ r̂ᵀ - 1/3)``.

``T = J 1 + A + S(D)`` with ``S(D)_ab = -ε_abc D_c`` (RS-LMTO convention).
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from rsutil.campaign.ht17 import EXECUTION_SCHEMA_VERSION
from rsutil.slc.parser import load_stage, stage_path
from rsutil.slc.symmetry import LEVI_CIVITA, SLCCrystal, sites_within

A_FE = 2.8612

HOST_INPUT = """&lattice
alat = {alat}
crystal_sym = 'file'
rc = 80
ntype = 1
ct = 3.0
r2 = {r2}
wav = 1.4088
/
&atoms
database = './'
label = 'Fe'
/
&control
calctype = 'B'
nsp = {nsp}
lld = 20
recur = 'block'
/
&energy
fermi = -0.069559
energy_min = -1.0
energy_max = 1.2
channels_ldos = 2500
/
&self
nstep = 100
/
&mix
beta = 0.1
/
"""

HOST_LATTICE = """&lattice
nbulk_bulk = 1
ntot = 1
nbas = 1
nrec = 1
a(:, 1) = -0.5, 0.5, 0.5
a(:, 2) = 0.5, -0.5, 0.5
a(:, 3) = 0.5, 0.5, -0.5
crd(:, 1) = 0.0, 0.0, 0.0
izp = 1
no = 1
iu = 1
ib = 1
irec = 1
/
"""

TYPE_FILE = """&element
 f_core = 0
 symbol = 'Fe'
 atomic_number = 26.000000000000000
 core = 18.000000000000000
 valence = 8.0000000000000000
/
&par
 lmax = 2
 ws_r = 2.6621999999999999
 vmad = 3.3815563284505739E-014
 c(:, 1) = -0.29300025894758364, 0.72509183510161801, -0.21467013394120280
/
"""


def write_bcc_fe_host(
    path: Path, *, nsp: int = 1, r2: float = 9.0, moment: float = 2.2, mom: Sequence[float] | None = None
) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    (path / "input.nml").write_text(HOST_INPUT.format(alat=A_FE, r2=r2, nsp=nsp))
    (path / "lattice.nml").write_text(HOST_LATTICE)
    type_file = TYPE_FILE
    if mom is not None:
        type_file = type_file.replace(" lmax = 2\n", " lmax = 2\n mom = " + ", ".join(f"{value:.1f}" for value in mom) + "\n")
    (path / "Fe_out.nml").write_text(type_file)
    (path / "report.out").write_text(f" Spin moment of atom 1: {moment:.6f}\n")
    return path


@dataclass(frozen=True)
class TensorModel:
    J0: float = 1.3
    r0: float = 2.478
    lam: float = 0.6
    dm: float = 0.05
    sigma: float = 1.2
    aniso: float = 0.02
    xi: float = 1.5

    def heisenberg(self, r: float) -> float:
        return self.J0 * np.exp(-(r - self.r0) / self.lam)

    def tensor(self, ri: np.ndarray, rj: np.ndarray, environment: Sequence[np.ndarray]) -> np.ndarray:
        bond = rj - ri
        r = float(np.linalg.norm(bond))
        T = self.heisenberg(r) * np.eye(3)
        unit = bond / r
        T += self.aniso * np.exp(-r / self.xi) * (np.outer(unit, unit) - np.eye(3) / 3.0)
        D = np.zeros(3)
        for rl in environment:
            a, b = ri - rl, rj - rl
            D += np.exp(-(a @ a + b @ b) / self.sigma**2) * np.cross(a, b)
        D *= self.dm
        T += -np.einsum("abc,c->ab", LEVI_CIVITA, D)
        return T


def environment(crystal: SLCCrystal, ri: np.ndarray, rj: np.ndarray, k_eq: np.ndarray, u: np.ndarray, *, reach: float = 7.0) -> list[np.ndarray]:
    midpoint = 0.5 * (ri + rj)
    sites = []
    for _, _, position in sites_within(crystal, midpoint, 0.5 * float(np.linalg.norm(rj - ri)) + reach):
        if np.allclose(position, k_eq, atol=1e-9):
            position = position + u
        sites.append(position)
    return sites


def _mask(T: np.ndarray, axis: Sequence[float] | None) -> np.ndarray:
    masked = T.copy()
    if axis is None:
        return masked
    s = np.asarray(axis, dtype=float)
    for a in range(3):
        for b in range(3):
            if abs(s[a]) > 1e-8 or abs(s[b]) > 1e-8:
                masked[a, b] = np.nan
    return masked


def _fmt(values: Sequence[float]) -> str:
    return "".join(f"{float(value):24.16E}" if np.isfinite(value) else f"{'NaN':>24s}" for value in values)


def write_execution(job_dir: Path, stage_id: str, job_id: str, *, status: str = "success", return_code: int | None = 0) -> None:
    payload = {
        "schema_version": EXECUTION_SCHEMA_VERSION,
        "identity": {"slc_stage_id": stage_id, "job_id": job_id, "phase": None, "array_index": "0"},
        "command": ["rslmto.x", "input.nml"],
        "status": status,
        "return_code": return_code,
        "signal": None,
    }
    (job_dir / "rsutil_execution.json").write_text(json.dumps(payload))


def run_fake_job(
    root: Path,
    manifest: Mapping[str, Any],
    job: Mapping[str, Any],
    model: TensorModel,
    *,
    crystal: SLCCrystal,
    converged: bool = True,
    finished: bool = True,
    return_code: int = 0,
    drop_last_pair: bool = False,
    scf_diffs: Sequence[float] | None = None,
    eq_columns: str = "cr_eq",
    scale: float = 1.0,
) -> Path:
    job_dir = stage_path(root, job["path"])
    if scf_diffs is None:
        scf_diffs = (1.0e-6, 4.0e-9) if converged else (1.0e-6, 3.0e-8, 2.0e-8)
    log = [f"[self.f90:2238] <info> Not converged! Diff= {value:12.10f}" for value in scf_diffs[:-1]]
    log.append(f"[self.f90:2226] <info> {'Converged!' if converged else 'Not converged! Diff= '}{scf_diffs[-1]:12.10f}")
    (job_dir / "rslmto.log").write_text("\n".join(log) + "\n")
    stage_id = manifest["stage_id"]
    mode = job.get("slc_mode", "none")
    conv = "T" if converged else "F"
    if job["phase"] == "host_axis":
        for label in manifest["host"]["labels"]:
            (job_dir / f"{label}_out.nml").write_text((job_dir / f"{label}.nml").read_text())
        (job_dir / "fermi.out").write_text("# fermi (Ry)\n  -6.9600000000000000E-02\n")
    else:
        family = next(item for item in manifest["families"] if item["family_id"] == job["family_id"])
        pairs = json.loads(stage_path(root, family["pairs_file"]).read_text())["pairs"]
        if drop_last_pair:
            pairs = pairs[:-1]
        alat = manifest["host"]["alat_angstrom"]
        k_eq = np.asarray(job["disp_site_alat"]) * alat
        u = np.asarray(job["disp_vec_alat"]) * alat
        axis = job["axis"] if job["use_soc"] else None
        index: dict[tuple[float, ...], int] = {}

        def cluster_index(position: Sequence[float]) -> int:
            key = tuple(round(value, 9) for value in position)
            if key not in index:
                index[key] = len(index) + 1
            return index[key]

        cluster_index(job["disp_site_alat"])
        lines = [
            "# rslmto jtens.out",
            "# version fake commit 0000000",
            f"# calctype I nsp {job['nsp']} recur chebyshev lld 100 hoh T ccor_2c F soc {'T' if job['use_soc'] else 'F'} sym_term F",
            "# nmax 609",
            "# spin_axis " + (_fmt(axis) if axis is not None else " 0.0 0.0 1.0"),
            "# columns: ...",
        ]
        for number, entry in enumerate(pairs, start=1):
            ri_eq = np.asarray(entry["ri_alat"]) * alat
            rj_eq = np.asarray(entry["rj_alat"]) * alat
            ri = ri_eq + (u if np.allclose(ri_eq, k_eq) else 0.0)
            rj = rj_eq + (u if np.allclose(rj_eq, k_eq) else 0.0)
            T = model.tensor(ri, rj, environment(crystal, ri_eq, rj_eq, k_eq, u))
            if not job["use_soc"]:
                T = model.heisenberg(float(np.linalg.norm(rj - ri))) * np.eye(3)
            T = scale * T  # tests: a zone-size dependent coupling strength
            J = 0.5 * (T[0, 0] + T[1, 1]) if axis is None else scale * model.heisenberg(float(np.linalg.norm(rj - ri)))
            antisym = 0.5 * (T - T.T)
            D = -0.5 * np.einsum("abc,ab->c", LEVI_CIVITA, antisym)
            A = 0.5 * (T + T.T) - J * np.eye(3)
            masked = _mask(T, axis)
            Dm = D.copy()
            if axis is not None:
                for c in range(3):
                    if abs(abs(axis[c]) - 1.0) > 1e-8:
                        Dm[c] = np.nan
            i = cluster_index(entry["ri_alat"])
            j = cluster_index(entry["rj_alat"])
            actual_i, actual_j = ri / alat, rj / alat
            # columns 12-17: cr_eq (rslmtoasa >= de174af), cr (bd217c7 and older) or garbage (tests)
            eq_i, eq_j = {
                "cr_eq": (np.asarray(entry["ri_alat"]), np.asarray(entry["rj_alat"])),
                "cr": (actual_i, actual_j),
                "bad": (actual_i + 0.25, actual_j),
            }[eq_columns]
            lines.append(
                f"{number:8d}{i:8d}{j:8d}{1:6d}{1:6d}"
                + _fmt(actual_i) + _fmt(actual_j) + _fmt(eq_i) + _fmt(eq_j)
                + _fmt(masked.ravel()) + _fmt([J]) + _fmt(Dm) + _fmt(_mask(A, axis).ravel())
            )
        (job_dir / "jtens.out").write_text("\n".join(lines) + "\n")
        rows = ["# index iz label symbol cr_eq_x cr_eq_y cr_eq_z cr_x cr_y cr_z (alat) is_inclu is_local is_displaced has_site_strux num n1 n2 n3"]
        for key, number in sorted(index.items(), key=lambda item: item[1]):
            eq = np.asarray(key)
            moved = np.allclose(eq, job["disp_site_alat"]) and np.any(job["disp_vec_alat"])
            cr = eq + (np.asarray(job["disp_vec_alat"]) if moved else 0.0)
            rows.append(
                f"{number:8d} {1:5d} Fe Fe" + _fmt(eq) + _fmt(cr)
                + f" {'T' if number == 1 else 'F'} T {'T' if moved else 'F'} T     1 0 0 0"
            )
        (job_dir / "cluster_map.out").write_text("\n".join(rows) + "\n")
        for item in family["inclu"]:
            (job_dir / f"{item['label']}_out.nml").write_text((job_dir / f"{item['label']}.nml").read_text())
    report = [" Spin moment of atom 1: 2.200000", f"Total RMS Diff: {scf_diffs[-1]:10.6f}", "slc_mode " + mode + " parameters_frozen F local_strux site nmax 609"]
    if finished:
        report.append(f"rslmto finished: status=ok slc_mode={mode} converged={conv if job['phase'] != 'displaced' or mode == 'eca' else 'n/a'}")
    (job_dir / "report.out").write_text("\n".join(report) + "\n")
    write_execution(job_dir, stage_id, job["job_id"], status="success" if return_code == 0 else "failure", return_code=return_code)
    return job_dir


def run_phase(stage: Path, phase: str, model: TensorModel, crystal: SLCCrystal, *, rerun: bool = False, **kwargs: Any) -> int:
    manifest, root = load_stage(stage)
    count = 0
    for job in manifest["jobs"]:
        if job["phase"] != phase or job["state"] != "materialized":
            continue
        if rerun or not (stage_path(root, job["path"]) / "report.out").exists():
            run_fake_job(root, manifest, job, model, crystal=crystal, **kwargs)
            count += 1
    return count


def analytic_heisenberg_gamma(model: TensorModel, ri: np.ndarray, rj: np.ndarray, k_is_i: bool, k_is_j: bool) -> np.ndarray:
    """∂J/∂u_k (mRy/Å) for the Heisenberg model."""

    bond = rj - ri
    r = float(np.linalg.norm(bond))
    derivative = -model.heisenberg(r) / model.lam * bond / r
    return derivative * (float(k_is_j) - float(k_is_i))
