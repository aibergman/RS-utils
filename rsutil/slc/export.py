"""Persistence and export of :class:`~rsutil.slc.tensor.SLCTensor`.

* ``save_hdf5``/``load_hdf5``: a self-contained HDF5 file (schema
  ``rsutil-slc-tensor-v1``) with keys, Γ, the crystal, equilibrium couplings,
  the raw directional derivatives, provenance, symmetry tables and diagnostics.
* ``write_uppasd_mml``: UppASD-style spin-lattice coupling list (design Q8):
  one line per coupling ``i j k  r_ij  r_ik  Γ`` with one-based basis indices,
  bond vectors in alat units and Γ in mRy/Å (27 values ``αβμ`` row-major, or the
  3 isotropic values with ``diag=True``), matching the ``jfile`` conventions of
  :mod:`rsutil.export.uppasd`.
* ``validation_report``: concise human-readable summary.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from .symmetry import MeasuredDerivative, SLCCrystal, build_symmetry_plan
from .tensor import SLC_TENSOR_SCHEMA, SLCTensor, ValidationReport


def _h5py():
    try:
        import h5py
    except ImportError as exc:  # pragma: no cover - optional dependency guard
        raise ImportError("HDF5 export needs h5py (pip install h5py)") from exc
    return h5py


def _json_default(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, tuple):
        return list(value)
    raise TypeError(f"not JSON serializable: {type(value).__name__}")


def _dumps(value: Any) -> str:
    return json.dumps(value, default=_json_default, sort_keys=True)


def save_hdf5(tensor: SLCTensor, path: str | Path) -> Path:
    """Write ``tensor`` (and everything needed to re-validate it) to HDF5."""

    h5py = _h5py()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as handle:
        handle.attrs["schema_version"] = SLC_TENSOR_SCHEMA
        handle.attrs["soc"] = bool(tensor.soc)
        handle.attrs["units_gamma"] = "mRy/Angstrom"
        handle.attrs["key_layout"] = "k, i_basis, i_n1, i_n2, i_n3, j_basis, j_n1, j_n2, j_n3 (zero-based, k in home cell)"
        handle.attrs["gamma_layout"] = "gamma[n, alpha, beta, mu]; T convention H = -sum_{i/=j} e_i.T_ij.e_j (RS-LMTO)"
        handle.create_dataset("keys", data=tensor.keys_array())
        handle.create_dataset("gamma", data=tensor.gamma, compression="gzip")
        crystal = handle.create_group("crystal")
        crystal.create_dataset("lattice_angstrom", data=tensor.crystal.lattice)
        crystal.create_dataset("frac", data=tensor.crystal.frac)
        crystal.create_dataset("species", data=np.array(tensor.crystal.species))
        crystal.create_dataset("signs", data=np.array(tensor.crystal.signs))
        crystal.attrs["labels"] = _dumps(list(tensor.crystal.labels))
        crystal.attrs["alat_angstrom"] = tensor.crystal.alat
        pairs = sorted(tensor.pair_exchange.items())
        handle.create_dataset("pair_exchange_ids", data=np.array([pid for pid, _ in pairs], dtype=np.int64).reshape(-1, 5))
        handle.create_dataset("pair_exchange_J", data=np.array([value for _, value in pairs], dtype=float))
        measured = handle.create_group("measured")
        if tensor.measured:
            measured.create_dataset("keys", data=np.array([item.key for item in tensor.measured], dtype=np.int64))
            measured.create_dataset("direction", data=np.array([item.direction for item in tensor.measured]))
            blocks = np.array([item.block if item.block is not None else np.full((3, 3), np.nan) for item in tensor.measured])
            measured.create_dataset("block", data=blocks, compression="gzip")
            measured.create_dataset("scalar", data=np.array([np.nan if item.scalar is None else item.scalar for item in tensor.measured]))
            measured.attrs["sqa_id"] = _dumps([item.sqa_id for item in tensor.measured])
        if tensor.plan is not None:
            handle.attrs["symmetry"] = _dumps(tensor.plan.to_dict())
        handle.attrs["provenance"] = _dumps(tensor.provenance)
        handle.attrs["diagnostics"] = _dumps(tensor.diagnostics)
    return path


def load_hdf5(path: str | Path) -> SLCTensor:
    """Read a tensor written by :func:`save_hdf5` (the symmetry plan is rebuilt and checked)."""

    h5py = _h5py()
    with h5py.File(Path(path), "r") as handle:
        if handle.attrs.get("schema_version") != SLC_TENSOR_SCHEMA:
            raise ValueError(f"unsupported SLC tensor file schema {handle.attrs.get('schema_version')!r}")
        group = handle["crystal"]
        crystal = SLCCrystal(
            lattice=group["lattice_angstrom"][()],
            frac=group["frac"][()],
            species=tuple(int(value) for value in group["species"][()]),
            signs=tuple(int(value) for value in group["signs"][()]),
            labels=tuple(json.loads(group.attrs["labels"])),
            alat=float(group.attrs["alat_angstrom"]),
        )
        soc = bool(handle.attrs["soc"])
        keys = [tuple(int(value) for value in row) for row in handle["keys"][()]]
        gamma = handle["gamma"][()]
        pair_exchange = {
            tuple(int(value) for value in pid): float(value)
            for pid, value in zip(handle["pair_exchange_ids"][()], handle["pair_exchange_J"][()])
        }
        measured: list[MeasuredDerivative] = []
        if "keys" in handle["measured"]:
            m = handle["measured"]
            sqa = json.loads(m.attrs["sqa_id"])
            for index, key in enumerate(m["keys"][()]):
                scalar = float(m["scalar"][index])
                measured.append(
                    MeasuredDerivative(
                        sqa_id=sqa[index],
                        key=tuple(int(value) for value in key),  # type: ignore[arg-type]
                        direction=m["direction"][index],
                        block=m["block"][index],
                        scalar=None if np.isnan(scalar) else scalar,
                    )
                )
        symmetry = json.loads(handle.attrs["symmetry"]) if "symmetry" in handle.attrs else None
        provenance = json.loads(handle.attrs["provenance"])
        diagnostics = json.loads(handle.attrs["diagnostics"])
    plan = None
    if symmetry is not None:
        plan = build_symmetry_plan(
            crystal,
            soc=soc,
            symprec=float(symmetry["symprec"]),
            mag_symprec=float(symmetry["mag_symprec"]),
            sqa_axes=[axis["axis"] for axis in symmetry["axes"]],
        )
        if plan.counts() != symmetry["counts"]:
            raise ValueError("the symmetry plan rebuilt from the file differs from the stored one")
    return SLCTensor(
        crystal=crystal,
        soc=soc,
        keys=keys,  # type: ignore[arg-type]
        gamma=gamma,
        pair_exchange=pair_exchange,  # type: ignore[arg-type]
        measured=measured,
        plan=plan,
        provenance=provenance,
        diagnostics=diagnostics,
    )


def write_uppasd_mml(tensor: SLCTensor, path: str | Path, *, diag: bool = False, threshold: float = 0.0) -> Path:
    """UppASD-style spin-lattice (``mml``) coupling list, see module docstring.

    ``threshold`` drops couplings whose largest component (mRy/Å) is smaller.
    """

    path = Path(path)
    alat = tensor.crystal.alat
    lines = [
        "# rsutil SLC export (UppASD mml-style): i j k  r_ij(3)  r_ik(3)  couplings",
        "# i, j, k: one-based basis atoms (posfile order); r_ij = r_j - r_i, r_ik = r_k - r_i in alat units (Cartesian)",
        "# couplings: dT_ij/du_k in mRy/Angstrom, "
        + ("isotropic d(tr T/3)/du^mu (mu = x y z)" if diag else "Gamma^{alpha beta mu} row-major over (alpha, beta, mu)"),
        "# convention: H = -sum_{i/=j} e_i.T_ij.e_j (RS-LMTO/UppASD); first-order expansion in u_k",
    ]
    iso = np.einsum("naam->nm", tensor.gamma) / 3.0
    for row, key in enumerate(tensor.keys):
        values = iso[row] if diag else tensor.gamma[row].ravel()
        if threshold > 0 and float(np.max(np.abs(values))) < threshold:
            continue
        r_k, r_i, r_j = tensor.positions(key)
        rij = (r_j - r_i) / alat
        rik = (r_k - r_i) / alat
        lines.append(
            f"{key[1] + 1:5d} {key[5] + 1:5d} {key[0] + 1:5d} "
            + " ".join(f"{value: .10f}" for value in (*rij, *rik))
            + "  "
            + " ".join(f"{value: .10e}" for value in values)
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def validation_report(tensor: SLCTensor, report: ValidationReport | None = None) -> str:
    """Plain-text summary of the tensor and its validation."""

    report = report or tensor.validate()
    provenance = tensor.provenance
    lines = [
        "rsutil spin-lattice coupling tensor",
        f"  stage            : {provenance.get('stage_id', 'n/a')}",
        f"  spin-orbit       : {tensor.soc}",
        f"  keys (i, j, k)   : {len(tensor)}",
        f"  pairs            : {len({(key[1], key[5], key[6] - key[2], key[7] - key[3], key[8] - key[4]) for key in tensor.keys})}",
        f"  max |Gamma|      : {float(np.max(np.abs(tensor.gamma))) if len(tensor) else 0.0:.6e} mRy/A",
    ]
    if tensor.soc:
        lines.append(f"  max |D-like|     : {float(np.max(np.abs(tensor.dm()))) if len(tensor) else 0.0:.6e} mRy/A")
    commits = provenance.get("rslmto_commits")
    if commits:
        lines.append(f"  rslmto commit(s) : {', '.join(commits)}")
    methods = sorted(set(tensor.diagnostics.get("difference_methods", {}).values()))
    if methods:
        lines.append(f"  differences      : {', '.join(methods)}")
    asr = tensor.asr_summary()
    lines.append(f"  ASR residual     : max abs {asr['max_abs']:.3e} mRy/A, max rel {asr['max_rel']:.3%} (pair {asr['worst_pair']})")
    fits = tensor.diagnostics.get("linearity") or []
    if fits:
        worst = max(fits, key=lambda item: item["quadratic_to_linear"])
        lines.append(
            f"  linearity        : min R^2 {min(item['r2_linear'] for item in fits):.6f}, "
            f"max |c2| u / |c1| {worst['quadratic_to_linear']:.3e} ({worst['quantity']}, {worst['series']})"
        )
    lines.append("checks:")
    for check in report.checks:
        value = check.get("value")
        value_text = "n/a" if value is None else f"{value:.3e}"
        threshold = check.get("threshold")
        threshold_text = "" if threshold is None else f" (limit {threshold:.1e})"
        lines.append(f"  [{check['status'].upper():7s}] {check['name']}: {value_text}{threshold_text} - {check['message']}")
    lines.append(f"overall: {'PASSED' if report.passed else 'FAILED'}")
    return "\n".join(lines) + "\n"


__all__ = ["load_hdf5", "save_hdf5", "validation_report", "write_uppasd_mml"]
