"""SLC tensor extraction, physical constraints, observables and export."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("spglib")

from rsutil.slc.analysis import (
    MRY_PER_ANGSTROM_TO_J_PER_M,
    compare_tensors,
    default_q_points,
    dm_fourier,
    magnetic_gruneisen,
    magnetoelastic_B,
    magnetoelastic_Bprime,
    nonlocal_anisotropy_fourier,
)
from rsutil.slc.config import SLCConfig
from rsutil.slc.export import load_hdf5, save_hdf5, validation_report, write_uppasd_mml
from rsutil.slc.generator import advance_slc_stage, prepare_slc_stage, read_host
from rsutil.slc.parser import collect_measurements
from rsutil.slc.symmetry import MeasuredDerivative, dm_from_gamma, swap_key
from rsutil.slc.tensor import SLCIncompleteError, SLCTensor, pair_id

from .slc_fake import A_FE, TensorModel, analytic_heisenberg_gamma, environment, run_phase, write_bcc_fe_host

MODEL = TensorModel()


def _stage(tmp_path: Path, soc: bool = False, **overrides):
    host = write_bcc_fe_host(tmp_path / "host", nsp=4 if soc else 1)
    values = {"bond_cutoff": 1.0 * A_FE, "displacement_cutoff": 1.2 * A_FE}
    values.update(overrides)
    prep = prepare_slc_stage(host, SLCConfig(**values), tmp_path / "slc")
    crystal = read_host(host).crystal
    for phase in ("host_axis", "reference", "displaced"):
        run_phase(prep.stage_root, phase, MODEL, crystal)
        advance_slc_stage(prep.stage_root)
    return prep.stage_root, crystal


def _model_gamma(tensor: SLCTensor, key, step: float = 1e-6) -> np.ndarray:
    """Exact Γ of the fake model by a tiny central difference of the model itself."""

    r_k, r_i, r_j = tensor.positions(key)
    result = np.zeros((3, 3, 3))
    for mu in range(3):
        u = np.zeros(3)
        u[mu] = step
        tensors = []
        for sign in (1, -1):
            ri = r_i + (sign * u if np.allclose(r_i, r_k) else 0.0)
            rj = r_j + (sign * u if np.allclose(r_j, r_k) else 0.0)
            tensors.append(MODEL.tensor(ri, rj, environment(tensor.crystal, r_i, r_j, r_k, sign * u)))
        result[:, :, mu] = (tensors[0] - tensors[1]) / (2 * step)
    return result


# --------------------------------------------------------------------------- Heisenberg model
def test_heisenberg_derivatives_asr_and_continuum_limit(tmp_path):
    stage, _ = _stage(tmp_path, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    assert set(tensor.diagnostics["difference_methods"].values()) == {"central"}
    # exact derivative recovery: Γ^{αβμ}_ijk = δ_αβ J'(r) r̂^μ (δ_kj − δ_ki)
    for row, key in enumerate(tensor.keys):
        r_k, r_i, r_j = tensor.positions(key)
        expected = analytic_heisenberg_gamma(MODEL, r_i, r_j, np.allclose(r_k, r_i), np.allclose(r_k, r_j))
        np.testing.assert_allclose(tensor.gamma[row], np.einsum("ab,m->abm", np.eye(3), expected), atol=1e-6)
    # translational invariance: Σ_k Γ_ijk = 0 for a two-body model
    assert tensor.asr_summary()["max_abs"] < 1e-9
    assert tensor.validate().passed
    # continuum limit: the unattenuated sum equals the closed form 1/(4V) Σ_j J'(r)/r (r^μ r^κ)^2 ...
    direct = magnetoelastic_Bprime(tensor)["direct"]
    closed = np.zeros((3, 3))
    origin = tensor.crystal.cartesian(0)
    for pid in {pair_id(key) for key in tensor.keys if key[1] == 0}:
        r = tensor.crystal.cartesian(pid[1], pid[2:5]) - origin
        distance = np.linalg.norm(r)
        derivative = -MODEL.heisenberg(distance) / MODEL.lam
        closed += derivative / distance * np.outer(r**2, r**2)
    closed /= 4.0 * tensor.crystal.volume
    np.testing.assert_allclose(direct, closed, rtol=1e-6)
    # ... and the Λ → 0 polynomial extrapolation converges to it as the grid approaches 0
    errors = []
    for low in (1.5, 0.6, 0.1):
        result = magnetoelastic_Bprime(tensor, np.linspace(low, low + 1.5, 16))
        errors.append(np.abs(result["extrapolated"] - direct).max() / np.abs(direct).max())
    assert errors[0] > errors[1] > errors[2] and errors[2] < 5e-3
    assert result["extrapolated_J_per_m"][0, 0] == pytest.approx(result["extrapolated"][0, 0] * MRY_PER_ANGSTROM_TO_J_PER_M)
    # cubic symmetry of B'
    assert direct[0, 0] == pytest.approx(direct[1, 1]) and direct[0, 1] == pytest.approx(direct[1, 2])


def test_magnetic_gruneisen_from_two_body_model(tmp_path):
    stage, _ = _stage(tmp_path, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    full = magnetic_gruneisen(tensor)
    two_body = magnetic_gruneisen(tensor, approximation="two_body")
    assert full["gamma_m"] == pytest.approx(two_body["gamma_m"])
    origin = tensor.crystal.cartesian(0)
    J0 = aJ = 0.0
    for pid in {pair_id(key) for key in tensor.keys if key[1] == 0}:
        r = np.linalg.norm(tensor.crystal.cartesian(pid[1], pid[2:5]) - origin)
        J0 += MODEL.heisenberg(r)
        aJ += -MODEL.heisenberg(r) / MODEL.lam * r  # dJ/d ln a
    assert full["J0"] == pytest.approx(J0)
    assert full["gamma_m"] == pytest.approx(-aJ / (3 * J0), rel=1e-6)


def test_linearity_audit_and_forward_differences(tmp_path):
    stage, _ = _stage(tmp_path / "multi", amplitudes=(0.005, 0.01, 0.015))
    tensor = SLCTensor.from_stage(stage)
    fits = tensor.diagnostics["linearity"]
    assert fits and all(fit["points"] == 7 for fit in fits)
    assert min(fit["r2_linear"] for fit in fits if fit["quantity"] == "J") > 0.999
    assert 0 < max(fit["quadratic_to_linear"] for fit in fits) < 0.05  # O(u²) curvature is visible but small
    forward_stage, _ = _stage(tmp_path / "forward", amplitudes=(1e-3,), one_sided=True)
    forward = SLCTensor.from_stage(forward_stage)
    central_stage, _ = _stage(tmp_path / "central", amplitudes=(1e-3,))
    central = SLCTensor.from_stage(central_stage)
    assert set(forward.diagnostics["difference_methods"].values()) == {"forward"}
    exact = central.gamma.copy()
    for row, key in enumerate(central.keys):
        r_k, r_i, r_j = central.positions(key)
        exact[row] = np.einsum("ab,m->abm", np.eye(3), analytic_heisenberg_gamma(MODEL, r_i, r_j, np.allclose(r_k, r_i), np.allclose(r_k, r_j)))
    # raw forward differences carry the O(u) error ...
    def raw_error(tensor):
        worst = 0.0
        for item in tensor.measured:
            r_k, r_i, r_j = tensor.positions(item.key)
            expected = analytic_heisenberg_gamma(MODEL, r_i, r_j, np.allclose(r_k, r_i), np.allclose(r_k, r_j)) @ item.direction
            worst = max(worst, abs(item.scalar - expected))
        return worst

    assert raw_error(forward) > 100 * raw_error(central)
    # ... but in centrosymmetric bcc Fe inversion maps +u on a pair onto -u on its image, so the
    # symmetric unfolding turns forward into central differences (why use_neg_u_symmetry is safe)
    np.testing.assert_allclose(forward.gamma, central.gamma, atol=1e-12)
    assert compare_tensors(forward, central)["common_keys"] == len(central)


# --------------------------------------------------------------------------- SOC model
def test_soc_dm_extraction_matches_model_and_is_imaginary_in_q(tmp_path):
    stage, _ = _stage(tmp_path, soc=True, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    worst = 0.0
    for row, key in enumerate(tensor.keys):
        worst = max(worst, float(np.abs(tensor.gamma[row] - _model_gamma(tensor, key)).max()))
    assert worst < 1e-6
    dm = tensor.dm()
    assert np.abs(dm).max() > 1e-4  # DM-like couplings are genuinely present
    # pair symmetry Γ_ijk^{αβμ} = Γ_jik^{βαμ}, hence 𝒟_jik = −𝒟_ijk
    for row, key in enumerate(tensor.keys):
        partner = tensor[swap_key(key)]
        np.testing.assert_allclose(tensor.gamma[row], np.swapaxes(partner, 0, 1), atol=1e-12)
        np.testing.assert_allclose(dm[row], -dm_from_gamma(partner), atol=1e-12)
    # centrosymmetric bcc: 𝒟_q is purely imaginary
    dq = dm_fourier(tensor, default_q_points(tensor.crystal))
    assert np.abs(dq.imag).max() > 1e-4 and np.abs(dq.real).max() < 1e-10 * np.abs(dq.imag).max() + 1e-14
    report = tensor.validate()
    assert report.passed and {check["name"] for check in report.checks} >= {"moriya_forbidden_dm", "dm_q_real_over_imag", "asr_relative"}
    # nonlocal anisotropy transform has the documented shape
    kvec = default_q_points(tensor.crystal, n=2)
    assert nonlocal_anisotropy_fourier(tensor, kvec, kvec[:3]).shape == (8, 3, 3)


def test_moriya_validation_flags_forbidden_raw_dm(tmp_path):
    stage, _ = _stage(tmp_path, soc=True, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    assert tensor.validate(moriya_tol=1e-5).passed
    polluted = []
    for item in tensor.measured:
        block = np.array(item.block, dtype=float)
        if np.allclose(item.direction, [0, 0, 1]) and item.key[1:5] == (0, 0, 0, 0):
            block[0, 1] += 1e-3  # u ∥ z on a NN bond: D^z must vanish (mirror containing i, j and z)
            block[1, 0] -= 1e-3
        polluted.append(MeasuredDerivative(item.sqa_id, item.key, item.direction, block, item.scalar))
    tensor.measured = polluted
    report = tensor.validate(moriya_tol=1e-5)
    moriya = next(check for check in report.checks if check["name"] == "moriya_forbidden_dm")
    assert not report.passed and moriya["status"] == "fail" and moriya["value"] == pytest.approx(1e-3, rel=1e-6)


def test_asr_warning_and_enforcement(tmp_path):
    stage, _ = _stage(tmp_path, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    target = pair_id(tensor.keys[0])
    rows = [row for row, key in enumerate(tensor.keys) if pair_id(key) == target]
    for row in rows:
        tensor.gamma[row] += 0.2 * np.einsum("ab,m->abm", np.eye(3), [1.0, 0.0, 0.0])
    report = tensor.validate()
    assert any(check["name"] == "asr_relative" and check["status"] == "warning" for check in report.checks)
    for method in ("uniform", "self_site"):
        copy = SLCTensor(tensor.crystal, tensor.soc, list(tensor.keys), tensor.gamma.copy(), plan=tensor.plan)
        copy.enforce_asr(method)
        assert copy.asr_summary()["max_abs"] < 1e-12
    copy = SLCTensor(tensor.crystal, tensor.soc, list(tensor.keys), tensor.gamma.copy(), plan=tensor.plan)
    copy.symmetrize_pairs()
    for row, key in enumerate(copy.keys):
        np.testing.assert_allclose(copy.gamma[row], np.swapaxes(copy[swap_key(key)], 0, 1), atol=1e-14)


def test_incomplete_stage_is_reported(tmp_path):
    host = write_bcc_fe_host(tmp_path / "host")
    prep = prepare_slc_stage(host, SLCConfig(bond_cutoff=1.0 * A_FE, displacement_cutoff=1.2 * A_FE), tmp_path / "slc")
    run_phase(prep.stage_root, "reference", MODEL, read_host(host).crystal)
    advance_slc_stage(prep.stage_root)
    with pytest.raises(SLCIncompleteError, match="not converged"):
        SLCTensor.from_stage(prep.stage_root)
    series, statuses = collect_measurements(prep.stage_root)
    assert {item.state for item in statuses if item.phase == "displaced"} == {"missing"}


# --------------------------------------------------------------------------- export
def test_hdf5_round_trip_uppasd_and_report(tmp_path):
    pytest.importorskip("h5py")
    stage, _ = _stage(tmp_path, soc=True, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    tensor.validate()
    path = save_hdf5(tensor, tmp_path / "slc.h5")
    loaded = load_hdf5(path)
    assert loaded.keys == tensor.keys and loaded.soc is True
    np.testing.assert_array_equal(loaded.gamma, tensor.gamma)
    np.testing.assert_array_equal(loaded.crystal.lattice, tensor.crystal.lattice)
    assert loaded.pair_exchange == tensor.pair_exchange
    assert loaded.provenance["stage_id"] == tensor.provenance["stage_id"]
    assert loaded.provenance["software"]["spglib"]
    assert loaded.diagnostics["validation"]["passed"] is True
    assert loaded.plan is not None and loaded.plan.counts() == tensor.plan.counts()
    assert len(loaded.measured) == len(tensor.measured)
    np.testing.assert_array_equal(np.array([item.block for item in loaded.measured]), np.array([item.block for item in tensor.measured]))
    assert loaded.validate().passed
    mml = write_uppasd_mml(tensor, tmp_path / "mmlfile").read_text().splitlines()
    rows = [line for line in mml if not line.startswith("#")]
    assert len(rows) == len(tensor) and len(rows[0].split()) == 3 + 6 + 27
    first = rows[0].split()
    np.testing.assert_allclose([float(value) for value in first[9:]], tensor.gamma[0].ravel(), rtol=1e-9, atol=1e-15)
    diag = [line for line in write_uppasd_mml(tensor, tmp_path / "mml_diag", diag=True).read_text().splitlines() if not line.startswith("#")]
    assert len(diag[0].split()) == 3 + 6 + 3
    text = validation_report(loaded)
    assert "PASSED" in text and "ASR residual" in text and "moriya_forbidden_dm" in text


def test_onsite_constants_need_onsite_pairs(tmp_path):
    stage, _ = _stage(tmp_path, amplitudes=(1e-4,))
    tensor = SLCTensor.from_stage(stage)
    with pytest.raises(ValueError, match="include_onsite"):
        magnetoelastic_B(tensor)
