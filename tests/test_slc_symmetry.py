"""Symmetry layer of the finite-displacement spin-lattice coupling workflow."""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("spglib")

from rsutil.slc.config import SLCConfig, SLCConfigError
from rsutil.slc.symmetry import (
    CARTESIAN_AXES,
    MeasuredDerivative,
    SLCCrystal,
    SymmetryCoverageError,
    build_symmetry_plan,
    dm_from_gamma,
    key_positions,
    raw_symmetry_residuals,
    swap_key,
    symmetrize,
    target_keys,
    transform_dm,
    transform_gamma,
    transverse_frame,
    triple_keys,
    unfold,
)

A_FE = 2.8612


def bcc_fe() -> SLCCrystal:
    lattice = 0.5 * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], dtype=float)
    return SLCCrystal.from_alat_cartesian(lattice, [[0, 0, 0]], alat=A_FE, species=[1], signs=[1], labels=["Fe"])


def l10_fept() -> SLCCrystal:
    a, c = 2.72, 3.71
    return SLCCrystal(
        lattice=np.diag([a, a, c]),
        frac=[[0, 0, 0], [0.5, 0.5, 0.5]],
        species=[1, 2],
        signs=[1, 1],
        labels=["Fe", "Pt"],
        alat=a,
    )


def afm_cr(signs=(1, -1), species=(1, 1)) -> SLCCrystal:
    return SLCCrystal(
        lattice=np.eye(3) * 2.88,
        frac=[[0, 0, 0], [0.5, 0.5, 0.5]],
        species=list(species),
        signs=list(signs),
        labels=["Cr1", "Cr2"],
        alat=2.88,
    )


def triclinic() -> SLCCrystal:
    return SLCCrystal(
        lattice=[[3.1, 0.0, 0.0], [0.4, 3.3, 0.0], [0.2, 0.3, 3.7]],
        frac=[[0.0, 0.0, 0.0], [0.31, 0.17, 0.43]],
        species=[1, 2],
        signs=[1, -1],
        labels=["A", "B"],
        alat=3.1,
    )


def directions(plan, sqa_id):
    return [tuple(np.round(spec.direction, 12)) for site in plan.site_specs(sqa_id) for spec in site.displacements]


# --------------------------------------------------------------------------- config
def test_config_requires_explicit_lld_and_hoh_and_reserves_noncollinear():
    with pytest.raises(SLCConfigError, match="lld"):
        SLCConfig()
    with pytest.raises(NotImplementedError):
        SLCConfig(noncollinear=True, rslmto={"lld": 100, "hoh": True})
    config = SLCConfig(soc=True, amplitudes=(0.015, 0.005, 0.01), rslmto={"lld": 100, "hoh": True})
    assert config.amplitudes == (0.005, 0.01, 0.015)
    assert config.nsp == 4
    assert config.rslmto["recur"] == "chebyshev"
    assert SLCConfig.from_dict(config.to_dict()).to_dict() == config.to_dict()
    assert config.identity_hash() == SLCConfig.from_dict(config.to_dict()).identity_hash()


def test_config_negative_u_policy():
    central = SLCConfig(rslmto={"lld": 50, "hoh": False})
    assert central.signs_for_displacement(True) == (1, -1)
    halved = SLCConfig(use_neg_u_symmetry=True, rslmto={"lld": 50, "hoh": False})
    assert halved.signs_for_displacement(True) == (1,)
    assert halved.signs_for_displacement(False) == (1, -1)
    with pytest.raises(SLCConfigError):
        SLCConfig(use_neg_u_symmetry=True, one_sided=True, rslmto={"lld": 50, "hoh": False})


# --------------------------------------------------------------------------- bcc Fe
def test_bcc_fe_without_soc_needs_one_axis_one_site_one_displacement():
    plan = build_symmetry_plan(bcc_fe(), soc=False)
    assert plan.space_group["number"] == 229
    assert plan.counts() == {"sqa_axes": 1, "irreducible_sites": 1, "displacements": 1}
    assert plan.axes[0].axis == (0.0, 0.0, 1.0)
    assert directions(plan, "z") == [(1.0, 0.0, 0.0)]


def test_bcc_fe_with_soc_needs_z_axis_and_two_displacements():
    plan = build_symmetry_plan(bcc_fe(), soc=True)
    assert [axis.sqa_id for axis in plan.axes] == ["z"]
    assert plan.counts() == {"sqa_axes": 1, "irreducible_sites": 1, "displacements": 2}
    assert directions(plan, "z") == [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
    # M(z) of a cubic ferromagnet is 4/mm'm' (16 point operations, half with time reversal)
    assert plan.axes[0].inner_group_order == 16
    assert sum(op.theta == -1 for op in plan.inner_ops["z"]) == 8
    # inversion is in M_k, so -u is equivalent to +u, but it is not dropped by default
    assert all(spec.neg_u_equivalent for spec in plan.displacement_specs())
    assert SLCConfig(rslmto={"lld": 1, "hoh": True}).signs_for_displacement(True) == (1, -1)
    # cubic: the coset operations move z onto x and y
    assert {item["image_name"] for item in plan.axes[0].coset_ops} == {"x", "y"}


def test_moriya_rule_bcc_fe_nearest_neighbours():
    crystal = bcc_fe()
    plan = build_symmetry_plan(crystal, soc=True)
    nn = np.sqrt(3) / 2 * A_FE
    keys = target_keys(crystal, pair_cutoff=nn, site_cutoff=nn)
    rng = np.random.default_rng(7)
    for group in (plan.sign_ops, plan.inner_ops["z"]):
        gamma = symmetrize({key: rng.normal(size=(3, 3, 3)) for key in keys}, group)
        nn_pairs = [
            key for key in keys
            if key[1:5] == (0, 0, 0, 0) and abs(np.linalg.norm(np.subtract(*key_positions(crystal, key)[1:][::-1])) - nn) < 1e-8
        ]
        assert len(nn_pairs) == 8
        for key in nn_pairs:
            dm = dm_from_gamma(gamma[key])
            assert abs(dm[2, 2]) < 1e-12  # D^{z, mu=z}_{iji} vanishes (mirror containing i, j and z)
        assert max(abs(dm_from_gamma(gamma[key])[2, 0]) for key in nn_pairs) > 1e-3  # u along x is allowed


# --------------------------------------------------------------------------- FePt
def test_l10_fept_needs_two_axes_and_two_sites():
    plan = build_symmetry_plan(l10_fept(), soc=True)
    assert plan.space_group["number"] == 123
    assert [axis.sqa_id for axis in plan.axes] == ["z", "x"]
    assert [axis.axis for axis in plan.axes] == [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0)]
    for sqa_id in ("z", "x"):
        assert [site.site for site in plan.site_specs(sqa_id)] == [0, 1]
    # z keeps the 4-fold axis: x and z displacements; x breaks it: three directions
    assert directions(plan, "z") == [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0)] * 2
    assert directions(plan, "x") == [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)] * 2
    # the x axis is mapped onto y by a coset operation of the crystal group
    assert {item["image_name"] for item in plan.axis("x").coset_ops} == {"y"}


def test_requested_axes_must_cover_all_spin_components():
    with pytest.raises(SymmetryCoverageError):
        build_symmetry_plan(l10_fept(), soc=True, sqa_axes=[(0, 0, 1)])


# --------------------------------------------------------------------------- AFM
def test_afm_magnetic_group_uses_time_reversal_to_relate_sublattices():
    crystal = afm_cr()
    plan = build_symmetry_plan(crystal, soc=True)
    magnetic = plan.inner_ops["z"]
    swapping = [op for op in magnetic if op.perm[0] == 1]
    assert swapping and all(op.theta * op.det * (op.R @ [0, 0, 1])[2] < 0 for op in swapping)
    assert any(op.theta == -1 for op in swapping)
    assert plan.counts()["irreducible_sites"] == 1
    assert len(magnetic) == 32
    # every G_sigma operation that swaps the sublattices flips the sign pattern
    assert all(op.eps == -1 for op in plan.sign_ops if op.perm[0] == 1)
    assert all(op.eps == 1 for op in plan.sign_ops if op.perm[0] == 0)


def test_ferromagnet_in_same_cell_needs_no_time_reversal_for_the_translation():
    plan = build_symmetry_plan(afm_cr(signs=(1, 1)), soc=True)
    translations = [op for op in plan.inner_ops["z"] if op.perm[0] == 1 and np.allclose(op.R, np.eye(3))]
    assert translations and all(op.theta == 1 for op in translations)


def test_ferrimagnet_sublattices_are_separate_orbits():
    plan = build_symmetry_plan(afm_cr(species=(1, 2)), soc=True)
    assert [site.site for site in plan.site_specs("z")] == [0, 1]


def test_afm_without_soc_keeps_sign_flipping_operations():
    plan = build_symmetry_plan(afm_cr(), soc=False)
    assert plan.counts() == {"sqa_axes": 1, "irreducible_sites": 1, "displacements": 1}
    assert any(op.eps == -1 for op in plan.inner_ops["z"])


# --------------------------------------------------------------------------- P1
def test_triclinic_needs_three_axes_and_three_displacements_per_site():
    plan = build_symmetry_plan(triclinic(), soc=True)
    assert plan.space_group["number"] == 1
    assert [axis.sqa_id for axis in plan.axes] == ["z", "x", "y"]
    for sqa_id in ("z", "x", "y"):
        sites = plan.site_specs(sqa_id)
        assert [site.site for site in sites] == [0, 1]
        assert all(len(site.displacements) == 3 for site in sites)
        assert not any(spec.neg_u_equivalent for site in sites for spec in site.displacements)


# --------------------------------------------------------------------------- tensor laws
def test_dm_transforms_with_det_and_matches_full_tensor_unfolding():
    rng = np.random.default_rng(3)
    gamma = rng.normal(size=(3, 3, 3))
    plan = build_symmetry_plan(bcc_fe(), soc=False)
    improper = 0
    for op in plan.crystal_ops:
        direct = transform_dm(dm_from_gamma(gamma), op.R)
        via_full = dm_from_gamma(transform_gamma(gamma, op.R))
        np.testing.assert_allclose(direct, via_full, atol=1e-13)
        if op.det < 0:
            improper += 1
            no_det = np.einsum("ig,mc,gc->im", op.R, op.R, dm_from_gamma(gamma))
            assert not np.allclose(no_det, via_full)
    assert improper == 24


def test_transverse_frames_are_right_handed():
    for name, axis in CARTESIAN_AXES.items():
        frame = transverse_frame(axis)
        np.testing.assert_allclose(np.cross(frame[:, 0], frame[:, 1]), axis)
    frame = transverse_frame((1, 1, 0))
    np.testing.assert_allclose(frame.T @ frame, np.eye(2), atol=1e-14)


# --------------------------------------------------------------------------- round trip
def _mask(block: np.ndarray, axis) -> np.ndarray:
    masked = block.copy()
    s = np.asarray(axis)
    for a in range(3):
        for b in range(3):
            if abs(s[a]) > 1e-8 or abs(s[b]) > 1e-8:
                masked[a, b] = np.nan
    return masked


def _measure(plan, gamma, *, pair_cutoff, site_cutoff):
    measured = []
    for site in plan.sites:
        axis = plan.axis(site.sqa_id).axis
        keys = triple_keys(
            plan.crystal, [site.site], pair_cutoff=pair_cutoff, site_cutoff=site_cutoff, both_orientations=False
        )
        for spec in site.displacements:
            direction = np.asarray(spec.direction)
            for key in keys:
                block = np.einsum("abm,m->ab", gamma[key], direction)
                measured.append(
                    MeasuredDerivative(
                        sqa_id=site.sqa_id,
                        key=key,
                        direction=direction,
                        block=_mask(block, axis),
                        scalar=float(block[0, 0]),
                    )
                )
    return measured


@pytest.mark.parametrize(
    "factory, soc, shells",
    [
        (bcc_fe, True, (1.0, np.sqrt(3) / 2)),
        (bcc_fe, False, (1.0, 1.0)),
        (l10_fept, True, (1.05, 1.0)),
        (afm_cr, True, (1.0, 0.9)),
        (triclinic, True, (1.0, 1.0)),
    ],
)
def test_round_trip_unfolding_recovers_symmetric_tensor(factory, soc, shells):
    crystal = factory()
    plan = build_symmetry_plan(crystal, soc=soc)
    pair_cutoff, site_cutoff = (value * crystal.alat for value in shells)
    keys = target_keys(crystal, pair_cutoff=pair_cutoff, site_cutoff=site_cutoff)
    rng = np.random.default_rng(11)
    if soc:
        raw = {key: rng.normal(size=(3, 3, 3)) for key in keys}
    else:
        raw = {key: np.einsum("ab,m->abm", np.eye(3), rng.normal(size=3)) for key in keys}
    reference = symmetrize(raw, plan.sign_ops)
    if soc:
        assert max(np.abs(dm_from_gamma(value)).max() for value in reference.values()) > 1e-2
    measured = _measure(plan, reference, pair_cutoff=pair_cutoff, site_cutoff=site_cutoff)
    gamma, diagnostics = unfold(plan, measured, keys)
    error = max(np.abs(gamma[key] - reference[key]).max() for key in keys)
    assert error < 1e-12
    assert diagnostics["max_axis_residual"] < 1e-12
    # far fewer measurements than unfolded components
    assert len(measured) * (4 if soc else 1) < 27 * len(keys)
    for item in raw_symmetry_residuals(plan, measured):
        assert item["max_deviation"] < 1e-12


def test_raw_residuals_flag_moriya_forbidden_noise():
    crystal = bcc_fe()
    plan = build_symmetry_plan(crystal, soc=True)
    nn = np.sqrt(3) / 2 * crystal.alat
    key = triple_keys(crystal, [0], pair_cutoff=nn, site_cutoff=nn, both_orientations=False)[0]
    block = np.full((3, 3), np.nan)
    block[:2, :2] = [[1.0, 0.3], [-0.3, 1.0]]  # D^z for u along z: forbidden
    item = MeasuredDerivative(sqa_id="z", key=key, direction=np.array([0.0, 0.0, 1.0]), block=block)
    report = raw_symmetry_residuals(plan, [item])[0]
    assert report["stabilizer_size"] > 1
    assert report["max_dm_deviation"] == pytest.approx(0.3)
    assert swap_key(swap_key(key)) == key
