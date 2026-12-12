"""The spin-lattice coupling tensor ``Γ_ijk^{αβμ} = ∂T_ij^{αβ}/∂u_k^μ`` (mRy/Å).

``SLCTensor`` is built from displacement series (``parser.collect_measurements``):

1. directional derivatives per (spin axis, site k, direction, pair) by central
   differences ``(T(+u) − T(−u)) / 2u`` (forward differences against the
   reference when only ``+u`` exists), with a polynomial linearity audit when
   several amplitudes were run;
2. unfolding with :mod:`rsutil.slc.symmetry` (inner ``M(ŝ)`` layer, outer
   ``G_σ`` layer) to every site and all 27 Cartesian components;
3. pair symmetry ``Γ_ijk^{αβμ} = Γ_jik^{βαμ}``, the acoustic sum rule (ASR)
   residual ``Δ_ij = Σ_k Γ_ijk`` (always stored) and optional ASR enforcement;
4. ``validate()``: Moriya-forbidden DM-like components of the raw data, ASR
   residual, and ``Re/Im`` of ``𝒟_q`` for centrosymmetric crystals.

Conventions (``docs/SLC_DESIGN.md`` §2.6): ``T`` as written by RS-LMTO
(``H = −Σ_{i≠j} e_i·T_ij·e_j``); DM-like vector in the paper convention
``𝒟^{γμ} = ½ ε_{αβγ} Γ^{αβμ}``; keys are k-centric
``(k, i_b, i_n, j_b, j_n)`` with ``k`` in the home cell.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

from .symmetry import (
    Key,
    MeasuredDerivative,
    SLCCrystal,
    SymmetryPlan,
    build_symmetry_plan,
    dm_from_gamma,
    raw_symmetry_residuals,
    swap_key,
    symmetric_anisotropic_from_gamma,
    target_keys,
    unfold,
)

PairId = tuple[int, int, int, int, int]
SLC_TENSOR_SCHEMA = "rsutil-slc-tensor-v1"


class SLCIncompleteError(RuntimeError):
    """Raised when converged data are missing for a requested tensor."""


# --------------------------------------------------------------------------- key helpers
def pair_id(key: Key) -> PairId:
    """i-centric pair identity ``(i_b, j_b, R_j − R_i)`` of a k-centric key."""

    return (key[1], key[5], key[6] - key[2], key[7] - key[3], key[8] - key[4])


def k_relative(key: Key) -> tuple[int, int, int, int]:
    """Displaced site relative to ``i``: ``(k, −R_i)``."""

    return (key[0], -key[2], -key[3], -key[4])


# --------------------------------------------------------------------------- derivatives
@dataclass(frozen=True)
class LinearityFit:
    """Polynomial fit of one coupling against the signed displacement (Å)."""

    series: str
    pair_index: int
    quantity: str
    slope: float
    quadratic: float
    cubic: float
    r2_linear: float
    quadratic_to_linear: float
    points: int

    def to_dict(self) -> dict[str, Any]:
        return dict(self.__dict__)


def _poly_fit(u: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float]:
    """Return slope, quadratic, cubic coefficient and the linear-fit R²."""

    degree = min(3, len(u) - 1)
    coefficients = np.polynomial.polynomial.polyfit(u, y, degree)
    coefficients = np.pad(coefficients, (0, 4 - len(coefficients)))
    linear = np.polynomial.polynomial.polyfit(u, y, 1)
    residual = y - np.polynomial.polynomial.polyval(u, linear)
    total = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum(residual**2)) / total if total > 0 else 1.0
    return float(coefficients[1]), float(coefficients[2]), float(coefficients[3]), r2


def series_derivatives(series: Any, *, alat: float, one_sided: bool = False) -> tuple[np.ndarray, np.ndarray, str]:
    """Directional derivatives of ``T`` and ``J`` (mRy/Å) of one series.

    Uses the smallest amplitude with both signs (central difference) unless
    ``one_sided``; otherwise the smallest positive amplitude against ``u = 0``.
    """

    u = np.asarray(series.u_alat, dtype=float)
    positive = sorted(value for value in u if value > 0)
    if not one_sided:
        for value in positive:
            if np.any(np.isclose(u, -value)):
                plus = int(np.argmin(np.abs(u - value)))
                minus = int(np.argmin(np.abs(u + value)))
                step = 2.0 * value * alat
                return (series.T[:, plus] - series.T[:, minus]) / step, (series.J[:, plus] - series.J[:, minus]) / step, "central"
    zero = np.flatnonzero(np.isclose(u, 0.0))
    if positive and zero.size:
        plus = int(np.argmin(np.abs(u - positive[0])))
        step = positive[0] * alat
        return (series.T[:, plus] - series.T[:, zero[0]]) / step, (series.J[:, plus] - series.J[:, zero[0]]) / step, "forward"
    raise SLCIncompleteError(
        f"series {series.sqa_id}/k{series.site}/{series.disp_id} has no usable pair of displacements (u = {list(u)})"
    )


def linearity_audit(series: Any, *, alat: float, leading: int = 3) -> list[LinearityFit]:
    """Fits of the leading Heisenberg-like and DM-like couplings of one series."""

    u = np.asarray(series.u_alat, dtype=float) * alat
    if len(u) < 3:
        return []
    fits: list[LinearityFit] = []
    name = f"{series.sqa_id}/k{series.site}/{series.disp_id}"
    J = np.asarray(series.J, dtype=float)
    spread = np.ptp(J, axis=1)
    for index in np.argsort(-spread)[:leading]:
        slope, quad, cubic, r2 = _poly_fit(u, J[index])
        fits.append(LinearityFit(name, int(index), "J", slope, quad, cubic, r2, abs(quad) * float(np.max(np.abs(u))) / max(abs(slope), 1e-300), len(u)))
    T = np.asarray(series.T, dtype=float)
    dm = 0.5 * (T[:, :, 0, 1] - T[:, :, 1, 0])
    if np.all(np.isfinite(dm)) and np.ptp(dm) > 0:
        spread = np.ptp(dm, axis=1)
        for index in np.argsort(-spread)[:leading]:
            slope, quad, cubic, r2 = _poly_fit(u, dm[index])
            fits.append(LinearityFit(name, int(index), "D_xy", slope, quad, cubic, r2, abs(quad) * float(np.max(np.abs(u))) / max(abs(slope), 1e-300), len(u)))
    return fits


# --------------------------------------------------------------------------- tensor
@dataclass(eq=False)
class SLCTensor:
    crystal: SLCCrystal
    soc: bool
    keys: list[Key]
    gamma: np.ndarray
    pair_exchange: dict[PairId, float] = field(default_factory=dict)
    measured: list[MeasuredDerivative] = field(default_factory=list)
    plan: SymmetryPlan | None = None
    provenance: dict[str, Any] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.gamma = np.asarray(self.gamma, dtype=float).reshape(-1, 3, 3, 3)
        self.keys = [tuple(int(value) for value in key) for key in self.keys]  # type: ignore[misc]
        if len(self.keys) != len(self.gamma):
            raise ValueError("one Γ block per key is required")
        self._index = {key: row for row, key in enumerate(self.keys)}

    # ---------------------------------------------------------------- access
    def __len__(self) -> int:
        return len(self.keys)

    def __getitem__(self, key: Key) -> np.ndarray:
        return self.gamma[self._index[tuple(key)]]  # type: ignore[index]

    def __contains__(self, key: object) -> bool:
        return key in self._index

    def positions(self, key: Key) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``r_k, r_i, r_j`` in Å."""

        return (
            self.crystal.cartesian(key[0]),
            self.crystal.cartesian(key[1], key[2:5]),
            self.crystal.cartesian(key[5], key[6:9]),
        )

    def dm(self) -> np.ndarray:
        """DM-like vectors ``𝒟[n, γ, μ]`` (paper convention, mRy/Å)."""

        return dm_from_gamma(self.gamma)

    def heisenberg(self, kind: str = "isotropic") -> np.ndarray:
        """Heisenberg-like derivative ``[n, μ]``: ``tr/3`` or ``½(Γ^{xx}+Γ^{yy})`` (``"transverse_z"``)."""

        if kind == "isotropic":
            return np.einsum("naam->nm", self.gamma) / 3.0
        if kind == "transverse_z":
            return 0.5 * (self.gamma[:, 0, 0, :] + self.gamma[:, 1, 1, :])
        raise ValueError("kind must be 'isotropic' or 'transverse_z'")

    def symmetric_anisotropic(self) -> np.ndarray:
        return symmetric_anisotropic_from_gamma(self.gamma)

    def nonlocal_anisotropy(self) -> np.ndarray:
        """``𝒦^μ_ijk = ½(Γ^{xxμ} − Γ^{yyμ})`` ``[n, μ]``."""

        return 0.5 * (self.gamma[:, 0, 0, :] - self.gamma[:, 1, 1, :])

    # ---------------------------------------------------------------- construction
    @classmethod
    def from_series(
        cls,
        series: Sequence[Any],
        plan: SymmetryPlan,
        *,
        pair_cutoff: float,
        site_cutoff: float,
        include_onsite: bool = False,
        one_sided: bool = False,
        provenance: Mapping[str, Any] | None = None,
    ) -> "SLCTensor":
        """Derivatives, linearity audit and unfolding.

        ``pair_cutoff``/``site_cutoff`` are in Å and must match the generated
        pair lists so the target key set is reachable.
        """

        alat = plan.crystal.alat
        measured: list[MeasuredDerivative] = []
        methods: dict[str, str] = {}
        fits: list[LinearityFit] = []
        pair_exchange: dict[PairId, float] = {}
        for item in series:
            dT, dJ, method = series_derivatives(item, alat=alat, one_sided=one_sided)
            methods[f"{item.sqa_id}/k{item.site}/{item.disp_id}"] = method
            fits.extend(linearity_audit(item, alat=alat))
            zero = np.flatnonzero(np.isclose(item.u_alat, 0.0))
            for row, key in enumerate(item.pair_keys):
                measured.append(
                    MeasuredDerivative(
                        sqa_id=item.sqa_id,
                        key=tuple(key),  # type: ignore[arg-type]
                        direction=np.asarray(item.direction, dtype=float),
                        block=dT[row],
                        scalar=float(dJ[row]),
                    )
                )
                if zero.size:
                    pair_exchange[pair_id(tuple(key))] = float(item.J[row, zero[0]])  # type: ignore[arg-type]
        keys = target_keys(plan.crystal, pair_cutoff=pair_cutoff, site_cutoff=site_cutoff, include_onsite=include_onsite)
        gamma, unfold_info = unfold(plan, measured, keys)
        tensor = cls(
            crystal=plan.crystal,
            soc=plan.soc,
            keys=list(keys),
            gamma=np.array([gamma[key] for key in keys]),
            pair_exchange=_complete_pair_exchange(plan, pair_exchange),
            measured=measured,
            plan=plan,
            provenance=dict(provenance or {}),
        )
        tensor.diagnostics.update(
            {
                "difference_methods": methods,
                "linearity": [fit.to_dict() for fit in fits],
                "unfold": unfold_info,
                "pair_cutoff_angstrom": pair_cutoff,
                "site_cutoff_angstrom": site_cutoff,
                "raw_symmetry": _raw_summary(raw_symmetry_residuals(plan, measured)),
            }
        )
        tensor.diagnostics["asr"] = tensor.asr_summary()
        return tensor

    @classmethod
    def from_stage(
        cls, stage: str | Path, *, allow_partial: bool = False, accept_not_converged: bool = False
    ) -> "SLCTensor":
        """Collect a finished SLC stage into an unfolded tensor.

        ``accept_not_converged`` also uses runs whose SCF ended ``converged=F``
        (valid outputs, residual small and not diverging, see ``parser.scf_acceptance``); they are listed in ``diagnostics["accepted_not_converged"]``.
        """

        from .config import SLCConfig
        from .parser import collect_measurements, is_usable, load_stage

        manifest, root = load_stage(stage)
        config = SLCConfig.from_dict(manifest["config"])
        symmetry = json.loads((root / manifest["symmetry"]["file"]).read_text(encoding="utf-8"))
        crystal = SLCCrystal.from_dict(symmetry["crystal"])
        plan = build_symmetry_plan(
            crystal,
            soc=bool(manifest.get("soc", False)),
            symprec=config.symprec,
            mag_symprec=config.mag_symprec,
            sqa_axes=[axis["axis"] for axis in symmetry["axes"]],
        )
        if plan.counts() != symmetry["counts"]:
            raise SLCIncompleteError("the symmetry plan rebuilt from the stage differs from the stored one")
        series, statuses = collect_measurements(stage, accept_not_converged=accept_not_converged)
        accepted = [item.job_id for item in statuses if item.state == "not_converged" and is_usable(item, accept_not_converged)]
        pending = [
            item for item in statuses
            if item.phase in ("reference", "displaced") and not item.converged and item.job_id not in accepted
        ]
        if pending and not allow_partial:
            states = sorted({f"{item.phase}:{item.state}" for item in pending})
            raise SLCIncompleteError(f"{len(pending)} reference/displaced jobs are not converged ({', '.join(states)})")
        commits = sorted({str(item.details.get("commit")) for item in statuses if item.details.get("commit")})
        provenance = {
            "stage_id": manifest["stage_id"],
            "config": manifest["config"],
            "host": manifest["host"],
            "software": manifest["software"],
            "rslmto_commits": commits,
            "rslmto_commit_expected": manifest.get("rslmto_commit_expected"),
            "jobs": {item.job_id: item.state for item in statuses},
        }
        tensor = cls.from_series(
            series,
            plan,
            pair_cutoff=config.bond_cutoff,
            site_cutoff=config.displacement_cutoff,
            include_onsite=config.include_onsite,
            one_sided=config.one_sided,
            provenance=provenance,
        )
        if accepted:
            tensor.diagnostics["accepted_not_converged"] = accepted
        expected = manifest.get("rslmto_commit_expected")
        if expected and any(not commit.startswith(expected) and not expected.startswith(commit) for commit in commits):
            tensor.diagnostics["commit_mismatch"] = {"expected": expected, "found": commits}
        return tensor

    # ---------------------------------------------------------------- pair symmetry and ASR
    def symmetrize_pairs(self) -> "SLCTensor":
        """``Γ_ijk^{αβμ} ← ½(Γ_ijk^{αβμ} + Γ_jik^{βαμ})`` (in place, returns self)."""

        result = self.gamma.copy()
        for row, key in enumerate(self.keys):
            partner = self._index.get(swap_key(key))
            if partner is not None:
                result[row] = 0.5 * (self.gamma[row] + np.swapaxes(self.gamma[partner], 0, 1))
        self.gamma = result
        return self

    def _pair_groups(self) -> dict[PairId, list[int]]:
        groups: dict[PairId, list[int]] = {}
        for row, key in enumerate(self.keys):
            groups.setdefault(pair_id(key), []).append(row)
        return groups

    def asr_residual(self) -> dict[PairId, np.ndarray]:
        """``Δ_ij = Σ_k Γ_ijk`` per pair identity (3×3×3)."""

        return {pid: self.gamma[rows].sum(axis=0) for pid, rows in self._pair_groups().items()}

    def asr_summary(self) -> dict[str, Any]:
        """Absolute and relative ASR residuals (primary quality metric)."""

        worst_abs = 0.0
        worst_rel = 0.0
        worst_pair = None
        per_pair = []
        for pid, rows in self._pair_groups().items():
            residual = float(np.linalg.norm(self.gamma[rows].sum(axis=0)))
            scale = float(max(np.linalg.norm(self.gamma[row]) for row in rows))
            relative = residual / scale if scale > 0 else 0.0
            per_pair.append({"pair": list(pid), "abs": residual, "rel": relative, "n_k": len(rows)})
            if relative > worst_rel:
                worst_rel, worst_pair = relative, list(pid)
            worst_abs = max(worst_abs, residual)
        return {"max_abs": worst_abs, "max_rel": worst_rel, "worst_pair": worst_pair, "pairs": per_pair}

    def enforce_asr(self, method: str = "uniform") -> "SLCTensor":
        """Remove ``Δ_ij`` uniformly over all ``k`` or from the self sites ``k ∈ {i, j}``.

        Both choices commute with the crystal symmetry and keep pair symmetry.
        """

        if method not in ("uniform", "self_site"):
            raise ValueError("method must be 'uniform' or 'self_site'")
        corrected = self.gamma.copy()
        for pid, rows in self._pair_groups().items():
            residual = self.gamma[rows].sum(axis=0)
            if method == "uniform":
                corrected[rows] -= residual / len(rows)
                continue
            selves = [
                row for row in rows
                if k_relative(self.keys[row]) in ((pid[0], 0, 0, 0), (pid[1], pid[2], pid[3], pid[4]))
            ]
            if not selves:
                corrected[rows] -= residual / len(rows)
            else:
                corrected[selves] -= residual / len(selves)
        self.gamma = corrected
        self.diagnostics["asr_enforced"] = method
        self.diagnostics["asr"] = self.asr_summary()
        return self

    # ---------------------------------------------------------------- validation
    def has_site_inversion(self, site: int = 0) -> bool:
        if self.plan is None:
            return False
        return any(np.allclose(op.R, -np.eye(3)) and op.perm[site] == site for op in self.plan.sign_ops)

    def validate(
        self,
        *,
        moriya_tol: float = 1e-5,
        asr_rel_tol: float = 0.05,
        reim_tol: float = 0.01,
        q_points: np.ndarray | None = None,
    ) -> "ValidationReport":
        """Automated checks (design §3.5)."""

        checks: list[dict[str, Any]] = []
        if self.plan is not None and self.measured:
            raw = _raw_summary(raw_symmetry_residuals(self.plan, self.measured))
            self.diagnostics["raw_symmetry"] = raw
        else:
            raw = self.diagnostics.get("raw_symmetry") or _raw_summary([])
        if self.soc:
            value = float(raw.get("max_dm_deviation", 0.0))
            checks.append(
                _check(
                    "moriya_forbidden_dm",
                    value,
                    moriya_tol,
                    "max symmetry-forbidden DM-like component of the raw derivatives (mRy/Å)",
                )
            )
        checks.append(
            _check(
                "raw_symmetry",
                float(raw.get("max_deviation", 0.0)),
                max(moriya_tol, 1e-12),
                "max deviation of raw derivatives from their stabilizer average (mRy/Å)",
                severity="warning",
            )
        )
        asr = self.asr_summary()
        checks.append(
            _check(
                "asr_relative",
                float(asr["max_rel"]),
                asr_rel_tol,
                "max ‖Σ_k Γ_ijk‖ / max_k ‖Γ_ijk‖ (insufficient k ≠ i, j cutoff when large)",
                severity="warning",
            )
        )
        if self.soc and self.has_site_inversion():
            from .analysis import dm_fourier, default_q_points

            q = default_q_points(self.crystal) if q_points is None else np.asarray(q_points, dtype=float)
            dq = dm_fourier(self, q)
            imag = float(np.max(np.abs(dq.imag)))
            real = float(np.max(np.abs(dq.real)))
            ratio = real / imag if imag > 0 else (0.0 if real == 0 else np.inf)
            checks.append(
                _check("dm_q_real_over_imag", ratio, reim_tol, "max|Re 𝒟_q| / max|Im 𝒟_q| (centrosymmetric)")
            )
        if "commit_mismatch" in self.diagnostics:
            checks.append(
                {"name": "rslmto_commit", "status": "warning", "value": None, "threshold": None,
                 "message": f"jtens.out commits {self.diagnostics['commit_mismatch']['found']} differ from the expected one"}
            )
        report = ValidationReport(tuple(checks))
        self.diagnostics["validation"] = report.to_dict()
        return report

    # ---------------------------------------------------------------- serialization helpers
    def keys_array(self) -> np.ndarray:
        return np.array(self.keys, dtype=np.int64).reshape(-1, 9)


@dataclass(frozen=True)
class ValidationReport:
    checks: tuple[Mapping[str, Any], ...]

    @property
    def passed(self) -> bool:
        return all(check["status"] != "fail" for check in self.checks)

    @property
    def warnings(self) -> list[Mapping[str, Any]]:
        return [check for check in self.checks if check["status"] == "warning"]

    def to_dict(self) -> dict[str, Any]:
        return {"passed": self.passed, "checks": [dict(check) for check in self.checks]}


def _check(name: str, value: float, threshold: float, message: str, *, severity: str = "fail") -> dict[str, Any]:
    status = "ok" if value <= threshold else severity
    return {"name": name, "status": status, "value": value, "threshold": threshold, "message": message}


def _raw_summary(items: Iterable[Mapping[str, Any]]) -> dict[str, Any]:
    items = list(items)
    if not items:
        return {"items": 0, "max_deviation": 0.0, "max_dm_deviation": 0.0}
    worst = max(items, key=lambda item: item["max_dm_deviation"])
    return {
        "items": len(items),
        "max_deviation": max(item["max_deviation"] for item in items),
        "max_dm_deviation": worst["max_dm_deviation"],
        "worst_dm_item": worst,
    }


def _complete_pair_exchange(plan: SymmetryPlan, values: Mapping[PairId, float]) -> dict[PairId, float]:
    """Spread equilibrium ``J`` of the measured pairs to all equivalent pairs (``G_σ``)."""

    result = dict(values)
    for pid, value in values.items():
        for op in plan.sign_ops:
            ib, i_n = op.map_site(pid[0], (0, 0, 0))
            jb, j_n = op.map_site(pid[1], pid[2:5])
            image = (ib, jb, j_n[0] - i_n[0], j_n[1] - i_n[1], j_n[2] - i_n[2])
            result.setdefault(image, value)
            result.setdefault((jb, ib, -image[2], -image[3], -image[4]), value)
    return result


__all__ = [
    "LinearityFit",
    "SLCIncompleteError",
    "SLCTensor",
    "SLC_TENSOR_SCHEMA",
    "ValidationReport",
    "k_relative",
    "linearity_audit",
    "pair_id",
    "series_derivatives",
]
