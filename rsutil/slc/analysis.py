"""Observables of the spin-lattice tensor (Miranda et al., PRM 9, 024409 (2025)).

* ``dm_fourier``: ``𝒟_q^{αμ} = Σ_{jk} 𝒟_ijk^{αμ} e^{iq·(r_j−r_i)} e^{−iq·(r_k−r_i)}`` (Eq. 10);
* ``nonlocal_anisotropy_fourier``: ``𝒦_{k,k'}^μ = Σ_{jk} 𝒦_ijk^μ e^{ik·(r_i−r_k)} e^{−ik'·(r_j−r_k)}``
  with ``𝒦_ijk^μ = ½(Γ^{xxμ} − Γ^{yyμ})`` (Sec. IV C);
* ``magnetoelastic_B`` / ``magnetoelastic_Bprime``: Eqs. (9)/(B9)/(B10) with the
  attenuation ``e^{−Λ r̄}`` (``r̄ = ½(|r_ij| + |r_ik|)`` in units of alat) and a
  polynomial extrapolation ``Λ → 0``;
* ``magnetic_gruneisen``: ``γ_m ≈ −a J'_0 / (3 J_0)`` (Sec. IV B).

Vectors: ``r_ij = r_j − r_i`` and ``r_ik = r_k − r_i`` (``u_k − u_i ≈ (r_ik·∇)u``).
Units: Γ in mRy/Å, positions in Å, wave vectors in 1/Å; ``B`` and ``B'`` in
mRy/Å (``MRY_PER_ANGSTROM_TO_J_PER_M`` converts to J/m).
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .tensor import SLCTensor, pair_id

RYDBERG_J = 2.1798723611035e-18
MRY_PER_ANGSTROM_TO_J_PER_M = 1e-3 * RYDBERG_J / 1e-10


def _geometry(tensor: SLCTensor, site: int | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    rows, rij, rik = [], [], []
    for row, key in enumerate(tensor.keys):
        if site is not None and key[1] != site:
            continue
        r_k, r_i, r_j = tensor.positions(key)
        rows.append(row)
        rij.append(r_j - r_i)
        rik.append(r_k - r_i)
    rows_array = np.array(rows, dtype=int)
    return rows_array, np.array(rij).reshape(-1, 3), np.array(rik).reshape(-1, 3), tensor.gamma[rows_array]


def reciprocal_lattice(crystal: Any) -> np.ndarray:
    """Reciprocal vectors as rows (1/Å, including 2π)."""

    return 2.0 * np.pi * np.linalg.inv(crystal.lattice).T


def default_q_points(crystal: Any, *, n: int = 4) -> np.ndarray:
    """A shifted ``n×n×n`` grid of wave vectors (1/Å) without Γ."""

    b = reciprocal_lattice(crystal)
    grid = (np.arange(n) + 0.37) / n
    fractions = np.array(np.meshgrid(grid, grid, grid, indexing="ij")).reshape(3, -1).T
    return fractions @ b


def dm_fourier(tensor: SLCTensor, q: Sequence[Sequence[float]], *, site: int = 0) -> np.ndarray:
    """``𝒟_q[n_q, α, μ]`` (complex, mRy/Å) for reference site ``i = site``."""

    q = np.asarray(q, dtype=float).reshape(-1, 3)
    rows, rij, rik, gamma = _geometry(tensor, site)
    dm = 0.5 * np.einsum("abg,nabm->ngm", _levi_civita(), gamma)
    phase = np.exp(1j * (q @ rij.T)) * np.exp(-1j * (q @ rik.T))
    return np.einsum("qn,ngm->qgm", phase, dm)


def nonlocal_anisotropy_fourier(
    tensor: SLCTensor, k: Sequence[Sequence[float]], k_prime: Sequence[Sequence[float]], *, site: int = 0
) -> np.ndarray:
    """``𝒦_{k,k'}[n_k, n_k', μ]`` (complex, mRy/Å)."""

    k = np.asarray(k, dtype=float).reshape(-1, 3)
    kp = np.asarray(k_prime, dtype=float).reshape(-1, 3)
    rows, rij, rik, gamma = _geometry(tensor, site)
    K = 0.5 * (gamma[:, 0, 0, :] - gamma[:, 1, 1, :])
    r_i_minus_k = -rik
    r_j_minus_k = rij - rik
    left = np.exp(1j * (k @ r_i_minus_k.T))
    right = np.exp(-1j * (kp @ r_j_minus_k.T))
    return np.einsum("an,bn,nm->abm", left, right, K)


def _levi_civita() -> np.ndarray:
    from .symmetry import LEVI_CIVITA

    return LEVI_CIVITA


def _extrapolate(lambdas: np.ndarray, values: np.ndarray, degree: int) -> np.ndarray:
    flat = values.reshape(len(lambdas), -1)
    result = np.empty(flat.shape[1])
    for column in range(flat.shape[1]):
        coefficients = np.polynomial.polynomial.polyfit(lambdas, flat[:, column], degree)
        result[column] = coefficients[0]
    return result.reshape(values.shape[1:])


def magnetoelastic_Bprime(
    tensor: SLCTensor,
    lambdas: Sequence[float] | None = None,
    *,
    spin_trace: str = "isotropic",
    degree: int = 3,
) -> dict[str, Any]:
    """Exchange magnetoelastic constants ``B'_{μκ}`` (Eq. B9).

    ``spin_trace="isotropic"`` replaces ``Σ_α Γ^{ααμ}`` by the Heisenberg-like
    part ``tr(Γ^μ)/3`` (design Q6); ``"sum"`` keeps the literal sum over α.
    Returns the values on the Λ grid, the ``Λ → 0`` polynomial extrapolation
    and the unattenuated finite sum (``direct``), in mRy/Å and J/m.
    """

    if spin_trace not in ("isotropic", "sum"):
        raise ValueError("spin_trace must be 'isotropic' or 'sum'")
    grid = np.linspace(1.5, 3.0, 16) if lambdas is None else np.asarray(lambdas, dtype=float)
    _, rij, rik, gamma = _geometry(tensor)
    trace = np.einsum("naam->nm", gamma)
    g = trace / 3.0 if spin_trace == "isotropic" else trace
    rbar = 0.5 * (np.linalg.norm(rij, axis=1) + np.linalg.norm(rik, axis=1)) / tensor.crystal.alat
    # term[n, μ, κ] = g^μ r^μ_ij r^κ_ij r^κ_ik + g^κ r^κ_ij r^μ_ij r^μ_ik
    first = np.einsum("nm,nm,nk,nk->nmk", g, rij, rij, rik)
    term = first + np.swapaxes(first, 1, 2)
    volume = tensor.crystal.volume

    def at(value: float) -> np.ndarray:
        return np.einsum("n,nmk->mk", np.exp(-value * rbar), term) / (8.0 * volume)

    values = np.array([at(value) for value in grid])
    extrapolated = _extrapolate(grid, values, degree)
    direct = at(0.0)
    return {
        "lambda": grid,
        "values": values,
        "extrapolated": extrapolated,
        "direct": direct,
        "extrapolated_J_per_m": extrapolated * MRY_PER_ANGSTROM_TO_J_PER_M,
        "spin_trace": spin_trace,
        "units": "mRy/Angstrom",
    }


def magnetoelastic_B(
    tensor: SLCTensor, lambdas: Sequence[float] | None = None, *, degree: int = 3
) -> dict[str, Any]:
    """On-site magnetoelastic constants ``B_{μκ}`` (Eq. B10); needs on-site keys (``include_onsite``)."""

    grid = np.linspace(1.5, 3.0, 16) if lambdas is None else np.asarray(lambdas, dtype=float)
    rows = [row for row, key in enumerate(tensor.keys) if key[1:5] == key[5:9]]
    if not rows:
        raise ValueError("B_{μκ} needs the on-site tensors Γ_iik (prepare the stage with include_onsite=True)")
    rik = np.array([np.subtract(*tensor.positions(tensor.keys[row])[:2]) for row in rows])
    gamma = tensor.gamma[rows]
    distance = np.linalg.norm(rik, axis=1) / tensor.crystal.alat
    # Γ^{μκμ} r^κ + Γ^{μκκ} r^μ
    first = np.einsum("nmkm,nk->nmk", gamma, rik)
    second = np.einsum("nmkk,nm->nmk", gamma, rik)
    term = first + second
    volume = tensor.crystal.volume

    def at(value: float) -> np.ndarray:
        return np.einsum("n,nmk->mk", np.exp(-value * distance), term) / (4.0 * volume)

    values = np.array([at(value) for value in grid])
    return {"lambda": grid, "values": values, "extrapolated": _extrapolate(grid, values, degree), "direct": at(0.0)}


def magnetic_gruneisen(tensor: SLCTensor, *, site: int = 0, approximation: str = "full") -> dict[str, float]:
    """``γ_m ≈ −a J'_0 / (3 J_0)`` from the isotropic part of Γ.

    ``a J'_0 = Σ_j Σ_k Γ^{iso}_{0jk} · (r_k − r_0)`` (homogeneous dilation);
    ``approximation="two_body"`` keeps only ``k ∈ {0, j}``.  ``J_0`` sums the
    equilibrium couplings of the reference runs within the pair cutoff.
    """

    if approximation not in ("full", "two_body"):
        raise ValueError("approximation must be 'full' or 'two_body'")
    J0 = sum(value for pid, value in tensor.pair_exchange.items() if pid[0] == site)
    iso = np.einsum("naam->nm", tensor.gamma) / 3.0
    derivative = 0.0
    for row, key in enumerate(tensor.keys):
        if key[1] != site:
            continue
        r_k, r_i, r_j = tensor.positions(key)
        is_self = np.allclose(r_k, r_i) or np.allclose(r_k, r_j)
        if approximation == "two_body" and not is_self:
            continue
        derivative += float(iso[row] @ (r_k - r_i))
    if J0 == 0:
        raise ValueError("no equilibrium couplings for this site")
    return {"J0": J0, "aJ0_prime": derivative, "gamma_m": -derivative / (3.0 * J0)}


def compare_tensors(first: SLCTensor, second: SLCTensor) -> dict[str, Any]:
    """Differences on the common keys (e.g. for ``lld`` or amplitude scans)."""

    common = [key for key in first.keys if key in second]
    if not common:
        return {"common_keys": 0}
    difference = np.array([first[key] - second[key] for key in common])
    scale = max(float(np.max(np.abs([first[key] for key in common]))), 1e-300)
    return {
        "common_keys": len(common),
        "max_abs": float(np.max(np.abs(difference))),
        "max_rel": float(np.max(np.abs(difference))) / scale,
        "pairs": len({pair_id(key) for key in common}),
    }


__all__ = [
    "MRY_PER_ANGSTROM_TO_J_PER_M",
    "compare_tensors",
    "default_q_points",
    "dm_fourier",
    "magnetic_gruneisen",
    "magnetoelastic_B",
    "magnetoelastic_Bprime",
    "nonlocal_anisotropy_fourier",
    "reciprocal_lattice",
]
