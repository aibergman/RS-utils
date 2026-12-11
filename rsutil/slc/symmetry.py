"""Two-layer symmetry analysis for finite-displacement spin-lattice couplings.

Notation (``docs/SLC_DESIGN.md`` §3.2)::

    Γ_ijk^{αβμ} = ∂T_ij^{αβ} / ∂u_k^μ

``α, β`` are spin (axial) indices, ``μ`` is the displacement (polar) index.

Outer layer
    ``G`` is the crystallographic space group of the atomic structure
    (``spglib.get_symmetry_dataset``).  Only the subgroup ``G_σ`` of operations
    that permute the collinear sign pattern ``σ_i`` up to a global sign may map
    one collinear reference onto another; for a ferromagnet ``G_σ = G``.  An
    LKAG calculation with every moment along the axis ``ŝ`` fixes the bilinear
    form of ``T`` on the plane ``⊥ ŝ``.  Operations of ``G_σ`` move that plane,
    and a minimal set of global spin quantization axes (SQAs) is chosen so the
    planes reach every Cartesian spin component.

Inner layer
    For each computed axis ``ŝ`` the magnetic space group ``M(ŝ)``
    (``spglib.get_magnetic_symmetry`` with axial moments ``σ_i ŝ``) partitions
    the sites into orbits; for each representative site ``k`` the magnetic site
    group ``M_k`` selects a minimal set of displacement directions.  Without
    spin-orbit coupling the spin decouples from the lattice and ``G_σ`` is used.

Transformation laws, for ``g = {R|t, θ}``: displacements are polar
(``u' = R u``), spins are axial (``m' = θ det(R) R m``).  Because
``θ² = det(R)² = 1``::

    Γ_{g(i)g(j)g(k)}^{α'β'μ'} = R_{α'α} R_{β'β} R_{μ'μ} Γ_{ijk}^{αβμ}

and the DM-like vector ``𝒟^{γμ} = ½ ε_{αβγ} Γ^{αβμ}`` transforms with an extra
``det(R)``.

Keys are k-centric: ``(k, i_b, i_n1, i_n2, i_n3, j_b, j_n1, j_n2, j_n3)`` with the
displaced site ``k`` in the home cell, ``i_b``/``j_b`` zero-based basis indices
and ``n`` integer lattice translations.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

SLC_SYMMETRY_SCHEMA = "rsutil-slc-symmetry-v1"

Key = tuple[int, int, int, int, int, int, int, int, int]

CARTESIAN_AXES: dict[str, tuple[float, float, float]] = {
    "x": (1.0, 0.0, 0.0),
    "y": (0.0, 1.0, 0.0),
    "z": (0.0, 0.0, 1.0),
}
#: Order in which global spin axes are tried by the outer layer.
SQA_CANDIDATE_ORDER = ("z", "x", "y")

_EPS = np.zeros((3, 3, 3))
_EPS[0, 1, 2] = _EPS[1, 2, 0] = _EPS[2, 0, 1] = 1.0
_EPS[0, 2, 1] = _EPS[2, 1, 0] = _EPS[1, 0, 2] = -1.0
LEVI_CIVITA = _EPS


class SymmetryCoverageError(ValueError):
    """Raised when the computed data cannot determine a requested component."""


# --------------------------------------------------------------------------- crystal
@dataclass(frozen=True, eq=False)
class SLCCrystal:
    """Crystal and collinear magnetic reference used by the symmetry analysis.

    ``lattice`` holds the lattice vectors as rows in Å; ``frac`` the fractional
    basis positions; ``species`` integer species ids (RS types); ``signs`` the
    collinear moment signs ``σ_i`` (``+1``, ``-1`` or ``0`` for non-magnetic
    sites); ``alat`` the RS lattice parameter in Å.
    """

    lattice: np.ndarray
    frac: np.ndarray
    species: tuple[int, ...]
    signs: tuple[int, ...]
    labels: tuple[str, ...] = ()
    alat: float = 1.0

    def __post_init__(self) -> None:
        lattice = np.array(self.lattice, dtype=float).reshape(3, 3)
        frac = np.array(self.frac, dtype=float).reshape(-1, 3)
        if abs(np.linalg.det(lattice)) < 1e-10:
            raise ValueError("lattice vectors are singular")
        species = tuple(int(value) for value in self.species)
        signs = tuple(int(value) for value in self.signs)
        if len(species) != len(frac) or len(signs) != len(frac):
            raise ValueError("species and signs need one entry per basis site")
        if any(value not in (-1, 0, 1) for value in signs):
            raise ValueError("magnetic signs must be -1, 0 or +1")
        labels = tuple(str(value) for value in self.labels) or tuple(f"s{index}" for index in range(len(frac)))
        if len(labels) != len(frac):
            raise ValueError("labels need one entry per basis site")
        if not math.isfinite(self.alat) or self.alat <= 0:
            raise ValueError("alat must be positive")
        object.__setattr__(self, "lattice", lattice)
        object.__setattr__(self, "frac", frac)
        object.__setattr__(self, "species", species)
        object.__setattr__(self, "signs", signs)
        object.__setattr__(self, "labels", labels)
        object.__setattr__(self, "alat", float(self.alat))

    @property
    def n_sites(self) -> int:
        return len(self.frac)

    @property
    def columns(self) -> np.ndarray:
        """Lattice vectors as columns (Cartesian = columns @ fractional)."""

        return self.lattice.T

    @property
    def volume(self) -> float:
        return float(abs(np.linalg.det(self.lattice)))

    def cartesian(self, site: int, translation: Sequence[int] = (0, 0, 0)) -> np.ndarray:
        """Cartesian position (Å) of basis site ``site`` in cell ``translation``."""

        return self.columns @ (self.frac[site] + np.asarray(translation, dtype=float))

    @classmethod
    def from_alat_cartesian(
        cls,
        lattice_alat: Sequence[Sequence[float]],
        positions_alat: Sequence[Sequence[float]],
        *,
        alat: float,
        species: Sequence[int],
        signs: Sequence[int] | None = None,
        labels: Sequence[str] = (),
    ) -> "SLCCrystal":
        """Build from RS-style alat units (``a`` rows and Cartesian ``crd``)."""

        a = np.asarray(lattice_alat, dtype=float).reshape(3, 3)
        crd = np.asarray(positions_alat, dtype=float).reshape(-1, 3)
        frac = np.linalg.solve(a.T, crd.T).T
        return cls(
            lattice=a * alat,
            frac=frac,
            species=tuple(species),
            signs=tuple(signs) if signs is not None else (1,) * len(crd),
            labels=tuple(labels),
            alat=alat,
        )

    @classmethod
    def from_rs_namelists(
        cls,
        lattice_nml: Mapping[str, Any],
        input_nml: Mapping[str, Any],
        *,
        signs: Sequence[int] | None = None,
    ) -> "SLCCrystal":
        """Build from RS-LMTO ``lattice.nml`` (``a``, ``crd``, ``izp``) and ``input.nml``."""

        from ..exchange.reference import build_rs_structure

        structure = build_rs_structure(lattice_nml, input_nml)
        alat = float(input_nml["lattice"]["alat"])
        return cls.from_alat_cartesian(
            structure.lattice_vectors,
            [site.position for site in structure.sites],
            alat=alat,
            species=[int(site.rs_type_index or 1) for site in structure.sites],
            signs=signs,
            labels=[str(site.rs_label) for site in structure.sites],
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "lattice_angstrom": self.lattice.tolist(),
            "frac": self.frac.tolist(),
            "species": list(self.species),
            "signs": list(self.signs),
            "labels": list(self.labels),
            "alat": self.alat,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "SLCCrystal":
        return cls(
            lattice=np.asarray(data["lattice_angstrom"], dtype=float),
            frac=np.asarray(data["frac"], dtype=float),
            species=tuple(data["species"]),
            signs=tuple(data["signs"]),
            labels=tuple(data.get("labels", ())),
            alat=float(data["alat"]),
        )


# --------------------------------------------------------------------------- operations
@dataclass(frozen=True, eq=False)
class SymOp:
    """One space-group operation with its action on the basis sites.

    ``W x_b + w = x_{perm[b]} + shift[b]`` in fractional coordinates; ``R`` is
    the Cartesian rotation; ``theta`` the time-reversal sign; ``eps`` the global
    sign by which the operation maps the collinear sign pattern (``G_σ``).
    """

    W: np.ndarray
    w: np.ndarray
    R: np.ndarray
    perm: tuple[int, ...]
    shift: np.ndarray
    theta: int = 1
    eps: int = 1

    @property
    def det(self) -> int:
        return int(round(np.linalg.det(self.R)))

    def map_site(self, site: int, translation: Sequence[int]) -> tuple[int, tuple[int, int, int]]:
        moved = self.shift[site] + self.W @ np.asarray(translation, dtype=int)
        return self.perm[site], (int(moved[0]), int(moved[1]), int(moved[2]))

    def map_key(self, key: Key) -> Key:
        """Image of a k-centric key, re-centred so that k stays in the home cell."""

        k = key[0]
        kb, kn = self.map_site(k, (0, 0, 0))
        ib, i_n = self.map_site(key[1], key[2:5])
        jb, j_n = self.map_site(key[5], key[6:9])
        return (
            kb,
            ib, i_n[0] - kn[0], i_n[1] - kn[1], i_n[2] - kn[2],
            jb, j_n[0] - kn[0], j_n[1] - kn[1], j_n[2] - kn[2],
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "W": self.W.astype(int).tolist(),
            "w": [float(value) for value in self.w],
            "R": self.R.tolist(),
            "perm": list(self.perm),
            "theta": self.theta,
            "eps": self.eps,
        }


def swap_key(key: Key) -> Key:
    """The same pair with the orientation reversed (``T_ji = T_ijᵀ``)."""

    return (key[0], *key[5:9], *key[1:5])  # type: ignore[return-value]


def key_positions(crystal: SLCCrystal, key: Key) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cartesian positions (Å) of ``k``, ``i`` and ``j`` of a k-centric key."""

    return (
        crystal.cartesian(key[0]),
        crystal.cartesian(key[1], key[2:5]),
        crystal.cartesian(key[5], key[6:9]),
    )


def _site_permutation(
    crystal: SLCCrystal, W: np.ndarray, w: np.ndarray, tolerance: float
) -> tuple[tuple[int, ...], np.ndarray] | None:
    perm: list[int] = []
    shifts: list[np.ndarray] = []
    for site in range(crystal.n_sites):
        image = W @ crystal.frac[site] + w
        found = None
        for target in range(crystal.n_sites):
            if crystal.species[target] != crystal.species[site]:
                continue
            delta = image - crystal.frac[target]
            rounded = np.round(delta)
            if np.linalg.norm(crystal.columns @ (delta - rounded)) < tolerance:
                found = (target, rounded.astype(int))
                break
        if found is None:
            return None
        perm.append(found[0])
        shifts.append(found[1])
    if sorted(perm) != list(range(crystal.n_sites)):
        return None
    return tuple(perm), np.array(shifts, dtype=int)


def _cartesian_rotation(crystal: SLCCrystal, W: np.ndarray) -> np.ndarray:
    A = crystal.columns
    R = A @ W @ np.linalg.inv(A)
    if not np.allclose(R @ R.T, np.eye(3), atol=1e-6):
        raise ValueError("symmetry operation is not orthogonal in Cartesian coordinates")
    # Clean round-off so that exact zeros/ones survive repeated products.
    R[np.abs(R) < 1e-12] = 0.0
    return R


def _make_ops(
    crystal: SLCCrystal,
    rotations: Iterable[np.ndarray],
    translations: Iterable[np.ndarray],
    thetas: Iterable[int],
    symprec: float,
) -> list[SymOp]:
    tolerance = max(10.0 * symprec, 1e-4)
    ops: list[SymOp] = []
    for W, w, theta in zip(rotations, translations, thetas):
        W = np.asarray(W, dtype=int)
        w = np.asarray(w, dtype=float)
        mapping = _site_permutation(crystal, W, w, tolerance)
        if mapping is None:
            raise ValueError("spglib operation does not map the basis onto itself")
        ops.append(SymOp(W=W, w=w, R=_cartesian_rotation(crystal, W), perm=mapping[0], shift=mapping[1], theta=int(theta)))
    return ops


def _spglib():
    try:
        import spglib
    except ImportError as exc:  # pragma: no cover - optional dependency guard
        raise ImportError("rsutil.slc symmetry needs spglib (pip install 'rslmto-utils[bands]')") from exc
    return spglib


def crystal_operations(crystal: SLCCrystal, *, symprec: float = 1e-5) -> tuple[list[SymOp], dict[str, Any]]:
    """Space group ``G`` of the atomic structure (species only, no moments)."""

    spglib = _spglib()
    dataset = spglib.get_symmetry_dataset((crystal.lattice, crystal.frac, list(crystal.species)), symprec=symprec)
    if dataset is None:
        raise ValueError("spglib could not determine the space group")

    def get(name: str) -> Any:
        return getattr(dataset, name) if hasattr(dataset, name) else dataset[name]

    ops = _make_ops(crystal, get("rotations"), get("translations"), [1] * len(get("rotations")), symprec)
    info = {"international": str(get("international")), "number": int(get("number")), "order": len(ops)}
    return ops, info


def sign_preserving_operations(crystal: SLCCrystal, ops: Sequence[SymOp]) -> list[SymOp]:
    """``G_σ``: operations that map the sign pattern onto ``ε σ`` with one global ``ε``."""

    result: list[SymOp] = []
    signs = crystal.signs
    for op in ops:
        eps_values = {
            signs[op.perm[site]] * signs[site]
            for site in range(crystal.n_sites)
            if signs[site] != 0 or signs[op.perm[site]] != 0
        }
        if eps_values in ({1}, {-1}):
            eps = eps_values.pop()
        elif not eps_values:
            eps = 1
        else:
            continue
        result.append(SymOp(W=op.W, w=op.w, R=op.R, perm=op.perm, shift=op.shift, theta=1, eps=eps))
    return result


def magnetic_operations(
    crystal: SLCCrystal,
    axis: Sequence[float],
    *,
    symprec: float = 1e-5,
    mag_symprec: float = 1e-3,
) -> list[SymOp]:
    """Magnetic space group ``M(ŝ)`` of the collinear reference with moments ``σ_i ŝ``."""

    spglib = _spglib()
    axis = _unit(axis)
    magmoms = np.array([sign * axis for sign in crystal.signs], dtype=float)
    data = spglib.get_magnetic_symmetry(
        (crystal.lattice, crystal.frac, list(crystal.species), magmoms),
        symprec=symprec,
        mag_symprec=mag_symprec,
        is_axial=True,
    )
    if data is None:
        raise ValueError("spglib could not determine the magnetic space group")
    thetas = [-1 if flag else 1 for flag in data["time_reversals"]]
    ops = _make_ops(crystal, data["rotations"], data["translations"], thetas, symprec)
    for op in ops:
        for site in range(crystal.n_sites):
            moved = op.theta * op.det * (op.R @ magmoms[site])
            if not np.allclose(moved, magmoms[op.perm[site]], atol=1e-6):
                raise ValueError("magnetic operation does not preserve the moments; check mag_symprec")
    return ops


# --------------------------------------------------------------------------- tensors
def transform_gamma(gamma: np.ndarray, R: np.ndarray) -> np.ndarray:
    """``Γ'^{α'β'μ'} = R R R Γ`` for arrays of shape ``(..., 3, 3, 3)``."""

    return np.einsum("ia,jb,mc,...abc->...ijm", R, R, R, gamma)


def dm_from_gamma(gamma: np.ndarray) -> np.ndarray:
    """DM-like vector ``𝒟^{γμ} = ½ ε_{αβγ} Γ^{αβμ}`` (paper convention, ``𝒟^z = ½(Γ^{xy}-Γ^{yx})``)."""

    return 0.5 * np.einsum("abg,...abm->...gm", LEVI_CIVITA, gamma)


def transform_dm(dm: np.ndarray, R: np.ndarray) -> np.ndarray:
    """``𝒟'^{γ'μ'} = det(R) R_{γ'γ} R_{μ'μ} 𝒟^{γμ}`` (axial in γ, polar in μ)."""

    det = float(np.linalg.det(R))
    return det * np.einsum("ig,mc,...gc->...im", R, R, dm)


def symmetric_anisotropic_from_gamma(gamma: np.ndarray) -> np.ndarray:
    """Traceless symmetric part ``½(Γ^{αβ}+Γ^{βα}) - δ_{αβ} tr/3`` for each μ."""

    sym = 0.5 * (gamma + np.swapaxes(gamma, -3, -2))
    trace = np.einsum("...aam->...m", sym)
    return sym - np.einsum("ab,...m->...abm", np.eye(3), trace) / 3.0


def transverse_frame(axis: Sequence[float]) -> np.ndarray:
    """Orthonormal basis (3×2) of the plane ``⊥ ŝ``, right-handed with ŝ.

    For Cartesian axes the frame is made of Cartesian unit vectors
    (z → (x, y), x → (y, z), y → (z, x)), so selecting valid ``jtens.out``
    components never mixes in the NaN entries.
    """

    s = _unit(axis)
    for name, vector in CARTESIAN_AXES.items():
        if np.allclose(s, vector, atol=1e-10) or np.allclose(s, -np.asarray(vector), atol=1e-10):
            order = {"z": ("x", "y"), "x": ("y", "z"), "y": ("z", "x")}[name]
            frame = np.array([CARTESIAN_AXES[order[0]], CARTESIAN_AXES[order[1]]]).T
            return frame if s @ np.asarray(vector) > 0 else frame[:, ::-1]
    reference = np.array([0.0, 0.0, 1.0]) if abs(s[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(reference, s)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(s, e1)
    return np.array([e1, e2]).T


def cartesian_axis_name(axis: Sequence[float]) -> str | None:
    s = _unit(axis)
    for name, vector in CARTESIAN_AXES.items():
        if np.allclose(np.abs(s), np.abs(vector), atol=1e-10):
            return name
    return None


def _unit(vector: Sequence[float]) -> np.ndarray:
    array = np.asarray(vector, dtype=float).reshape(3)
    norm = np.linalg.norm(array)
    if norm < 1e-12:
        raise ValueError("zero vector")
    return array / norm


# --------------------------------------------------------------------------- orbits
def site_orbits(n_sites: int, ops: Sequence[SymOp]) -> list[tuple[int, ...]]:
    """Orbits of basis sites (each sorted, representative = smallest index)."""

    seen: set[int] = set()
    orbits: list[tuple[int, ...]] = []
    for site in range(n_sites):
        if site in seen:
            continue
        orbit = tuple(sorted({op.perm[site] for op in ops}))
        seen.update(orbit)
        orbits.append(orbit)
    return orbits


def site_group(ops: Sequence[SymOp], site: int) -> list[SymOp]:
    """Operations that fix ``site`` modulo lattice translations."""

    return [op for op in ops if op.perm[site] == site]


_DIRECTION_CANDIDATES = [
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
    (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1),
]


def minimal_displacements(
    rotations: Sequence[np.ndarray], *, tolerance: float = 1e-8
) -> list[tuple[np.ndarray, bool, int]]:
    """Minimal displacement directions whose images under ``rotations`` span ℝ³.

    Returns ``(direction, neg_u_equivalent, orbit_size)`` triples.  Candidates are
    tried in the order x, y, z, ⟨110⟩, ⟨111⟩.
    """

    chosen: list[tuple[np.ndarray, bool, int]] = []
    span: list[np.ndarray] = []
    rank = 0
    for candidate in _DIRECTION_CANDIDATES:
        direction = _unit(candidate)
        images = [R @ direction for R in rotations]
        trial = np.array(span + images)
        new_rank = np.linalg.matrix_rank(trial, tol=1e-6)
        if new_rank > rank:
            neg = any(np.allclose(image, -direction, atol=1e-8) for image in images)
            distinct: list[np.ndarray] = []
            for image in images:
                if not any(np.allclose(image, other, atol=1e-8) for other in distinct):
                    distinct.append(image)
            chosen.append((direction, neg, len(distinct)))
            span.extend(images)
            rank = new_rank
        if rank == 3:
            return chosen
    raise SymmetryCoverageError("could not find displacement directions spanning R^3")


def _frame_rows(frame: np.ndarray) -> np.ndarray:
    """Rows ``vec(f_p ⊗ f_q)`` (9 coefficients of T_ab) for a 3×2 frame."""

    return np.array([np.outer(frame[:, p], frame[:, q]).ravel() for p in range(2) for q in range(2)])


def spin_coverage_rank(axes: Sequence[Sequence[float]], rotations: Sequence[np.ndarray]) -> int:
    """Rank of the spin components fixed by the planes ``⊥ R ŝ`` (maximum 9)."""

    rows = [_frame_rows(R @ transverse_frame(axis)) for axis in axes for R in rotations]
    if not rows:
        return 0
    return int(np.linalg.matrix_rank(np.vstack(rows), tol=1e-8))


def select_sqa_axes(rotations: Sequence[np.ndarray]) -> list[str]:
    """Greedy minimal subset of {z, x, y} whose ``G_σ`` images fix all 9 spin components."""

    chosen: list[str] = []
    rank = 0
    for name in SQA_CANDIDATE_ORDER:
        trial = chosen + [name]
        new_rank = spin_coverage_rank([CARTESIAN_AXES[item] for item in trial], rotations)
        if new_rank > rank:
            chosen, rank = trial, new_rank
        if rank == 9:
            return chosen
    raise SymmetryCoverageError("x, y and z together do not fix all spin components")


# --------------------------------------------------------------------------- plan
@dataclass(frozen=True)
class DisplacementSpec:
    sqa_id: str
    site: int
    index: int
    direction: tuple[float, float, float]
    neg_u_equivalent: bool
    orbit_size: int

    @property
    def disp_id(self) -> str:
        return f"d{self.index}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "sqa_id": self.sqa_id,
            "site": self.site,
            "index": self.index,
            "disp_id": self.disp_id,
            "direction": list(self.direction),
            "neg_u_equivalent": self.neg_u_equivalent,
            "orbit_size": self.orbit_size,
        }


@dataclass(frozen=True)
class SiteSpec:
    sqa_id: str
    site: int
    orbit: tuple[int, ...]
    site_group_order: int
    displacements: tuple[DisplacementSpec, ...]

    @property
    def site_id(self) -> str:
        return f"k{self.site}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "sqa_id": self.sqa_id,
            "site": self.site,
            "site_id": self.site_id,
            "orbit": list(self.orbit),
            "site_group_order": self.site_group_order,
            "displacements": [item.to_dict() for item in self.displacements],
        }


@dataclass(frozen=True)
class SQASpec:
    sqa_id: str
    axis: tuple[float, float, float]
    inner_group: str
    inner_group_order: int
    coset_ops: tuple[Mapping[str, Any], ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "sqa_id": self.sqa_id,
            "axis": list(self.axis),
            "inner_group": self.inner_group,
            "inner_group_order": self.inner_group_order,
            "coset_ops": [dict(item) for item in self.coset_ops],
        }


@dataclass(frozen=True, eq=False)
class SymmetryPlan:
    """Irreducible computations and the operations needed to unfold them."""

    crystal: SLCCrystal
    soc: bool
    space_group: Mapping[str, Any]
    axes: tuple[SQASpec, ...]
    sites: tuple[SiteSpec, ...]
    crystal_ops: tuple[SymOp, ...]
    sign_ops: tuple[SymOp, ...]
    inner_ops: Mapping[str, tuple[SymOp, ...]]
    symprec: float = 1e-5
    mag_symprec: float = 1e-3
    notes: tuple[str, ...] = field(default_factory=tuple)

    def axis(self, sqa_id: str) -> SQASpec:
        for item in self.axes:
            if item.sqa_id == sqa_id:
                return item
        raise KeyError(sqa_id)

    def site_specs(self, sqa_id: str) -> tuple[SiteSpec, ...]:
        return tuple(item for item in self.sites if item.sqa_id == sqa_id)

    def displacement_specs(self) -> tuple[DisplacementSpec, ...]:
        return tuple(spec for site in self.sites for spec in site.displacements)

    def counts(self) -> dict[str, int]:
        return {
            "sqa_axes": len(self.axes),
            "irreducible_sites": len(self.sites),
            "displacements": len(self.displacement_specs()),
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": SLC_SYMMETRY_SCHEMA,
            "soc": self.soc,
            "symprec": self.symprec,
            "mag_symprec": self.mag_symprec,
            "crystal": self.crystal.to_dict(),
            "space_group": dict(self.space_group),
            "sign_preserving_order": len(self.sign_ops),
            "axes": [item.to_dict() for item in self.axes],
            "sites": [item.to_dict() for item in self.sites],
            "counts": self.counts(),
            "crystal_ops": [op.to_dict() for op in self.crystal_ops],
            "sign_ops": [op.to_dict() for op in self.sign_ops],
            "inner_ops": {key: [op.to_dict() for op in ops] for key, ops in self.inner_ops.items()},
            "notes": list(self.notes),
        }


def _coset_ops(axis: np.ndarray, ops: Sequence[SymOp]) -> tuple[dict[str, Any], ...]:
    """One operation per distinct image axis (up to sign) of ``ŝ`` under ``G_σ``."""

    images: list[np.ndarray] = []
    result: list[dict[str, Any]] = []
    for index, op in enumerate(ops):
        image = op.R @ axis
        if any(np.allclose(image, other, atol=1e-8) or np.allclose(image, -other, atol=1e-8) for other in images):
            continue
        images.append(image)
        if np.allclose(image, axis, atol=1e-8) or np.allclose(image, -axis, atol=1e-8):
            continue
        result.append({"op_index": index, "image_axis": [float(value) for value in image], "image_name": cartesian_axis_name(image)})
    return tuple(result)


def build_symmetry_plan(
    crystal: SLCCrystal,
    *,
    soc: bool,
    symprec: float = 1e-5,
    mag_symprec: float = 1e-3,
    sqa_axes: Sequence[Sequence[float]] | None = None,
) -> SymmetryPlan:
    """Outer layer (SQAs from ``G_σ``) and inner layer (sites/displacements from ``M(ŝ)``)."""

    crystal_ops, info = crystal_operations(crystal, symprec=symprec)
    sign_ops = sign_preserving_operations(crystal, crystal_ops)
    notes: list[str] = []
    if len(sign_ops) < len(crystal_ops):
        notes.append(
            f"{len(crystal_ops) - len(sign_ops)} crystallographic operations do not preserve the collinear "
            "sign pattern and are not used"
        )
    rotations = [op.R for op in sign_ops]
    if not soc:
        axes_vectors = [np.array(CARTESIAN_AXES["z"])] if sqa_axes is None else [_unit(sqa_axes[0])]
        if sqa_axes is not None and len(sqa_axes) > 1:
            raise ValueError("without spin-orbit coupling only one spin axis is used")
    elif sqa_axes is None:
        axes_vectors = [np.array(CARTESIAN_AXES[name]) for name in select_sqa_axes(rotations)]
    else:
        axes_vectors = [_unit(axis) for axis in sqa_axes]
        if any(cartesian_axis_name(axis) is None for axis in axes_vectors):
            raise ValueError("with spin-orbit coupling the spin axes must be Cartesian (jtens.out masks other axes)")
        rank = spin_coverage_rank(axes_vectors, rotations)
        if rank < 9:
            raise SymmetryCoverageError(
                f"the requested spin axes fix only {rank} of 9 spin components under G_sigma; add axes"
            )

    axes: list[SQASpec] = []
    sites: list[SiteSpec] = []
    inner_ops: dict[str, tuple[SymOp, ...]] = {}
    used_ids: set[str] = set()
    for position, axis in enumerate(axes_vectors):
        sqa_id = cartesian_axis_name(axis) or f"s{position}"
        if sqa_id in used_ids:
            raise ValueError(f"duplicate spin axis {sqa_id}")
        used_ids.add(sqa_id)
        if soc:
            group = magnetic_operations(crystal, axis, symprec=symprec, mag_symprec=mag_symprec)
            group_name = "magnetic"
            sign_rotations = [op.R for op in sign_ops]
            for op in group:
                if not any(np.allclose(op.R, R, atol=1e-8) for R in sign_rotations):
                    raise ValueError("magnetic operation is not in the sign-preserving crystallographic group")
        else:
            group = list(sign_ops)
            group_name = "sign_preserving_crystal"
        inner_ops[sqa_id] = tuple(group)
        axes.append(
            SQASpec(
                sqa_id=sqa_id,
                axis=tuple(float(value) for value in axis),
                inner_group=group_name,
                inner_group_order=len(group),
                coset_ops=_coset_ops(axis, sign_ops),
            )
        )
        for orbit in site_orbits(crystal.n_sites, group):
            representative = orbit[0]
            stabilizer = site_group(group, representative)
            displacements = minimal_displacements([op.R for op in stabilizer])
            specs = tuple(
                DisplacementSpec(
                    sqa_id=sqa_id,
                    site=representative,
                    index=index,
                    direction=tuple(float(value) for value in direction),
                    neg_u_equivalent=bool(neg),
                    orbit_size=size,
                )
                for index, (direction, neg, size) in enumerate(displacements)
            )
            sites.append(
                SiteSpec(
                    sqa_id=sqa_id,
                    site=representative,
                    orbit=orbit,
                    site_group_order=len(stabilizer),
                    displacements=specs,
                )
            )
    return SymmetryPlan(
        crystal=crystal,
        soc=soc,
        space_group=info,
        axes=tuple(axes),
        sites=tuple(sites),
        crystal_ops=tuple(crystal_ops),
        sign_ops=tuple(sign_ops),
        inner_ops=inner_ops,
        symprec=symprec,
        mag_symprec=mag_symprec,
        notes=tuple(notes),
    )


# --------------------------------------------------------------------------- keys
def sites_within(
    crystal: SLCCrystal, center: np.ndarray, radius: float, *, tolerance: float = 1e-6
) -> list[tuple[int, tuple[int, int, int], np.ndarray]]:
    """All lattice sites within ``radius`` (Å) of ``center`` (Å), sorted by distance."""

    inverse = np.linalg.inv(crystal.columns)
    # Interplanar spacings bound the translation range.
    spacing = 1.0 / np.linalg.norm(inverse, axis=1)
    bound = (np.ceil((radius + np.linalg.norm(crystal.columns, axis=0).max()) / spacing) + 1).astype(int)
    result = []
    for n in itertools.product(*(range(-b, b + 1) for b in bound)):
        for site in range(crystal.n_sites):
            position = crystal.cartesian(site, n)
            distance = float(np.linalg.norm(position - center))
            if distance <= radius + tolerance:
                result.append((site, (int(n[0]), int(n[1]), int(n[2])), position))
    result.sort(key=lambda item: (round(float(np.linalg.norm(item[2] - center)), 8), item[0], item[1]))
    return result


def triple_keys(
    crystal: SLCCrystal,
    k_sites: Iterable[int],
    *,
    pair_cutoff: float,
    site_cutoff: float,
    include_onsite: bool = False,
    both_orientations: bool = True,
    tolerance: float = 1e-6,
) -> list[Key]:
    """k-centric keys for pairs ``(i, j)`` near each displaced site ``k``.

    Cutoffs are in Å: ``|r_ij| ≤ pair_cutoff`` and ``|r_i − r_k|, |r_j − r_k| ≤
    site_cutoff``.  With ``both_orientations=False`` one orientation per
    unordered pair is returned (the generator's pair list), ordered by
    ``(|r_ij|, max(|r_ik|, |r_jk|))`` and then by site.
    """

    keys: list[Key] = []
    for k in k_sites:
        center = crystal.cartesian(k)
        neighbours = sites_within(crystal, center, site_cutoff, tolerance=tolerance)
        entries = []
        for a, (ib, i_n, ri) in enumerate(neighbours):
            for b, (jb, j_n, rj) in enumerate(neighbours):
                if a == b and not include_onsite:
                    continue
                if not both_orientations and b < a:
                    continue
                distance = float(np.linalg.norm(rj - ri))
                if distance > pair_cutoff + tolerance:
                    continue
                reach = max(float(np.linalg.norm(ri - center)), float(np.linalg.norm(rj - center)))
                entries.append(((round(distance, 8), round(reach, 8), a, b), (k, ib, *i_n, jb, *j_n)))
        entries.sort(key=lambda item: item[0])
        keys.extend(key for _, key in entries)  # type: ignore[misc]
    return keys


def target_keys(
    crystal: SLCCrystal,
    *,
    pair_cutoff: float,
    site_cutoff: float,
    include_onsite: bool = False,
) -> list[Key]:
    """All keys (both orientations, every basis site as k) of the unfolded tensor."""

    return triple_keys(
        crystal,
        range(crystal.n_sites),
        pair_cutoff=pair_cutoff,
        site_cutoff=site_cutoff,
        include_onsite=include_onsite,
    )


# --------------------------------------------------------------------------- unfolding
@dataclass(frozen=True, eq=False)
class MeasuredDerivative:
    """Directional derivative ``∂T/∂u · ê`` of one pair (mRy/Å).

    ``block`` is the 3×3 tensor derivative with NaN where the spin axis leaves
    it undefined (``jtens.out`` mask); ``scalar`` is ``∂J/∂u · ê``.
    """

    sqa_id: str
    key: Key
    direction: np.ndarray
    block: np.ndarray | None = None
    scalar: float | None = None


def _transverse_block(block: np.ndarray, frame: np.ndarray) -> np.ndarray:
    """``Eᵀ T E`` using only the valid (non-NaN) components for Cartesian frames."""

    indices = [int(np.argmax(np.abs(frame[:, p]))) for p in range(2)]
    if all(abs(abs(frame[indices[p], p]) - 1.0) < 1e-12 for p in range(2)):
        signs = [float(np.sign(frame[indices[p], p])) for p in range(2)]
        result = np.array(
            [[signs[p] * signs[q] * block[indices[p], indices[q]] for q in range(2)] for p in range(2)]
        )
    else:
        result = frame.T @ block @ frame
    if not np.all(np.isfinite(result)):
        raise ValueError("measured block has no valid transverse components for this spin axis")
    return result


def unfold_inner(
    plan: SymmetryPlan,
    measured: Sequence[MeasuredDerivative],
    keys: Sequence[Key],
) -> dict[str, dict[Key, np.ndarray]]:
    """Inner layer: per spin axis, unfold to every key with ``M(ŝ)``.

    With SOC the result per key is the transverse block ``X[p, q, μ]`` (2×2×3) in
    the frame :func:`transverse_frame` of the axis; without SOC it is the
    gradient ``∂J/∂u^μ`` (3,).
    """

    wanted = set(keys)
    results: dict[str, dict[Key, np.ndarray]] = {}
    for axis in plan.axes:
        frame = transverse_frame(axis.axis)
        ops = plan.inner_ops[axis.sqa_id]
        rows: dict[Key, list[np.ndarray]] = {}
        rhs: dict[Key, list[np.ndarray]] = {}
        items = [item for item in measured if item.sqa_id == axis.sqa_id]
        for item in items:
            direction = np.asarray(item.direction, dtype=float)
            if plan.soc:
                if item.block is None:
                    raise ValueError("SOC unfolding needs tensor blocks")
                data = _transverse_block(np.asarray(item.block, dtype=float), frame)
                variants = ((item.key, data), (swap_key(item.key), data.T))
            else:
                if item.scalar is None:
                    raise ValueError("unfolding without SOC needs the scalar J derivative")
                variants = ((item.key, np.array([item.scalar])), (swap_key(item.key), np.array([item.scalar])))
            for key, data in variants:
                for op in ops:
                    target = op.map_key(key)
                    if target not in wanted:
                        continue
                    v = op.R @ direction
                    if plan.soc:
                        Q = frame.T @ op.R @ frame
                        if not np.allclose(op.R @ frame, frame @ Q, atol=1e-8):
                            raise ValueError("inner operation does not preserve the spin axis")
                        value = (Q @ data @ Q.T).ravel()
                    else:
                        value = data
                    rows.setdefault(target, []).append(v)
                    rhs.setdefault(target, []).append(value)
        solved: dict[Key, np.ndarray] = {}
        for target, design in rows.items():
            A = np.array(design)
            if np.linalg.matrix_rank(A, tol=1e-8) < 3:
                continue
            solution, *_ = np.linalg.lstsq(A, np.array(rhs[target]), rcond=None)
            if plan.soc:
                solved[target] = solution.T.reshape(2, 2, 3)
            else:
                solved[target] = solution.reshape(3)
        results[axis.sqa_id] = solved
    return results


def unfold_outer(
    plan: SymmetryPlan,
    inner: Mapping[str, Mapping[Key, np.ndarray]],
    keys: Sequence[Key],
) -> tuple[dict[Key, np.ndarray], dict[Key, float]]:
    """Outer layer: combine the spin axes with ``G_σ`` into full ``Γ[α, β, μ]``.

    Returns the unfolded tensors and, per key, the least-squares residual (a
    measure of the disagreement between spin axes, cf. design Q9).
    """

    wanted = set(keys)
    gamma: dict[Key, np.ndarray] = {}
    residuals: dict[Key, float] = {}
    if not plan.soc:
        only = inner[plan.axes[0].sqa_id]
        for key in keys:
            if key not in only:
                raise SymmetryCoverageError(f"no data reaches key {key}")
            gamma[key] = np.einsum("ab,m->abm", np.eye(3), only[key])
            residuals[key] = 0.0
        return gamma, residuals
    rows: dict[Key, list[np.ndarray]] = {}
    rhs: dict[Key, list[np.ndarray]] = {}
    for axis in plan.axes:
        frame = transverse_frame(axis.axis)
        for key, block in inner[axis.sqa_id].items():
            for op in plan.sign_ops:
                target = op.map_key(key)
                if target not in wanted:
                    continue
                coefficients = _frame_rows(op.R @ frame)
                # rotate the displacement index: Z[pq, μ'] = Σ_μ R_{μ'μ} X[pq, μ]
                rotated = block.reshape(4, 3) @ op.R.T
                rows.setdefault(target, []).append(coefficients)
                rhs.setdefault(target, []).append(rotated)
    for key in keys:
        if key not in rows:
            raise SymmetryCoverageError(f"no data reaches key {key}")
        A = np.vstack(rows[key])
        B = np.vstack(rhs[key])
        if np.linalg.matrix_rank(A, tol=1e-8) < 9:
            raise SymmetryCoverageError(f"spin components of key {key} are not all determined")
        solution, *_ = np.linalg.lstsq(A, B, rcond=None)
        gamma[key] = solution.reshape(3, 3, 3)
        residuals[key] = float(np.max(np.abs(A @ solution - B))) if len(A) else 0.0
    return gamma, residuals


def unfold(
    plan: SymmetryPlan,
    measured: Sequence[MeasuredDerivative],
    keys: Sequence[Key],
) -> tuple[dict[Key, np.ndarray], dict[str, Any]]:
    """Unfold irreducible directional derivatives to ``Γ[α, β, μ]`` on ``keys``."""

    inner = unfold_inner(plan, measured, keys)
    for axis in plan.axes:
        missing = [key for key in keys if key not in inner[axis.sqa_id]]
        if missing:
            raise SymmetryCoverageError(
                f"spin axis {axis.sqa_id}: {len(missing)} keys are not reached by the measured "
                f"displacements (first: {missing[0]})"
            )
    gamma, residuals = unfold_outer(plan, inner, keys)
    diagnostics = {
        "keys": len(keys),
        "measured": len(measured),
        "max_axis_residual": max(residuals.values()) if residuals else 0.0,
    }
    return gamma, diagnostics


def symmetrize(
    gamma: Mapping[Key, np.ndarray], ops: Sequence[SymOp], *, include_swap: bool = True
) -> dict[Key, np.ndarray]:
    """Reynolds projection onto tensors invariant under ``ops`` (and pair swap).

    The key set must be closed under the operations.
    """

    accumulated = {key: np.zeros((3, 3, 3)) for key in gamma}
    for key, value in gamma.items():
        value = np.asarray(value, dtype=float)
        for op in ops:
            target = op.map_key(key)
            if target not in accumulated:
                raise ValueError(f"key set is not closed under the operations: {target}")
            accumulated[target] += transform_gamma(value, op.R)
    result = {key: value / len(ops) for key, value in accumulated.items()}
    if include_swap:
        swapped: dict[Key, np.ndarray] = {}
        for key, value in result.items():
            partner = swap_key(key)
            if partner not in result:
                raise ValueError(f"key set is not closed under pair swap: {partner}")
            swapped[key] = 0.5 * (value + np.swapaxes(result[partner], 0, 1))
        result = swapped
    return result


def raw_symmetry_residuals(
    plan: SymmetryPlan, measured: Sequence[MeasuredDerivative]
) -> list[dict[str, Any]]:
    """Symmetry violation of each raw measurement under its own stabilizer.

    For ``g ∈ M(ŝ)`` with ``g(K) = K`` (or ``g(K) = swap(K)``) and ``R ê = ±ê`` the
    measurement must map onto itself.  Returns, per item, the maximum deviation
    of the full transverse block and of its antisymmetric (DM-like) part from the
    stabilizer average; non-zero values flag numerical noise or Moriya-forbidden
    components.
    """

    report = []
    for item in measured:
        ops = plan.inner_ops[item.sqa_id]
        direction = np.asarray(item.direction, dtype=float)
        if plan.soc:
            frame = transverse_frame(plan.axis(item.sqa_id).axis)
            data = _transverse_block(np.asarray(item.block, dtype=float), frame)
        else:
            data = np.array([[float(item.scalar)]])
        images = []
        for op in ops:
            image_dir = op.R @ direction
            if np.allclose(image_dir, direction, atol=1e-8):
                sign = 1.0
            elif np.allclose(image_dir, -direction, atol=1e-8):
                sign = -1.0
            else:
                continue
            target = op.map_key(item.key)
            if plan.soc:
                Q = frame.T @ op.R @ frame
                mapped = sign * (Q @ data @ Q.T)
            else:
                mapped = sign * data
            if target == item.key:
                images.append(mapped)
            elif target == swap_key(item.key):
                images.append(mapped.T)
        average = np.mean(images, axis=0) if images else data
        deviation = data - average
        antisym = 0.5 * (deviation - deviation.T)
        report.append(
            {
                "sqa_id": item.sqa_id,
                "key": list(item.key),
                "direction": direction.tolist(),
                "stabilizer_size": len(images),
                "max_deviation": float(np.max(np.abs(deviation))),
                "max_dm_deviation": float(np.max(np.abs(antisym))),
                "dm_value": float(0.5 * (data[0, 1] - data[1, 0])) if plan.soc else 0.0,
            }
        )
    return report


__all__ = [
    "CARTESIAN_AXES",
    "DisplacementSpec",
    "Key",
    "LEVI_CIVITA",
    "MeasuredDerivative",
    "SLCCrystal",
    "SLC_SYMMETRY_SCHEMA",
    "SQASpec",
    "SiteSpec",
    "SymOp",
    "SymmetryCoverageError",
    "SymmetryPlan",
    "build_symmetry_plan",
    "cartesian_axis_name",
    "crystal_operations",
    "dm_from_gamma",
    "key_positions",
    "magnetic_operations",
    "minimal_displacements",
    "raw_symmetry_residuals",
    "select_sqa_axes",
    "sign_preserving_operations",
    "site_group",
    "site_orbits",
    "sites_within",
    "spin_coverage_rank",
    "swap_key",
    "symmetric_anisotropic_from_gamma",
    "symmetrize",
    "target_keys",
    "transform_dm",
    "transform_gamma",
    "transverse_frame",
    "triple_keys",
    "unfold",
    "unfold_inner",
    "unfold_outer",
]
