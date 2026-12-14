"""Lattice Fourier transforms J(q), D(q) and alpha(q) along a high-symmetry path.

For sublattices (basis sites) s and t of the cell in ``lattice.nml``

    J_st(q) = sum_j J_{s,j in t} exp(i q . (r_j - r_s))

and likewise for the pair damping alpha_ij (onsite term included, so
alpha(q = 0) is the total site damping).  The plotted branches are the
eigenvalues of the sublattice matrix; for one site per cell this is J(q)
itself.  J_st(q) is Hermitian.  alldampings.out normalizes alpha_ij by the
origin moment, so alpha_st(q) is Hermitian only after multiplying by m_s; its
eigenvalues are still real and are taken from the raw matrix.

The DMI vectors are antisymmetric, D_ji = -D_ij, so each component of
D_st(q) is anti-Hermitian and -i D^a_st(q) is Hermitian; its eigenvalues are
plotted.  For one site per cell this is D^a(q) = sum_R D^a_R sin(q . R): real,
odd in q and zero at Gamma.  With inversion symmetry the pair vectors cancel
and D(q) vanishes.

These are lattice transforms only, not a magnon spectrum: no moment lengths
or spin-wave normalization enter.

Printed pairs are completed to full shells with the origin site's point group
(as in ``viz exchange-map``), and equivalent sites without their own
``Atom_<N>`` folder take the couplings of a computed site through a
space-group operation.  With J in mRy and ``H = -sum_{i!=j} J_ij e_i.e_j``,
the largest eigenvalue at Gamma gives the mean-field ``T_c = 2/3 J(0) / k_B``.
If J(q) peaks away from Gamma, the reference magnetic state is not the
mean-field ground state along the path, which the plot reports.
"""

from __future__ import annotations

import argparse
import warnings
from dataclasses import dataclass, field
from itertools import pairwise
from pathlib import Path

import numpy as np

from ._common import (
    BASELINE,
    GRID,
    INK,
    INK_SECONDARY,
    RunInputs,
    categorical,
    origin_dirs,
    output_location,
    require_matplotlib,
    save_figure,
    style_axes,
    zero_line,
)
from .exchange_tables import (
    DAMPING_COMPONENTS,
    MRY_TO_KELVIN,
    PairRow,
    load_damping_pairs,
    load_exchange_pairs,
    warn,
)

MRY_TO_MEV = 13.605693122994
OBSERVABLES = ("jij", "dmi", "alpha")
DMI_COMPONENTS = ("x", "y", "z")
PEAK_TOLERANCE = 0.02  # of max |J(q)| on the path
NEGLIGIBLE_DMI = 1e-4  # of the largest |J_ij|
_FRAC_TOL = 1e-3
_TENSOR_INDEX = {name: divmod(column - 2, 3) for name, column in DAMPING_COMPONENTS.items()
                 if name != "transverse"}


def add_plot_exchange_q_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folder", nargs="?", default=".",
                        help="result folder with Atom_<N> origins and lattice.nml/input.nml (default: .)")
    parser.add_argument("--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
                        help="transforms to plot when their tables exist (default: jij dmi alpha)")
    parser.add_argument("--dmi-component", nargs="+", choices=DMI_COMPONENTS, default=list(DMI_COMPONENTS),
                        help="DMI components to plot (default: x y z)")
    parser.add_argument("--alpha-component", choices=tuple(DAMPING_COMPONENTS), default="transverse",
                        help="alldampings.out component to transform (default: transverse)")
    parser.add_argument("--path", nargs="+", default=None, metavar="POINT",
                        help="high-symmetry points to visit, e.g. GAMMA X M GAMMA R; '|' starts a "
                             "new segment (default: the seekpath path of the cell)")
    parser.add_argument("--npoints", type=int, default=300,
                        help="q points along the whole path (default: 300)")
    parser.add_argument("--energy-unit", choices=("mRy", "meV"), default="mRy",
                        help="unit of J(q) and D(q) (default: mRy)")
    parser.add_argument("--no-unfold", action="store_true",
                        help="transform only the printed pairs instead of completing each shell by site symmetry")
    parser.add_argument("--magnetic-axis", nargs=3, type=float, default=None, metavar=("X", "Y", "Z"),
                        help="magnetization axis kept fixed when unfolding (default: manifest value or z)")
    parser.add_argument("--save-data", action="store_true",
                        help="also write the q path and branches to exchange_q.dat")
    parser.add_argument("--output-prefix", default=None, help="optional output filename prefix")
    parser.add_argument("--dpi", type=int, default=300)


# --------------------------------------------------------------------------
# Sublattice couplings
# --------------------------------------------------------------------------

@dataclass
class SiteCouplings:
    """Complete coupling stars of the sublattices of one cell.

    ``terms[s]`` lists ``(t, displacement, value)`` with the Cartesian
    displacement ``r_j - r_s`` in alat; ``value`` is a float, a DMI vector or
    a 3x3 damping tensor.
    """

    sites: list[int]
    labels: list[str]
    lattice: np.ndarray  # rows a1, a2, a3 in alat
    terms: dict[int, list[tuple[int, np.ndarray, object]]]
    component: str | None = None
    quantity: str = "J"
    origin_sites: dict[str, int] = field(default_factory=dict)  # origin folder -> basis site
    onsite: bool = False  # an onsite (zero-distance) term is present
    notes: list[str] = field(default_factory=list)


def _fractional_basis(inputs: RunInputs) -> np.ndarray:
    return inputs.basis @ np.linalg.inv(inputs.lattice)


def _locate(inputs: RunInputs, site: int, displacement: np.ndarray) -> int | None:
    """Basis site of the atom at ``r_site + displacement``, or None."""

    inverse = np.linalg.inv(inputs.lattice)
    position = (inputs.basis[site] + displacement) @ inverse
    offsets = position[None, :] - _fractional_basis(inputs)
    distance = np.max(np.abs(offsets - np.round(offsets)), axis=1)
    best = int(np.argmin(distance))
    return best if distance[best] <= _FRAC_TOL else None


def _site_type(inputs: RunInputs, site: int) -> int:
    return inputs.site_types[site] if inputs.site_types else 1


def _transform(value, rotation: np.ndarray):
    if isinstance(value, np.ndarray) and value.ndim == 1:
        return np.linalg.det(rotation) * rotation @ value  # axial vector (DMI)
    if isinstance(value, np.ndarray):
        return rotation @ value @ rotation.T  # det(R)^2 = 1 for axial indices
    return value


def _row_value(row: PairRow, quantity: str, component: str | None):
    if quantity == "J":
        return row.J
    if quantity == "D":
        return None if row.D is None else np.asarray(row.D, dtype=float)
    if component and component != "transverse":
        tensor = row.extra.get("tensor")
        return None if tensor is None else np.asarray(tensor, dtype=float)
    return row.alpha


def _assign_origin_sites(groups: dict, inputs: RunInputs, hints: dict[str, int] | None) -> dict:
    """Basis site of each origin group: hint, manifest site, else next site of its type."""

    assigned: dict = {}
    taken: set[int] = set()
    for key in groups:
        if hints and key[0] in hints and hints[key[0]] not in taken:
            assigned[key] = hints[key[0]]
            taken.add(hints[key[0]])
    for key, group in groups.items():
        if key in assigned:
            continue
        known = next((row.site_i for row in group
                      if row.site_i is not None and 0 <= row.site_i < len(inputs.basis)), None)
        if known is not None and known not in taken:
            assigned[key] = known
            taken.add(known)
    for key, group in groups.items():
        if key in assigned:
            continue
        type_i = group[0].type_i
        candidates = [site for site in range(len(inputs.basis))
                      if (not inputs.site_types or _site_type(inputs, site) == type_i or type_i == 0)
                      and site not in taken]
        if type_i == 0 and len(inputs.basis) > 1:
            candidates = []  # damping rows without manifest or onsite site evidence
        if candidates:
            assigned[key] = candidates[0]
            taken.add(candidates[0])
    return assigned


def _unfold_star(inputs: RunInputs, site: int, star: list, magnetic_axis) -> list:
    from .plot_exchange_map import site_operations

    operations = site_operations(inputs, site, magnetic_axis or (0.0, 0.0, 1.0))
    seen = {tuple(np.round(d, 4)) for _, d, _ in star}
    result = list(star)
    for target, displacement, value in star:
        for rotation in operations:
            image = rotation @ displacement
            key = tuple(np.round(image, 4))
            if key in seen:
                continue
            image_target = _locate(inputs, site, image)
            if image_target is None or _site_type(inputs, image_target) != _site_type(inputs, target):
                continue
            seen.add(key)
            result.append((image_target, image, _transform(value, rotation)))
    return result


def _space_group(inputs: RunInputs) -> list[tuple[np.ndarray, np.ndarray]]:
    from rsutil.exchange.reference import build_structure_and_analyzer, read_namelists

    input_nml, lattice_nml = read_namelists(inputs.directory / "input.nml", inputs.directory / "lattice.nml")
    _, analyzer = build_structure_and_analyzer(lattice_nml, input_nml)
    return [(np.asarray(op.rotation_matrix, dtype=float), np.asarray(op.translation_vector, dtype=float))
            for op in analyzer.get_symmetry_operations(cartesian=False)]


def _map_star(inputs: RunInputs, source: int, destination: int, star: list,
              operations: list, magnetic_axis) -> list | None:
    """Carry a computed site's star onto an equivalent site, or None."""

    frac = _fractional_basis(inputs)
    lattice_t = inputs.lattice.T
    axis = np.asarray(magnetic_axis or (0.0, 0.0, 1.0), dtype=float)
    axis = axis / np.linalg.norm(axis)
    candidates = []
    for rotation_frac, translation in operations:
        image = rotation_frac @ frac[source] + translation - frac[destination]
        if np.max(np.abs(image - np.round(image))) > _FRAC_TOL:
            continue
        rotation = lattice_t @ rotation_frac @ np.linalg.inv(lattice_t)
        axial = np.linalg.det(rotation) * rotation @ axis
        keeps_axis = min(np.linalg.norm(axial - axis), np.linalg.norm(axial + axis)) < 1e-6
        candidates.append((not keeps_axis, rotation))
    candidates.sort(key=lambda item: item[0])
    for _, rotation in candidates + [(False, np.eye(3))]:
        mapped = []
        for target, displacement, value in star:
            image = rotation @ displacement
            image_target = _locate(inputs, destination, image)
            if image_target is None or _site_type(inputs, image_target) != _site_type(inputs, target):
                break
            mapped.append((image_target, image, _transform(value, rotation)))
        else:
            return mapped
    return None


def site_couplings(rows: list[PairRow], inputs: RunInputs, quantity: str, *,
                   component: str | None = None, unfold_shells: bool = True,
                   magnetic_axis=None, origin_sites: dict[str, int] | None = None) -> SiteCouplings:
    """Build complete per-sublattice coupling stars from loaded pair rows.

    ``quantity`` is ``"J"`` (intersite exchange), ``"D"`` (DMI vectors,
    rotated as axial vectors ``det(R) R D``) or ``"alpha"`` (pair damping
    including the onsite term).  ``component`` selects a damping tensor
    component; tensor components are rotated as ``R alpha R^T`` when shells are
    completed.  ``origin_sites`` (origin folder -> basis site, for example
    ``SiteCouplings.origin_sites`` of the J couplings) places origins whose
    rows do not say which site they belong to, as in damping tables without
    a manifest.
    """

    if inputs.lattice is None or inputs.basis is None:
        raise ValueError(f"lattice.nml with a and crd is required for J(q) (looked in {inputs.directory})")
    groups: dict = {}
    for row in rows:
        if _row_value(row, quantity, component) is None:
            continue
        if quantity != "alpha" and row.onsite:
            continue
        key = (row.origin, row.type_i if quantity != "alpha" else 0)
        groups.setdefault(key, []).append(row)
    if not groups:
        raise ValueError(f"no {quantity} rows to transform")
    placed = _assign_origin_sites(groups, inputs, origin_sites)
    notes: list[str] = []
    terms: dict[int, list] = {}
    unplaced = 0
    for key, group in groups.items():
        site = placed.get(key)
        if site is None:
            notes.append(f"origin {key[0]} could not be placed on a basis site; skipped")
            continue
        if site in terms:
            notes.append(f"origin {key[0]} duplicates site {site + 1}; skipped")
            continue
        star = []
        for row in group:
            target = _locate(inputs, site, row.displacement)
            if target is None:
                unplaced += 1
                continue
            star.append((target, np.asarray(row.displacement, dtype=float), _row_value(row, quantity, component)))
        if unfold_shells:
            try:
                star = _unfold_star(inputs, site, star, magnetic_axis)
            except Exception as exc:  # symmetry is a convenience; never block the plot
                notes.append(f"could not complete shells for {key[0]} ({exc}); using printed pairs")
        terms[site] = star
    if unplaced:
        notes.append(f"{unplaced} printed pairs do not land on a lattice site of lattice.nml; ignored")
    if not terms:
        raise ValueError("no origin could be placed on the lattice of lattice.nml")

    computed = sorted(terms)
    missing = [site for site in range(len(inputs.basis))
               if site not in terms and any(_site_type(inputs, site) == _site_type(inputs, c) for c in computed)]
    if missing:
        try:
            operations = _space_group(inputs)
        except Exception as exc:
            operations = []
            notes.append(f"space group unavailable ({exc}); equivalent sites use translated couplings")
        for site in missing:
            sources = [c for c in computed if _site_type(inputs, c) == _site_type(inputs, site)]
            mapped = None
            for source in sources:
                mapped = _map_star(inputs, source, site, terms[source], operations, magnetic_axis)
                if mapped is not None:
                    break
            if mapped is None:
                notes.append(f"site {site + 1} has no computed equivalent; left out")
                continue
            terms[site] = mapped

    sites = sorted(terms)
    dropped = sum(1 for s in sites for target, _, _ in terms[s] if target not in terms)
    if dropped:
        notes.append(f"{dropped} couplings to sites without exchange data (non-magnetic or not computed) left out")
    labels = [inputs.site_label(site) for site in sites]
    onsite = any(float(np.linalg.norm(d)) < 1e-8 for star in terms.values() for _, d, _ in star)
    return SiteCouplings(sites=sites, labels=labels, lattice=np.asarray(inputs.lattice, dtype=float),
                         terms=terms, component=component, quantity=quantity, onsite=onsite,
                         origin_sites={key[0]: site for key, site in placed.items() if site in terms},
                         notes=notes)


def _raw_matrix(couplings: SiteCouplings, q_fractional: np.ndarray, component: str | None = None) -> np.ndarray:
    q_fractional = np.atleast_2d(np.asarray(q_fractional, dtype=float))
    index = {site: position for position, site in enumerate(couplings.sites)}
    size = len(couplings.sites)
    inverse = np.linalg.inv(couplings.lattice)
    matrix = np.zeros((len(q_fractional), size, size), dtype=complex)
    for site, star in couplings.terms.items():
        kept = [(index[target], displacement, value) for target, displacement, value in star if target in index]
        if not kept:
            continue
        targets = np.array([item[0] for item in kept])
        steps = np.array([item[1] for item in kept]) @ inverse  # fractional displacements
        values = np.array([_scalar(item[2], component or couplings.component) for item in kept])
        contribution = values[:, None] * np.exp(2j * np.pi * (steps @ q_fractional.T))  # (terms, nq)
        for target in np.unique(targets):
            matrix[:, index[site], target] += contribution[targets == target].sum(axis=0)
    return matrix


def _scalar(value, component: str | None) -> float:
    if isinstance(value, np.ndarray) and value.ndim == 1:
        return float(value[DMI_COMPONENTS.index(component)])
    if isinstance(value, np.ndarray):
        row, column = _TENSOR_INDEX[component]
        return float(value[row, column])
    return float(value)


def lattice_fourier(couplings: SiteCouplings, q_fractional: np.ndarray, *, hermitian: bool = True,
                    component: str | None = None) -> np.ndarray:
    """Sublattice matrices ``M_st(q)``, shape ``(nq, n, n)``.

    ``q_fractional`` is in units of the reciprocal lattice vectors of
    ``couplings.lattice``.  With ``hermitian`` (for J) the Hermitian part is
    returned, which removes small inconsistencies between origins; damping
    matrices need ``hermitian=False`` (see :func:`damping_branches`).  For DMI
    couplings ``component`` (``x``, ``y`` or ``z``) is required and the
    Hermitian matrix ``-i D^a(q)`` is returned (see :func:`dmi_branches`).
    """

    if couplings.quantity == "D":
        if component not in DMI_COMPONENTS:
            raise ValueError("DMI transforms need component 'x', 'y' or 'z'")
        raw = -1j * _raw_matrix(couplings, q_fractional, component)
    else:
        raw = _raw_matrix(couplings, q_fractional, component)
    if not hermitian:
        return raw
    return 0.5 * (raw + np.conj(np.swapaxes(raw, 1, 2)))


def hermiticity_error(couplings: SiteCouplings, q_fractional: np.ndarray, component: str | None = None) -> float:
    """Largest relative anti-Hermitian part of the raw matrices (0 when consistent).

    For DMI couplings this measures how far ``D_ji = -D_ij`` is violated.
    """

    raw = lattice_fourier(couplings, q_fractional, hermitian=False, component=component)
    scale = float(np.max(np.abs(raw))) or 1.0
    return float(np.max(np.abs(raw - np.conj(np.swapaxes(raw, 1, 2))))) / scale


# --------------------------------------------------------------------------
# q path
# --------------------------------------------------------------------------

@dataclass
class QPath:
    """Points along a path: fractional q, distance x, and continuous pieces."""

    fractional: np.ndarray
    x: np.ndarray
    pieces: list[slice]
    ticks: list[float]
    labels: list[str]


_SYNONYMS = {"G": "GAMMA", "Γ": "GAMMA", "GAMMA": "GAMMA"}


def _label_text(name: str) -> str:
    if name.upper() == "GAMMA":
        return r"$\Gamma$"
    base, _, sub = name.partition("_")
    return rf"$\mathrm{{{base}}}_{{{sub}}}$" if sub else name


def _default_points(inputs: RunInputs) -> tuple[dict, list[tuple[str, str]]]:
    numbers = inputs.site_types or [1] * len(inputs.basis)
    try:
        import seekpath

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            info = seekpath.get_path_orig_cell(
                (inputs.lattice, _fractional_basis(inputs).tolist(), numbers), with_time_reversal=True
            )
        return dict(info["point_coords"]), list(info["path"])
    except Exception as exc:  # seekpath missing or failing: a generic path
        warn(f"seekpath path unavailable ({exc}); using a generic path in reduced coordinates")
        points = {"GAMMA": [0, 0, 0], "A1": [0.5, 0, 0], "A12": [0.5, 0.5, 0], "A123": [0.5, 0.5, 0.5]}
        return points, [("GAMMA", "A1"), ("A1", "A12"), ("A12", "GAMMA"), ("GAMMA", "A123")]


def _custom_segments(tokens: list[str], points: dict) -> list[tuple[str, str]]:
    names = []
    for token in tokens:
        for part in token.replace(",", " | ").split():
            names.append(part if part == "|" else _SYNONYMS.get(part.upper(), part))
    segments = []
    for first, second in pairwise(names):
        if "|" in (first, second):
            continue
        for name in (first, second):
            if name not in points:
                raise ValueError(f"unknown q point {name!r}; available: {', '.join(sorted(points))}")
        segments.append((first, second))
    if not segments:
        raise ValueError("--path needs at least two points")
    return segments


def high_symmetry_path(inputs: RunInputs, points: list[str] | None = None, npoints: int = 300) -> QPath:
    """q path in the reciprocal basis of ``inputs.lattice`` (seekpath by default)."""

    coords, segments = _default_points(inputs)
    if points:
        segments = _custom_segments(points, coords)
    reciprocal = 2.0 * np.pi * np.linalg.inv(inputs.lattice).T  # rows b_i, 1/alat
    lengths = [float(np.linalg.norm((np.asarray(coords[b]) - np.asarray(coords[a])) @ reciprocal))
               for a, b in segments]
    total = sum(lengths) or 1.0
    fractional, xs, pieces, ticks, labels = [], [], [], [], []
    position, previous, count, piece_start = 0.0, None, 0, 0
    for (first, second), length in zip(segments, lengths):
        steps = max(2, round(npoints * length / total) + 1)
        t = np.linspace(0.0, 1.0, steps)
        start, end = np.asarray(coords[first], dtype=float), np.asarray(coords[second], dtype=float)
        points_frac = start[None, :] + t[:, None] * (end - start)[None, :]
        points_x = position + t * length
        if previous == first:
            points_frac, points_x = points_frac[1:], points_x[1:]
        else:
            if previous is None:
                ticks.append(position)
                labels.append(_label_text(first))
            else:
                pieces.append(slice(piece_start, count))
                labels[-1] = f"{labels[-1]}|{_label_text(first)}"
            piece_start = count
        fractional.append(points_frac)
        xs.append(points_x)
        count += len(points_x)
        position += length
        ticks.append(position)
        labels.append(_label_text(second))
        previous = second
    pieces.append(slice(piece_start, count))
    return QPath(np.vstack(fractional), np.concatenate(xs), pieces, ticks, labels)


# --------------------------------------------------------------------------
# Plot
# --------------------------------------------------------------------------

@dataclass
class _Panel:
    name: str
    ylabel: str
    series: list[tuple[str, str, np.ndarray]]  # (label, color, branches (nq, n))
    scale: float = 1.0
    ylim: tuple[float, float] | None = None
    note: str = ""  # Matplotlib mathtext, drawn in the panel
    summary: str = ""  # plain text for the terminal
    peak: tuple[float, float] | None = None


def _decade_scale(values: np.ndarray) -> tuple[float, str]:
    largest = float(np.max(np.abs(values))) if values.size else 0.0
    if largest == 0.0 or 1e-2 <= largest < 1e4:
        return 1.0, ""
    exponent = int(np.floor(np.log10(largest)))
    return 10.0 ** -exponent, rf" ($\times 10^{{{exponent}}}$)"


def _peak_label(path: QPath, index: int) -> str:
    x = path.x[index]
    for tick, label in zip(path.ticks, path.labels):
        if abs(tick - x) <= 1e-9 * max(1.0, path.x[-1]):
            return label
    q = path.fractional[index]
    return "q = (" + ", ".join(f"{value:.3f}" for value in q) + ")"


def _exchange_panel(couplings: SiteCouplings, path: QPath, unit: str) -> _Panel:
    factor = MRY_TO_MEV if unit == "meV" else 1.0
    branches = np.linalg.eigvalsh(lattice_fourier(couplings, path.fractional)) * factor
    gamma = np.linalg.eigvalsh(lattice_fourier(couplings, np.zeros((1, 3))))[0] * factor
    top = float(gamma[-1])
    panel = _Panel("J", rf"$J(\mathbf{{q}})$ ({unit})", [("J", categorical(0), branches)])
    peak = int(np.argmax(branches[:, -1]))
    # Truncated real-space sums ripple near Gamma; flag only clear maxima.
    if float(branches[peak, -1]) - top > PEAK_TOLERANCE * max(float(np.max(np.abs(branches))), 1e-9):
        # The reference state is unstable in mean field: a T_c would mislead.
        panel.peak = (float(path.x[peak]), float(branches[peak, -1]))
        where = _peak_label(path, peak)
        panel.note = (rf"$J(\Gamma)$ = {top:.3f} {unit};  maximum {branches[peak, -1]:.3f} {unit} at {where}: "
                      "reference state not the mean-field ground state")
        plain = where.replace("$", "").replace("\\Gamma", "Gamma").replace("\\mathrm", "")
        panel.summary = (f"J(Gamma) = {top:.3f} {unit}; maximum {branches[peak, -1]:.3f} {unit} at {plain}: "
                         "the reference state is not the mean-field ground state on this path")
    else:
        tc = 2.0 / 3.0 * top / factor * MRY_TO_KELVIN
        panel.note = rf"$J(\Gamma)$ = {top:.3f} {unit};  $T_c^{{\mathrm{{MFA}}}}$ = {tc:.0f} K"
        panel.summary = f"J(Gamma) = {top:.3f} {unit}, mean-field T_c = {tc:.0f} K"
    return panel


def damping_branches(couplings: SiteCouplings, q_fractional: np.ndarray) -> tuple[np.ndarray, float]:
    """Eigenvalues of the damping matrices and their largest relative imaginary part.

    ``alldampings.out`` normalizes alpha_ij by the origin moment, so
    ``m_s alpha_st(q)`` is Hermitian but ``alpha_st(q)`` is not.  Such a
    matrix has real eigenvalues, so the raw matrix is diagonalized, not its
    Hermitian part.
    """

    eigenvalues = np.linalg.eigvals(lattice_fourier(couplings, q_fractional, hermitian=False))
    scale = float(np.max(np.abs(eigenvalues))) or 1.0
    imaginary = float(np.max(np.abs(eigenvalues.imag))) / scale
    return np.sort(eigenvalues.real, axis=1), imaginary


def _damping_panel(couplings: SiteCouplings, path: QPath, component: str) -> _Panel:
    branches, imaginary = damping_branches(couplings, path.fractional)
    if imaginary > 0.02:
        warn(f"alpha(q) eigenvalues have imaginary parts up to {imaginary:.0%} of their size; the damping "
             "tables of different origins are inconsistent (real parts are plotted)")
    gamma = damping_branches(couplings, np.zeros((1, 3)))[0][0]
    scale, suffix = _decade_scale(branches)
    symbol = r"\alpha" if component == "transverse" else rf"\alpha_{{{component}}}"
    values = ", ".join(f"{value:.3g}" for value in gamma)
    note = rf"${symbol}(\Gamma)$ = {values}"
    if not couplings.onsite:
        note += ";  no onsite term in alldampings.out: intersite part only"
    summary = f"alpha_{component}(Gamma) = {values}"
    if not couplings.onsite:
        summary += " (no onsite term in alldampings.out: intersite part only)"
    return _Panel("alpha", rf"${symbol}(\mathbf{{q}})${suffix}", [("alpha", categorical(0), branches)],
                  scale=scale, note=note, summary=summary)


def dmi_branches(couplings: SiteCouplings, q_fractional: np.ndarray, component: str) -> np.ndarray:
    """Eigenvalues of ``-i D^a_st(q)`` for one Cartesian component ``a``.

    The matrix is Hermitian because ``D_ji = -D_ij``; for one site per cell
    the single branch is ``sum_R D^a_R sin(q . R)``.
    """

    return np.linalg.eigvalsh(lattice_fourier(couplings, q_fractional, component=component))


def _dmi_panel(couplings: SiteCouplings, path: QPath, components: list[str], unit: str,
               exchange_scale: float | None = None) -> _Panel:
    factor = MRY_TO_MEV if unit == "meV" else 1.0
    series = []
    for index, component in enumerate(DMI_COMPONENTS):
        if component in components:
            series.append((component, categorical(index), dmi_branches(couplings, path.fractional, component) * factor))
    largest = max(float(np.max(np.abs(branches))) for _, _, branches in series)
    if exchange_scale:
        # Centrosymmetric crystals print noise-level D_ij; compare with J.
        threshold = NEGLIGIBLE_DMI * exchange_scale * factor
    else:
        threshold = 1e-3 * factor * max(float(np.max(np.abs(np.asarray(value))))
                                         for star in couplings.terms.values() for _, _, value in star)
    ylim = None
    if largest <= threshold:
        note = rf"$|\mathbf{{D}}(\mathbf{{q}})| \leq$ {largest:.2g} {unit} on the whole path: negligible"
        summary = f"D(q) negligible on this path (largest {largest:.2g} {unit})"
        # Do not let autoscaling blow noise up into an apparent signal.
        half = 100 * threshold if exchange_scale else max(largest, 1e-12) * 10
        ylim = (-half, half)
    else:
        label, _, branches = max(series, key=lambda item: float(np.max(np.abs(item[2]))))
        index = int(np.unravel_index(np.argmax(np.abs(branches)), branches.shape)[0])
        where = _peak_label(path, index)
        note = rf"largest $|D^{label}(\mathbf{{q}})|$ = {largest:.3f} {unit} at {where}"
        plain = where.replace("$", "").replace("\\Gamma", "Gamma").replace("\\mathrm", "")
        summary = f"largest |D^{label}(q)| = {largest:.3f} {unit} at {plain}"
    labelled = [(rf"$D^{label}$", color, branches) for label, color, branches in series]
    return _Panel("D", rf"$D(\mathbf{{q}})$ ({unit})", labelled, ylim=ylim, note=note, summary=summary)


def _draw(panels: list[_Panel], path: QPath, *, title: str, destination: Path, dpi: int) -> Path:
    plt = require_matplotlib()
    fig, axes = plt.subplots(len(panels), 1, sharex=True, figsize=(7.2, 2.8 * len(panels) + 0.5),
                             layout="constrained", squeeze=False)
    for ax, panel in zip(axes[:, 0], panels):
        style_axes(ax, grid="y")
        for tick in path.ticks:
            ax.axvline(tick, color=GRID, linewidth=0.8, zorder=0)
        everything = np.concatenate([branches.ravel() for _, _, branches in panel.series]) * panel.scale
        if everything.min() < 0 < everything.max():
            zero_line(ax)
        for label, color, branches in panel.series:
            values = branches * panel.scale
            for piece in path.pieces:
                for branch in range(values.shape[1]):
                    first = piece is path.pieces[0] and branch == 0
                    ax.plot(path.x[piece], values[piece, branch], color=color, linewidth=1.8,
                            solid_capstyle="round", zorder=3, label=label if first else None)
        if len(panel.series) > 1:
            ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, handlelength=1.6)
        if panel.peak is not None:
            ax.plot(panel.peak[0], panel.peak[1] * panel.scale, "o", markersize=8, markerfacecolor="white",
                    markeredgecolor=INK, markeredgewidth=1.4, zorder=4)
        ax.set_ylabel(panel.ylabel)
        ax.set_title(panel.note, loc="left", fontsize=8.5, color=INK_SECONDARY)
        ax.margins(y=0.08)
        if panel.ylim is not None:
            ax.set_ylim(*panel.ylim)
    bottom = axes[-1, 0]
    bottom.set_xlim(path.x[0], path.x[-1])
    bottom.set_xticks(path.ticks, path.labels)
    bottom.tick_params(axis="x", length=0, labelcolor=INK)
    for side in ("bottom",):
        bottom.spines[side].set_color(BASELINE)
    fig.suptitle(title, x=0.01, ha="left", weight="bold", color=INK)
    return save_figure(fig, destination, dpi=dpi)


def _magnetic_axis(origins: list[tuple[str, Path]], requested):
    if requested is not None:
        return requested
    import json

    for _, directory in origins:
        manifest = directory / "rsutil_exchange_manifest.json"
        if manifest.is_file():
            axis = json.loads(manifest.read_text()).get("spec", {}).get("magnetic_axis")
            if axis:
                return axis
    return None


def plot_exchange_q(args: argparse.Namespace) -> int:
    """Write ``exchange_q.png`` with J(q), D(q) and alpha(q) (``rsutil viz exchange-q``)."""

    folder = Path(args.folder).expanduser().resolve()
    if not folder.is_dir():
        raise ValueError(f"result folder not found: {folder}")
    origins = origin_dirs(folder)
    inputs = RunInputs.find(origins[0][1])
    if inputs.lattice is None or inputs.basis is None:
        raise ValueError(f"J(q) needs lattice.nml and input.nml in {folder} or a parent folder")
    axis = _magnetic_axis(origins, args.magnetic_axis)
    path = high_symmetry_path(inputs, args.path, args.npoints)

    panels: list[_Panel] = []
    collected: list[SiteCouplings] = []
    rows = load_exchange_pairs(origins) if {"jij", "dmi"} & set(args.observables) else []
    if "jij" in args.observables and any(row.J is not None for row in rows):
        couplings = site_couplings(rows, inputs, "J", unfold_shells=not args.no_unfold, magnetic_axis=axis)
        panels.append(_exchange_panel(couplings, path, args.energy_unit))
        collected.append(couplings)
    if "dmi" in args.observables and any(row.D is not None for row in rows):
        hints = collected[0].origin_sites if collected else None
        couplings = site_couplings(rows, inputs, "D", unfold_shells=not args.no_unfold, magnetic_axis=axis,
                                   origin_sites=hints)
        exchange_scale = max((abs(row.J) for row in rows if row.J is not None and not row.onsite), default=None)
        panels.append(_dmi_panel(couplings, path, args.dmi_component, args.energy_unit, exchange_scale))
        collected.append(couplings)
    if "alpha" in args.observables:
        rows = load_damping_pairs(origins, args.alpha_component)
        if rows:
            component = None if args.alpha_component == "transverse" else args.alpha_component
            hints = collected[0].origin_sites if collected else None
            couplings = site_couplings(rows, inputs, "alpha", component=component,
                                       unfold_shells=not args.no_unfold, magnetic_axis=axis, origin_sites=hints)
            panels.append(_damping_panel(couplings, path, args.alpha_component))
            collected.append(couplings)
    if not panels:
        raise ValueError(f"no jijso.out, dijso.out or alldampings.out rows found in {folder}")

    for couplings in collected:
        for note in dict.fromkeys(couplings.notes):
            warn(note)
        # Only J is checked: for D the Hermitian part of -i D(q) is the
        # antisymmetric part D_ij = -D_ji, and centrosymmetric crystals print
        # noise-level D_ij without that symmetry.
        if couplings.quantity != "J":
            continue
        error = hermiticity_error(couplings, path.fractional[:: max(1, len(path.x) // 40)])
        if error > 0.02:
            warn(f"sublattice matrix is not Hermitian to {error:.0%}; origins may come from inconsistent "
                 "calculations or cutoffs (the symmetrized matrix is plotted)")

    sites = collected[0]
    species = "".join(dict.fromkeys(sites.labels))
    count = len(sites.sites)
    title = f"{species}: lattice Fourier transforms ({count} magnetic site{'s' if count != 1 else ''} per cell)"
    output_dir, prefix = output_location(folder, args.output_prefix)
    destination = _draw(panels, path, title=title, destination=output_dir / f"{prefix}exchange_q.png",
                        dpi=args.dpi)
    print(f"saved {destination}")
    for panel in panels:
        print(panel.summary)
    if args.save_data:
        _write_data(output_dir / f"{prefix}exchange_q.dat", path, panels, args.energy_unit)
    return 0


def _write_data(destination: Path, path: QPath, panels: list[_Panel], unit: str) -> None:
    columns = [path.x[:, None], path.fractional]
    header = ["x(1/alat)", "q1", "q2", "q3"]
    for panel in panels:
        for label, _, branches in panel.series:
            name = {"J": f"J({unit})", "alpha": "alpha"}.get(label, f"D{label.strip('$').replace('D^', '')}({unit})")
            columns.append(branches)
            header += [f"{name}_{branch + 1}" for branch in range(branches.shape[1])]
    np.savetxt(destination, np.hstack(columns), fmt="%.8e", header=" ".join(header))
    print(f"saved {destination}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    add_plot_exchange_q_arguments(parser)
    return plot_exchange_q(parser.parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
