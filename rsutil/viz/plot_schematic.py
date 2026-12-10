"""Static, publication-style 3D schematics of an RS-LMTO lattice.

Two figures are written: the crystal structure alone, and the same view with
the leading exchange paths from each computed origin atom.  Unlike the
interactive PyVista viewer this needs only Matplotlib and produces files that
can go straight into a paper or a campaign report.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np

from ._common import (
    DIVERGING_CMAP,
    INK,
    INK_SECONDARY,
    MUTED,
    RunInputs,
    atom_dirs,
    categorical,
    output_location,
    require_matplotlib,
    save_figure,
)
from .exchange_tables import PairRow, load_exchange_pairs, warn


_TOL = 1e-6


def add_plot_schematic_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folder", nargs="?", default=".",
                        help="calculation folder with lattice.nml and input.nml (default: .)")
    parser.add_argument("--exchange", default=None, metavar="DIR",
                        help="exchange result folder with Atom_N/jijso.out (default: search FOLDER and FOLDER/LS)")
    parser.add_argument("--shells", type=int, default=3,
                        help="exchange shells to draw per origin atom (default: 3)")
    parser.add_argument("--repeat", nargs=3, type=int, default=(1, 1, 1), metavar=("NA", "NB", "NC"),
                        help="unit cells to draw along a, b, c (default: 1 1 1)")
    parser.add_argument("--origin-species", nargs="+", default=None, metavar="EL",
                        help="draw exchange paths only from origins of these elements (default: all)")
    parser.add_argument("--moments", action="store_true",
                        help="draw spin moments from report.out as arrows")
    parser.add_argument("--dmi", action="store_true", help="draw DMI vectors at bond midpoints")
    parser.add_argument("--bond-color", choices=("shell", "value"), default="shell",
                        help="color exchange paths by shell (legend with values) or by J on a diverging scale")
    parser.add_argument("--view", nargs=2, type=float, default=(18.0, -58.0), metavar=("ELEV", "AZIM"),
                        help="camera elevation and azimuth in degrees (default: 18 -58)")
    parser.add_argument("--no-structure", action="store_true", help="skip the structure-only figure")
    parser.add_argument("--output-prefix", default=None, help="optional output filename prefix")
    parser.add_argument("--dpi", type=int, default=300)


@dataclass
class _Atom:
    position: np.ndarray
    species: str
    site: int


# --------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------

def cell_atoms(inputs: RunInputs, repeat: tuple[int, int, int]) -> list[_Atom]:
    """Atoms inside the repeated cell, including images on its faces/edges."""

    lattice = inputs.lattice
    inverse = np.linalg.inv(lattice.T)
    limit = np.asarray(repeat, dtype=float)
    atoms = []
    for site, position in enumerate(inputs.basis):
        frac = inverse @ position
        frac = frac - np.floor(frac + _TOL)
        for shift in product(*(range(int(n) + 1) for n in repeat)):
            image = frac + np.asarray(shift, dtype=float)
            if np.all(image <= limit + 1e-4):
                atoms.append(_Atom(lattice.T @ image, inputs.site_label(site), site))
    return atoms


def _cell_edges(lattice: np.ndarray, repeat) -> list[np.ndarray]:
    a, b, c = (lattice[index] * repeat[index] for index in range(3))
    corners = {corner: corner[0] * a + corner[1] * b + corner[2] * c for corner in product((0, 1), repeat=3)}
    edges = []
    for corner, point in corners.items():
        for axis in range(3):
            if corner[axis] == 0:
                other = list(corner)
                other[axis] = 1
                edges.append(np.array([point, corners[tuple(other)]]))
    return edges


def _species_style(species: list[str]) -> dict[str, tuple[str, float]]:
    from .helpers import get_atomic_radius, get_element_color, load_cpk_colors

    colors = load_cpk_colors()
    style = {}
    for name in sorted(set(species)):
        radius = get_atomic_radius(name) or 1.3
        style[name] = (get_element_color(name, colors), float(radius))
    return style


def _site_moments(folder: Path) -> dict[int, np.ndarray]:
    try:
        from rsutil.results import parse_run

        result = parse_run(folder)
    except Exception as exc:  # moments are optional decoration
        warn(f"could not read moments from {folder}: {exc}")
        return {}
    moments = {}
    for moment in result.site_spin_moments:
        if moment.vector is not None and isinstance(moment.vector.value, (list, tuple)):
            moments[moment.site_index] = np.asarray(moment.vector.value, dtype=float)
        elif moment.magnitude is not None and moment.orientation is not None:
            moments[moment.site_index] = float(moment.magnitude.value) * np.asarray(moment.orientation)
    return moments


# --------------------------------------------------------------------------
# Exchange paths
# --------------------------------------------------------------------------

@dataclass
class _Shell:
    origin_label: str
    origin_species: str
    neighbor_species: str
    distance: float
    J: float
    rows: list[PairRow]


def _find_exchange(folder: Path, explicit: str | None) -> list[tuple[str, Path]]:
    candidates = [Path(explicit).expanduser().resolve()] if explicit else [folder, folder / "LS"]
    for candidate in candidates:
        if not candidate.is_dir():
            continue
        if (candidate / "jijso.out").is_file():
            return [(candidate.name, candidate)]
        dirs = atom_dirs(candidate)
        if dirs:
            return dirs
    if explicit:
        raise ValueError(f"no jijso.out or Atom_N folders in {explicit}")
    return []


def _shells(rows: list[PairRow], count: int) -> list[tuple[int, _Shell]]:
    """First ``count`` shells per origin, strongest origin first.

    A shell that only repeats bonds already drawn from the other end (the
    Fe->Pt copy of a Pt->Fe shell) is skipped.  Returns (rank, shell) with
    the rank counted per origin.
    """

    by_origin: dict[str, list[PairRow]] = {}
    for row in rows:
        if row.J is not None and not row.onsite:
            by_origin.setdefault(row.origin, []).append(row)
    order = sorted(by_origin, key=lambda origin: -max(abs(row.J) for row in by_origin[origin]))
    shells = []
    drawn = set()
    for origin in order:
        group = by_origin[origin]
        buckets: dict[tuple, list[PairRow]] = {}
        for row in group:
            key = (round(row.distance, 3), row.species_j, round(row.J, 4))
            buckets.setdefault(key, []).append(row)
        rank = 0
        for key in sorted(buckets):
            if rank >= count:
                break
            members = buckets[key]
            species_i = members[0].origin_species
            signature = (frozenset((species_i, key[1])), key[0], key[2])
            if signature in drawn and species_i != key[1]:
                continue
            drawn.add(signature)
            rank += 1
            shells.append((rank, _Shell(origin, species_i, key[1], members[0].distance,
                                        float(np.mean([row.J for row in members])), members)))
    return shells


def _origin_position(rows: list[PairRow], inputs: RunInputs) -> tuple[int, np.ndarray] | None:
    from .plot_exchange_map import _origin_site

    site = _origin_site(rows, inputs)
    if site is None or inputs.basis is None:
        return None
    return site, inputs.basis[site]


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------

def _new_axes(view, *, legend_width: float = 0.0):
    plt = require_matplotlib()
    fig = plt.figure(figsize=(6.0 + legend_width, 6.0))
    ax = fig.add_axes((0.0, 0.0, 6.0 / (6.0 + legend_width), 0.94), projection="3d", computed_zorder=False)
    ax.view_init(elev=view[0], azim=view[1])
    ax.set_axis_off()
    return plt, fig, ax


def _finish(ax, points: np.ndarray) -> None:
    low, high = points.min(axis=0), points.max(axis=0)
    span = np.maximum(high - low, 1e-3)
    pad = 0.08 * span.max()
    ax.set_xlim(low[0] - pad, high[0] + pad)
    ax.set_ylim(low[1] - pad, high[1] + pad)
    ax.set_zlim(low[2] - pad, high[2] + pad)
    ax.set_box_aspect(span + 2 * pad, zoom=1.25)


def _draw_atoms(ax, atoms: list[_Atom], style, *, size_scale: float, alpha: float = 1.0) -> None:
    order = sorted(range(len(atoms)), key=lambda index: atoms[index].species)
    for index in order:
        atom = atoms[index]
        color, radius = style[atom.species]
        ax.scatter(*atom.position, s=size_scale * radius ** 2, color=color, edgecolors=INK,
                   linewidths=0.5, alpha=alpha, depthshade=True)


def _draw_cell(ax, inputs: RunInputs, repeat) -> None:
    for edge in _cell_edges(inputs.lattice, repeat):
        ax.plot(*edge.T, color=INK_SECONDARY, linewidth=0.8)


def _draw_moments(ax, atoms: list[_Atom], moments: dict[int, np.ndarray], length: float) -> None:
    if not moments:
        return
    peak = max(np.linalg.norm(vector) for vector in moments.values()) or 1.0
    for atom in atoms:
        vector = moments.get(atom.site)
        if vector is None or np.linalg.norm(vector) < 1e-3 * peak:
            continue
        arrow = vector / peak * length
        start = atom.position - arrow / 2
        ax.quiver(*start, *arrow, color=INK, linewidth=1.4, arrow_length_ratio=0.3)


def _species_legend(ax, style, species: set[str]) -> list:
    from matplotlib.lines import Line2D

    return [
        Line2D([], [], linestyle="none", marker="o", markersize=8, markerfacecolor=style[name][0],
               markeredgecolor=INK, markeredgewidth=0.5, label=name)
        for name in sorted(species)
    ]


def plot_schematic(args: argparse.Namespace) -> int:
    """Write ``structure.png`` and ``structure_exchange.png`` (``rsutil viz schematic``)."""

    folder = Path(args.folder).expanduser().resolve()
    inputs = RunInputs.find(folder)
    if inputs.lattice is None or inputs.basis is None:
        raise ValueError(f"lattice.nml and input.nml are required in {folder}")
    repeat = tuple(int(n) for n in args.repeat)
    if min(repeat) < 1:
        raise ValueError("--repeat values must be at least 1")
    output_dir, prefix = output_location(folder, args.output_prefix)
    atoms = cell_atoms(inputs, repeat)
    nearest = _nearest_distance(inputs)
    moments = _site_moments(inputs.directory) if args.moments else {}
    results = []

    exchange_origins = _find_exchange(folder, args.exchange)
    rows = load_exchange_pairs(exchange_origins) if exchange_origins else []
    neighbor_species = {row.species_j for row in rows}
    style = _species_style([atom.species for atom in atoms] + sorted(neighbor_species))
    size_scale = 520.0 / max(repeat) ** 1.2

    if not args.no_structure:
        plt, fig, ax = _new_axes(args.view)
        _draw_cell(ax, inputs, repeat)
        _draw_atoms(ax, atoms, style, size_scale=size_scale)
        _draw_moments(ax, atoms, moments, 0.6 * nearest)
        _finish(ax, np.array([atom.position for atom in atoms]))
        fig.legend(handles=_species_legend(ax, style, {atom.species for atom in atoms}),
                   loc="lower center", ncols=4, frameon=False)
        fig.suptitle("Crystal structure" + (" and spin moments" if moments else ""),
                     x=0.02, ha="left", weight="bold", color=INK)
        results.append(save_figure(fig, output_dir / f"{prefix}structure.png", dpi=args.dpi))

    if rows:
        results.append(_plot_exchange_paths(
            args, inputs, atoms, rows, style, size_scale, repeat, moments, nearest,
            output_dir / f"{prefix}structure_exchange.png",
        ))
    elif args.exchange is not None:
        raise ValueError(f"no exchange rows found in {args.exchange}")
    if not results:
        raise ValueError("nothing to draw: structure skipped and no exchange output found")
    for path in results:
        print(f"saved {path}")
    return 0


def _nearest_distance(inputs: RunInputs) -> float:
    best = np.inf
    lattice = inputs.lattice
    for first in inputs.basis:
        for second in inputs.basis:
            for shift in product((-1, 0, 1), repeat=3):
                distance = np.linalg.norm(second + np.asarray(shift) @ lattice - first)
                if distance > 1e-6:
                    best = min(best, distance)
    return float(best) if np.isfinite(best) else 1.0


def _plot_exchange_paths(args, inputs, atoms, rows, style, size_scale, repeat, moments, nearest,
                         destination: Path) -> Path:
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D

    from .plot_exchange_map import _unfold_group

    by_origin: dict[str, list[PairRow]] = {}
    for row in rows:
        by_origin.setdefault(row.origin, []).append(row)
    unfolded = []
    origin_positions = {}
    for origin, group in by_origin.items():
        located = _origin_position(group, inputs)
        if located is None:
            warn(f"cannot place origin {origin} in the cell; skipped")
            continue
        origin_positions[origin] = located[1]
        unfolded.extend(_unfold_group(group, inputs, None))
    if args.origin_species:
        unfolded = [row for row in unfolded if row.origin_species in set(args.origin_species)]
    shells = _shells(unfolded, args.shells)
    if not shells:
        raise ValueError("no intersite exchange shells to draw")

    plt, fig, ax = _new_axes(args.view, legend_width=3.4)
    _draw_cell(ax, inputs, repeat)
    _draw_atoms(ax, atoms, style, size_scale=size_scale, alpha=0.35)
    peak = max(abs(shell.J) for _, shell in shells) or 1.0
    norm = Normalize(-peak, peak)
    cmap = plt.get_cmap(DIVERGING_CMAP)
    handles = []
    ghosts: dict[tuple, _Atom] = {}
    cell_keys = {tuple(np.round(atom.position, 4)) for atom in atoms}
    endpoints = [atom.position for atom in atoms]
    d_peak = max((float(np.linalg.norm(row.D)) for _, shell in shells for row in shell.rows if row.D is not None),
                 default=0.0)
    used_origins = set()
    for index, (rank, shell) in enumerate(shells):
        used_origins.add(shell.origin_label)
        start = origin_positions[shell.origin_label]
        color = categorical(index) if args.bond_color == "shell" else cmap(norm(shell.J))
        if args.bond_color == "shell" and index >= 8:
            color = MUTED
        width = 0.8 + 3.2 * abs(shell.J) / peak
        for row in shell.rows:
            end = start + row.displacement
            ax.plot(*np.array([start, end]).T, color=color, linewidth=width, solid_capstyle="round", zorder=5)
            endpoints.append(end)
            key = tuple(np.round(end, 4))
            if key not in cell_keys and key not in ghosts:
                ghosts[key] = _Atom(end, row.species_j, -1)
            if args.dmi and row.D is not None and d_peak > 0:
                arrow = row.D / d_peak * 0.45 * nearest
                if np.linalg.norm(arrow) > 1e-3 * nearest:
                    middle = start + row.displacement / 2
                    ax.quiver(*(middle - arrow / 2), *arrow, color=INK, linewidth=1.0,
                              arrow_length_ratio=0.35, zorder=6)
        handles.append(Line2D([], [], color=color, linewidth=width,
                              label=(f"$J_{{{rank}}}$ {shell.origin_species}–{shell.neighbor_species}"
                                     f"  r = {shell.distance:.3f}  J = {shell.J:+.3f} mRy")))
    _draw_atoms(ax, list(ghosts.values()), style, size_scale=size_scale * 0.45, alpha=0.55)
    origin_atoms = [_Atom(position, "", -1) for origin, position in origin_positions.items() if origin in used_origins]
    for atom in origin_atoms:
        ax.scatter(*atom.position, s=size_scale * 2.2, facecolors="none", edgecolors=INK, linewidths=1.2, zorder=7)
    _finish(ax, np.array(endpoints))
    if args.bond_color == "value":
        mappable = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        colorbar = fig.colorbar(mappable, ax=ax, shrink=0.6, pad=0.02)
        colorbar.set_label(r"$J_{ij}$ (mRy)")
        colorbar.outline.set_visible(False)
    species = {atom.species for atom in atoms} | {atom.species for atom in ghosts.values()}
    legend_items = handles + _species_legend(ax, style, species)
    fig.legend(handles=legend_items, loc="center right", frameon=False, fontsize=8)
    note = "circled: origin atoms; r in alat" + ("; arrows: DMI vectors" if args.dmi else "")
    fig.text(0.98, 0.02, note, ha="right", fontsize=7, color=INK_SECONDARY)
    fig.suptitle(f"Leading exchange paths (first {args.shells} shells per origin)",
                 x=0.02, ha="left", weight="bold", color=INK)
    return save_figure(fig, destination, dpi=args.dpi)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_schematic_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_schematic(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
