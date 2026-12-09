"""Real-space 2D maps of Jij, Dij and ``|D/J|`` around each origin atom.

Each neighbor is drawn at its in-plane displacement from the origin (the
origin is the × at the center).  Fill color is the coupling value, marker
shape and size encode the out-of-plane layer: nearer layers get larger
markers so stacked neighbors stay visible as nested rings.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np

from ._common import (
    BASELINE,
    DIVERGING_CMAP,
    INK,
    INK_SECONDARY,
    RunInputs,
    origin_dirs,
    output_location,
    require_matplotlib,
    save_figure,
)
from .exchange_tables import PairRow, load_exchange_pairs, warn


PLANES = {"xy": (0, 1, 2), "xz": (0, 2, 1), "yz": (1, 2, 0)}
PANELS = ("J", "D", "ratio")
LAYER_MARKERS = ("o", "s", "D", "^", "v", "p", "h")
LAYER_SHRINK = 0.62
_LAYER_TOL = 1e-3  # alat


def add_plot_exchange_map_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folder", nargs="?", default=".", help="result folder (default: .)")
    parser.add_argument("--atom", help="map only this origin folder, such as Atom_1")
    parser.add_argument("--plane", choices=tuple(PLANES), default="xy",
                        help="projection plane (default: xy)")
    parser.add_argument("--panels", nargs="+", choices=PANELS, default=None,
                        help="panels to draw: J, D and ratio (|D/J|); default all available")
    parser.add_argument("--dmi-component", choices=("x", "y", "z", "norm"), default=None,
                        help="DMI component for the D and ratio panels (default: plane normal)")
    parser.add_argument("--rmax", type=float, default=None,
                        help="half-width of the window in --units (default: 3x nearest-neighbor distance)")
    parser.add_argument("--max-layers", type=int, default=3,
                        help="number of out-of-plane layers to draw (default: 3)")
    parser.add_argument("--layers", choices=("abs", "signed"), default="abs",
                        help="group layers by |height| (default) or keep +h and -h apart")
    parser.add_argument("--units", choices=("angstrom", "alat"), default="angstrom",
                        help="axis units; Å needs alat in input.nml (default: angstrom)")
    parser.add_argument("--vmax", type=float, default=None,
                        help="symmetric color limit for J and D panels in mRy (default: data maximum)")
    parser.add_argument("--cmap", default=DIVERGING_CMAP,
                        help=f"diverging Matplotlib colormap (default: {DIVERGING_CMAP})")
    parser.add_argument("--no-cell", action="store_true", help="do not draw unit-cell outlines")
    parser.add_argument("--no-unfold", action="store_true",
                        help="draw only the printed pairs instead of completing each shell by site symmetry")
    parser.add_argument("--magnetic-axis", nargs=3, type=float, default=None, metavar=("X", "Y", "Z"),
                        help="magnetization axis kept fixed when unfolding (default: manifest value or z)")
    parser.add_argument("--output-prefix", default=None, help="optional output filename prefix")
    parser.add_argument("--dpi", type=int, default=300)


@dataclass
class _Point:
    x: float
    y: float
    height: float
    layer: int
    row: PairRow


def _value(row: PairRow, panel: str, component: str) -> float | None:
    axis = {"x": 0, "y": 1, "z": 2}.get(component)
    if panel == "J":
        return row.J
    if row.D is None:
        return None
    d = float(np.linalg.norm(row.D)) if axis is None else float(row.D[axis])
    if panel == "D":
        return d
    if row.J is None or abs(row.J) < 1e-12:
        return None
    return abs(d / row.J)


def _layers(rows: list[PairRow], plane: str, mode: str, max_layers: int, scale: float,
            rmax: float) -> tuple[list[_Point], list[float], int]:
    first, second, normal = PLANES[plane]
    heights = []
    candidates = []
    for row in rows:
        x, y = row.displacement[first] * scale, row.displacement[second] * scale
        if abs(x) > rmax * 1.0001 or abs(y) > rmax * 1.0001:
            continue
        height = float(row.displacement[normal])
        key = abs(height) if mode == "abs" else height
        heights.append(key)
        candidates.append((x, y, key, row))
    levels: list[float] = []
    for value in sorted(set(round(h / _LAYER_TOL) for h in heights), key=lambda v: (abs(v), v)):
        levels.append(value * _LAYER_TOL)
    kept = levels[:max_layers]
    points = []
    dropped = 0
    for x, y, key, row in candidates:
        matches = [index for index, level in enumerate(kept) if abs(level - key) <= _LAYER_TOL]
        if matches:
            points.append(_Point(x, y, key, matches[0], row))
        else:
            dropped += 1
    return points, kept, dropped


def _layer_label(level: float, plane: str, inputs: RunInputs, scale: float, unit: str, mode: str) -> str:
    normal = PLANES[plane][2]
    axis_name = "xyz"[normal]
    if inputs.lattice is not None:
        components = np.abs(inputs.lattice[:, normal])
        best = int(np.argmax(components))
        if components[best] > 1e-6:
            name = "abc"[best]
            value = level / components[best]
            sign = "" if mode == "abs" else ("+" if value > 0 else "")
            return rf"${axis_name}_{{ij}}$ = {sign}{value:.2f} {name}"
    return rf"${axis_name}_{{ij}}$ = {level * scale:.2f} {unit}"


def site_operations(inputs: RunInputs, origin_site: int, magnetic_axis=(0.0, 0.0, 1.0)) -> list[np.ndarray]:
    """Cartesian rotations of the origin site's point group that map the
    magnetization axis (an axial vector) onto itself or its reverse."""

    from rsutil.exchange.reference import build_structure_and_analyzer, read_namelists

    input_nml, lattice_nml = read_namelists(inputs.directory / "input.nml", inputs.directory / "lattice.nml")
    structure, analyzer = build_structure_and_analyzer(lattice_nml, input_nml)
    frac = structure[origin_site].frac_coords
    axis = np.asarray(magnetic_axis, dtype=float)
    axis = axis / np.linalg.norm(axis)
    operations = []
    for operation in analyzer.get_symmetry_operations(cartesian=False):
        image = operation.operate(frac) - frac
        if np.max(np.abs(image - np.round(image))) > 1e-4:
            continue
        lattice = structure.lattice.matrix  # rows are lattice vectors
        rotation = lattice.T @ operation.rotation_matrix @ np.linalg.inv(lattice.T)
        # Operations that reverse m are symmetries combined with time
        # reversal; J and D are time-even, so both kinds apply.
        image_axis = np.linalg.det(rotation) * rotation @ axis
        if min(np.linalg.norm(image_axis - axis), np.linalg.norm(image_axis + axis)) > 1e-6:
            continue
        if not any(np.allclose(rotation, known, atol=1e-6) for known in operations):
            operations.append(rotation)
    return operations


def unfold(rows: list[PairRow], operations: list[np.ndarray]) -> list[PairRow]:
    """Add the symmetry images of each printed pair around the same origin.

    J is invariant; D transforms as an axial vector, det(R) R D.  Printed rows
    always win over generated images at the same displacement.
    """

    from dataclasses import replace

    seen = {tuple(np.round(row.displacement, 4)) for row in rows}
    result = list(rows)
    for row in rows:
        for rotation in operations:
            displacement = rotation @ row.displacement
            key = tuple(np.round(displacement, 4))
            if key in seen:
                continue
            seen.add(key)
            d = None if row.D is None else np.linalg.det(rotation) * rotation @ row.D
            result.append(replace(row, displacement=displacement, D=d, extra={"generated": True}))
    return result


def _origin_site(rows: list[PairRow], inputs: RunInputs) -> int | None:
    for row in rows:
        if row.site_i is not None:
            return row.site_i
    if inputs.site_types:
        type_i = rows[0].type_i
        for index, value in enumerate(inputs.site_types):
            if value == type_i:
                return index
    return None


def _draw_cell(ax, inputs: RunInputs, plane: str, origin_site: int | None, scale: float, rmax: float) -> None:
    if inputs.lattice is None:
        return
    first, second, normal = PLANES[plane]
    in_plane = [vector for vector in inputs.lattice if abs(vector[normal]) < 1e-6]
    if len(in_plane) < 2:
        return
    a1 = np.array([in_plane[0][first], in_plane[0][second]]) * scale
    a2 = np.array([in_plane[1][first], in_plane[1][second]]) * scale
    shift = np.zeros(2)
    if origin_site is not None and inputs.basis is not None and origin_site < len(inputs.basis):
        position = inputs.basis[origin_site]
        shift = -np.array([position[first], position[second]]) * scale
    span = int(np.ceil(2.5 * rmax / max(min(np.linalg.norm(a1), np.linalg.norm(a2)), 1e-9))) + 2
    t = np.array([-span, span], dtype=float)
    for m in range(-span, span + 1):
        for direction, offset in ((a1, a2), (a2, a1)):
            start = shift + m * offset
            line = start[None, :] + t[:, None] * direction[None, :]
            ax.plot(line[:, 0], line[:, 1], color=BASELINE, linewidth=0.45, alpha=0.7, zorder=1)


def _marker_area(points: list[_Point], ax, fig, rmax: float) -> float:
    xy = np.array([[p.x, p.y] for p in points])
    if len(xy) < 2:
        return 160.0
    unique = np.unique(np.round(xy, 4), axis=0)
    if len(unique) < 2:
        return 160.0
    deltas = unique[:, None, :] - unique[None, :, :]
    distances = np.linalg.norm(deltas, axis=-1)
    distances[distances < 1e-6] = np.inf
    spacing = float(np.min(distances))
    bbox = ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    points_per_unit = bbox.width * 72.0 / (2.0 * rmax)
    diameter = 0.82 * spacing * points_per_unit
    return float(np.clip(diameter, 4.0, 40.0) ** 2)


def _panel_title(panel: str, component: str) -> str:
    d = r"|\mathbf{D}_{ij}|" if component == "norm" else rf"D_{{ij}}^{{{component}}}"
    if panel == "J":
        return r"$J_{ij}$ (mRy)"
    if panel == "D":
        return rf"${d}$ (mRy)"
    if component == "norm":
        return r"$|\mathbf{D}_{ij}|/|J_{ij}|$"
    return rf"$|D_{{ij}}^{{{component}}}/J_{{ij}}|$"


def plot_map(rows: list[PairRow], *, inputs: RunInputs, title: str, destination: Path,
             plane: str = "xy", panels: list[str] | None = None, component: str | None = None,
             rmax: float | None = None, max_layers: int = 3, layer_mode: str = "abs",
             units: str = "angstrom", vmax: float | None = None, cmap: str = DIVERGING_CMAP,
             draw_cell: bool = True, dpi: int = 300) -> Path:
    """Draw the J / D / ``|D/J|`` map panels for the pair rows of one origin.

    ``rows`` are :class:`~rsutil.viz.exchange_tables.PairRow` objects of a
    single origin, normally already completed with :func:`unfold`.
    ``inputs`` supplies the lattice for cell outlines, layer labels and Å
    units.  Returns the written image path.
    """

    plt = require_matplotlib()
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.lines import Line2D

    component = component or "xyz"[PLANES[plane][2]]
    has_d = any(row.D is not None for row in rows)
    has_j = any(row.J is not None for row in rows)
    if panels is None:
        panels = [panel for panel in PANELS if (panel == "J" and has_j) or (panel != "J" and has_d and (panel == "D" or has_j))]
    panels = [panel for panel in panels if (panel == "J" and has_j) or (panel == "D" and has_d) or (panel == "ratio" and has_d and has_j)]
    if not panels:
        raise ValueError("no J or D values available for the requested panels")
    scale, unit = inputs.length_unit(units)
    if rmax is None:
        nearest = min(row.distance for row in rows if not row.onsite)
        rmax = 3.0 * nearest * scale
    points, levels, dropped = _layers(rows, plane, layer_mode, max_layers, scale, rmax)
    if not points:
        raise ValueError("no neighbors inside the map window; increase --rmax")
    if dropped:
        warn(f"{dropped} neighbors in more distant layers not drawn (raise --max-layers to include them)")

    fig, axes = plt.subplots(1, len(panels), figsize=(3.9 * len(panels) + 1.2, 4.2), squeeze=False,
                             sharey=True, layout="constrained")
    axes = axes[0]
    axis_names = ["xyz"[PLANES[plane][0]], "xyz"[PLANES[plane][1]]]
    origin_site = _origin_site(rows, inputs)
    for ax in axes:
        ax.set_xlim(-rmax, rmax)
        ax.set_ylim(-rmax, rmax)
        ax.set_aspect("equal")
    fig.canvas.draw()
    base_area = _marker_area(points, axes[0], fig, rmax)

    for ax, panel in zip(axes, panels):
        values = np.array([np.nan if (v := _value(p.row, panel, component)) is None else v for p in points])
        finite = np.isfinite(values)
        if panel == "ratio":
            positive = values[finite & (values > 0)]
            decades = 1.0
            if positive.size:
                decades = float(np.clip(np.ceil(np.max(np.abs(np.log10(positive)))), 1, 3))
            norm = LogNorm(vmin=10 ** -decades, vmax=10 ** decades)
            values = np.where(finite & (values > 0), values, np.nan)
        else:
            limit = vmax if vmax is not None else float(np.nanmax(np.abs(values))) if finite.any() else 1.0
            limit = limit if limit > 0 else 1.0
            norm = Normalize(vmin=-limit, vmax=limit)
        if draw_cell:
            _draw_cell(ax, inputs, plane, origin_site, scale, rmax)
        mappable = None
        for layer in range(len(levels)):
            selected = [index for index, point in enumerate(points)
                        if point.layer == layer and np.isfinite(values[index])]
            if not selected:
                continue
            mappable = ax.scatter(
                [points[i].x for i in selected], [points[i].y for i in selected],
                c=values[selected], cmap=cmap, norm=norm,
                s=base_area * LAYER_SHRINK ** (2 * layer),
                marker=LAYER_MARKERS[layer % len(LAYER_MARKERS)],
                edgecolors="white", linewidths=0.6, zorder=3 + layer,
            )
        if panel == "ratio":
            zero = [index for index, point in enumerate(points)
                    if (v := _value(point.row, "D", component)) is not None and abs(v) < 1e-12]
            for layer in range(len(levels)):
                selected = [i for i in zero if points[i].layer == layer]
                if selected:
                    ax.scatter([points[i].x for i in selected], [points[i].y for i in selected],
                               s=base_area * LAYER_SHRINK ** (2 * layer) * 0.55,
                               marker=LAYER_MARKERS[layer % len(LAYER_MARKERS)], facecolors="none",
                               edgecolors=BASELINE, linewidths=0.8, zorder=3 + layer)
            if zero:
                ax.text(0.01, 0.01, "open: D = 0", transform=ax.transAxes, fontsize=7,
                        color=INK_SECONDARY, va="bottom")
        ax.scatter([0], [0], marker="x", s=30, color=INK, linewidths=1.0, zorder=10)
        ax.set_title(_panel_title(panel, component), loc="center")
        ax.set_xlabel(rf"${axis_names[0]}_{{ij}}$ ({unit})")
        ax.tick_params(length=3)
        for side in ("top", "right", "bottom", "left"):
            ax.spines[side].set_color(BASELINE)
        if mappable is not None:
            colorbar = fig.colorbar(mappable, ax=ax, shrink=0.82, pad=0.02, aspect=25)
            colorbar.outline.set_visible(False)
            colorbar.ax.tick_params(labelsize=8, colors=INK_SECONDARY, length=2)
    axes[0].set_ylabel(rf"${axis_names[1]}_{{ij}}$ ({unit})")

    handles = [
        Line2D([], [], linestyle="none", marker=LAYER_MARKERS[index % len(LAYER_MARKERS)],
               markersize=max(np.sqrt(base_area * LAYER_SHRINK ** (2 * index)) * 0.55, 4),
               markerfacecolor="#d9d9d9", markeredgecolor="white",
               label=_layer_label(level, plane, inputs, scale, unit, layer_mode))
        for index, level in enumerate(levels)
    ]
    fig.legend(handles=handles, loc="outside right center", frameon=False, labelspacing=1.1)
    fig.suptitle(title, x=0.01, ha="left", weight="bold", color=INK)
    return save_figure(fig, destination, dpi=dpi)


def _unfold_group(group: list[PairRow], inputs: RunInputs, magnetic_axis) -> list[PairRow]:
    site = _origin_site(group, inputs)
    if site is None or inputs.lattice is None:
        warn(f"no lattice.nml/input.nml for {group[0].directory}; drawing printed pairs only")
        return group
    if magnetic_axis is None:
        manifest = group[0].directory / "rsutil_exchange_manifest.json"
        if manifest.is_file():
            import json

            magnetic_axis = json.loads(manifest.read_text()).get("spec", {}).get("magnetic_axis")
    try:
        operations = site_operations(inputs, site, magnetic_axis or (0.0, 0.0, 1.0))
    except Exception as exc:  # symmetry is a convenience; never block the plot
        warn(f"could not determine site symmetry ({exc}); drawing printed pairs only")
        return group
    return unfold(group, operations)


def _safe(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("_")


def plot_exchange_map(args: argparse.Namespace) -> int:
    """Write one ``exchange_map_<origin>.png`` per origin (``rsutil viz exchange-map``)."""

    folder = Path(args.folder).expanduser().resolve()
    if not folder.is_dir():
        raise ValueError(f"result folder not found: {folder}")
    origins = origin_dirs(folder, args.atom, names=("jijso.out", "dijso.out"))
    rows = load_exchange_pairs(origins)
    if not rows:
        raise ValueError(f"no jijso.out or dijso.out rows found in {folder}")
    output_dir, prefix = output_location(folder, args.output_prefix)
    groups: dict[tuple[str, int], list[PairRow]] = {}
    for row in rows:
        groups.setdefault((row.origin, row.type_i), []).append(row)
    several_types = len({key[1] for key in groups}) > len({key[0] for key in groups})
    results = []
    for (origin, type_i), group in groups.items():
        inputs = RunInputs.find(group[0].directory)
        species = group[0].origin_species
        if not args.no_unfold:
            group = _unfold_group(group, inputs, args.magnetic_axis)
        name = f"{origin}_{species}" if several_types else origin
        title = f"{species} origin ({origin})" if origin != species else f"{species} origin"
        results.append(plot_map(
            group, inputs=inputs, title=title,
            destination=output_dir / f"{prefix}exchange_map_{_safe(name)}.png",
            plane=args.plane, panels=args.panels, component=args.dmi_component,
            rmax=args.rmax, max_layers=args.max_layers, layer_mode=args.layers,
            units=args.units, vmax=args.vmax, cmap=args.cmap, draw_cell=not args.no_cell,
            dpi=args.dpi,
        ))
    for path in results:
        print(f"saved {path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_exchange_map_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_exchange_map(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
