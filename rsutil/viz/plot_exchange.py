"""Plot pair exchange, DMI and Gilbert damping tables from RS-LMTO output."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from ._common import (
    INK_SECONDARY,
    MARKERS,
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
    PairRow,
    load_damping_pairs,
    load_exchange_pairs,
    warn,
)


OBSERVABLES = ("jij", "dmi", "alpha")
DMI_COMPONENTS = ("norm", "x", "y", "z")

Points = list[tuple[float, float, float]]  # (r, value, weight)


def add_plot_exchange_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folder", nargs="?", default=".", help="result folder (default: .)")
    parser.add_argument(
        "--projection", choices=("total", "atom"), default="total",
        help="group by pair species, or keep each origin site distinct (default: total)",
    )
    parser.add_argument("--atom", help="select one origin folder, such as Atom_1 (implies --projection atom)")
    parser.add_argument(
        "--view", choices=("pairs", "cumulative", "both"), default="both",
        help="plot every pair, cumulative shell sums, or both (default: both)",
    )
    parser.add_argument(
        "--observables", nargs="+", choices=OBSERVABLES, default=list(OBSERVABLES),
        help="tables to plot when present: jij (jijso.out), dmi (dijso.out), alpha (alldampings.out)",
    )
    parser.add_argument(
        "--alpha-component", choices=tuple(DAMPING_COMPONENTS), default="transverse",
        help="alldampings.out component to plot (default: transverse)",
    )
    parser.add_argument(
        "--dmi-component", choices=DMI_COMPONENTS, default="norm",
        help="DMI quantity for the pair plot: |D| or one Cartesian component (default: norm)",
    )
    parser.add_argument("--exclude-onsite", action="store_true",
                        help="exclude onsite damping from cumulative alpha (included by default)")
    parser.add_argument("--output-prefix", default=None, help="optional output filename prefix")
    parser.add_argument("--shell-tolerance", type=float, default=1e-3,
                        help="distance tolerance for grouping cumulative shells (default: 1e-3 alat)")
    parser.add_argument("--dpi", type=int, default=300)


# --------------------------------------------------------------------------
# Grouping
# --------------------------------------------------------------------------

def _series_label(symbol: str, row: PairRow, projection: str) -> str:
    label = rf"${symbol}^{{\mathrm{{{row.pair_label}}}}}$"
    if projection == "atom":
        label = f"{label} ({row.origin_species} origin)"
    return label


def exchange_groups(rows: list[PairRow], projection: str) -> tuple[dict[str, Points], dict[str, Points]]:
    """Pair and cumulative J series keyed by legend label.

    In the total projection a mixed-species bond enters the cumulative sum
    once, from the origin whose species sorts first alphabetically (for
    Fe-Ni the Fe-centred rows).  Use the atom projection to see both sides.
    """

    pairs: dict[str, Points] = {}
    cumulative: dict[str, Points] = {}
    for row in rows:
        if row.J is None or row.onsite:
            continue
        label = _series_label("J", row, projection)
        weight = row.weight if projection == "total" else row.center_weight
        pairs.setdefault(label, []).append((row.distance, row.J, weight))
        cumulative_weight = weight
        first_species = sorted((row.species_i, row.species_j))[0]
        if projection == "total" and row.species_i != row.species_j and row.origin_species != first_species:
            cumulative_weight = 0.0
        cumulative.setdefault(label, []).append((row.distance, row.J, cumulative_weight))
    return pairs, cumulative


def dmi_groups(rows: list[PairRow], projection: str, component: str) -> dict[str, Points]:
    """Pair series of ``|D|`` (``component="norm"``) or one D component."""

    pairs: dict[str, Points] = {}
    axis = {"x": 0, "y": 1, "z": 2}.get(component)
    for row in rows:
        if row.D is None or row.onsite:
            continue
        value = float(np.linalg.norm(row.D)) if axis is None else float(row.D[axis])
        weight = row.weight if projection == "total" else row.center_weight
        pairs.setdefault(_series_label("D", row, projection), []).append((row.distance, value, weight))
    return pairs


def damping_groups(rows: list[PairRow], projection: str, *, include_onsite: bool
                   ) -> tuple[dict[str, Points], dict[str, Points], dict[str, float]]:
    """Intersite pair series, per-origin cumulative series, and onsite values."""

    pairs: dict[str, Points] = {}
    cumulative: dict[str, Points] = {}
    onsite: dict[str, float] = {}
    for row in rows:
        if row.onsite:
            onsite[row.origin_species] = row.alpha
            if not include_onsite:
                continue
        else:
            weight = row.weight if projection == "total" else row.center_weight
            pairs.setdefault(_series_label(r"\alpha", row, projection), []).append(
                (row.distance, row.alpha, weight)
            )
        label = rf"$\alpha_{{\mathrm{{{row.origin_species}}}}}$"
        cumulative.setdefault(label, []).append((row.distance, row.alpha, row.center_weight))
    return pairs, cumulative, onsite


def shell_sums(radius: np.ndarray, value: np.ndarray, weights: np.ndarray,
               tolerance: float) -> tuple[np.ndarray, np.ndarray]:
    """Sum nearby output distances into shells, then accumulate by increasing r."""

    if tolerance < 0:
        raise ValueError("--shell-tolerance must be non-negative")
    order = np.argsort(radius, kind="stable")
    radii, contributions = radius[order], (value * weights)[order]
    shell_r, shell_sum = [], []
    start = 0
    while start < len(radii):
        stop = start + 1
        while stop < len(radii) and radii[stop] - radii[start] <= tolerance:
            stop += 1
        shell_r.append(float(np.mean(radii[start:stop])))
        shell_sum.append(float(np.sum(contributions[start:stop])))
        start = stop
    return np.asarray(shell_r), np.cumsum(np.asarray(shell_sum))


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------

def _plot_series(groups: dict[str, Points], *, view: str, title: str, ylabel: str,
                 legend_title: str, shell_tolerance: float, destination: Path, dpi: int,
                 note: str | None = None) -> Path:
    plt = require_matplotlib()
    fig, ax = plt.subplots(figsize=(7, 4.5))
    many = len(groups) > 3
    scale, ylabel = _axis_scale(groups, view, shell_tolerance, ylabel)
    for index, (label, points) in enumerate(sorted(groups.items())):
        values = np.asarray(points, dtype=float)
        order = np.argsort(values[:, 0], kind="stable")
        radius, value, weights = values[order].T
        color = categorical(index)
        marker = MARKERS[index % len(MARKERS)] if many else "o"
        if view == "pairs":
            ax.scatter(radius, value * scale, s=18 * np.sqrt(np.maximum(weights, 1.0)), alpha=0.85,
                       color=color, marker=marker, edgecolors="white", linewidths=0.4,
                       label=label, zorder=3)
        else:
            shell_r, total = shell_sums(radius, value, weights, shell_tolerance)
            ax.plot(shell_r, total * scale, marker=marker, ms=3.5, lw=1.6, color=color, label=label, zorder=3)
    zero_line(ax)
    ax.set_xlabel(r"Pair distance $r$ (alat)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", weight="bold")
    ax.set_xlim(left=0)
    style_axes(ax)
    if len(groups) > 1:
        ax.legend(title=legend_title, loc="best")
    if note:
        ax.text(0.99, 0.02, note, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=8, color=INK_SECONDARY)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


def _axis_scale(groups: dict[str, Points], view: str, tolerance: float, ylabel: str) -> tuple[float, str]:
    """Scale tiny values (damping) into the label instead of an offset text."""

    peak = 0.0
    for points in groups.values():
        values = np.asarray(points, dtype=float)
        if view == "pairs":
            peak = max(peak, float(np.max(np.abs(values[:, 1]))))
        else:
            _, total = shell_sums(values[:, 0], values[:, 1], values[:, 2], tolerance)
            peak = max(peak, float(np.max(np.abs(total))))
    if peak == 0 or 1e-2 <= peak < 1e4:
        return 1.0, ylabel
    exponent = int(np.floor(np.log10(peak)))
    return 10.0 ** -exponent, rf"{ylabel} ($\times 10^{{{exponent}}}$)"


def _manifest_note(rows: list[PairRow]) -> None:
    missing = sorted({str(row.directory) for row in rows
                      if not (row.directory / "rsutil_exchange_manifest.json").is_file()})
    if missing:
        warn(
            "no rsutil exchange manifest in " + ", ".join(missing)
            + "; each printed row is counted once, so cumulative sums are only "
            "correct for complete (unreduced) pair lists"
        )


def plot_exchange(args: argparse.Namespace) -> int:
    """Write Jij, Dij and alpha figures for ``args.folder`` (``rsutil viz exchange``).

    Outputs ``Jij_pairs.png``, ``Jij_cumulative.png``, ``Dij_pairs.png``,
    ``alpha_pairs.png`` and ``alpha_cumulative.png`` (each only when its
    table exists), optionally prefixed by ``args.output_prefix``.
    """

    folder = Path(args.folder).expanduser().resolve()
    if not folder.is_dir():
        raise ValueError(f"result folder not found: {folder}")
    origins = origin_dirs(folder, args.atom)
    projection = "atom" if args.atom else args.projection
    output_dir, prefix = output_location(folder, args.output_prefix)
    views = ("pairs", "cumulative") if args.view == "both" else (args.view,)
    observables = set(getattr(args, "observables", OBSERVABLES))
    common = dict(shell_tolerance=args.shell_tolerance, dpi=args.dpi)
    results: list[Path] = []

    exchange_rows = load_exchange_pairs(origins) if {"jij", "dmi"} & observables else []
    if "cumulative" in views and any(row.J is not None for row in exchange_rows):
        _manifest_note(exchange_rows)

    if "jij" in observables:
        jij_pairs, jij_cumulative = exchange_groups(exchange_rows, projection)
        for view in views:
            groups = jij_pairs if view == "pairs" else jij_cumulative
            if groups:
                results.append(_plot_series(
                    groups, view=view, title=f"Exchange $J_{{ij}}$ — {view}",
                    ylabel=r"$J_{ij}$ (mRy)" if view == "pairs" else r"Cumulative $J_{ij}$ (mRy)",
                    legend_title="Pair species", destination=output_dir / f"{prefix}Jij_{view}.png",
                    **common,
                ))

    if "dmi" in observables:
        component = getattr(args, "dmi_component", "norm")
        groups = dmi_groups(exchange_rows, projection, component)
        if groups and "pairs" in views:
            symbol = r"|\mathbf{D}_{ij}|" if component == "norm" else rf"D_{{ij}}^{{{component}}}"
            results.append(_plot_series(
                groups, view="pairs", title=f"DMI ${symbol}$ — pairs", ylabel=f"${symbol}$ (mRy)",
                legend_title="Pair species", destination=output_dir / f"{prefix}Dij_pairs.png", **common,
            ))

    if "alpha" in observables:
        component = args.alpha_component
        damping_rows = load_damping_pairs(origins, component)
        alpha_pairs, alpha_cumulative, onsite = damping_groups(
            damping_rows, projection, include_onsite=not args.exclude_onsite
        )
        onsite_note = None
        if onsite:
            onsite_note = "onsite (not shown): " + ", ".join(
                rf"$\alpha_{{{species}}}^{{0}}$ = {value:.3g}" for species, value in sorted(onsite.items())
            )
        for view in views:
            if view == "pairs" and alpha_pairs:
                results.append(_plot_series(
                    alpha_pairs, view="pairs", title=rf"Pair damping $\alpha_{{ij}}^{{{component}}}$",
                    ylabel=rf"$\alpha_{{ij}}^{{{component}}}$", legend_title="Pair species",
                    destination=output_dir / f"{prefix}alpha_pairs.png", note=onsite_note, **common,
                ))
            if view == "cumulative" and alpha_cumulative:
                note = "onsite term excluded" if args.exclude_onsite else "includes onsite term at r = 0"
                results.append(_plot_series(
                    alpha_cumulative, view="cumulative", title=rf"Site damping $\alpha_i^{{{component}}}$",
                    ylabel=rf"Cumulative $\alpha_i^{{{component}}}$", legend_title="Origin site",
                    destination=output_dir / f"{prefix}alpha_cumulative.png", note=note, **common,
                ))
        if not damping_rows and "alpha" in observables:
            warn(f"alldampings.out not found in the selected origin folder(s) of {folder}; skipped")

    if not results:
        raise ValueError(f"no jijso.out, dijso.out or alldampings.out tables found in {folder}")
    for path in results:
        print(f"saved {path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_exchange_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_exchange(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
