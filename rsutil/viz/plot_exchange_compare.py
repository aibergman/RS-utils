"""Overlay cumulative J0(r) and alpha_i(r) of several exchange calculations.

Typical use is comparing variants of one origin (``Atom_1`` vs ``Atom_1_lp``)
or convergence parameters across result folders.  Each folder is one series
(fixed categorical order); origins inside a folder get distinct line styles.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from ._common import (
    categorical,
    origin_dirs,
    require_matplotlib,
    save_figure,
    style_axes,
    zero_line,
)
from .exchange_tables import DAMPING_COMPONENTS, load_damping_pairs, load_exchange_pairs, warn
from .plot_exchange import shell_sums

_LINESTYLES = ("-", "--", ":", "-.")


def add_plot_exchange_compare_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folders", nargs="+", help="result folders (an Atom_N folder or a folder of Atom_N)")
    parser.add_argument("--labels", nargs="+", default=None, help="legend label per folder (default: folder names)")
    parser.add_argument("--alpha-component", choices=tuple(DAMPING_COMPONENTS), default="transverse",
                        help="alldampings.out component to plot (default: transverse)")
    parser.add_argument("--shell-tolerance", type=float, default=1e-3,
                        help="distance tolerance for grouping cumulative shells (default: 1e-3 alat)")
    parser.add_argument("--output", default="exchange_compare.png", help="output image (default: exchange_compare.png)")
    parser.add_argument("--dpi", type=int, default=300)


def plot_exchange_compare(args: argparse.Namespace) -> int:
    """Overlay cumulative J0(r) and alpha_i(r) of ``args.folders`` (``rsutil viz exchange-compare``)."""

    folders = [Path(folder).expanduser().resolve() for folder in args.folders]
    labels = args.labels or [folder.name for folder in folders]
    if len(labels) != len(folders):
        raise ValueError("--labels needs one label per folder")
    if len(folders) > 8:
        raise ValueError("compare at most 8 folders in one figure")
    series = []
    for folder, label in zip(folders, labels):
        if not folder.is_dir():
            raise ValueError(f"result folder not found: {folder}")
        origins = origin_dirs(folder)
        exchange = load_exchange_pairs(origins)
        damping = load_damping_pairs(origins, args.alpha_component)
        if not exchange and not damping:
            warn(f"no exchange or damping tables in {folder}; skipped")
            continue
        series.append((label, origins, exchange, damping))
    if not series:
        raise ValueError("none of the folders contain exchange or damping tables")

    has_damping = any(damping for *_, damping in series)
    plt = require_matplotlib()
    ncols = 2 if has_damping else 1
    fig, axes = plt.subplots(1, ncols, figsize=(6.2 * ncols, 4.4), squeeze=False, layout="constrained")
    axes = axes[0]
    handles = []
    for index, (label, origins, exchange, damping) in enumerate(series):
        color = categorical(index)
        # Earlier series are drawn wider so coinciding curves stay visible.
        width = max(2.8 - 0.5 * index, 1.1)
        for style_index, (origin, _) in enumerate(origins):
            style = _LINESTYLES[style_index % len(_LINESTYLES)]
            name = label if len(origins) == 1 else f"{label} · {origin}"
            finals = []
            line = None
            rows = [row for row in exchange if row.origin == origin and row.J is not None and not row.onsite]
            if rows:
                r = np.array([row.distance for row in rows])
                v = np.array([row.J for row in rows])
                w = np.array([row.center_weight for row in rows])
                shell_r, total = shell_sums(r, v, w, args.shell_tolerance)
                (line,) = axes[0].plot(shell_r, total, style, color=color, lw=width, zorder=3 + index)
                finals.append(f"$J_0$ = {total[-1]:.2f} mRy")
            rows = [row for row in damping if row.origin == origin]
            if rows and has_damping:
                r = np.array([row.distance for row in rows])
                v = np.array([row.alpha for row in rows])
                w = np.array([row.center_weight for row in rows])
                shell_r, total = shell_sums(r, v, w, args.shell_tolerance)
                (damping_line,) = axes[1].plot(shell_r, total, style, color=color, lw=width, zorder=3 + index)
                line = line or damping_line
                finals.append(rf"$\alpha$ = {total[-1]:.3g}")
            if line is not None:
                handles.append((line, f"{name}  ({', '.join(finals)})"))
    axes[0].set_title(r"Site exchange $J_0(r)$", loc="left", weight="bold")
    axes[0].set_ylabel(r"Cumulative $\sum_j J_{0j}$ (mRy)")
    if has_damping:
        axes[1].set_title(rf"Site damping $\alpha_i^{{{args.alpha_component}}}(r)$", loc="left", weight="bold")
        axes[1].set_ylabel(r"Cumulative $\alpha_i$ (incl. onsite)")
    for ax in axes:
        zero_line(ax)
        ax.set_xlabel(r"Pair distance $r$ (alat)")
        ax.set_xlim(left=0)
        style_axes(ax)
    fig.legend([h for h, _ in handles], [text for _, text in handles], loc="outside lower center",
               ncols=min(len(handles), 2), fontsize=8)
    output = Path(args.output).expanduser()
    if not output.is_absolute():
        output = folders[0] / output if len(folders) == 1 else Path.cwd() / output
    print(f"saved {save_figure(fig, output, dpi=args.dpi)}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_exchange_compare_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_exchange_compare(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
