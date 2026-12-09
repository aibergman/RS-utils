"""Plot RS-LMTO self-consistency traces from ``out.scf`` / ``out.cold`` logs.

One run gives small multiples sharing the iteration axis (charge difference,
spin moment per atom, Fermi energy).  Several runs, or every run of a
campaign, overlay the charge difference so stalled or oscillating runs stand
out against the converged ones.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path
import re
import sys
from typing import Sequence

import numpy as np


LOG_NAMES = ("out.scf", "out.cold")
_ANSI_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_NOT_CONVERGED_RE = re.compile(rf"Not\s+converged!\s*Diff\s*=\s*({_NUMBER})", re.I)
_CONVERGED_RE = re.compile(rf"(?<!Not )Converged!\s*(?:Diff\s*=\s*)?({_NUMBER})?", re.I)
_FERMI_RE = re.compile(rf"(Free\s+)?Fermi\s+energy\s*:?\s*({_NUMBER})", re.I)
_SPIN_RE = re.compile(rf"Spin\s+moment\s+of\s+atom\s+(\d+)\s+is\s+({_NUMBER})", re.I)


def _float(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))


@dataclass
class ScfTrace:
    """Per-iteration evidence from one SCF log.

    ``converged`` is True/False from the last convergence marker and None when
    the log has no marker yet (still running or crashed before step 1 ended).
    """

    path: Path
    diff: list[float] = field(default_factory=list)
    fermi: list[float | None] = field(default_factory=list)
    fermi_kind: str = "Fermi energy"
    spin_moments: dict[int, list[float | None]] = field(default_factory=dict)
    converged: bool | None = None

    @property
    def iterations(self) -> int:
        return len(self.diff)

    @property
    def final_diff(self) -> float | None:
        return self.diff[-1] if self.diff else None


def find_scf_log(run_dir: str | Path) -> Path | None:
    """Return ``out.scf`` (preferred) or ``out.cold`` in ``run_dir``."""

    run_dir = Path(run_dir)
    if run_dir.is_file():
        return run_dir
    for name in LOG_NAMES:
        path = run_dir / name
        if path.is_file():
            return path
    return None


def parse_scf_log(path: str | Path) -> ScfTrace:
    """Parse convergence differences, Fermi energies and spin moments.

    An iteration ends at each ``Not converged! Diff= X`` or ``Converged!X``
    line; Fermi energy and moment lines seen before it belong to it.  A plain
    ``Fermi energy`` line is preferred over the ``Free Fermi energy`` estimate
    when a log contains both.
    """

    path = Path(path)
    trace = ScfTrace(path=path)
    text = path.read_text(encoding="utf-8", errors="replace")
    pending_fermi: dict[bool, float] = {}
    pending_spin: dict[int, float] = {}
    saw_plain_fermi = False
    fermi_by_kind: dict[bool, list[float | None]] = {True: [], False: []}
    for raw in text.splitlines():
        line = _ANSI_RE.sub("", raw)
        match = _NOT_CONVERGED_RE.search(line)
        converged = None
        if match:
            converged = False
        else:
            match = _CONVERGED_RE.search(line)
            if match:
                converged = True
        if converged is not None:
            value = match.group(1)
            trace.diff.append(_float(value) if value else float("nan"))
            trace.converged = converged
            for kind in (True, False):
                fermi_by_kind[kind].append(pending_fermi.get(kind))
            iteration = len(trace.diff) - 1
            for atom, moment in pending_spin.items():
                series = trace.spin_moments.setdefault(atom, [None] * iteration)
                series.append(moment)
            for series in trace.spin_moments.values():
                if len(series) < len(trace.diff):
                    series.append(None)
            pending_fermi.clear()
            pending_spin.clear()
            continue
        match = _FERMI_RE.search(line)
        if match:
            free = bool(match.group(1))
            saw_plain_fermi = saw_plain_fermi or not free
            pending_fermi[free] = _float(match.group(2))
            continue
        match = _SPIN_RE.search(line)
        if match:
            pending_spin[int(match.group(1))] = abs(_float(match.group(2)))
    if saw_plain_fermi:
        trace.fermi, trace.fermi_kind = fermi_by_kind[False], "Fermi energy"
    else:
        trace.fermi, trace.fermi_kind = fermi_by_kind[True], "Free Fermi energy"
    trace.spin_moments = dict(sorted(trace.spin_moments.items()))
    return trace


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def add_plot_scf_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("folders", nargs="*", help="run folders or log files (default: .)")
    parser.add_argument("--campaign", help="campaign_index.json (file or folder): overlay every run")
    parser.add_argument("--output", help="output PNG (default: scf_convergence.png in the first folder or campaign root)")
    parser.add_argument("--tolerance", type=float, help="draw a reference line at this convergence threshold")
    parser.add_argument("--dpi", type=int, default=200)


def _campaign_runs(index_path: str) -> tuple[Path, list[tuple[str, Path]]]:
    from rsutil.campaign.ht17 import _load_index, _run_dir

    index, root, _ = _load_index(index_path)
    return root, [(entry.name, _run_dir(root, entry)) for entry in index.entries]


def _run_label(path: Path) -> str:
    folder = path if path.is_dir() else path.parent
    return folder.name or str(folder)


def plot_scf(args: argparse.Namespace) -> int:
    """Plot SCF convergence of one run, several runs or a campaign (``rsutil viz scf``)."""

    runs: list[tuple[str, Path]] = []
    default_dir: Path | None = None
    if args.campaign:
        default_dir, runs = _campaign_runs(args.campaign)
    for folder in args.folders or ([] if args.campaign else ["."]):
        path = Path(folder).expanduser().resolve()
        runs.append((_run_label(path), path))
        default_dir = default_dir or (path if path.is_dir() else path.parent)

    traces: list[tuple[str, ScfTrace]] = []
    missing = []
    for label, run in runs:
        log = find_scf_log(run)
        if log is None:
            missing.append(label)
            continue
        trace = parse_scf_log(log)
        if trace.iterations:
            traces.append((label, trace))
        else:
            missing.append(label)
    if missing:
        print(f"warning: no SCF iterations found for {len(missing)} run(s): {', '.join(missing[:10])}"
              + (" ..." if len(missing) > 10 else ""), file=sys.stderr)
    if not traces:
        raise ValueError("no out.scf or out.cold log with convergence lines found")

    destination = Path(args.output).expanduser() if args.output else default_dir / "scf_convergence.png"
    if len(traces) == 1:
        path = plot_single_trace(traces[0][1], destination, title=traces[0][0], tolerance=args.tolerance, dpi=args.dpi)
    else:
        path = plot_trace_overlay(traces, destination, tolerance=args.tolerance, dpi=args.dpi)
    print(f"saved {path}")
    return 0


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------

def spread_positions(values: Sequence[float], min_gap: float) -> list[float]:
    """Shift sorted label positions apart so neighbours are ``min_gap`` apart.

    Returns new positions in the original order; the group is re-centred so
    labels stay close to their marks.
    """

    if not values:
        return []
    order = sorted(range(len(values)), key=lambda index: values[index])
    placed = [float(values[order[0]])]
    for index in order[1:]:
        placed.append(max(float(values[index]), placed[-1] + min_gap))
    shift = (sum(placed) - sum(values[index] for index in order)) / len(placed)
    result = [0.0] * len(values)
    for index, position in zip(order, placed):
        result[index] = position - shift
    return result


def _tolerance_line(ax, tolerance: float | None) -> None:
    from ._common import INK_SECONDARY

    if tolerance:
        ax.axhline(tolerance, color=INK_SECONDARY, linewidth=0.8)
        ax.annotate("tolerance", xy=(1, tolerance), xycoords=("axes fraction", "data"),
                    xytext=(-2, 3), textcoords="offset points", ha="right", va="bottom",
                    color=INK_SECONDARY, fontsize=8)


def plot_single_trace(trace: ScfTrace, destination: Path, *, title: str = "",
                      tolerance: float | None = None, dpi: int = 200) -> Path:
    """Small multiples: Diff (log), spin moment per atom, Fermi energy."""

    from ._common import CATEGORICAL, INK_SECONDARY, MUTED, require_matplotlib, save_figure, style_axes

    plt = require_matplotlib()
    iterations = np.arange(1, trace.iterations + 1)
    has_spin = bool(trace.spin_moments)
    has_fermi = any(value is not None for value in trace.fermi)
    panels = 1 + has_spin + has_fermi
    fig, axes = plt.subplots(panels, 1, sharex=True, figsize=(7, 2.1 + 1.7 * panels), squeeze=False)
    axes = axes[:, 0]

    ax = axes[0]
    diff = np.asarray(trace.diff, dtype=float)
    ax.semilogy(iterations, diff, color=CATEGORICAL[0], lw=2, marker="o", ms=3.5)
    if trace.converged:
        ax.plot(iterations[-1], diff[-1], marker="o", ms=8, mfc="none", mec=CATEGORICAL[0], mew=1.5)
    _tolerance_line(ax, tolerance)
    ax.set_ylabel("Charge difference")
    state = {True: "converged", False: "not converged", None: "no convergence marker"}[trace.converged]
    ax.set_title(f"{title or trace.path.parent.name} — SCF {state} after {trace.iterations} iterations",
                 loc="left", weight="bold")
    style_axes(ax)

    row = 1
    if has_spin:
        ax = axes[row]
        row += 1
        atoms = list(trace.spin_moments)
        for position, atom in enumerate(atoms):
            values = np.asarray([np.nan if v is None else v for v in trace.spin_moments[atom]], dtype=float)
            color = CATEGORICAL[position] if position < len(CATEGORICAL) else MUTED
            label = f"atom {atom}" if position < len(CATEGORICAL) else None
            ax.plot(iterations[: len(values)], values, color=color, lw=2, label=label)
        ax.set_ylabel(r"$|m_\mathrm{spin}|$ ($\mu_B$)")
        if len(atoms) > 1:
            ax.legend(ncols=min(len(atoms), 4), fontsize=8, loc="best")
        style_axes(ax)
    if has_fermi:
        ax = axes[row]
        values = np.asarray([np.nan if v is None else v for v in trace.fermi], dtype=float)
        ax.plot(iterations, values, color=CATEGORICAL[0], lw=2)
        ax.set_ylabel(f"{trace.fermi_kind} (Ry)")
        ax.ticklabel_format(axis="y", useOffset=False)
        style_axes(ax)
    axes[-1].set_xlabel("SCF iteration")
    axes[-1].xaxis.get_major_locator().set_params(integer=True)
    fig.text(0.01, 0.003, str(trace.path), color=INK_SECONDARY, fontsize=7)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


def plot_trace_overlay(traces: list[tuple[str, ScfTrace]], destination: Path, *,
                       tolerance: float | None = None, dpi: int = 200, max_labels: int = 8) -> Path:
    """Diff vs iteration for many runs; unconverged runs highlighted and named."""

    from ._common import INK, MUTED, STATUS_CRITICAL, require_matplotlib, save_figure, style_axes

    plt = require_matplotlib()
    fig, ax = plt.subplots(figsize=(8, 4.8))
    converged = [(label, trace) for label, trace in traces if trace.converged is True]
    flagged = [(label, trace) for label, trace in traces if trace.converged is not True]
    for _, trace in converged:
        ax.semilogy(np.arange(1, trace.iterations + 1), trace.diff, color=MUTED, lw=1, alpha=0.8)
    # Name the worst offenders first: largest final difference.
    flagged.sort(key=lambda item: -(item[1].final_diff or 0.0))
    for _, trace in flagged:
        x = np.arange(1, trace.iterations + 1)
        ax.semilogy(x, trace.diff, color=STATUS_CRITICAL, lw=1.8)
        ax.plot(x[-1], trace.diff[-1], marker="o", ms=4, color=STATUS_CRITICAL)
    _tolerance_line(ax, tolerance)
    labelled = [(label, trace) for label, trace in flagged[:max_labels] if trace.final_diff and trace.final_diff > 0]
    if labelled:
        last = max(trace.iterations for _, trace in traces)
        ax.set_xlim(right=last * 1.14 + 1)
        low, high = (np.log10(limit) for limit in ax.get_ylim())
        logs = spread_positions([float(np.log10(trace.final_diff)) for _, trace in labelled],
                                0.05 * (high - low))
        for (label, trace), position in zip(labelled, logs):
            ax.annotate(label, xy=(trace.iterations, trace.final_diff), xytext=(last * 1.02 + 0.5, 10 ** position),
                        textcoords="data", va="center", fontsize=8, color=INK,
                        arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.6, "shrinkA": 0, "shrinkB": 3})
    not_converged = sum(trace.converged is False for _, trace in flagged)
    unknown = len(flagged) - not_converged
    parts = [f"{len(converged)} converged", f"{not_converged} not converged"]
    if unknown:
        parts.append(f"{unknown} without marker")
    if len(flagged) > max_labels:
        parts.append(f"{max_labels} of {len(flagged)} flagged runs labeled")
    ax.set_title("SCF convergence — " + ", ".join(parts), loc="left", weight="bold")
    ax.set_xlabel("SCF iteration")
    ax.set_ylabel("Charge difference")
    ax.xaxis.get_major_locator().set_params(integer=True)
    style_axes(ax)
    handles = [
        plt.Line2D([], [], color=MUTED, lw=1.2, label="converged"),
        plt.Line2D([], [], color=STATUS_CRITICAL, lw=1.8, label="not converged / no marker"),
    ]
    ax.legend(handles=handles, loc="upper center", fontsize=8, ncols=2)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_scf_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_scf(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 1


if __name__ == "__main__":
    sys.exit(main())
