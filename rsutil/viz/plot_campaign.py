"""Monitoring and summary plots for rsutil HT campaigns.

Views
    status    run state per entry (and per exchange job with ``--stage``)
    overview  distributions of collected scalars with outliers named
    runtime   wall-time ECDF and wall time against system size
    exchange  mean-field T_c and site damping per material of an exchange stage

The ``plot_*`` functions take plain dictionaries (the ``to_dict()`` shapes of
the campaign status and collection reports) so they can be reused and tested
without a campaign on disk.
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Mapping, Sequence

import numpy as np


STATUS_ORDER = (
    "COMPLETED_VALID",
    "COMPLETED_UNKNOWN",
    "UNKNOWN",
    "COMPLETED_NOT_CONVERGED",
    "COMPLETED_INVALID",
    "FAILED",
    "LOCKED",
    "GENERATED",
)
_STATUS_LABELS = {
    "COMPLETED_VALID": "completed, valid",
    "COMPLETED_UNKNOWN": "completed, convergence unknown",
    "UNKNOWN": "running or unknown",
    "COMPLETED_NOT_CONVERGED": "completed, not converged",
    "COMPLETED_INVALID": "completed, invalid output",
    "FAILED": "failed",
    "LOCKED": "locked (running)",
    "GENERATED": "generated, not run",
}


def status_color(status: str) -> str:
    from ._common import STATUS_CRITICAL, STATUS_GOOD, STATUS_NEUTRAL, STATUS_SERIOUS, STATUS_WARNING

    return {
        "COMPLETED_VALID": STATUS_GOOD,
        "COMPLETED_UNKNOWN": STATUS_WARNING,
        "UNKNOWN": STATUS_WARNING,
        "COMPLETED_NOT_CONVERGED": STATUS_SERIOUS,
        "COMPLETED_INVALID": STATUS_SERIOUS,
        "FAILED": STATUS_CRITICAL,
    }.get(status, STATUS_NEUTRAL)


def status_label(status: str) -> str:
    return _STATUS_LABELS.get(status, status.replace("_", " ").lower())


def _ordered_statuses(statuses: Sequence[str]) -> list[str]:
    present = set(statuses)
    known = [status for status in STATUS_ORDER if status in present]
    return known + sorted(present - set(STATUS_ORDER))


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def add_plot_campaign_arguments(parser: argparse.ArgumentParser) -> None:
    views = parser.add_subparsers(dest="campaign_view", required=True)

    def _common(view: argparse.ArgumentParser) -> None:
        view.add_argument("--output", help="output PNG (default: campaign_<view>.png beside the index or stage)")
        view.add_argument("--dpi", type=int, default=200)

    status = views.add_parser("status", help="Run state of every campaign entry")
    status.add_argument("index", help="campaign_index.json or its folder")
    status.add_argument("--stage", help="also show an exchange stage (manifest or folder)")
    _common(status)

    overview = views.add_parser("overview", help="Distributions of collected results with outliers named")
    overview.add_argument("index", help="campaign_index.json or its folder")
    overview.add_argument("--results", help="campaign_results.json (default: <campaign root>/campaign_results.json)")
    _common(overview)

    runtime = views.add_parser("runtime", help="Wall time distribution and wall time against system size")
    runtime.add_argument("index", help="campaign_index.json or its folder")
    _common(runtime)

    exchange = views.add_parser("exchange", help="Mean-field T_c and damping per material of an exchange stage")
    exchange.add_argument("stage", help="exchange_stage_manifest.json or its folder")
    _common(exchange)


def plot_campaign(args: argparse.Namespace) -> int:
    """Dispatch ``rsutil viz campaign status|overview|runtime|exchange``."""

    view = args.campaign_view
    if view == "status":
        from rsutil.campaign.exchange_stage import ExchangeStageError

        try:
            path = _run_status(args)
        except ExchangeStageError as exc:
            raise ValueError(str(exc)) from exc
    elif view == "overview":
        path = _run_overview(args)
    elif view == "runtime":
        path = _run_runtime(args)
    elif view == "exchange":
        from rsutil.campaign.exchange_stage import ExchangeStageError

        try:
            path = _run_exchange(args)
        except ExchangeStageError as exc:
            raise ValueError(str(exc)) from exc
    else:  # pragma: no cover - argparse restricts the choices
        raise ValueError(f"unknown campaign view: {view}")
    print(f"saved {path}")
    return 0


def _destination(args: argparse.Namespace, root: Path, view: str) -> Path:
    return Path(args.output).expanduser() if args.output else root / f"campaign_{view}.png"


def _load_index(value: str):
    from rsutil.campaign.ht17 import _load_index as load

    return load(value)


def _run_status(args: argparse.Namespace) -> Path:
    from rsutil.campaign import status_campaign, status_exchange_stage

    index, root, _ = _load_index(args.index)
    reports = [("SCF runs", status_campaign(index, campaign_root=root).to_dict())]
    if args.stage:
        reports.append(("Exchange jobs", status_exchange_stage(args.stage).to_dict()))
    return plot_status(reports, _destination(args, root, "status"),
                       title=f"Campaign {index.campaign_name}", dpi=args.dpi)


def _run_overview(args: argparse.Namespace) -> Path:
    index, root, _ = _load_index(args.index)
    results_path = Path(args.results).expanduser() if args.results else root / "campaign_results.json"
    if not results_path.is_file():
        raise ValueError(
            f"{results_path} not found; run `rsutil campaign collect {root}` first or pass --results"
        )
    results = json.loads(results_path.read_text(encoding="utf-8"))
    scf = _scf_metrics(root, results.get("entries", []))
    return plot_overview(results, _destination(args, root, "overview"), scf_metrics=scf,
                         title=f"Campaign {index.campaign_name}", dpi=args.dpi)


def _run_runtime(args: argparse.Namespace) -> Path:
    from rsutil.campaign import status_campaign

    index, root, _ = _load_index(args.index)
    report = status_campaign(index, campaign_root=root).to_dict()
    resources = {entry.entry_id: dict(entry.resources) for entry in index.entries}
    rows = runtime_rows(report, root, resources)
    return plot_runtime(rows, _destination(args, root, "runtime"),
                        title=f"Campaign {index.campaign_name}", dpi=args.dpi)


def _run_exchange(args: argparse.Namespace) -> Path:
    from rsutil.campaign import status_exchange_stage
    from rsutil.campaign.exchange_stage import _load_stage

    _, stage_root, _ = _load_stage(args.stage)
    report = status_exchange_stage(args.stage).to_dict()
    rows, skipped = exchange_rows(report, stage_root)
    if skipped:
        print(f"warning: skipped {len(skipped)} material(s) with incomplete exchange jobs: "
              + ", ".join(skipped), file=sys.stderr)
    return plot_exchange_summary(rows, _destination(args, stage_root, "exchange"), skipped=skipped,
                                 title=f"Exchange stage {report.get('campaign_name', '')}".strip(),
                                 dpi=args.dpi)


# --------------------------------------------------------------------------
# status
# --------------------------------------------------------------------------

def plot_status(reports: Sequence[tuple[str, Mapping[str, Any]]] | Mapping[str, Any], destination: Path, *,
                title: str = "Campaign status", dpi: int = 200) -> Path:
    """Counts per status plus an entry grid in array order, one row per report.

    ``reports`` is a list of ``(name, report_dict)``; a single status report
    dictionary is also accepted.
    """

    from ._common import INK, INK_SECONDARY, require_matplotlib, save_figure, style_axes

    if isinstance(reports, Mapping):
        reports = [("Entries", reports)]
    reports = [(name, report) for name, report in reports if report.get("entries")]
    if not reports:
        raise ValueError("status report has no entries")
    plt = require_matplotlib()
    heights = []
    for _, report in reports:
        statuses = len({entry["status"] for entry in report["entries"]})
        rows = math.ceil(len(report["entries"]) / _grid_columns(len(report["entries"])))
        heights.append(max(statuses * 0.42 + 0.6, rows * 0.28 + 0.9))
    fig, axes = plt.subplots(len(reports), 2, figsize=(11, sum(heights) + 0.8),
                             gridspec_kw={"width_ratios": [1, 1.25], "height_ratios": heights}, squeeze=False)
    for row, (name, report) in enumerate(reports):
        entries = sorted(report["entries"], key=lambda entry: int(entry.get("array_index", 0)))
        counts = Counter(entry["status"] for entry in entries)
        order = _ordered_statuses(list(counts))

        ax = axes[row, 0]
        y = np.arange(len(order))[::-1]
        values = [counts[status] for status in order]
        ax.barh(y, values, color=[status_color(status) for status in order], height=0.62,
                edgecolor="white", linewidth=1)
        ax.set_yticks(y, [status_label(status) for status in order])
        ax.tick_params(axis="y", length=0, labelcolor=INK)
        for position, value in zip(y, values):
            ax.annotate(str(value), xy=(value, position), xytext=(4, 0), textcoords="offset points",
                        va="center", color=INK, fontsize=9)
        ax.set_xlim(0, max(values) * 1.15 + 0.5)
        ax.xaxis.get_major_locator().set_params(integer=True)
        ax.set_title(f"{name}: {len(entries)} total", loc="left", weight="bold")
        style_axes(ax, grid="x")

        ax = axes[row, 1]
        _waffle(ax, entries)
        valid = counts.get("COMPLETED_VALID", 0)
        ax.set_title(f"{valid}/{len(entries)} valid — grid in array order", loc="left",
                     color=INK_SECONDARY, fontsize=10)
    fig.suptitle(title, x=0.01, ha="left", weight="bold", color=INK)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


def _grid_columns(count: int) -> int:
    return int(min(40, max(10, math.ceil(math.sqrt(count * 3)))))


def _waffle(ax, entries: Sequence[Mapping[str, Any]]) -> None:
    from matplotlib.patches import Rectangle

    from ._common import INK_SECONDARY

    columns = _grid_columns(len(entries))
    rows = math.ceil(len(entries) / columns)
    for position, entry in enumerate(entries):
        column, line = position % columns, position // columns
        ax.add_patch(Rectangle((column + 0.06, rows - line - 1 + 0.06), 0.88, 0.88,
                               facecolor=status_color(entry["status"]), edgecolor="none"))
    ax.set_xlim(0, columns)
    ax.set_ylim(0, rows)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([index + 0.5 for index in range(rows)][::-1],
                  [str(index * columns) for index in range(rows)])
    ax.tick_params(axis="y", length=0, labelcolor=INK_SECONDARY, labelsize=7)
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)


# --------------------------------------------------------------------------
# overview
# --------------------------------------------------------------------------

def _quantity_value(value: Any) -> float | None:
    if isinstance(value, Mapping):
        value = value.get("value")
    if isinstance(value, (list, tuple)):
        try:
            return float(np.linalg.norm(np.asarray(value, dtype=float)))
        except (TypeError, ValueError):
            return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _quantity_unit(entries: Sequence[Mapping[str, Any]], field: str) -> str:
    for entry in entries:
        quantity = entry.get("summary", {}).get(field)
        if isinstance(quantity, Mapping) and quantity.get("unit"):
            return str(quantity["unit"])
    return ""


def _scf_metrics(root: Path, entries: Sequence[Mapping[str, Any]]) -> dict[str, dict[str, float]]:
    from .plot_scf import find_scf_log, parse_scf_log

    metrics: dict[str, dict[str, float]] = {}
    for entry in entries:
        run_path = entry.get("run_path")
        if not run_path:
            continue
        log = find_scf_log(root / run_path)
        if log is None:
            continue
        try:
            trace = parse_scf_log(log)
        except OSError:
            continue
        if trace.iterations:
            metrics[entry["entry_id"]] = {"iterations": float(trace.iterations),
                                          "final_diff": float(trace.final_diff)}
    return metrics


def overview_metrics(results: Mapping[str, Any], scf_metrics: Mapping[str, Mapping[str, float]] | None = None
                     ) -> list[tuple[str, bool, list[tuple[str, float]]]]:
    """``(axis label, log scale, [(entry name, value)])`` for each metric with data."""

    entries = results.get("entries", [])
    scf_metrics = scf_metrics or {}

    def summary_values(field: str, fallback: str | None = None) -> list[tuple[str, float]]:
        values = []
        for entry in entries:
            summary = entry.get("summary") or {}
            value = _quantity_value(summary.get(field))
            if value is None and fallback:
                value = _quantity_value(summary.get(fallback))
            if value is not None:
                values.append((entry.get("name", entry.get("entry_id", "?")), abs(value) if fallback else value))
        return values

    def scf_values(key: str) -> list[tuple[str, float]]:
        return [(entry.get("name", entry["entry_id"]), scf_metrics[entry["entry_id"]][key])
                for entry in entries if entry.get("entry_id") in scf_metrics]

    fermi_unit = _quantity_unit(entries, "fermi_energy")
    spin_unit = _quantity_unit(entries, "total_spin_moment")
    orbital_unit = _quantity_unit(entries, "total_orbital_moment")
    metrics = [
        (f"Fermi energy{f' ({fermi_unit})' if fermi_unit else ''}", False, summary_values("fermi_energy")),
        (f"|spin moment|{f' ({spin_unit})' if spin_unit else ''}", False,
         summary_values("total_spin_moment_norm", "total_spin_moment")),
        (f"|orbital moment|{f' ({orbital_unit})' if orbital_unit else ''}", False,
         summary_values("total_orbital_moment_norm", "total_orbital_moment")),
        ("SCF iterations", False, scf_values("iterations")),
        ("Final charge difference", True, scf_values("final_diff")),
    ]
    return [metric for metric in metrics if metric[2]]


def plot_overview(results: Mapping[str, Any], destination: Path, *,
                  scf_metrics: Mapping[str, Mapping[str, float]] | None = None,
                  title: str = "Campaign overview", max_labels: int = 6, dpi: int = 200) -> Path:
    """One strip plot per metric; robust outliers highlighted and named."""

    from ._common import CATEGORICAL, INK, INK_SECONDARY, require_matplotlib, robust_outliers, save_figure, style_axes

    metrics = overview_metrics(results, scf_metrics)
    if not metrics:
        raise ValueError("collected results contain no numeric summaries to plot")
    plt = require_matplotlib()
    fig, axes = plt.subplots(len(metrics), 1, figsize=(8, 1.45 * len(metrics) + 0.9), squeeze=False)
    rng = np.random.default_rng(0)
    for ax, (label, log_scale, items) in zip(axes[:, 0], metrics):
        names = [name for name, _ in items]
        values = np.asarray([value for _, value in items], dtype=float)
        if log_scale:
            positive = values > 0
            names = [name for name, keep in zip(names, positive) if keep]
            values = values[positive]
        scored = np.log10(values) if log_scale else values
        outliers = robust_outliers(scored)
        jitter = rng.uniform(-0.28, 0.28, size=len(values))
        ax.scatter(values[~outliers], jitter[~outliers], s=18, color=CATEGORICAL[0], alpha=0.75,
                   edgecolors="white", linewidths=0.4, zorder=3)
        ax.scatter(values[outliers], jitter[outliers], s=30, color=CATEGORICAL[1],
                   edgecolors="white", linewidths=0.5, zorder=4)
        flagged = np.flatnonzero(outliers)
        flagged = flagged[np.argsort(-np.abs(scored[flagged] - np.median(scored)))][:max_labels]
        for count, position in enumerate(flagged):
            ax.annotate(names[position], xy=(values[position], jitter[position]),
                        xytext=(0, 7 if count % 2 == 0 else -9), textcoords="offset points",
                        ha="center", va="center", fontsize=7.5, color=INK)
        if log_scale:
            ax.set_xscale("log")
        ax.set_ylim(-0.75, 0.75)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        note = f"  n = {len(values)}" + (f", {int(outliers.sum())} outlier(s)" if outliers.any() else "")
        ax.set_title(label + note, loc="left", fontsize=9.5, color=INK)
        ax.ticklabel_format(axis="x", useOffset=False) if not log_scale else None
        style_axes(ax, grid="x")
    fig.suptitle(title, x=0.01, ha="left", weight="bold", color=INK)
    fig.text(0.99, 0.005, "orange: robust outlier (|modified z| > 3.5)", ha="right",
             color=INK_SECONDARY, fontsize=7.5)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


# --------------------------------------------------------------------------
# runtime
# --------------------------------------------------------------------------

def _parse_time(value: Any) -> datetime | None:
    if not isinstance(value, str) or not value:
        return None
    try:
        return datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None


_SLURM_TIME_RE = re.compile(r"^(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?$")


def parse_slurm_time(value: Any) -> float | None:
    """Slurm time limit (``MM``, ``HH:MM:SS``, ``D-HH[:MM[:SS]]``) in hours."""

    if value is None:
        return None
    match = _SLURM_TIME_RE.match(str(value).strip())
    if not match:
        return None
    days, first, second, third = match.groups()
    if days is None and second is None:
        return int(first) / 60.0  # bare minutes
    if days is None and third is None:
        hours, minutes, seconds = 0, int(first), int(second)  # MM:SS
    else:
        hours, minutes, seconds = int(first), int(second or 0), int(third or 0)
    return (int(days or 0) * 24 + hours) + minutes / 60.0 + seconds / 3600.0


def _site_count(run_dir: Path) -> int | None:
    path = run_dir / "lattice.nml"
    if not path.is_file():
        return None
    try:
        import f90nml

        lattice = f90nml.read(str(path))["lattice"]
    except Exception:
        return None
    for key in ("ntot", "nrec"):
        if key in lattice:
            try:
                return int(lattice[key])
            except (TypeError, ValueError):
                pass
    crd = lattice.get("crd")
    return len(crd) if isinstance(crd, list) and crd and isinstance(crd[0], list) else None


def runtime_rows(report: Mapping[str, Any], root: Path,
                 resources: Mapping[str, Mapping[str, Any]] | None = None) -> list[dict[str, Any]]:
    """Wall time, site count and requested time for each executed entry."""

    resources = resources or {}
    rows = []
    for entry in report.get("entries", []):
        evidence = entry.get("execution_evidence") or {}
        run_dir = root / entry.get("run_path", "")
        if not (evidence.get("started_at") and evidence.get("finished_at")):
            path = run_dir / "rsutil_execution.json"
            if path.is_file():
                try:
                    evidence = {**json.loads(path.read_text(encoding="utf-8")), **evidence}
                except (OSError, ValueError):
                    pass
        start, finish = _parse_time(evidence.get("started_at")), _parse_time(evidence.get("finished_at"))
        if start is None or finish is None:
            continue
        rows.append({
            "name": entry.get("name", entry.get("entry_id", "?")),
            "status": entry.get("status", "UNKNOWN"),
            "hours": max((finish - start).total_seconds(), 0.0) / 3600.0,
            "sites": _site_count(run_dir),
            "requested_hours": parse_slurm_time((resources.get(entry.get("entry_id"), {}) or {}).get("time")),
        })
    return rows


def plot_runtime(rows: Sequence[Mapping[str, Any]], destination: Path, *,
                 title: str = "Campaign runtime", max_labels: int = 8, dpi: int = 200) -> Path:
    """ECDF of wall time with requested limits, and wall time vs site count."""

    from ._common import CATEGORICAL, INK, INK_SECONDARY, STATUS_CRITICAL, require_matplotlib, save_figure, style_axes

    if not rows:
        raise ValueError(
            "no entry has both started_at and finished_at execution timestamps; "
            "runtime needs runs executed through the rendered Slurm array"
        )
    plt = require_matplotlib()
    has_sites = any(row.get("sites") for row in rows)
    fig, axes = plt.subplots(1, 2 if has_sites else 1, figsize=(11 if has_sites else 6.5, 4.2), squeeze=False)
    axes = axes[0]
    hours = np.sort(np.asarray([row["hours"] for row in rows], dtype=float))
    ecdf = np.arange(1, len(hours) + 1) / len(hours)

    ax = axes[0]
    ax.step(np.concatenate([[0.0], hours]), np.concatenate([[0.0], ecdf]), where="post",
            color=CATEGORICAL[0], lw=2)
    limits = sorted({row["requested_hours"] for row in rows if row.get("requested_hours")})
    for limit in limits:
        ax.axvline(limit, color=INK_SECONDARY, lw=0.9)
        ax.annotate(f"requested {limit:g} h", xy=(limit, 0.02), xytext=(-3, 0), textcoords="offset points",
                    rotation=90, ha="right", va="bottom", fontsize=8, color=INK_SECONDARY)
    ax.set_xlim(0, max([hours[-1], *limits]) * 1.05 or 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Wall time (h)")
    ax.set_ylabel("Fraction of runs finished")
    median = float(np.median(hours))
    ax.set_title(f"{len(hours)} runs — median {median:.2g} h, max {hours[-1]:.2g} h",
                 loc="left", weight="bold")
    style_axes(ax)

    if has_sites:
        ax = axes[1]
        ok = [row for row in rows if row.get("sites") and row["status"] != "FAILED"]
        failed = [row for row in rows if row.get("sites") and row["status"] == "FAILED"]
        if ok:
            ax.scatter([row["sites"] for row in ok], [row["hours"] for row in ok], s=22,
                       color=CATEGORICAL[0], alpha=0.8, edgecolors="white", linewidths=0.4, label="finished")
        if failed:
            ax.scatter([row["sites"] for row in failed], [row["hours"] for row in failed], s=30,
                       color=STATUS_CRITICAL, marker="X", edgecolors="white", linewidths=0.4, label="failed")
        for limit in limits:
            ax.axhline(limit, color=INK_SECONDARY, lw=0.9)
            ax.annotate(f"requested {limit:g} h", xy=(1, limit), xycoords=("axes fraction", "data"),
                        xytext=(-2, 3), textcoords="offset points", ha="right", va="bottom",
                        fontsize=8, color=INK_SECONDARY)
        if failed:
            _label_points(ax, [(row["sites"], row["hours"], row["name"]) for row in failed],
                          max_labels=max_labels)
        ax.set_xlabel("Number of sites (ntot / nrec)")
        ax.set_ylabel("Wall time (h)")
        ax.set_title("Wall time vs system size", loc="left", weight="bold")
        if failed:
            ax.legend(fontsize=8, loc="upper left")
        style_axes(ax)
    fig.suptitle(title, x=0.01, ha="left", weight="bold", color=INK)
    fig.tight_layout()
    return save_figure(fig, destination, dpi=dpi)


def _label_points(ax, points: Sequence[tuple[float, float, str]], *, max_labels: int = 8) -> None:
    """Name points without overlapping labels; extra names are counted, not drawn."""

    from ._common import INK, INK_SECONDARY

    ax.figure.canvas.draw()
    to_axes = ax.transAxes.inverted()
    occupied: list[tuple[float, float]] = []
    skipped = 0
    for x, y, name in points:
        fx, fy = to_axes.transform(ax.transData.transform((x, y)))
        for dy in (0.045, -0.045, 0.09, -0.09):
            spot = (fx + 0.01, fy + dy)
            if all(abs(spot[0] - ox) > 0.12 or abs(spot[1] - oy) > 0.04 for ox, oy in occupied):
                break
        else:
            skipped += 1
            continue
        if len(occupied) >= max_labels:
            skipped += 1
            continue
        occupied.append(spot)
        ax.annotate(name, xy=(x, y), xytext=spot, textcoords="axes fraction", fontsize=7.5, color=INK,
                    va="center", arrowprops={"arrowstyle": "-", "color": INK_SECONDARY, "lw": 0.5,
                                             "shrinkA": 0, "shrinkB": 2})
    if skipped:
        ax.annotate(f"+{skipped} more failed", xy=(0.99, 0.02), xycoords="axes fraction", ha="right",
                    fontsize=7.5, color=INK_SECONDARY)


# --------------------------------------------------------------------------
# exchange
# --------------------------------------------------------------------------

def exchange_rows(report: Mapping[str, Any], stage_root: Path) -> tuple[list[dict[str, Any]], list[str]]:
    """Mean-field T_c, J0 and alpha per parent material of an exchange stage."""

    from .exchange_tables import load_damping_pairs, load_exchange_pairs, mean_field_tc, site_sums

    jobs: dict[str, list[Mapping[str, Any]]] = {}
    for entry in report.get("entries", []):
        jobs.setdefault(entry.get("parent_name") or entry.get("parent_entry_id", "?"), []).append(entry)
    rows, skipped = [], []
    for parent, entries in sorted(jobs.items()):
        if any(entry.get("status") != "COMPLETED_VALID" for entry in entries):
            skipped.append(parent)
            continue
        origins = []
        for entry in sorted(entries, key=lambda item: str(item.get("atom_path", ""))):
            directory = stage_root / entry["atom_path"]
            origins.append((directory.name, directory))
        try:
            pairs = load_exchange_pairs(origins)
            tc, _, sublattices = mean_field_tc(pairs)
        except (OSError, ValueError) as exc:
            print(f"warning: {parent}: {exc}", file=sys.stderr)
            skipped.append(parent)
            continue
        j0 = site_sums(pairs, "J")
        alpha = None
        try:
            damping = load_damping_pairs(origins)
            sums = site_sums(damping, "alpha")
            if sums:
                alpha = float(np.mean(list(sums.values())))
        except (OSError, ValueError) as exc:
            print(f"warning: {parent}: damping skipped: {exc}", file=sys.stderr)
        rows.append({
            "name": parent,
            "tc": tc,
            "j0": j0,
            "sublattices": sublattices,
            "alpha": alpha,
        })
    return rows, skipped


def plot_exchange_summary(rows: Sequence[Mapping[str, Any]], destination: Path, *,
                          skipped: Sequence[str] = (), title: str = "Exchange stage",
                          dpi: int = 200) -> Path:
    """Ranked T_c^MFA per material and, when available, site-averaged alpha."""

    from ._common import CATEGORICAL, INK, INK_SECONDARY, require_matplotlib, save_figure, style_axes

    if not rows:
        raise ValueError("no material has a complete set of exchange jobs to summarize"
                         + (f" (incomplete: {', '.join(skipped)})" if skipped else ""))
    plt = require_matplotlib()
    ordered = sorted(rows, key=lambda row: row["tc"])
    has_alpha = any(row.get("alpha") is not None for row in ordered)
    height = max(2.6, 0.36 * len(ordered) + 1.6)
    fig, axes = plt.subplots(1, 2 if has_alpha else 1, figsize=(11 if has_alpha else 7, height),
                             sharey=True, squeeze=False)
    axes = axes[0]
    y = np.arange(len(ordered))
    names = [row["name"] for row in ordered]

    ax = axes[0]
    values = [row["tc"] for row in ordered]
    ax.barh(y, values, color=CATEGORICAL[0], height=0.62)
    for position, value in zip(y, values):
        ax.annotate(f"{value:.0f} K", xy=(max(value, 0), position), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8.5, color=INK)
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.set_xlim(min(0, min(values) * 1.1), max(max(values) * 1.18, 1))
    ax.set_xlabel(r"$T_c^\mathrm{MFA}$ (K)")
    ax.set_title(r"Mean-field $T_c$ per material", loc="left", weight="bold")
    style_axes(ax, grid="x")

    if has_alpha:
        ax = axes[1]
        alpha = [row.get("alpha") for row in ordered]
        present = [(position, value) for position, value in zip(y, alpha) if value is not None]
        ax.barh([p for p, _ in present], [v for _, v in present], color=CATEGORICAL[0], height=0.62)
        for position, value in present:
            ax.annotate(f"{value:.2e}", xy=(value, position), xytext=(4, 0), textcoords="offset points",
                        va="center", fontsize=8.5, color=INK)
        for position, value in zip(y, alpha):
            if value is None:
                ax.annotate("no damping output", xy=(0, position), xytext=(4, 0), textcoords="offset points",
                            va="center", fontsize=8, color=INK_SECONDARY)
        top = max((v for _, v in present), default=1.0)
        ax.set_xlim(0, top * 1.3)
        ax.set_xlabel(r"Site-averaged $\alpha_i$ (incl. onsite)")
        ax.set_title(r"Gilbert damping per material", loc="left", weight="bold")
        ax.tick_params(axis="y", length=0)
        style_axes(ax, grid="x")
    suptitle = title
    if skipped:
        suptitle += f" — {len(skipped)} incomplete material(s) not shown"
    fig.suptitle(suptitle, x=0.01, ha="left", weight="bold", color=INK)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.text(0.01, 0.01,
             r"Mean-field estimate $T_c = \frac{2}{3}\,\lambda_\mathrm{max}(J_0)/k_B$ over RS-type sublattices, "
             r"convention $H = -\sum_{i\neq j} J_{ij}\,\mathbf{e}_i\cdot\mathbf{e}_j$, $J$ in mRy",
             ha="left", va="bottom", fontsize=8, color=INK_SECONDARY)
    return save_figure(fig, destination, dpi=dpi)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_plot_campaign_arguments(parser)
    args = parser.parse_args(argv)
    try:
        return plot_campaign(args)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 1


if __name__ == "__main__":
    sys.exit(main())
