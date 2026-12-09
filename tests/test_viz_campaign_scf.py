"""SCF convergence and campaign monitoring plots."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")
import matplotlib

matplotlib.use("Agg")

from rsutil.viz.plot_campaign import (  # noqa: E402
    exchange_rows,
    overview_metrics,
    parse_slurm_time,
    plot_exchange_summary,
    plot_overview,
    plot_runtime,
    plot_status,
    runtime_rows,
    status_color,
)
from rsutil.viz.plot_scf import find_scf_log, parse_scf_log, plot_scf  # noqa: E402


ESC = "\x1b"


def _log_line(text: str) -> str:
    return f"[Dec  8 2025 09:01:32.062] [self.f90:777]   {ESC}[1m{ESC}[32m<info> {ESC}[0m{ESC}[0m{text}\n"


def _write_log(path: Path, diffs: list[float], *, converged: bool, moments=(2.2, 0.3)) -> Path:
    lines = []
    for step, diff in enumerate(diffs, start=1):
        lines.append(_log_line(f"Perform recursion at step {step}"))
        lines.append(_log_line(f"Free Fermi energy: {-0.08 - 0.001 * step:.6f}"))
        for atom, moment in enumerate(moments, start=1):
            lines.append(_log_line(f"Spin moment of atom   {atom} is   {moment + 0.01 * step:.6f}"))
            lines.append(_log_line(f"Spin moment projections of atom   {atom} is 0.0 0.0 {-moment:.6f}"))
        last = step == len(diffs)
        if last and converged:
            lines.append(_log_line(f"Converged!{diff:.10f}"))
        else:
            lines.append(_log_line(f"Not converged! Diff= {diff:.10f}"))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lines), encoding="utf-8")
    return path


def test_parse_scf_log_reads_iterations_moments_and_state(tmp_path: Path) -> None:
    log = _write_log(tmp_path / "run" / "out.scf", [1e-2, 1e-4, 1e-7], converged=True)
    trace = parse_scf_log(log)
    assert trace.iterations == 3
    assert trace.converged is True
    assert trace.diff == pytest.approx([1e-2, 1e-4, 1e-7])
    assert trace.fermi_kind == "Free Fermi energy"
    assert trace.fermi == pytest.approx([-0.081, -0.082, -0.083])
    assert sorted(trace.spin_moments) == [1, 2]
    assert trace.spin_moments[1] == pytest.approx([2.21, 2.22, 2.23])
    assert find_scf_log(log.parent) == log

    unfinished = parse_scf_log(_write_log(tmp_path / "b" / "out.cold", [0.05, 0.04], converged=False))
    assert unfinished.converged is False
    assert unfinished.final_diff == pytest.approx(0.04)


def test_parse_prefers_plain_fermi_energy(tmp_path: Path) -> None:
    path = tmp_path / "out.scf"
    path.write_text(
        "Free Fermi energy: -0.1\nFermi energy: -0.2\nNot converged! Diff= 0.1\n"
        "Free Fermi energy: -0.1\nFermi energy: -0.25\nConverged!0.001\n",
        encoding="utf-8",
    )
    trace = parse_scf_log(path)
    assert trace.fermi_kind == "Fermi energy"
    assert trace.fermi == pytest.approx([-0.2, -0.25])


def test_plot_scf_single_and_overlay(tmp_path: Path) -> None:
    single = _write_log(tmp_path / "a" / "out.scf", [1e-2, 1e-5, 1e-8], converged=True).parent
    args = argparse.Namespace(folders=[str(single)], campaign=None, output=None, tolerance=1e-7, dpi=60)
    assert plot_scf(args) == 0
    assert (single / "scf_convergence.png").is_file()

    other = _write_log(tmp_path / "b" / "out.scf", [1e-1, 5e-2, 6e-2], converged=False).parent
    output = tmp_path / "overlay.png"
    args = argparse.Namespace(folders=[str(single), str(other)], campaign=None, output=str(output),
                              tolerance=None, dpi=60)
    assert plot_scf(args) == 0
    assert output.is_file()


def _status_report(statuses: list[str]) -> dict:
    return {
        "campaign_name": "demo",
        "entries": [
            {"array_index": index, "entry_id": f"id{index}", "name": f"run{index}",
             "run_path": f"runs/run{index}", "status": status, "execution_evidence": None}
            for index, status in enumerate(statuses)
        ],
    }


def test_status_colors_are_reserved_status_tokens() -> None:
    from rsutil.viz import _common

    assert status_color("COMPLETED_VALID") == _common.STATUS_GOOD
    assert status_color("FAILED") == _common.STATUS_CRITICAL
    assert status_color("COMPLETED_NOT_CONVERGED") == _common.STATUS_SERIOUS
    assert status_color("GENERATED") == _common.STATUS_NEUTRAL


def test_plot_status_from_dicts(tmp_path: Path) -> None:
    report = _status_report(["COMPLETED_VALID"] * 20 + ["FAILED", "COMPLETED_NOT_CONVERGED", "GENERATED"])
    stage = _status_report(["COMPLETED_VALID", "COMPLETED_INVALID"])
    path = plot_status([("SCF runs", report), ("Exchange jobs", stage)], tmp_path / "status.png", dpi=60)
    assert path.is_file()
    with pytest.raises(ValueError):
        plot_status({"entries": []}, tmp_path / "empty.png")


def test_overview_metrics_and_plot(tmp_path: Path) -> None:
    entries = []
    for index in range(12):
        moment = 2.2 + 0.01 * index if index != 11 else 9.0
        entries.append({
            "entry_id": f"id{index}", "name": f"run{index}", "run_path": f"runs/run{index}",
            "summary": {
                "fermi_energy": {"value": -0.1 - 0.001 * index, "unit": "Ry"},
                "total_spin_moment": {"value": [0.0, 0.0, moment], "unit": "mu_B"},
                "total_spin_moment_norm": moment,
                "total_orbital_moment": None,
                "total_orbital_moment_norm": None,
            },
        })
    results = {"entries": entries}
    scf = {f"id{index}": {"iterations": 10.0 + index, "final_diff": 1e-8} for index in range(12)}
    metrics = overview_metrics(results, scf)
    labels = [label for label, _, _ in metrics]
    assert labels[0] == "Fermi energy (Ry)"
    assert any(label.startswith("|spin moment|") for label in labels)
    assert not any(label.startswith("|orbital moment|") for label in labels)
    assert plot_overview(results, tmp_path / "overview.png", scf_metrics=scf, dpi=60).is_file()


def test_runtime_rows_and_plot(tmp_path: Path) -> None:
    assert parse_slurm_time("02:00:00") == pytest.approx(2.0)
    assert parse_slurm_time("1-12:00:00") == pytest.approx(36.0)
    assert parse_slurm_time("90") == pytest.approx(1.5)
    report = _status_report(["COMPLETED_VALID", "FAILED", "GENERATED"])
    for index, entry in enumerate(report["entries"][:2]):
        entry["execution_evidence"] = {
            "started_at": "2026-01-01T00:00:00+00:00",
            "finished_at": f"2026-01-01T0{index + 1}:30:00+00:00",
        }
        run = tmp_path / entry["run_path"]
        run.mkdir(parents=True)
        (run / "lattice.nml").write_text(f"&lattice\nntot = {10 * (index + 1)}\n/\n", encoding="utf-8")
    rows = runtime_rows(report, tmp_path, {"id0": {"time": "04:00:00"}})
    assert [row["hours"] for row in rows] == pytest.approx([1.5, 2.5])
    assert rows[0]["sites"] == 10 and rows[0]["requested_hours"] == pytest.approx(4.0)
    assert plot_runtime(rows, tmp_path / "runtime.png", dpi=60).is_file()
    with pytest.raises(ValueError, match="timestamps"):
        plot_runtime([], tmp_path / "none.png")


def _write_atom(directory: Path, j_nn: float) -> None:
    directory.mkdir(parents=True)
    # bcc-like single sublattice: 8 nearest and 6 next-nearest neighbours.
    rows = []
    for sx in (-0.5, 0.5):
        for sy in (-0.5, 0.5):
            for sz in (-0.5, 0.5):
                rows.append((sx, sy, sz, j_nn, 0.866025))
    for axis in range(3):
        for sign in (-1.0, 1.0):
            vector = [0.0, 0.0, 0.0]
            vector[axis] = sign
            rows.append((*vector, 0.1, 1.0))
    (directory / "jijso.out").write_text(
        "".join(f"  1  1  {x: .6f} {y: .6f} {z: .6f}  {j: .6f}  {r:.6f}\n" for x, y, z, j, r in rows),
        encoding="utf-8",
    )


def test_exchange_rows_and_summary(tmp_path: Path) -> None:
    _write_atom(tmp_path / "jobs" / "fe" / "Atom_1", 1.0)
    _write_atom(tmp_path / "jobs" / "co" / "Atom_1", 1.5)
    report = {"entries": [
        {"parent_name": "fe", "atom_path": "jobs/fe/Atom_1", "status": "COMPLETED_VALID"},
        {"parent_name": "co", "atom_path": "jobs/co/Atom_1", "status": "COMPLETED_VALID"},
        {"parent_name": "ni", "atom_path": "jobs/ni/Atom_1", "status": "GENERATED"},
    ]}
    rows, skipped = exchange_rows(report, tmp_path)
    assert skipped == ["ni"]
    by_name = {row["name"]: row for row in rows}
    # J0 = 8 * J1 + 6 * 0.1; T_c = 2/3 J0 * 157.8875 K/mRy
    assert by_name["fe"]["tc"] == pytest.approx(2 / 3 * 8.6 * 157.8875)
    assert by_name["co"]["tc"] > by_name["fe"]["tc"]
    assert plot_exchange_summary(rows, tmp_path / "exchange.png", skipped=skipped, dpi=60).is_file()


def test_status_view_end_to_end(tmp_path: Path) -> None:
    from rsutil.campaign import CampaignIndex, CampaignIndexEntry
    from rsutil.viz.plot_campaign import plot_campaign

    entries = []
    for name in ("alpha", "beta"):
        entry = CampaignIndexEntry(name[0] * 64, name, f"runs/{name}", f"runs/{name}/run_manifest.json",
                                   f"manifest-{name}")
        run = tmp_path / entry.run_path
        run.mkdir(parents=True)
        (run / "run_manifest.json").write_text(json.dumps({
            "schema_version": "rsutil-run-v1",
            "campaign": {"entry_id": entry.entry_id, "manifest_hash": entry.manifest_hash},
        }), encoding="utf-8")
        entries.append(entry)
    (tmp_path / "runs" / "beta" / "FAILED").write_text("", encoding="utf-8")
    index = CampaignIndex("campaign-id", "demo", "spec-hash", tuple(entries))
    (tmp_path / "campaign_index.json").write_text(json.dumps(index.to_dict()), encoding="utf-8")
    args = argparse.Namespace(campaign_view="status", index=str(tmp_path), stage=None, output=None, dpi=60)
    assert plot_campaign(args) == 0
    assert (tmp_path / "campaign_status.png").is_file()
