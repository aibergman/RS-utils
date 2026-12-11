"""``rsutil slc``: plan, prepare, advance, render-slurm, status and collect an SLC stage."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any


def _load_config(path: str) -> Any:
    from .config import SLCConfig

    return SLCConfig.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def _error(exc: BaseException) -> int:
    print(f"ERROR: {exc}", file=sys.stderr)
    return 1


def run_plan(args) -> int:
    from .generator import plan_stage

    try:
        _host, plan, manifest = plan_stage(args.host, _load_config(args.config))
    except Exception as exc:
        return _error(exc)
    counts: dict[str, int] = {}
    for job in manifest["jobs"]:
        counts[job["phase"]] = counts.get(job["phase"], 0) + 1
    print(f"space group {plan.space_group['international']} ({plan.space_group['number']}), stage {manifest['stage_id']}")
    for axis in plan.axes:
        images = ", ".join(str(item["image_name"]) for item in axis.coset_ops) or "-"
        print(f"spin axis {axis.sqa_id} {list(axis.axis)}: inner group {axis.inner_group} (order {axis.inner_group_order}); maps onto {images}")
        for site in plan.site_specs(axis.sqa_id):
            directions = "; ".join(
                f"{spec.disp_id} {list(spec.direction)}{' (±u equivalent)' if spec.neg_u_equivalent else ''}"
                for spec in site.displacements
            )
            print(f"  site k{site.site} orbit {list(site.orbit)}: {directions}")
    print("jobs: " + ", ".join(f"{phase} {count}" for phase, count in counts.items()))
    return 0


def run_prepare(args) -> int:
    from .generator import prepare_slc_stage

    try:
        result = prepare_slc_stage(args.host, _load_config(args.config), args.destination)
    except Exception as exc:
        return _error(exc)
    print(json.dumps(result.to_dict(), indent=2) if args.json else f"SLC stage {result.stage_id}: {result.manifest_path}")
    if not args.json:
        print("jobs: " + ", ".join(f"{phase} {count}" for phase, count in result.counts.items()) + f"; materialized now: {len(result.materialized)}")
    return 0


def run_advance(args) -> int:
    from .generator import advance_slc_stage

    try:
        created = advance_slc_stage(args.stage, accept_not_converged=args.accept_not_converged)
    except Exception as exc:
        return _error(exc)
    print(f"materialized {len(created)} job(s)")
    return 0


def run_render(args) -> int:
    from .generator import render_slc_slurm

    resources = {}
    for item in args.resource or ():
        key, _, value = item.partition("=")
        if not key or not value:
            return _error(ValueError(f"--resource expects KEY=VALUE, got {item!r}"))
        resources[key] = value
    try:
        result = render_slc_slurm(
            args.stage,
            phase=args.phase,
            executable=args.executable,
            launcher=args.launcher,
            only_pending=not args.all,
            job_name=args.job_name,
            partition=args.partition,
            account=args.account,
            time_limit=args.time,
            resources=resources,
            environment_preamble=args.env_preamble,
        )
    except Exception as exc:
        return _error(exc)
    print(f"{result.phase}: {result.array_size} task(s); run list {result.run_list_path}; script {result.script_path}")
    return 0


def run_status(args) -> int:
    from .parser import stage_status, summarize_status

    try:
        statuses = stage_status(args.stage, phase=args.phase)
    except Exception as exc:
        return _error(exc)
    if args.json:
        print(json.dumps([item.to_dict() for item in statuses], indent=2))
        return 0
    for phase, counts in summarize_status(statuses).items():
        print(f"{phase}: " + ", ".join(f"{state} {count}" for state, count in counts.items() if count))
    for item in statuses:
        if item.state != "converged" or args.verbose:
            note = "; ".join(item.messages)
            print(f"  {item.phase}\t{item.state}\t{item.path}\t{note}")
    return 0


def run_collect(args) -> int:
    from .export import save_hdf5, validation_report, write_uppasd_mml
    from .tensor import SLCTensor

    try:
        tensor = SLCTensor.from_stage(
            args.stage, allow_partial=args.allow_partial, accept_not_converged=args.accept_not_converged
        )
        if args.enforce_asr:
            tensor.enforce_asr(args.enforce_asr)
        report = tensor.validate()
        text = validation_report(tensor, report)
        if args.output:
            save_hdf5(tensor, args.output)
        if args.uppasd:
            directory = Path(args.uppasd)
            directory.mkdir(parents=True, exist_ok=True)
            write_uppasd_mml(tensor, directory / "mmlfile")
            write_uppasd_mml(tensor, directory / "mmlfile_diag", diag=True)
        if args.report:
            Path(args.report).write_text(text, encoding="utf-8")
    except Exception as exc:
        return _error(exc)
    print(text, end="")
    return 0 if report.passed else 2


def create_slc_parser(subparsers) -> Any:
    parser = subparsers.add_parser("slc", help="Finite-displacement spin-lattice coupling stage (sECA/ECA)")
    commands = parser.add_subparsers(dest="slc_command", required=True)

    plan = commands.add_parser("plan", help="Print the symmetry plan and job counts (writes nothing)")
    plan.add_argument("host", help="Converged bulk host directory")
    plan.add_argument("--config", required=True, help="SLC configuration JSON (SLCConfig fields)")
    plan.set_defaults(func=run_plan)

    prepare = commands.add_parser("prepare", help="Write the stage manifest and the jobs that are ready")
    prepare.add_argument("host", help="Converged bulk host directory")
    prepare.add_argument("--config", required=True, help="SLC configuration JSON (SLCConfig fields)")
    prepare.add_argument("--destination", default="slc-stage", help="Parent directory of <stage_id>/")
    prepare.add_argument("--json", action="store_true")
    prepare.set_defaults(func=run_prepare)

    advance = commands.add_parser("advance", help="Materialize jobs whose parents converged")
    advance.add_argument("stage", help="Stage directory or slc_manifest.json")
    advance.add_argument("--accept-not-converged", action="store_true",
                         help="Also branch from parents with valid outputs whose SCF ended converged=F (recorded)")
    advance.set_defaults(func=run_advance)

    render = commands.add_parser("render-slurm", aliases=["render"], help="Render a Slurm array for one phase")
    render.add_argument("stage")
    render.add_argument("--phase", required=True, choices=["host_axis", "reference", "displaced"])
    render.add_argument("--executable", required=True)
    render.add_argument("--launcher")
    render.add_argument("--all", action="store_true", help="Include converged jobs (default: pending jobs only)")
    render.add_argument("--job-name")
    render.add_argument("--partition")
    render.add_argument("--account")
    render.add_argument("--time")
    render.add_argument("--resource", action="append", metavar="KEY=VALUE")
    render.add_argument("--env-preamble")
    render.set_defaults(func=run_render)

    status = commands.add_parser("status", help="Classify jobs from files (scheduler not queried)")
    status.add_argument("stage")
    status.add_argument("--phase", choices=["host_axis", "reference", "displaced"])
    status.add_argument("--json", action="store_true")
    status.add_argument("--verbose", action="store_true")
    status.set_defaults(func=run_status)

    collect = commands.add_parser("collect", help="Build, validate and export the spin-lattice tensor")
    collect.add_argument("stage")
    collect.add_argument("--output", help="HDF5 output path")
    collect.add_argument("--report", help="Text validation report path")
    collect.add_argument("--uppasd", help="Directory for UppASD mml-style files")
    collect.add_argument("--enforce-asr", choices=["uniform", "self_site"])
    collect.add_argument("--allow-partial", action="store_true")
    collect.add_argument("--accept-not-converged", action="store_true",
                         help="Use runs with valid outputs whose SCF ended converged=F (listed in the diagnostics)")
    collect.set_defaults(func=run_collect)
    return parser


__all__ = ["create_slc_parser"]
