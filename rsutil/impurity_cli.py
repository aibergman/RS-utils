"""``rsutil impurity``: prepare, advance, render-slurm, status and collect an impurity stage."""

from __future__ import annotations

import json
import sys
from typing import Any


def _error(exc: BaseException) -> int:
    print(f"ERROR: {exc}", file=sys.stderr)
    return 1


def add_zone_arguments(parser) -> None:
    """Self-consistent zone and embedded-SCF options shared by ``setup impurity`` and ``impurity prepare``."""

    zone = parser.add_mutually_exclusive_group()
    zone.add_argument("--scf-radius", type=float, default=0.0,
                      help="Also make host sites within this radius (Å) of an impurity self-consistent")
    zone.add_argument("--scf-shells", type=int, default=0,
                      help="Also make the first N neighbour shells around the impurities self-consistent")
    parser.add_argument("--self-steps", type=int, default=100, help="Impurity SCF steps (default: 100)")
    parser.add_argument("--mixing-beta", type=float, default=0.1, help="Impurity mixing beta (default: 0.1)")
    parser.add_argument("--mixtype", choices=["linear", "broyden"], default=None,
                        help="Impurity mixing scheme (default: the host's)")


def _spec(args, **extra: Any):
    from .impurity import ImpuritySpec

    return ImpuritySpec(
        xyz=args.xyz,
        scf_radius=args.scf_radius,
        scf_shells=args.scf_shells,
        self_steps=args.self_steps,
        mixing_beta=args.mixing_beta,
        mixtype=args.mixtype,
        **extra,
    )


def run_prepare(args) -> int:
    from .impurity import prepare_impurity_stage

    try:
        spec = _spec(
            args,
            expand=args.expand,
            max_shells=args.max_shells,
            moment_tolerance=args.moment_tolerance,
            charge_tolerance=args.charge_tolerance,
        )
        result = prepare_impurity_stage(args.host, spec, args.destination)
    except Exception as exc:
        return _error(exc)
    if args.json:
        print(json.dumps(result.to_dict(), indent=2))
    else:
        print(f"impurity stage {result.stage_id}: {result.manifest_path}; materialized now: {len(result.materialized)}")
    return 0


def run_advance(args) -> int:
    from .impurity import advance_impurity_stage, load_impurity_stage

    try:
        created = advance_impurity_stage(args.stage, accept_not_converged=args.accept_not_converged)
        manifest, _ = load_impurity_stage(args.stage)
    except Exception as exc:
        return _error(exc)
    print(f"materialized {len(created)} job(s)")
    for entry in manifest["zone_history"]:
        print(
            f"  shells {entry['shells']}: {'converged' if entry['converged'] else 'not converged'}"
            + (f" (|Δm| {entry['max_moment_deviation']:.4f} μB, |Δq| {entry['max_charge_deviation']:.4f} e)"
               if "max_moment_deviation" in entry else f" ({entry.get('reason')})")
        )
    if manifest.get("final_job"):
        print(f"final zone run: {manifest['final_job']}" + (" (max_shells reached)" if manifest.get("zone_unconverged") else ""))
    return 0


def run_render(args) -> int:
    from .impurity import render_impurity_slurm

    resources = {}
    for item in args.resource or ():
        key, _, value = item.partition("=")
        if not key or not value:
            return _error(ValueError(f"--resource expects KEY=VALUE, got {item!r}"))
        resources[key] = value
    try:
        result = render_impurity_slurm(
            args.stage,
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
    print(f"{result.array_size} task(s); run list {result.run_list_path}; script {result.script_path}")
    return 0


def run_status(args) -> int:
    from .embedding.stage import summarize_status
    from .impurity import impurity_stage_status

    try:
        statuses = impurity_stage_status(args.stage)
    except Exception as exc:
        return _error(exc)
    if args.json:
        print(json.dumps([item.to_dict() for item in statuses], indent=2))
        return 0
    for phase, counts in summarize_status(statuses).items():
        print(f"{phase}: " + ", ".join(f"{state} {count}" for state, count in counts.items() if count))
    for item in statuses:
        if item.state != "converged" or args.verbose:
            print(f"  {item.state}\t{item.path}\t{'; '.join(item.messages)}")
    return 0


def run_collect(args) -> int:
    from .impurity import collect_impurity_stage

    try:
        result = collect_impurity_stage(args.stage, accept_not_converged=args.accept_not_converged, output=args.output)
    except Exception as exc:
        return _error(exc)
    if args.json:
        print(json.dumps(result, indent=2, default=str))
        return 0
    print(f"final zone: {result['shells']} shell(s), zone converged: {result['zone_converged']}")
    for site in result["sites"]:
        moment = site.get("moment")
        delta = site.get("moment_minus_host")
        print(
            f"  {site['label']:<8s} {site['role']:<8s} shell {site['shell']}  m = "
            + (f"{moment:.4f}" if moment is not None else "n/a")
            + (f"  (Δm vs host {delta:+.4f})" if delta is not None else "")
        )
    return 0


def create_impurity_parser(subparsers) -> Any:
    parser = subparsers.add_parser("impurity", help="Embedded impurity stage (bulk or surface host, optional zone growth)")
    commands = parser.add_subparsers(dest="impurity_command", required=True)

    prepare = commands.add_parser("prepare", help="Write the stage manifest and the first zone run")
    prepare.add_argument("host", help="Converged bulk or surface host directory")
    prepare.add_argument("--xyz", required=True, help="XYZ file of impurity elements and positions (Å)")
    prepare.add_argument("--destination", default="impurity-stage", help="Parent directory of <stage_id>/")
    add_zone_arguments(prepare)
    prepare.add_argument("--expand", action="store_true",
                         help="Grow the zone by one shell while its outer shell still differs from the host")
    prepare.add_argument("--max-shells", type=int, default=4)
    prepare.add_argument("--moment-tolerance", type=float, default=0.01, help="Outer-shell |Δm| vs host (μB)")
    prepare.add_argument("--charge-tolerance", type=float, default=0.005, help="Outer-shell |Δq| vs host (e)")
    prepare.add_argument("--json", action="store_true")
    prepare.set_defaults(func=run_prepare)

    advance = commands.add_parser("advance", help="Check the newest zone run and plan the next shell if needed")
    advance.add_argument("stage")
    advance.add_argument("--accept-not-converged", action="store_true",
                         help="Also use runs that ended converged=F with a small, non-growing residual (recorded)")
    advance.set_defaults(func=run_advance)

    render = commands.add_parser("render-slurm", aliases=["render"], help="Render a Slurm array for pending zone runs")
    render.add_argument("stage")
    render.add_argument("--executable", required=True)
    render.add_argument("--launcher")
    render.add_argument("--all", action="store_true", help="Include runs that already finished")
    render.add_argument("--job-name")
    render.add_argument("--partition")
    render.add_argument("--account")
    render.add_argument("--time")
    render.add_argument("--resource", action="append", metavar="KEY=VALUE")
    render.add_argument("--env-preamble")
    render.set_defaults(func=run_render)

    status = commands.add_parser("status", help="Classify zone runs from files (scheduler not queried)")
    status.add_argument("stage")
    status.add_argument("--json", action="store_true")
    status.add_argument("--verbose", action="store_true")
    status.set_defaults(func=run_status)

    collect = commands.add_parser("collect", help="Per-site moments and charges of the final zone run")
    collect.add_argument("stage")
    collect.add_argument("--output", help="JSON output path")
    collect.add_argument("--accept-not-converged", action="store_true")
    collect.add_argument("--json", action="store_true")
    collect.set_defaults(func=run_collect)
    return parser


__all__ = ["add_zone_arguments", "create_impurity_parser"]
