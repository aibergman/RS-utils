"""``rsutil mope spiral``: prepare and collect frozen-magnon runs for mope fits."""

from __future__ import annotations

import sys
from typing import Any


def run_prepare(args) -> int:
    from .spiral import prepare_spiral_deck, read_mope_qpoints

    try:
        out = prepare_spiral_deck(
            args.source_dir, read_mope_qpoints(args.qpoints), args.output, theta_ss_deg=args.theta_ss, mode=args.mode
        )
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"frozen_magnon deck: {out}")
    return 0


def run_collect(args) -> int:
    from .spiral import collect_spiral

    try:
        result = collect_spiral(args.run_dir, args.output, energy_unit=args.energy_unit, shells=args.shells)
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"mope inputs ({result['n_q']} q points): {result['output_dir']}")
    print(f"fit with: {result['mope_command']}")
    return 0


def run_fields_prepare(args) -> int:
    from .fields import prepare_fields_stage

    try:
        out = prepare_fields_stage(args.plan, args.deck, args.output)
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"constraining-field stage: {out}")
    return 0


def run_fields_collect(args) -> int:
    from .fields import collect_fields

    try:
        out = collect_fields(args.stage_dir, args.output, field_sign=args.field_sign)
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"mope observations: {out}")
    return 0


def create_mope_parser(subparsers) -> Any:
    parser = subparsers.add_parser("mope", help="Exchange fits with the mope package")
    groups = parser.add_subparsers(dest="mope_command", required=True)
    spiral = groups.add_parser("spiral", help="Frozen-magnon (spin-spiral) runs for mope fits")
    commands = spiral.add_subparsers(dest="spiral_command", required=True)

    prepare = commands.add_parser("prepare", help="Build a frozen_magnon deck from a mope q-point file")
    prepare.add_argument("source_dir", help="Noncollinear deck directory (input.nml and type files)")
    prepare.add_argument("--qpoints", required=True, help="mope q-point file (reduced coordinates, Gamma first)")
    prepare.add_argument("--output", required=True, help="New run directory (must not exist)")
    prepare.add_argument("--theta-ss", type=float, required=True, help="Cone angle in degrees, in (0, 180)")
    prepare.add_argument("--mode", choices=["scf", "mft"], default="scf", help="frozen_magnon mode (default scf)")
    prepare.set_defaults(func=run_prepare)

    collect = commands.add_parser("collect", help="Write mope fit inputs from a finished frozen_magnon run")
    collect.add_argument("run_dir", help="Finished run directory")
    collect.add_argument("--output", required=True, help="New output directory (must not exist)")
    collect.add_argument("--energy-unit", choices=["mRy", "Ry", "meV", "eV"], default="mRy", help="Energy unit of the output (default mRy)")
    collect.add_argument("--shells", type=int, default=3, help="Number of distance shells in the vector file (default 3)")
    collect.set_defaults(func=run_collect)

    fields = groups.add_parser("fields", help="Constraining-field runs for mope exchange fits")
    field_commands = fields.add_subparsers(dest="fields_command", required=True)

    fprepare = field_commands.add_parser("prepare", help="Build constrained jobs from a mope exchange plan")
    fprepare.add_argument("plan", help="mope plan file (plan.npz)")
    fprepare.add_argument("--deck", required=True, help="Noncollinear supercell deck directory")
    fprepare.add_argument("--output", required=True, help="New stage directory (must not exist)")
    fprepare.set_defaults(func=run_fields_prepare)

    fcollect = field_commands.add_parser("collect", help="Write mope adapter arguments from finished jobs")
    fcollect.add_argument("stage_dir", help="Stage directory made by 'fields prepare'")
    fcollect.add_argument("--output", required=True, help="New output directory (must not exist)")
    fcollect.add_argument("--field-sign", type=int, choices=[1, -1], required=True, help="Sign relating the RS field to mope's applied field")
    fcollect.set_defaults(func=run_fields_collect)
    return parser
