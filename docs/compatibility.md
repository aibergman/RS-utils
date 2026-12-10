# Legacy commands and compatibility

This page is for users with existing RS-LMTO workflows and scripts. It lists
the legacy command-line flags that RS-utils keeps, the file names and
directory layouts that stay stable, and the behaviour you can rely on.

## Legacy flags

These flag forms are supported alongside the `rsutil <subcommand>` interface:

```text
rsutil -S ...
rsutil --setup ...
rsutil -J ...
rsutil --exchange ...
```

- `-S` / `--setup` processes `lattice.nml` and `input.nml` from the working
  directory and produces the setup outputs. The equivalent subcommand is
  `rsutil setup bulk`.
- `-J` / `--exchange` builds exchange input directories from the conventional
  RS-LMTO files (`lattice.nml`, `input.nml`, `clust`, `report.out`).

Both flags are documented in {doc}`cli_section`.

## File names and layouts

Setup and exchange keep the file names and directory layout used by existing
RS-LMTO workflows:

| Workflow | File names and layout |
|---|---|
| Setup input | `lattice.nml`, `input.nml` |
| Setup generated namelists | `lattice_new.nml`, `input_new.nml` |
| Setup sphere/potential files | `radii.out`, `spheres.log`, `<label>.nml`, `<label>_out.nml` |
| Exchange inputs | `Atom_<index>/lattice.nml`, `Atom_<index>/input.nml`, copied `<label>_out.nml` files |
| Exchange source data | `clust`, `report.out`, and root `lattice.nml`/`input.nml` |
| Optional exchange mapping | `R_ij` mapping file, written when requested with `--rij-out` |

With `--max-pairs-per-job N` the exchange directories are
`Atom_<index><letters>` (`Atom_1a`, `Atom_1b`, ...), each holding a slice of
at most `N` pairs; the default keeps `Atom_<index>`.

`Atom_<index>` is a disk and job layout only. The identity of an exchange
pair is the periodic key `(i, j, R)`, where `R` is an integer lattice
translation (see {doc}`exchange_jobs`).

## What you can rely on

- Generated files are readable by the RS-LMTO workflows for the supported
  modes. Whitespace, namelist ordering, and diagnostic formatting may differ
  between releases, and additional manifest or report files may appear next to
  the familiar ones; scientifically meaningful parameters, site ordering, and
  output meaning do not change.
- Setup source inputs are left unchanged when an operation fails.
- Setup runs the Fortran kernel in an isolated worker workspace and publishes
  the results only on success.
- Setup and campaign operations record any stochastic operation and its seed.
  Deterministic operations do not need a seed; a requested distortion or SQS
  without a seed is rejected for campaigns.
- Exchange directories that rsutil did not generate are never overwritten
  unless you pass `--force-legacy-collision`.
- Symmetry reduction is conservative for SOC and magnetic states (see
  {doc}`exchange_symmetry`).
- If an explicitly requested output cannot be written, the command fails
  rather than continuing silently.
- Raw calculation output is retained when results are parsed.

ASE `Atoms <-> RSStructure` conversion is the supported structure boundary
(see {doc}`ase_interop`). Automatic generation of LMTO setup sources from ASE
is experimental and requires explicit opt-in.
