# RS-utils

RS-utils is a Python + Fortran toolkit for preparing, running and analysing
calculations with the real-space linear muffin-tin orbital code RS-LMTO-ASA
([`rs-lmto-asa`](https://github.com/ramoncardias/rs-lmto-asa)). It converts
crystal structures (including CIF files) into RS-LMTO input, sets up bulk,
surface and impurity calculations, prepares exchange-interaction jobs and
UppASD input, organises many calculations as reproducible campaigns, and
includes pure-Python band-structure and DOS analysis and plotting.

The package is distributed on PyPI as **`rslmto-utils`**; you import it as
`rsutil` and run it as the `rsutil` command.

## Documentation

- **Documentation home:** <https://aibergman.github.io/RS-utils/index.html>
- **Quick start:** <https://aibergman.github.io/RS-utils/quickstart.html>
  (also [docs/quickstart.md](docs/quickstart.md))
- **CLI reference** (every command and option):
  <https://aibergman.github.io/RS-utils/cli_section.html>
- **Support matrix** (what is supported, restricted or experimental):
  <https://aibergman.github.io/RS-utils/support_matrix.html>
  (also [docs/support_matrix.md](docs/support_matrix.md))
- Campaigns and Slurm: [docs/campaigns.md](docs/campaigns.md);
  CIF conversion: [docs/cif_conversion.md](docs/cif_conversion.md);
  legacy flags: [docs/compatibility.md](docs/compatibility.md)
- Source and issue tracker: <https://github.com/aibergman/RS-utils>

## Components

- **Structure input (Python):** CIF to RS-LMTO `lattice.nml`/`input.nml`
  (primitive or conventional cell, automatic neighbour cutoff), replacing the
  external `cif2cell` step.
- **Setup (Python + Fortran kernel):** bulk setup with supercells, SQS,
  distortions and 2D slabs; surface and impurity preparation from converged
  hosts; non-destructive output with validation and backups.
- **Embedded impurities and spin-lattice couplings:** impurity stages in bulk
  and surface hosts with automatic growth of the self-consistent zone
  (`rsutil impurity`), and finite-displacement spin-lattice coupling tensors
  Γ_ijk with full crystal and magnetic symmetry reduction (`rsutil slc`,
  sECA/ECA, ECA zone convergence on Γ); both inherit every solver setting from
  the host run. Needs RS-LMTO-ASA `main` from `d932369` for the displacement
  runs.
- **Exchange and export:** exchange-job generation with symmetry reduction,
  structured exchange results, export to UppASD and LMTO47 CTRL.
- **Campaigns:** deterministic multi-calculation run trees, Slurm array
  rendering, filesystem-based status and result collection.
- **Band/DOS analysis (Python):** band structures with projections, altermagnet,
  Berry-curvature and spin-texture analysis, DOS and DOS moments. Needs only
  NumPy/SciPy/Matplotlib/Spglib/seekpath, no Fortran runtime.
- **Plotting (`rsutil viz`):** DOS, exchange/DMI/damping against distance,
  real-space exchange maps, reciprocal-space J(q), D(q) and α(q), comparison
  of exchange calculations, structure schematics, SCF convergence, campaign
  monitoring and interactive structure viewers.
- **Fortran library and tools:** namelist I/O, lattice processing and sphere
  calculations, built with CMake.

## Installation

```bash
python -m venv rsutil-env && source rsutil-env/bin/activate
pip install rslmto-utils            # core: setup, CIF conversion, exchange, campaigns
pip install 'rslmto-utils[bands]'   # + band structure / DOS analysis and plotting
pip install 'rslmto-utils[full]'    # + ASE interoperability and 3D structure viewer
python -c "import rsutil; print(rsutil.__version__)"
```

Binary wheels (which include the compiled Fortran setup kernel) are provided
for Linux (x86_64, aarch64) and macOS on Apple silicon (arm64). On other
platforms, including Intel Macs, `pip` builds from source, which needs CMake
and a Fortran compiler such as `gfortran`. For a pre-release version
(for example `1.1.0rc1`) add `--pre`. Without the Fortran kernel the
pure-Python parts (CIF conversion, bands/DOS, campaigns) still work; only the
Fortran-backed setup (`rsutil setup bulk`, `-S`) needs it. For cluster
deployment see the [quick start](docs/quickstart.md).

### Developer checkout

```bash
pip install -e '.[test]'
```

The editable install builds and exposes the native Fortran library in the
`rsutil/` package automatically; no manual shared-library copying is needed.
Core runtime dependencies are `numpy`, `f90nml` and `pymatgen`; the extras are
`bands`, `visualization` and `full`.

### Fortran build (optional; standalone tools)

```bash
cmake -S . -B build
cmake --build build
```

This builds the Fortran library and executables (for example `rsutil.x` in the
build tree).

### Tests

```bash
python -m pip install -e '.[test]'
python -m pytest -q
```

For the complete clean-checkout procedure, including the required Linux
Fortran toolchain, see [docs/dev/testing.md](docs/dev/testing.md).

## Example commands

All commands and options are described in the
[CLI reference](https://aibergman.github.io/RS-utils/cli_section.html).

```bash
# CIF -> lattice.nml/input.nml -> setup, in one step (run in an empty directory)
rsutil setup bulk --cif structure.cif --validate --summary

# Convert a CIF only, keeping the conventional cell
rsutil setup cif structure.cif -o run --cell conventional

# Bulk setup from lattice.nml + input.nml in the current directory
rsutil setup bulk --supercell 1 1 2

# Band structure and DOS from the RS-LMTO Hamiltonian (rs2txt.dat)
rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 100 --output bands.png
rsutil dos --lattice lattice.nml --hamiltonian rs2txt.dat --mesh 6 6 6 --electrons 16 --moments

# Exchange-interaction jobs, then plots of the finished calculation
rsutil --exchange --cutoff 3.0 --unique
rsutil viz exchange ./calc/LS --view both
rsutil viz exchange-q ./calc/LS                # J(q), D(q), alpha(q)

# Campaign: validate a specification, create run directories, render Slurm
rsutil campaign validate examples/campaigns/pilot.json
rsutil campaign create examples/campaigns/pilot.json --destination campaign-runs
rsutil campaign render-slurm campaign-runs/campaign_index.json \
    --executable /path/to/rs-lmto --launcher 'srun --exclusive' --time 02:00:00

# Export to UppASD
rsutil --export --jij jijso.out --dmi dmi --out uppasd_export
```

Campaign generation only prepares files; it never submits jobs. Exchange is a
separate, explicit second stage (`rsutil campaign exchange ...`). See
[docs/campaigns.md](docs/campaigns.md) and the
[support matrix](docs/support_matrix.md) for the support boundaries.
The flag-style commands `-S`, `-J`, `--export` and `--lmto47` remain supported
(see [docs/compatibility.md](docs/compatibility.md)).

## Notes

Caution: the f-electron treatment is not fully optimal yet, so double-check the
occupations and the core/valence electrons described in the input.

Automated UppASD integration is not part of the validated high-throughput
workflow; RS-utils does not claim an automatic `SCF -> exchange -> UppASD`
pipeline.

## License and citation

RS-utils is licensed under the GNU General Public License, version 3 (see
[LICENSE](LICENSE)). Some Fortran sources under `source/` were adapted from
earlier LMTO codes, including the LMTO47 lineage and the sphere routines of
SPR-KKR/xband; see [NOTICE](NOTICE) for attribution and status.

If you use RS-utils in published work, please cite the repository
(<https://github.com/aibergman/RS-utils>) together with the RS-LMTO-ASA code it
builds on, and state the RS-utils version (`python -c "import rsutil;
print(rsutil.__version__)"`).
