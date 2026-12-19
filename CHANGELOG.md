# Changelog

## Unreleased

### New workflows

- Finite-displacement spin-lattice coupling stage (`rsutil slc plan|prepare|advance|render-slurm|status|collect`, `rsutil.slc`), following Miranda et al., Phys. Rev. Materials 9, 024409 (2025). It needs the RS-LMTO-ASA impurity-mode displacement support (`slc_mode = 'seca' | 'eca'`, `ndisp`/`disp_*`, `npair_pos`, `jtens.out`, `cluster_map.out`). Two-layer symmetry reduction (sign-preserving crystal group for the global spin axes, magnetic space group for sites and displacements), central differences with an optional linearity audit, unfolding to the full 3×3×3 tensor, acoustic-sum-rule diagnostics, Moriya and `𝒟_q` checks, magnetoelastic constants `B'`, magnetic Grüneisen parameter, HDF5 and UppASD-style export. Design contract: `docs/SLC_DESIGN.md`.
- Embedded-cluster layer `rsutil.embedding` shared by impurity and SLC runs: host reading (bulk `B`, surface `S`; layered `L` hosts are read but refused for embedding until rslmtoasa has a cluster route for `buildinterface`), decks that inherit every solver setting from the host and change only the embedding keys, self-consistent zones by `scf_radius` (Å) or `scf_shells`, SCF residual parsing with an acceptance gate, file-based job states and Slurm arrays.
- Impurity stages (`rsutil impurity prepare|advance|render-slurm|status|collect`, `rsutil.impurity.prepare_impurity_stage`, ...) with provenance, convergence checks and optional automatic growth of the self-consistent zone (`--expand`: one shell at a time until the outer shell's moments and charges match the host).
- ECA zone convergence (`rsutil slc zone prepare|advance|render-slurm|status|collect`, `rsutil.slc.zone_series`): one ECA stage per `scf_shells`, each warm-started from the previous zone's converged potentials, grown until `max|ΔΓ|/max|Γ|` between successive zones is within `--gamma-tolerance` or `--max-shells` is reached.
- Frozen-magnon fits with mope (`rsutil mope spiral prepare|collect`, `rsutil.mope`): builds a `frozen_magnon` deck from a mope q-point file and converts a finished single-sublattice run into mope's energy file, vector YAML and fit command (`--fm-energy-scale = sin²θ/2`).
- `rsutil mope spiral collect` reads `frozen_magnon_kspace.dat` for runs with `&self use_kspace = .true.` (modes `mft` and `scf`), and records the route in the metadata.
- Constraining-field runs for mope exchange fits (`rsutil mope fields prepare|collect`, `rsutil.mope.load_mope_observations`): builds constrained RS-LMTO-ASA jobs from a mope plan and converts the converged fields, moments and energies into the arguments of mope's `collect_rslmto_asa_arrays`. `--field-sign` is required because the sign is not yet calibrated.
- New optional extra `slc` (`spglib`, `h5py`); `h5py` added to the `test`, `full` and `dev` extras.

### Changed

- No more macOS x86_64 (Intel) wheels: Homebrew no longer provides gcc for Intel macOS and GitHub retires the Intel runners in 2027. Intel Macs build from the sdist (CMake and gfortran).
- `rsutil setup impurity`: new `--scf-shells` and `--mixtype`; the deck now inherits the host's `&mix` scheme unless `--mixtype` is given and always pins `fix_fermi = .true.`; added host-site labels are `<El>-G###` (impurities `<El>-I###`); converged host potentials are staged as `<label>.nml`.
- SLC configuration schema `rsutil-slc-config-v2`: solver settings (`soc`, `rslmto.*`) are inherited from the host instead of configured; `pair_cutoff`/`site_cutoff`/`eca_radius` (alat) became `bond_cutoff`/`displacement_cutoff`/`scf_radius` (Å) plus `scf_shells`; `noncollinear` became `texture`; embedded-run settings moved to `embedded`. Spin axes other than z use derived nsp=4 hosts automatically; an nsp=4 host is reused for its own axis.
- Runs whose SCF ended `converged=F` are accepted (with `--accept-not-converged`) only when the last mixing residual is ≤ 1e-6 and ≤ 10× its minimum along the run.

## 1.0.0 — 2026-11-17

First public release, distributed on PyPI as `rslmto-utils` under the GNU GPL v3. It follows the 0.11.0rc1 candidate (31 August 2026); the HT qualification evidence was gathered on that candidate. Changes since then:

### New workflows

- CIF to RS-LMTO conversion (replaces the external `cif2cell` step; see `docs/cif_conversion.md`):
  - CIF conversion now reduces centred cells to the standard primitive cell by default, matching `cif2cell` (e.g. 2 atoms for zinc-blende FeN instead of the 8-atom cubic cell). Use `--cell conventional` to keep the CIF cell; this replaces the `--primitive` flag of the unreleased converter.
  - `rsutil setup cif` / `rsutil.cif`: convert ordered CIF files to RS-LMTO `lattice.nml` and `input.nml` (pymatgen-based, one RS type per atom), validated against `cif2cell` output. See `docs/cif_conversion.md`.
  - `rsutil setup bulk --cif FILE` converts a CIF into the working directory and then runs the normal setup; `ct` is chosen automatically from a target neighbour count (`--ct-neighbors`, default 15) unless `--ct` is given.
- Surface preparation from a converged bulk calculation (`rsutil setup surface`): Miller-index surfaces, layers and empty-sphere types, `--orientation global-z`, in-plane bond alignment, and expansion of an existing surface.
- Embedded impurity setup in bulk and surface hosts (`rsutil setup impurity`).
- Campaign exchange execution stage (`rsutil campaign exchange prepare|render-slurm|status|collect`), campaign scaffolding from collections of RS-LMTO source bundles, heterogeneous per-entry Slurm resources, and scalar summaries.
- DOS plotting from calculation directories (`rsutil viz dos`) with interactive controls.
- Single-run workflows are grouped under `rsutil setup`; `-S` remains as a shortcut.

### Setup, exchange and export

- `--preset KS` setup option and a default `strux_backend`; fixes to first-pass empty-sphere generation and to `ct`/`r2` allocation in the Fortran setup kernel.
- Exchange pair slicing and magnetic defaults; UppASD `momfile` moments are read from `report.out`.
- CIF provenance is kept separate from campaign entry identity.

### Packaging, licensing and robustness

- Packaging for public release: distribution renamed `rslmto-utils` (import name and command remain `rsutil`), metadata moved to `pyproject.toml`, GPL-3.0 `LICENSE` and a `NOTICE` recording the provenance of derived Fortran sources, minimum Python raised to 3.11, clear error when CMake or a Fortran compiler is missing for source builds.
- Failures in band-analysis numerics (Chern numbers, effective masses, tetrahedra) now warn and yield NaN instead of being silently replaced by plausible values; removed a dead call to a non-existent Berry-curvature method.
- Importing `rsutil` no longer warns when the Fortran library is missing; the 21 kernel tests are skipped, not failed, without it.

## 0.11.0rc1 — 2026-08-31

Release candidate for controlled high-throughput (HT) RS-LMTO pilot use.

### High-throughput foundation

- Transactional, isolated `-S` setup with a protected Fortran worker.
- Typed structure, setup, and result contracts with deterministic manifests and provenance.
- Lightweight campaign generation, filesystem status, collection, and Slurm array rendering.
- Convergence-aware run-state handling that keeps execution, parsing, and scientific convergence distinct.

### Exchange

- Canonical periodic `PairKey(i,j,R)` identity and RS site-to-RS-type preservation through `izp`.
- Scalar exchange `J`, DMI, anisotropic `Aij`, and derived full interaction tensor contracts.
- Explicit source units, conservative magnetic symmetry reduction, and hardened exchange-job manifests/reuse.

### Data and interoperability

- Versioned tight-binding/ML data formats and ASE `Atoms <-> RSStructure` interoperability.
- Machine-readable JSON/NPZ results and explicit unsupported or restricted domains for formats without a safe contract.

### Compatibility and qualification

- Traditional `rsutil -S` and `rsutil -J` workflows remain supported.
- `0.11.0rc1` is intended for controlled HT pilot use. Some workflows remain `RESTRICTED`, `EXPERIMENTAL`, or `UNSUPPORTED` according to the support matrix; this release does not promise universal RS-LMTO workflow coverage.
