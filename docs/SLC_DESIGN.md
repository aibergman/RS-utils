# Spin-lattice coupling (SLC) workflow: design contract

Status: design contract and implementation notes for `rsutil.slc` (and the shared embedded-cluster layer
`rsutil.embedding`, §9).
Physics reference: I. P. Miranda *et al.*, Phys. Rev. Materials **9**, 024409 (2025) (below: "the paper").
Code reference: RS-LMTO-ASA `main` from commit `d932369` on ("Support for finite displacements of
impurity atoms", rslmtoasa PR #41; its SLC sources are those of the development commits `bd217c7` and
`de174af` quoted below). `docs/slc_finite_displacement.md` there is the authoritative description of the
Fortran side.

The workflow computes the rank-3 spin-lattice tensor

```text
Γ_ijk^{αβμ} = ∂T_ij^{αβ} / ∂u_k^μ        (mRy/Å)
```

by central finite differences of the LKAG exchange tensor `T_ij` of an embedded impurity cluster in which
one site `k` is displaced. v1 covers collinear magnetic ground states (FM, AFM, ferrimagnets), with and
without spin-orbit coupling (SOC); the common moment axis may be z, x or y (x and y need `nsp=4`).
Noncollinear textures are reserved (`texture` other than `"collinear"` raises `NotImplementedError`).

---

## 0. Findings of the read-only audit

### 0.1 RS-utils (base `574157e`, 296 tests passing)

| Area | What exists | Reused by SLC |
|---|---|---|
| `rsutil/core/hashing.py` | `canonical_json`, `scientific_hash` (timestamps dropped), `hash_file` | stage/job identities, input hashes |
| `rsutil/core/contracts.py` | `RSStructure`, `StructureSite`, `PairKey(i, j, R)` (zero-based, integer `R`), `Diagnostic`, `ErrorCode` | site/pair keys, diagnostics |
| `rsutil/exchange/reference.py` | `build_rs_structure(lattice_nml, input_nml)`: `a` and `crd` in alat, Cartesian; `izp` maps basis sites to RS types | crystal input for symmetry |
| `rsutil/impurity.py` | `prepare_impurity`, `_copy_generated_seed` (renames `symbol` to the label), `_patch_inclu_assignments` | type-file copying with symbol rename |
| `rsutil/campaign/ht17.py` | Slurm array rendering helpers, execution evidence `rsutil_execution.json` (`rsutil-execution-v1`), three-axis status (execution / output / scientific) and summary states (`GENERATED`, `COMPLETED_VALID`, `FAILED`, ...) | status vocabulary, evidence schema, render helpers |
| `rsutil/campaign/exchange_stage.py` | the "explicit derived stage" pattern: stage id from parent identity + policy, `<stage_id>/` root, a JSON stage manifest listing jobs with `array_index`, relative paths and hashes, `render-slurm` / `status` / `collect` commands | the SLC stage follows this pattern one-to-one |
| `rsutil/export/uppasd.py` | UppASD `posfile`/`momfile`/`jfile`/`dmfile` writers (mRy, lattice units) | export conventions |

RS-utils conventions that the SLC module keeps: frozen dataclasses with `to_dict`/`from_dict`; versioned
JSON schemas (`rsutil-…-v1`); only relative paths inside manifests (relocatable trees); atomic writes;
explicit stages that are never chained automatically and never retried; filesystem-only status (no
scheduler queries); zero-based indices internally, one-based only at the Fortran boundary.

### 0.2 RS-LMTO-ASA (audited at `bd217c7`; merged to `main` as `d932369`)

Summary of the interface delivered for this workflow (details in §2):

* every SLC run is an impurity run (`&control calctype='I'`) on a converged bulk host;
* displacement keys `&lattice ndisp, disp_site(n,:), disp_vec(n,:)` (alat, Cartesian); `ndisp>0`
  forces `local_strux='site'`; `local_radius` (0 = automatic R_strux + R_hop) and `herm_tol` guard the
  local/bulk boundary;
* pairs by equilibrium position: `npair_pos, pair_ri(n,:), pair_rj(n,:)` (alat);
* `&control slc_mode='seca'|'eca'`, `keep_input=.true.`, `strict_out_names=.true.`;
* outputs `jtens.out` (full-precision tensor rows with a NaN validity mask), `cluster_map.out`,
  `fermi.out`, and the `report.out` status line `rslmto finished: status=ok slc_mode=… converged=…`.

Audit notes that affect RS-utils (verified in the source):

1. **`jtens.out` columns 12-17** (equilibrium positions) repeated the actual positions in `bd217c7`;
   fixed in `de174af` and in `main` (`d932369`). The parser identifies pairs by the pair number (column 1
   is the row of our `pair_ri/pair_rj` list), takes equilibrium positions from `cluster_map.out` (`cr_eq`
   by cluster index) and cross-checks columns 12-17 against it (Q1).
2. Recursion route: block recursion is neither spin-axis invariant (≈1e-2 mRy) nor smooth in `u`; the
   Chebyshev one-shot route (`recur='chebyshev'`, `intersite_mode='one_shot'`,
   `exchange_integration='moments'`) is recommended upstream and required for `nsp=3,4`. The route is a
   property of the host deck, which every embedded run inherits (§9).
3. Γ is not converged in recursion depth at `lld=100` for bcc Fe (−25 % against block `lld=20`); an
   `lld` scan is a set of hosts with different `lld` (§1.6). `lld` enters every stage identity through
   the host file hashes.
4. `hoh` changes Γ by a factor ≈4 (bcc Fe NN Γ^{xx,x}: 0.51 vs 2.02 mRy/Å); `hoh=.true.` reproduces the
   paper's ≈1.9 mRy/Å. Like `lld` it comes from the host deck and is recorded in the manifest
   (`host.inherited`).
5. ECA–sECA differences measured upstream (12-35 %) exceed the paper's 3-5 % and are unexplained; the
   workflow supports both modes on identical decks so this can be studied.
6. Output files are written as `<symbol>_out.nml`: every impurity type file is a copy of a host file with
   `symbol` renamed to its label, and `strict_out_names=.true.` is always set.

---

## 1. HT integration plan

### 1.1 Stage, not engine

`rsutil slc` is an explicit stage in the sense of `campaign exchange`: it prepares directories, records
provenance, renders Slurm arrays, classifies status from files, and collects results. It never submits,
waits, chains, or retries. Dependencies between phases are resolved by an explicit `advance` command
that materializes downstream jobs only from parents classified `COMPLETED_VALID`.

```text
converged bulk host (user)                      ─┐
   │  rsutil slc prepare  (symmetry plan, stage manifest, phase-1 jobs)
   ▼                                              │ never chained automatically
[host_axis]  bulk nsp=4 SCF per spin axis ŝ      │ (SOC hosts, axes the host is not converged along)
   │  rsutil slc advance
   ▼
[reference]  equilibrium impurity run per (ŝ, k)  │ u = 0, same deck as the displaced runs
   │  rsutil slc advance
   ▼
[displaced]  one run per (ŝ, k, ê, ±, |u|)         │ each copies the SAME converged reference
   │  rsutil slc status / collect
   ▼
SLCTensor (tensor.py) → analysis.py → export.py (HDF5, UppASD, report)
```

Each displaced job is materialized from the converged reference of its own `(ŝ, k)` and nothing else:
displacements are never chained, so every job is independent and the displaced phase is one
embarrassingly parallel Slurm array.

### 1.2 Directory layout

```text
<destination>/<stage_id>/
  slc_manifest.json            # schema rsutil-slc-stage-v1 (the single source of truth)
  slc_symmetry.json            # serialized SymmetryPlan (also embedded by hash in the manifest)
  jobs/
    host_axis/<sqa_id>/                       input.nml, <label>.nml …
    reference/<sqa_id>/<site_id>/             input.nml, type files
    displaced/<sqa_id>/<site_id>/<disp_id>/<sign><amp_id>/
  pairs/<sqa_id>/<site_id>.json                # pair list per family
  slurm/<phase>/run_list.tsv, submit_array.sbatch
```

`collect` writes where it is told (`--output` HDF5, `--report`, `--uppasd`). A zone series (§9) is a
directory `<series_id>/` with `slc_zone_series.json` and its member stages under `stages/`.

Identifiers are short, readable, and stable: `sqa_id ∈ {z, x, y}` (or `s0, s1, …` for general axes),
`site_id = k<basis index>`, `disp_id = d<n>`, sign `p`/`m`, amplitude `a<n>`.

### 1.3 Identities and provenance

* `stage_id = scientific_hash({schema, host file hashes (input.nml, lattice.nml, type files, clust,
  fermi.out), normalized SLCConfig, symmetry-plan hash, host E_F})[:16]`. Changing any scientific setting
  (amplitudes, cutoffs, zone, mode, SQA set, or any host setting such as `lld`, `hoh`, `nsp`) creates a
  new stage directory; operational resources and warm-start seeds never do.
* `job_id = scientific_hash({stage_id, phase, sqa_id, site, direction, sign, amplitude, mode, soc})`.
* `slc_manifest.json` records: `rsutil` version, `spglib` version, `numpy` version, Python version, the
  RS-LMTO commit expected (`config.rslmto_commit`, compared with the `jtens.out` header at collect time),
  the host files and their SHA-256, the full normalized config, the symmetry tables (operations, orbits,
  site groups, displacement specs, SQA coverage), every job with its `(phase, sqa_id, site_k, direction,
  amplitude, sign, mode, use_soc)`, its relative path, its parent job ids, the SHA-256 of each generated
  input file, and (after `advance`) the SHA-256 of each file copied from the parent.
* Execution evidence reuses `rsutil_execution.json` (`rsutil-execution-v1`) written by the rendered
  Slurm wrapper; identity keys: `stage_kind` (`slc`/`impurity`), `stage_id, job_id, phase, array_index`
  (evidence with the earlier `slc_stage_id` key is still read).

### 1.4 Job status (compatible with HT resubmission)

`parser.job_status(job_dir, job)` keeps the three HT axes and adds a compact state:

| state | condition |
|---|---|
| `missing` | no execution evidence and no outputs (not run yet, or directory missing) |
| `running` | evidence `status=running`, or outputs without final evidence |
| `failed` | exit ≠ 0 / signal, or exit 0 without the `rslmto finished: status=ok` line |
| `not_converged` | status line says `converged=F` for a job that requires SCF (host_axis, ECA) |
| `invalid` | outputs present but `jtens.out`/`cluster_map.out` fail validation (pair count, positions, NaN mask, `nmax` mismatch with the reference) |
| `converged` | exit 0 and status line present and (if SCF) `converged=T` and outputs valid |

`render-slurm` renders only jobs that are not `converged` (unless `--all`), so after failures the same
command produces the resubmission array. `converged` maps to the HT summary `COMPLETED_VALID`. A
`not_converged` run is used downstream only with `--accept-not-converged` and only when its SCF
residual passes the gate of §7.

### 1.5 CLI (`rsutil slc …`)

```text
rsutil slc plan     HOST_DIR --config slc.json            # print symmetry plan + job counts, writes nothing
rsutil slc prepare  HOST_DIR --config slc.json --destination slc-runs
rsutil slc advance  STAGE                                  # materialize jobs whose parents converged
rsutil slc render-slurm STAGE --phase displaced --executable rslmto.x [--launcher 'srun'] …
rsutil slc status   STAGE [--phase …] [--verbose] [--json]
rsutil slc collect  STAGE --output slc_tensor.h5 [--report report.txt] [--uppasd DIR]
rsutil slc zone     prepare|advance|render-slurm|status|collect …   # ECA Γ convergence over the zone (§9)
```

### 1.6 Linearity and convergence audits

* `amplitudes=[0.005, 0.010, 0.015]` (alat by default, `amplitude_unit='angstrom'` optional) generates
  ±u for each amplitude; `tensor.py` fits polynomials and reports R² and the quadratic/linear ratio.
* `lld` scans: one host per `lld` (the embedded runs inherit it), hence one stage per host; tensors of
  several stages can be compared with `analysis.compare_tensors`.
* ECA zone size: automated by the zone series (§9).

### 1.7 Truncation-error cancellation

All runs of one `(ŝ, k)` family share: the cluster (`rc`), `r2`, `ct`, the `inclu` set, the type files
and their order, `local_strux='site'`, `local_radius`, the pair list (by position, same order), the
energy contour (`channels_ldos`, `energy_min/max`), `lld`, the recursion route, `hoh`, and the host
Fermi energy. Only `ndisp/disp_site/disp_vec` (and `slc_mode`, `pre_processing`) differ. The parser
asserts equal `nmax` (from the `jtens.out` header) across the family.

---

## 2. RS-LMTO-ASA interface specification

Units: `alat` in Å; positions, `disp_*`, `pair_*`, `local_radius` in alat (Cartesian); `r2` in Å²; `rc`
in alat²; energies in Ry, exchange in mRy. Spin axis = `&par mom` (global Cartesian, unit vector) in
every type file.

### 2.1 Run types

| phase | `calctype` | `pre_processing` | `post_processing` | `slc_mode` | `nsp` | other |
|---|---|---|---|---|---|---|
| host (user) | `'B'` | `'bravais'` | — | — | 1, 2, 3 or 4 | converged |
| host_axis (derived) | `'B'` | `'bravais'` | — | — | 4 | host deck with `nsp=4`; `mom=ŝ` in every type file |
| reference (u=0) | `'I'` | `'newclubulk'` | `'exchange'` | — | host's (4 on derived axes) | `fermi`=host E_F, `fix_fermi`, `local_strux='site'` |
| displaced sECA | `'I'` | `'none'` | `'exchange'` | `'seca'` | as reference | type files from the reference, `ndisp=1` |
| displaced ECA | `'I'` | `'newclubulk'` | `'exchange'` | `'eca'` | as reference | start from reference files; `density_policy='constrained_spiral'` for nsp ≥ 3 |

SOC follows the host's `nsp` (1, 3: without; 2, 4: with). Without SOC the spin and lattice are
decoupled and one axis suffices. With SOC an nsp=2 host (axis fixed to +z) is used directly when z is
the only axis the symmetry plan needs; otherwise every axis gets a derived nsp=4 host (`host_axis`), so
that all axes share one Hamiltonian route. An nsp=4 host is reused for the axis its `&par mom` points
along.

Every embedded deck is the host deck with only the embedding keys changed (§9): `&control
calctype='I', keep_input=.true., strict_out_names=.true.` (+ `nsp=4` on derived axes, `slc_mode`,
`density_policy`, optional `intersite_mode`/`exchange_integration` from `embedded`), `&calculation`,
`&self nstep`, `&mix` (only if `embedded.mixtype/mixing_beta` are given), `&energy fermi, fix_fermi`, and
the `&lattice` keys of §2.2. `recur`, `lld`, `hoh`, `strux_backend`, … stay the host's.

### 2.2 `&lattice` ordering (old size-key trap)

Emitted in this order by a dedicated writer (f90nml is not used for `&lattice`):
`ntype, nclu, npair_pos`, other scalars, `ct`, `r2`, `inclu(n,:)`, `pair_ri(n,:)/pair_rj(n,:)`,
`ndisp`, `disp_site(n,:)`, `disp_vec(n,:)`, `local_strux`, `local_radius`.

### 2.3 Type files

Host types: the converged `<label>_out.nml` of the host (or host_axis) run, copied as `<label>.nml`.
Impurity types (`inclu` sites, one type per site, ≤ 8 characters): the displaced site `<El>-K001`, zone
sites `<El>-G###` (shell order), each a copy of the type file of the host type of that site with
`symbol='<label>'` (in a zone series, shared sites start from the previous zone's converged potentials).
In `displaced` jobs every type file comes from the reference run's `<symbol>_out.nml`. With SOC the
`&par mom` line is set to `ŝ` in every type file; the AFM/ferrimagnetic sign stays in the potential's
spin polarization (the collinear host's negative moments), see open question Q4.

### 2.4 Sites and pairs

For representative site `k` (basis index `b_k`, home cell): `disp_site = crd(:, b_k)`. Pairs are all
unordered site pairs `{i, j}` with `0 < |r_ij| ≤ bond_cutoff` and `|r_i − r_k|, |r_j − r_k| ≤
displacement_cutoff` (Å, tolerance 1e-6), emitted once each in a canonical order (sorted by `(|r_ij|,
max(|r_ik|,|r_jk|), i, j)`); `T_ji = T_ijᵀ` gives the reverse orientation. Optional on-site pairs
(`include_onsite=True`, `pair_ri = pair_rj`, needed for `B_μκ`) — see Q5.

### 2.5 Outputs parsed

* `jtens.out`: header (`# version … commit …`, `# calctype … nsp … recur … lld … hoh … soc …`,
  `# nmax`, `# spin_axis sx sy sz | n/a`), then rows of 39 columns (`numpy.genfromtxt`, `#` comments,
  literal `NaN`): 1 pair, 2-3 cluster i/j, 4-5 types, 6-11 actual r_i/r_j, 12-17 equilibrium r_i/r_j
  (actual positions before `de174af`; see §0.2 note 1),
  18-26 T row-major, 27 J, 28-30 D, 31-39 A. Convention `H = −Σ_{i≠j} e_i·T_ij·e_j` over ordered pairs,
  `T = J·1 + A + S(D)`, `S(D)_ab = −ε_abc D_c`. Validity: `T_ab` valid iff `a, b ⊥ ŝ`; `D_c` iff `c ∥ ŝ`.
* `cluster_map.out`: index, iz, label, symbol, `cr_eq`(3), `cr`(3), is_inclu, is_local, is_displaced,
  has_site_strux, num, n1 n2 n3.
* `report.out`: last line `rslmto finished: status=ok slc_mode=<m> converged=<T|F|n/a>`; `slc …`
  diagnostic lines (Hermiticity residual, sECA Madelung shift).
* `fermi.out` (host/host_axis with `keep_input`): `# fermi (Ry)` + one value. The log line
  `Free Fermi energy: <x>` is the fallback.

### 2.6 Units and sign conventions inside RS-utils

* `T` and `Γ` keep the RS-LMTO convention (mRy; `H = −Σ_{i≠j}`, both orientations of each bond).
* Γ is reported in **mRy/Å**: `Γ = (T(+u ê) − T(−u ê)) / (2 u · alat)` with `u` in alat.
* DM-like vector (paper convention): `𝒟^{γμ}_{ijk} = ½ Σ_{αβ} ε_{αβγ} Γ^{αβμ}_{ijk}`, i.e.
  `𝒟^{z,μ} = ½(Γ^{xyμ} − Γ^{yxμ})` (paper, Sec. IV A 2). Note `𝒟 = −∂D_rslmto/∂u` because
  `S(D)_ab = −ε_abc D_c` (Q2).
* Symmetric anisotropic part `Γ^{z,μ}_{sym} = ½(Γ^{xyμ} + Γ^{yxμ})`; nonlocal anisotropy
  `𝒦^μ_{ijk} = ½(Γ^{xxμ} − Γ^{yyμ})`; Heisenberg-like part `½(Γ^{xxμ} + Γ^{yyμ})` for ŝ = z.

---

## 3. Module layout (`rsutil/slc/`)

```text
rsutil/slc/
  __init__.py      public API
  config.py        SLCConfig (frozen, validated, to_dict/from_dict, scientific hash)
  symmetry.py      crystal + magnetic symmetry, SQA selection, site orbits, displacement specs,
                   tensor transformation laws, inner/outer unfolding
  generator.py     stage preparation, advance, deck writing, Slurm rendering (HT helpers reused)
  parser.py        jtens/cluster_map/report/fermi parsers, job status, measured-block extraction
  tensor.py        SLCTensor: finite differences, linearity audit, unfolding, pair symmetry, ASR, validate
  analysis.py      D_q, K_{k,k'}, B_μκ, B'_μκ with Λ extrapolation, magnetic Grüneisen γ_m
  export.py        HDF5 save/load, UppASD export, text validation report
  zone_series.py   ECA Γ convergence over the number of self-consistent shells (§9)
  cli.py           rsutil slc …
```

Host reading, deck writing, zone selection, SCF checks, job states and Slurm arrays are shared with
`rsutil.impurity` in `rsutil.embedding` (§9).

### 3.1 `config.py`

Schema `rsutil-slc-config-v2`.  Solver settings are **not** configured here: every embedded run inherits
`nsp` (and with it SOC), `lld`, `recur`, `hoh`, `ccor`, `strux_backend`, … from the host deck (§9), so
an impurity run always matches its host.  `SLCConfig.from_dict` names the replacement of every removed
v1 key (`soc`, `rslmto`, `pair_cutoff`, `site_cutoff`, `eca_radius`, `noncollinear`, `reuse_host_axis`).

```python
@dataclass(frozen=True)
class SLCConfig:
    mode: str = "sECA"                    # "sECA" | "ECA"
    texture: str = "collinear"            # anything else raises NotImplementedError
    amplitudes: tuple[float, ...] = (0.01,)
    amplitude_unit: str = "alat"          # "alat" | "angstrom"
    use_neg_u_symmetry: bool = False      # allow dropping −u when neg_u_equivalent
    one_sided: bool = False               # forward differences against the reference
    bond_cutoff: float = 2.9              # Å, |r_j − r_i| of the bonds whose T is differentiated
    displacement_cutoff: float = 2.9      # Å, |r_k − r_i|, |r_k − r_j| of the displaced atom k
    include_onsite: bool = False
    scf_radius: float = 0.0               # Å, ECA zone around k (as rsutil.impurity)
    scf_shells: int = 0                   # or: neighbour shells around k
    sqa_axes: tuple[tuple[float,float,float], ...] | None = None   # override outer layer
    magnetic_signs: tuple[int, ...] | None = None                  # σ per basis site (+1/−1/0)
    symprec: float = 1e-5; mag_symprec: float = 1e-3
    embedded: Mapping[str, Any] = {self_steps: 40, mixing_beta: None, mixtype: None,
                                   host_axis_steps: 60, local_radius: 0.0,
                                   intersite_mode: None, exchange_integration: None}
    rslmto_commit: str | None = None
```

`None` in `embedded` keeps the host's value.  SOC follows the host's `nsp` (1, 3: without; 2, 4: with):
an nsp=2 host (axis fixed to +z) serves a plan whose only axis is z; when the plan needs x or y (moments
along x or y need nsp > 2) every axis gets a derived nsp=4 bulk run (`host_axis`, only `nsp` and `mom`
changed); an nsp=4 host is reused for the axis its `&par mom` points along.

Data structures carry a full spin frame (`MagneticReference` with per-site unit vectors) so that a later
noncollinear version can replace the collinear `σ_i ŝ` construction without changing the containers.

### 3.2 `symmetry.py` — two-layer architecture

Crystal input: `SLCCrystal(lattice (Å, rows), frac positions, species ids, labels, signs σ_i)`, built
from `lattice.nml`/`input.nml` (`build_rs_structure`) plus magnetic signs (config or host moments).

**Outer layer (crystallographic, `spglib.get_symmetry_dataset`).** `G` is the space group of the atomic
structure. Only the subgroup `G_σ = {g ∈ G : σ_{g(i)} = ε_g σ_i ∀i, ε_g = ±1}` may map one collinear
reference onto another (for FM `G_σ = G`; for AFM it keeps operations that swap the sublattices
globally). For `g ∈ G_σ` the reference with moments `σ_i ŝ` maps to `ε σ_i (det R) R ŝ`, and because
`E({e}) = E({−e})`, `T^{(−c)} = T^{(c)}`; hence the LKAG tensor computed at axis ŝ gives the tensor at
axis `R ŝ` by `R T Rᵀ`. A computation at axis ŝ fixes the bilinear form on the plane `⊥ ŝ` (4 numbers).
The SQA set is chosen greedily from `[z, x, y]` such that, for every crystallographic orbit
representative `k`, the planes `⊥ R ŝ` over `g ∈ G_σ` with `g(k) = k` (site group) give rank 9 for the
3×3 spin block. This yields 1 axis for cubic, 2 for tetragonal/hexagonal/trigonal (in-plane images at
60°/120° supply `xz`), 3 for orthorhombic and lower. Without SOC: 1 axis (`[0,0,1]`), spin block
isotropic. For each computed axis the coset operations that map it onto other axes are stored.

**Inner layer (magnetic, `spglib.get_magnetic_symmetry`, axial moments).** For each computed axis ŝ:
magnetic cell with moments `σ_i ŝ`; `M(ŝ) = {(R, t, θ)}`. Sites are partitioned into `M(ŝ)` orbits (one
representative per orbit); the magnetic site group `M_k = {g ∈ M(ŝ) : g(k) = k mod lattice}` selects a
minimal set of displacement directions (candidates in order x, y, z, then ⟨110⟩, ⟨111⟩, lattice vectors)
whose images `{R ê}` span ℝ³ (`d ≤ 3`). Without SOC the inner layer uses `G_σ` (spin decoupled).
Each `DisplacementSpec(sqa_id, site, direction, neg_u_equivalent, multiplicity)` flags `neg_u_equivalent`
when some `g ∈ M_k` has `R ê = −ê`. The `−u` job is generated unless `use_neg_u_symmetry=True` and the
flag is set.

**Transformation laws.** `u' = R u` (polar), `m' = θ (det R) R m` (axial), so for every `g`
(`θ² = (det R)² = 1`): `Γ_{g(i)g(j)g(k)}^{α'β'μ'} = R_{α'α} R_{β'β} R_{μ'μ} Γ_{ijk}^{αβμ}` and the DM-like
vector `𝒟^{γ'μ'} = (det R) R_{γ'γ} R_{μ'μ} 𝒟^{γμ}`. Both paths are implemented and tested against each
other (Moriya's rules follow).

**Unfolding.** Inner: for each axis and each target key `(k, i, j)` in an `M(ŝ)` orbit, least squares
over `g ∈ M(ŝ)` gives the transverse spin block × all three `μ`. Outer: for each target key, least
squares over the images `R T Rᵀ` of the inner results from all computed axes (via `G_σ`) gives the full
9 spin components × 3 `μ`. Rank deficits raise `SymmetryCoverageError`. Keys are k-centric:
`(k_basis; i_basis, R_i; j_basis, R_j)` with `k` in the home cell; `tensor.py` converts to
i-centric keys for sums over `k`.

### 3.3 `generator.py`

`prepare_slc_stage(host_dir, config, destination, seed_stage=None)` → reads the host, builds the
`SymmetryPlan`, decides the host of every axis (`axis_runs`), writes `slc_manifest.json`,
`slc_symmetry.json`, the pair lists and the phase-1 jobs; an optional seed stage warm-starts the SCF
runs (§9). `advance_slc_stage(stage)` materializes downstream jobs whose parents are `converged`,
copying parent files with hashes. `render_slc_slurm(stage, phase, …)` writes a run list + array script
with the HT wrapper (execution evidence). Decks come from `rsutil.embedding.deck.embedded_input`
(deterministic emitter, §2.2).

### 3.4 `parser.py`

`parse_jtens`, `parse_cluster_map`, `job_status`, `stage_status`, `collect_measurements(stage)` →
`DisplacementSeries` (one per spin axis, site `k` and direction: amplitudes, `T` (NaN-masked), `J`, pair
keys) plus structured status reports (`converged | missing | running | failed | not_converged |
invalid`). Report/Fermi/SCF parsing and the job classification itself live in `rsutil.embedding`.

### 3.5 `tensor.py`

`SLCTensor` holds k-centric keys, `Γ` arrays `(n, 3, 3, 3)`, positions (Å), provenance, diagnostics.
Methods: `from_stage`/`from_series` (central / forward differences, polynomial linearity audit with R²
and quadratic/linear ratio, unfolding), `symmetrize_pairs` (`Γ_ijk^{αβμ} ← ½(Γ_ijk^{αβμ} + Γ_jik^{βαμ})`),
`asr_residual` (`Δ_ij = Σ_k Γ_ijk`, always stored), `enforce_asr("uniform" | "self_site")`, `dm`,
`symmetric_anisotropic`, `heisenberg`, `validate()` (Moriya-forbidden components on the raw data,
ASR > 5 % warning, centrosymmetric `Re/Im D_q < 1 %`).

### 3.6 `analysis.py`

`dm_fourier(t, q)` (paper Eq. 10), `nonlocal_anisotropy_fourier(t, k, k')`, `magnetoelastic_B`,
`magnetoelastic_Bprime` (paper Eqs. 9, B9-B10, attenuation `e^{−Λ r̄}`, polynomial extrapolation
Λ → 0), `magnetic_gruneisen` (`γ_m ≈ −J'_0 a / (3 J_0)`), unit helpers (mRy/Å ↔ J/m).

### 3.7 `export.py`

`save_hdf5/load_hdf5` (keys, Γ, positions, lattice, symmetry tables, config, manifest, diagnostics,
schema `rsutil-slc-tensor-v1`), `write_uppasd_mml` (UppASD-style spin-lattice coupling file + header),
`validation_report(t)` (plain text).

---

## 4. Workflow defaults (v1)

| setting | default | reason |
|---|---|---|
| mode | sECA | cheap; ECA available on identical decks |
| amplitudes | (0.01,) alat | paper; linear regime (paper Fig. 1) |
| differences | central ±u | cancels O(u²) (measured antisymmetry error 2-30 % at 0.01 alat) |
| solver settings | the host's | an embedded run must match its host (§9) |
| ECA zone | `scf_shells`/`scf_radius` | same semantics and code as `rsutil.impurity` |
| ECA mixing | the host's unless `embedded.mixtype/mixing_beta` | bcc Fe ECA: Broyden β 0.1 diverges; linear needs β ≲ 0.08 (§8) |
| `local_radius` | 0 (automatic) | identical for reference and displaced runs since `disp_site ∈ inclu` |

---

## 5. Validation plan

* Unit tests without Fortran: symmetry counts (bcc Fe, L1₀ FePt, AFM, P1), transformation-law
  consistency, exact round-trip unfolding (1e-12), deck/manifest round-trip, parser on mocked outputs,
  synthetic `J(r)` models for derivatives, ASR and `B'` convergence, HDF5 round-trip.
* Integration (manual, outside CI): reproduce upstream §6 for bcc Fe — done for sECA and, through the
  upstream decks, for ECA (§8); still open: the Chebyshev route with an `lld` scan, nsp=4 with several
  spin axes, an antiferromagnet (Q4), and a low-symmetry crystal.

---

## 6. Open questions and edge cases (to confirm before production)

* **Q1 – jtens equilibrium columns. Resolved upstream (de174af).** Up to bd217c7 `write_jtens_row`
  wrote `cr` into columns 12-17; de174af writes `cr_eq` (upstream test `SlcImpurity_smooth` now checks
  both column sets). RS-utils keeps `cluster_map.out` as the authority and cross-checks columns 12-17:
  `cr_eq` (new) or `cr` (old binaries) is accepted and recorded as `details["jtens_eq_columns"]`;
  anything else makes the run `invalid`.
* **Q2 – absolute DM sign and factor of A.** Upstream caveat 7.2: not checked against an independent
  code; the kernel expansion suggests `A` may be half the symmetric part. RS-utils stores `T` as
  written and converts to the paper's `𝒟` (`𝒟^z = ½(Γ^{xy}−Γ^{yx}) = −∂D_z/∂u`). Needs one cross-check
  (e.g. against SPR-KKR or a supercell DM calculation). *Upstream answer:* `A` is symmetric by
  construction, so `½(T^{xy}−T^{yx}) = −D^z` exactly; the sign difference to the paper is this
  convention, as implemented here. The absolute DM sign and the size of `A` remain unchecked against
  an independent code.
* **Q3 – double counting.** RS-LMTO: `H = −Σ_{i≠j}` over ordered pairs; the paper's Eq. (1) carries a
  ½. bcc Fe magnitudes agree without a factor 2 (1.256 mRy vs 1.31 mRy), so the paper's ½ is treated as
  notational. Confirm, because `B'` and `γ_m` scale with it. *Upstream answer:* the double sum
  follows from the 1/(4π) prefactor of the exchange formula; Γ^{xx,x} = 2.02 mRy/Å (hoh) against the
  paper's ~1.9 needs no factor 2 either. Decision: the paper's ½ is notational; `B'`, `B` and `γ_m`
  use Γ as written in `jtens.out` (no extra factor).
* **Q4 – AFM/ferrimagnet moments with nsp=4.** Is a down sublattice represented by `mom = −ŝ` or by
  `mom = ŝ` and a negative spin polarization in the potential? v1 keeps `mom = ŝ` and the host
  potential's polarization; `magnetic_signs` are read from the config (host moments as fallback).
  *Upstream answer (untested there):* a down sublattice is `mom = −ŝ` in that type's `&par`;
  `jtens.out` treats antiparallel moments as the same axis. KNOWN_ISSUES lists a moment collapse for
  nsp=1 with `mom = −z` and a suspected sign flip for `mom(3) < 0` in the GBT code. So v1's `mom = +ŝ`
  is right for ferromagnets only; before an antiferromagnet with nsp=4 is used, run a smoke test
  (both conventions, compare moments and `J` with the collinear host) and then write `mom = σ ŝ`.
* **Q5 – on-site pairs.** `B_μκ` (paper Eq. B10) needs `Γ_iik` (on-site tensor). Does `pair_ri = pair_rj`
  give the on-site LKAG tensor in `jtens.out`? Until confirmed, `include_onsite=False` and `B_μκ` is
  computed only when on-site data exist.
* **Q6 – sum over α in B'.** Eq. (B9) sums `Γ^{ααμ}` over α, which for an isotropic tensor gives 3×
  the Heisenberg derivative. v1 uses the Heisenberg-like part `tr(Γ^μ)/3` (`spin_trace="isotropic"`) and offers
  `"sum"`; confirm the intended normalization.
* **Q7 – ECA–sECA gap** (12-35 % upstream vs 3-5 % in the paper) and the unmet strict SCF criterion of
  the ECA runs: needs analysis before ECA results are used quantitatively. Findings so far (§8): the
  default Broyden mixing (β 0.1) is unstable near the ECA fixed point; linear mixing is stable for
  β ≲ 0.08 in bcc Fe but slow. The gap's dependence on the zone size can now be measured with a zone
  series (§9).
* **Q8 – UppASD format.** The spin-lattice coupling input of UppASD's SLD module is written as a
  documented text file (`i j k`, bond vectors in lattice units, 27 couplings or 3 for `mml_diag`);
  confirm column order and sign/normalization (`mml_scale`) against the UppASD reader.
* **Q9 – Spin-axis dependence.** Combining axes assumes `T` is independent of the reference direction
  (standard LKAG/Udvardi practice). The outer layer averages components obtained from several axes
  (e.g. `xx` from ŝ = y and ŝ = z) and reports their spread as a diagnostic of this assumption.
* **Q10 – host axis runs.** With SOC, RS-utils derives one bulk `nsp=4` SCF per axis from the user's
  host (only `nsp` and `mom` changed) unless the host can serve it: an nsp=2 host for a z-only plan, an
  nsp=4 host for the axis its moments point along (`generator.axis_runs`).
* **Q11 – reference runs use `ndisp=1` with `disp_vec=0`.** So that the automatic local region, `nmax`
  and `local_strux='site'` are identical in the reference and the displaced runs, the reference deck
  differs from a displaced deck only in `disp_vec`, `slc_mode`, `pre_processing` and `nstep`.
  *Confirmed upstream:* it is what `SlcImpurity_consistency` runs; same local region (nmax 609) as the
  displaced runs and `J` equal to the undisplaced reference to 2.5e-14 mRy. Omitting `slc_mode` costs
  nothing (the sECA Madelung shift is zero at u = 0; for ECA the flag only affects messages).
* **Q12 – `T` of non-magnetic sites.** Pairs that involve `σ = 0` sites are generated (they are needed for
  the ASR) but their `T` is whatever LKAG returns; confirm the expected magnitude before relying on them.
* **Edge cases handled:** displaced neighbour crossing `sqrt(r2)` (fatal upstream: choose `r2` away from a
  shell; RS-utils checks `|u|` against the distance of the nearest shell to `sqrt(r2)`); labels ≤ 8
  characters; pairs ≤ 100000; `ndisp ≤ 64` (v1 uses 1); sites with `σ = 0` (empty spheres, nonmagnetic
  atoms) are kept as displacement sites but their pairs only enter through `T` of magnetic sites.

---

## 7. Implementation notes (v1, as built)

* Modules and tests: `rsutil/slc/{config,symmetry,generator,parser,tensor,analysis,export,cli}.py`;
  `tests/test_slc_symmetry.py` (20), `tests/test_slc_io.py` (20), `tests/test_slc_tensor.py` (9),
  `tests/test_slc_zone_series.py` (5); the shared layer is covered by `tests/test_impurity.py` (11).
  `tests/slc_fake.py` is a stand-in for RS-LMTO that writes `jtens.out`, `cluster_map.out`,
  `report.out`, `fermi.out` and type files from an analytic, symmetry-consistent tensor model
  (Heisenberg `J(r)`, three-site DM, pseudo-dipolar `A`) and is used for end-to-end tests including the
  rendered Slurm wrapper and the CLI.
* Unfolding is solved as least squares: inner layer per axis over `M(ŝ)` (transverse 2×2 block × 3 `μ`),
  outer layer over `G_σ` (9 spin components × 3 `μ`). The transverse block is expressed in a frame of
  Cartesian unit vectors, so `NaN` entries of `jtens.out` never enter. Rank deficits raise
  `SymmetryCoverageError`; the outer residual measures the disagreement between spin axes (Q9).
* The outer layer needs, per target key, data from every computed axis at *some* site; since the inner
  layer measures every `M(ŝ)` orbit, the SQA set is chosen from the point group of `G_σ` (rank 9 of the
  planes `⊥ R ŝ`). This reproduces 1 (cubic) / 2 (tetragonal, hexagonal, trigonal) / 3 (lower) axes.
* With a site inversion (or any `g ∈ M_k` with `Rê = −ê`) the symmetric unfolding combines `+u` on a
  pair with `+u` on its image, i.e. `−u` on the pair: forward differences become central after
  unfolding (verified in `test_linearity_audit_and_forward_differences`). This is why
  `use_neg_u_symmetry=True` is safe there; the raw forward derivatives still carry the `O(u)` error and
  are what the linearity audit and the raw-symmetry check see.
* `B'` attenuation uses `r̄` in units of alat (Λ dimensionless, as in the paper's Fig. 5); the
  polynomial extrapolation (default Λ ∈ [1.5, 3], cubic) is reported together with the unattenuated
  finite sum (`direct`). For a finite model the extrapolation error shrinks from 15 % to 0.3 % as the
  Λ grid approaches 0 (test), so the grid is a user choice to be converged for real data.
* `γ_m` uses `a J'_0 = Σ_j Σ_k Γ^{iso}_{0jk}·(r_k − r_0)` (homogeneous dilation) and `J_0` from the
  reference runs' equilibrium `J` within `bond_cutoff`; `approximation="two_body"` keeps `k ∈ {0, j}`.
* Convergence policy: `advance`/`collect` use only `converged` runs unless `--accept-not-converged` is
  given. Even then a `converged=F` run is used only if its mixing residual (per-step `Diff` from
  `rslmto.log`, else `Total RMS Diff` of `report.out`) ends ≤ `1e-6` and ≤ 10× its minimum along the
  run (`rsutil.embedding.scf.scf_acceptance`); accepted runs are listed in the manifest (`accepted_parents`) and in
  `diagnostics["accepted_not_converged"]`. See §8 for why the growth criterion is needed.

## 8. Reproduction: bcc Fe with rslmtoasa `bd217c7`/`de174af` (now `main`, `d932369`)

Setting of `tests/validation/val_slc_fe.py` upstream: bcc Fe, `alat = 2.8612 Å`, `nsp = 2` (collinear,
SOC, axis z), `recur = 'block'`, `lld = 20`, legacy strux (`rc 80`, `ct 3.0`, `r2 9.0`), `u = 0.01 alat`
along x on the origin, bonds b1 = (½,½,½), b2 = (−½,½,½). Host: bulk SCF (60 steps) per `hoh`.
RS-utils stage (run with the v1 configuration; in v2 terms): `amplitudes (0.01,)`, `bond_cutoff 2.86 Å`,
`displacement_cutoff 2.49 Å`, ECA zone `scf_shells 1` (origin + 8 NN); the host deck supplies `lld 20,
nsp 2, recur block, strux_backend legacy`. Γ in mRy/Å.

| quantity | upstream | upstream deck, this build | RS-utils workflow |
|---|---|---|---|
| E_F hoh F / T (Ry) | −0.069559 / −0.085291 | — | −0.069559 / −0.085291 |
| sECA J1 hoh F / T | 0.704457 / 1.256180 | 0.704457 / — | 0.704470 / 1.256205 |
| sECA Γ^{xx,x} b1, hoh F | +0.511355 | +0.511355 | +0.511378 (unfolded +0.511378) |
| sECA Γ^{xx,x} b2, hoh F | −0.511354 | −0.511354 | −0.511378 |
| sECA Γ^{xx,x} b1 / b2, hoh T | +2.017201 / −2.020675 | — | +2.017265 / −2.020715 (unfolded 2.019075) |
| ECA Γ^{xx,x} b1, hoh F | +0.689984 | +0.690039 (final Diff 5.8e-7) | Broyden β 0.1: displaced runs diverge (5e-3), refused; linear β 0.07, all runs `converged=T`: +0.689882 (unfolded +0.689882) / b2 −0.689882 |
| ECA hoh T | +2.260730 | u=0 run diverges (NaN) | reference diverges (NaN): refused; linear β 0.05: stable |

* sECA: the ~5e-5 relative offset comes from the reference run (newclubulk route with frozen
  parameters, which differ from the upstream deck's by ~1e-10); the binary reproduces upstream exactly.
* Validation, sECA hoh F: passes; `asr_relative` 0.23 (warning). The ASR residual is entirely the
  antisymmetric (DM-like) part: with a displacement cutoff of 0.87 alat only `k ∈ {i, j}` enter for NN bonds, and the
  three-site DM needs `k ≠ i, j`. Production runs need a larger `displacement_cutoff`.
* Validation, sECA hoh T: `moriya_forbidden_dm` fails (4.7e-4) and `raw_symmetry` warns (5e-4): the
  block recursion with `hoh` breaks b1 ↔ −b2 by 3.4e-3 (upstream caveat 7.1). The check catches it.
* ECA: the 9-site impurity SCF (Broyden, β 0.1, 40 steps, `conv_thr 5e-9`) never reaches `converged=T`.
  hoh F: the upstream ±u runs (started from the host) decay to ~6e-7; the workflow's displaced runs
  (started from the reference output, Diff 2e-8) follow almost the same path to ~1e-5 at step 20 and
  then grow to 5e-3 — accepting them gave Γ = 2.216 while `validate()` still passed, which motivated
  the residual gate above. hoh T: the u=0 run grows from 7.5e-6 by ×1.1–1.4 per step to 0.1 and ends
  with NaN fields, identically for the upstream deck. Linear mixing (β 0.05) is stable for hoh F but
  slow (×0.97 per step, 1.9e-5 after 60 steps); for hoh T it is stable as well (7.5e-6 → 7.1e-7 in 40
  steps, no NaN). The workflow's displaced decks started from the *host* potentials instead of the
  reference output reproduce the upstream trajectory to 4 digits (final 5.8e-7) and Γ = +0.690060.
  Conclusion: the ECA fixed point exists and is the same; Broyden (β 0.1) is unstable near it and its
  outcome depends on 1e-8 differences in the starting point. Linear mixing has a strongly negative
  mode (≈ −18 to −24 in units of the SCF map) besides the slow one: β 0.2 and 0.3 diverge (×2.7 and
  ×4.6 per step), β 0.09 diverges slowly (×1.12) near the converged reference, β 0.07 is stable. ECA
  production therefore needs `embedded = {"mixtype": "linear", "mixing_beta": 0.07, "self_steps": ~300}`
  (bcc Fe) or a fix of the Broyden history in rslmtoasa; the residual gate keeps diverged runs out of the
  tensor either way.
* ECA hoh F through the workflow with these settings (rslmtoasa `de174af`, `mixtype linear`,
  `mixing_beta 0.07`, `self_steps 300`): the reference converges in 91 steps and the four displaced
  runs (warm-started from the reference output) in 280–281 steps, all with `converged=T` and a final
  Diff of 4.8–4.9e-9, so no run needs `accept_not_converged`. Γ^{xx,x} b1 = +0.689882 and b2 = −0.689882
  mRy/Å, J1 = 0.704450 mRy. That is 1.5e-4 relative to upstream (+0.689984), whose ±u runs stop at
  Diff ≈ 6e-7 without converging; the host-start Broyden decks (+0.690060) stop at the same level.
  Validation passes; `asr_relative` is 0.17 (warning), for the same reason as for sECA (displacement
  cutoff 0.87 alat). The displaced runs were interrupted and restarted from their `_scf.nml` checkpoints
  (copied to `_out.nml`); the residual continued from where it stopped (2.2e-7 → 2.0e-7).
  ECA hoh T with linear mixing has not been run through the workflow.

## 9. Embedded runs shared with `rsutil.impurity`

SLC reference/displaced runs and ordinary impurity runs are the same kind of calculation (an embedded
cluster, `calctype = 'I'`) and are built by one package, `rsutil.embedding`:

| module | role |
|---|---|
| `host` | converged hosts: bulk `B` (`newclubulk`), surface `S` (`newclusurf`, rebuilds the surface from the inherited `&lattice` keys), layered `L` (read, refused for embedding: rslmtoasa has no cluster route for `buildinterface` yet) |
| `deck` | `input.nml` = host deck + embedding keys only (`calctype`, `pre_processing`, `ntype`, `nclu`, `ct`, `inclu`, labels, `fix_fermi`, `nstep`, mixing); labels `<El>-I###` impurity, `<El>-G###` zone, `<El>-K###` displaced |
| `zone` | self-consistent zone by `scf_radius` (Å) or `scf_shells`, empty spheres skipped; expansion test of the outer shell against the host |
| `scf` | completion line, residual history, acceptance gate, per-site moments/charges |
| `stage` | file-based job states, execution evidence, Slurm arrays |

`rsutil impurity prepare|advance|render-slurm|status|collect` is the impurity stage on top of it.  With
`--expand` the zone grows one shell at a time (restarting from the previous potentials, the new shell
from the host) until the outermost shell's moments and charges match the host within
`--moment-tolerance`/`--charge-tolerance` (defaults 0.01 μB, 0.005 e) or `--max-shells` is reached;
frozen host types without reference values (bulk types of a surface host) are skipped in the test.

SLC ECA zones use the same selection, but their automatic growth is driven by Γ, not by moments: a
displacement of 0.01 alat perturbs moments by ~10⁻⁴ μB, so a moment criterion says nothing about whether
Γ is converged.  A **zone series** (`rsutil slc zone …`, `rsutil.slc.zone_series`) holds one ECA stage per
zone size `scf_shells = n0, n0+1, …` with otherwise identical settings.  `advance` drives the newest stage;
when its tensor is complete it computes

    δ = max |Γ(n) − Γ(n−1)| / max |Γ(n)|   (common keys)

and either finishes (`δ ≤ gamma_tolerance`, default 0.02) or prepares stage `n+1`, up to `max_shells`
(default 3).  Stage `n+1` is warm-started from stage `n` (`prepare_slc_stage(seed_stage=…)`): its host-axis
runs from the seed's host-axis outputs, its reference run site by site (matched by position) from the
seed's converged reference potentials; new-shell sites start from the host.  The seed changes only the
starting point, so it is recorded in the manifest (`seed`, per job `seeded_from`) but is not part of the
stage identity.  The history records δ, the worst key, the leading component before/after and each
stage's validation result; `collect` exports the final stage's tensor with that history in its
diagnostics.

```text
rsutil slc zone prepare HOST --config eca.json --destination zone --gamma-tolerance 0.02 --max-shells 3
rsutil slc zone render-slurm SERIES --executable rslmto.x    # first phase with pending jobs of the active stage
rsutil slc zone advance SERIES                                # after each array; prepares the next zone when due
rsutil slc zone status SERIES
rsutil slc zone collect SERIES --output gamma.h5 --summary zone.json
```
