# Quick start

This page is the shortest path from an installed RS-utils release to a
small campaign of RS-LMTO calculations (a high-throughput pilot). It is for
users who want to prepare, run, and collect many calculations in a controlled
way. Read the [support matrix](support_matrix) before scaling a campaign:
some workflows are marked `RESTRICTED`, `EXPERIMENTAL`, or `UNSUPPORTED`.

## 1. Install a release wheel

For a user or cluster deployment, install the release wheel into a dedicated
environment.

```bash
python -m venv rsutil-env
source rsutil-env/bin/activate

# from PyPI ...
python -m pip install rslmto-utils
# ... or from a downloaded wheel
python -m pip install /path/to/rslmto_utils-1.0.0-<python>-<abi>-<platform>.whl
python -c "import rsutil; print(rsutil.__version__)"
```

The version check prints the installed version (for example `1.0.0`).
Developers working on the source tree can use
`python -m pip install -e '.[test]'`; see [testing](dev/testing) for the
build and test procedure.

## 2. Requirements

- Python 3.11 or newer is supported.
- The wheel includes the compiled Fortran component. A build from source
  needs a working CMake and Fortran compiler/runtime; the cluster runtime
  must be compatible with the wheel’s platform and compiler runtime.
- Core runtime dependencies are NumPy, pymatgen, and f90nml. `ase`, band/DOS
  analysis, visualization, and test tooling are optional extras.
- Slurm is required only for the rendered Slurm helper path. Campaign
  generation, status, and collection use local filesystem evidence and do not
  require a scheduler.

See [testing](dev/testing) for detailed build, wheel, and test requirements.

## 3. Single-calculation commands

Individual runs use the setup and exchange commands directly:

```bash
rsutil setup bulk                 # setup in the current working directory
rsutil -J --cutoff 3.0 --unique  # generate exchange jobs
```

See {doc}`cli_section` for the full option set and {doc}`compatibility` for
the legacy flag forms. Campaigns provide deterministic preparation around
these same operations; they do not replace them.

## 4. Campaign lifecycle

A campaign follows this lifecycle:

```text
prepared RS source -> SCF campaign -> converged canonical result
    -> explicit exchange stage -> canonical exchange result
```

Scientific identity, operational resources, source provenance, and exchange
stage provenance are kept separate: setup/source content determines an
entry's identity, scheduler allocation is operational metadata, CIF hashes are
campaign-level source evidence, and an exchange stage records the parent
result and policy used to prepare its jobs.

### Scaffold a prepared source collection

For a collection of prepared RS-LMTO source bundles:

1. Generate `input.nml` and `lattice.nml`, for example with
   `rsutil setup cif` (see {doc}`cif_conversion`) or another trusted tool.
2. Keep `source.cif` alongside the source bundle when possible.
3. Run `rsutil campaign scaffold`.
4. Inspect the discovery and validation summary.
5. Run `rsutil campaign validate`.
6. Run `rsutil campaign create`.

```bash
rsutil campaign scaffold examples/campaigns/scaffold_sources \
    --name scaffolded-pilot \
    --output examples/campaigns/scaffolded_pilot.json
rsutil campaign validate examples/campaigns/scaffolded_pilot.json
rsutil campaign create examples/campaigns/scaffolded_pilot.json \
    --destination scaffolded-pilot-runs
```

An existing scaffold output is rejected by default. Use `--overwrite` only
for a deliberate replacement:

```bash
rsutil campaign scaffold examples/campaigns/scaffold_sources \
    --name scaffolded-pilot \
    --output examples/campaigns/scaffolded_pilot.json --overwrite
```

Scaffolding discovers existing prepared bundles only; it does not convert
CIF files. In the campaign model, `structures` is the source/material
catalog, while `entries` is the calculation matrix, so one structure can be
used by several entries.

Validate and create a representative campaign from the checked-in example:

```bash
rsutil campaign validate examples/campaigns/ht18_pilot.json
rsutil campaign create examples/campaigns/ht18_pilot.json \
    --destination pilot-runs
```

Render a site-specific Slurm array for review. The executable, launcher,
modules, partition, account, and resource choices belong to the cluster
administrator:

```bash
rsutil campaign render-slurm pilot-runs/campaign_index.json \
    --executable /path/to/rs-lmto \
    --launcher 'srun --exclusive' \
    --partition compute --account project --time 02:00:00 \
    --resource cpus_per_task=8 \
    --env-preamble 'module load gcc'

cd pilot-runs
sbatch submit_array.sbatch
cd ..

rsutil campaign status pilot-runs
rsutil campaign collect pilot-runs --csv pilot-runs/results.csv
```

Entries may optionally carry operational resource requirements, for example
`"resources": {"ntasks": 8, "memory": "4G", "time": "02:00:00"}`.
With entry overrides, rendering creates one Slurm array per homogeneous
resource class and writes `resource_plan.json` plus `submit_all.sh`. Resource
allocation is operational policy, not scientific calculation identity.
RS-utils does not infer an MPI size; choose resources from your own scaling
tests.

`create` prepares setup-owned run directories but does not execute RS-LMTO.
For a homogeneous campaign, `render-slurm` writes the familiar
`slurm_run_list.tsv` and `submit_array.sbatch`; resource-aware campaigns put
these files under their class directories. It does not submit them. Inspect
the rendered files before submitting. `status` and `collect` do not query
Slurm, retry jobs, restart runs, or manage dependencies.
See [campaigns](campaigns) for the full schema and state table.

## 5. Interpret statuses scientifically

Execution success, parser validity, and SCF convergence are independent:

1. A zero process exit proves only that the launched command exited normally.
2. Parser validity proves that an output matches a supported result format.
3. Scientific convergence requires explicit SCF convergence evidence.

A parseable result is not necessarily converged. The convenience
`COMPLETED_VALID` state is reserved for an entry with zero execution exit,
valid parsed output, and explicit convergence. Non-converged or
convergence-unknown results remain collectable but are not successful
scientific results. See the [campaign state table](campaigns).

## 6. Exchange workflow

Exchange is an explicit second campaign stage. The sequence is:

```text
SCF campaign
    ↓
inspect convergence
    ↓
explicit exchange prepare
    ↓
render Slurm array
    ↓
execute Atom_* jobs
    ↓
exchange status
    ↓
exchange collect
```

By default, only successfully executed, parse-valid, explicitly converged
parent calculations are eligible for exchange preparation. Full pairs are
the conservative starting point; symmetry reduction requires an explicitly
supported magnetic context.

```bash
rsutil campaign exchange prepare pilot-runs/campaign_index.json \
    --destination pilot-runs/exchange-stage \
    --cutoff 3.0 --full-pairs

# Use the parent directory of the manifest path printed by prepare.
rsutil campaign exchange render-slurm \
    pilot-runs/exchange-stage/<stage-id> \
    --executable /path/to/rs-lmto-exchange \
    --launcher 'srun --exclusive' \
    --partition compute --account project --time 02:00:00 \
    --resource cpus_per_task=8

cd pilot-runs/exchange-stage/<stage-id>
sbatch exchange_submit_array.sbatch
cd ../../..

rsutil campaign exchange status pilot-runs/exchange-stage/<stage-id>
rsutil campaign exchange collect pilot-runs/exchange-stage/<stage-id>
```

Each stage is stored under its own `<stage-id>/exchange_stage_manifest.json`,
with its own jobs and artifacts. A changed parent result or exchange policy
therefore creates a new stage; identical preparation reuses valid
exchange-job directories.

Use `--unique` only with an explicitly supported magnetic context, for
example `--magnetic-reference collinear_fm` and any required axis. RS-utils
does not chain SCF and exchange automatically and does not retry jobs.

RS-utils preserves the canonical periodic identity `PairKey(i,j,R)`, source
site identity, and RS type identity. Chemically identical atoms can remain
distinct RS types when the RS input assigns them separately through `izp`.
The exchange service and parsers also retain explicit source units and
conservative magnetic-symmetry decisions.

Read [exchange jobs](exchange_jobs), [exchange results](exchange_results),
and [exchange symmetry](exchange_symmetry) before interpreting or reducing
large pair sets.

## 7. Recommendation

> **Start small.** Begin with a representative campaign and inspect
> convergence, manifests, and parsed results before scaling up.

## 8. Deployment and provenance

The recommended cluster shape is:

```text
release wheel -> dedicated venv/environment module -> fixed RS-LMTO executable
    -> campaign manifest -> Slurm array
```

Preserve the following with every real campaign:

- RS-utils version and, when known, the Git commit;
- wheel filename and SHA-256 hash;
- RS-LMTO executable version and provenance;
- `campaign_index.json`, run manifests, and execution records;
- raw outputs, parsed result sidecars, and collection summaries.

The campaign layer does not provide a provenance server, restart manager,
scheduler daemon, or automatic SCF-to-exchange orchestration.

## Support boundaries

The [support matrix](support_matrix) lists the supported workflows. Its labels mean:

- `READY`: validated within the stated boundary;
- `RESTRICTED`: usable only with the stated qualification or limited domain;
- `EXPERIMENTAL`: available for evaluation, not a general production claim;
- `UNSUPPORTED`: not a validated workflow or deliberately fail-closed.

UppASD export is available (see {doc}`file_formats_uppasd`), but automated
UppASD integration is not part of the validated campaign workflow; there is no
automatic `SCF -> exchange -> UppASD` pipeline.
