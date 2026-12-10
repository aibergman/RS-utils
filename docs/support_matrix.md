<!-- REVIEW: This matrix was carried over from the pre-1.0 qualification and should be reviewed by the maintainer. -->

# Support matrix

This page states which high-throughput (HT) workflows in RS-utils are
validated, which are usable only with qualifications, and which are not
supported.

## Status labels

- `READY`: validated within the stated boundary.
- `RESTRICTED`: usable only with the stated qualification or in a limited domain.
- `EXPERIMENTAL`: available for evaluation, not a general production claim.
- `UNSUPPORTED`: not a validated workflow, or deliberately fail-closed.

## Workflows

| Capability | Status | Qualification |
| --- | --- | --- |
| Ordinary bulk setup | READY | Validated with bcc, FeN and FePt fixtures against the real Fortran worker; setup is isolated and transactional. |
| HCP setup | RESTRICTED | Generic lattice validation is covered, but no end-to-end HCP worker fixture is validated. |
| Supercell setup | READY | Seeded supercell generation is deterministic and non-destructive. |
| Surface setup | RESTRICTED | Unequal-count semantics validate; surface potential generation is not claimed. |
| Impurity/defect setup | RESTRICTED | Impurity label/count semantics validate; no broad defect workflow is claimed. |
| Stochastic transformations/SQS | READY | Seeded transformations reproduce; active unseeded stochastic generation is rejected. |
| Scalar exchange J | READY | Canonical pair generation, manifests and result parsing preserve the source units (mRy). |
| DMI vector D | READY | Results parse with source mRy provenance. |
| Raw anisotropic A tensor | EXPERIMENTAL | Meaning and ordering follow the source, but tensors from unverified external sources retain unknown units. |
| Derived full exchange tensor | EXPERIMENTAL | The derivation `J I + D(antisym) + A` is exact and missing components fail, but broader production tensor coverage is bounded. |
| Pair geometry | READY | Distance and displacement keep explicit length units and conventions through JSON/text export. |
| No-SOC FM symmetry | READY | Exact reduction is enabled only by an explicit collinear-FM context. |
| SOC FM symmetry | RESTRICTED | The source `nsp` controls SOC; reduction additionally requires an explicit collinear-FM reference and an axial magnetization axis. |
| AFM/ferrimagnetic symmetry | RESTRICTED | Conservative identity/full-pair behavior only; no general magnetic reduction is claimed. |
| Generic noncollinear symmetry | UNSUPPORTED | No general equivalence is asserted; a full inventory and domain review would be required. |
| SCF parsing/convergence | READY | Converged, non-converged, malformed, unknown and execution-failure states are distinct. |
| Conductivity | UNSUPPORTED | Insufficient machine-readable unit/operator context; the parser fails closed. |
| Damping | UNSUPPORTED | Insufficient validated format/context; no scientific readiness claim. |
| Legacy interaction output formats | RESTRICTED | Audited scalar/DMI current formats are ready; legacy or unverified tensor variants require explicit review. |
| Versioned current interaction formats | READY | Versioned result schemas preserve source units, provenance and tensor meaning for the supported scalar/DMI paths. |
| Versioned TB | READY | Versioned metadata, index base, units and provenance are preserved on export. |
| Legacy TB | RESTRICTED | Conversion and geometry checks are exact and fail closed; legacy source formats require explicit review. |
| ASE structure interop | READY | `Atoms <-> RSStructure` conversion preserves identity and units. |
| ASE automatic setup | EXPERIMENTAL | Requires explicit opt-in; a placeholder policy, not production setup generation. |
| Campaign generation | READY | Deterministic identity, collision detection and seeded reproducibility. |
| Authoritative campaign/exchange reuse | READY | Fresh regeneration rejects coordinated tampering of scientific files and historical manifests. |
| Slurm rendering | READY | Shell-safe array script and run-list rendering. |
| Slurm execution | RESTRICTED | Validated only with controlled local execution; no scheduler or remote cluster execution has been validated. |
| Convergence-aware status/collection | READY | Filesystem-only status, parse failures, sidecars, hashes, continuation, stale-report and execution-state handling. |
| Collection | READY | Result collection and sidecar/provenance handling. |
| AiiDA integration | UNSUPPORTED | Outside the validated boundary. |
| UppASD workflow integration | UNSUPPORTED | Outside the validated boundary; UppASD export remains available. |
| Database backend | UNSUPPORTED | Not implemented. |
| ML training | UNSUPPORTED | Not implemented. |

## Known limitations

- Transport/damping parsers and full tensor writer support remain fail-closed
  or experimental because no upstream format evidence is available for them.
- The legacy setup kernel can report `lld=21` for the default historical
  setup while the normalized spec carries `rec_steps=20`; this is kept as a
  compatibility warning.
- Electronic reports can contain explicit `Not converged!` markers and do not
  establish units for every energy/moment field; the parser does not infer
  convergence or units.
- Tight-binding overlap data is not provided by the upstream versioned writer
  and is absent from the model. `control%nsp` is recorded only when supplied by
  the input/metadata contract.
- Generic noncollinear magnetic symmetry, scheduler submission/retry/restart,
  database backends, ML training, AiiDA integration and automated UppASD
  workflow integration are not part of the HT workflow.
