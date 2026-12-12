# Support matrix

<!-- REVIEW: This matrix was carried over from the pre-1.0 qualification and should be reviewed by the maintainer. -->

This page is for users deciding what to rely on. It states which RS-utils
workflows (including high-throughput campaigns) are validated, which are
usable only with qualifications, and which are not supported.

## Status labels

- `READY`: validated within the stated boundary.
- `RESTRICTED`: usable only with the stated qualification or in a limited domain.
- `EXPERIMENTAL`: available for evaluation, not a general production claim.
- `UNSUPPORTED`: not a validated workflow, or deliberately fail-closed.

## Workflows

| Capability | Status | Qualification |
| --- | --- | --- |
| Ordinary bulk setup | READY | Tested with bcc, FeN and FePt examples; setup is isolated and transactional. |
| HCP setup | RESTRICTED | Generic lattice validation is covered, but no end-to-end HCP setup run is validated. |
| Supercell setup | READY | Seeded supercell generation is deterministic and non-destructive. |
| Surface setup | RESTRICTED | Unequal-count semantics validate; surface potential generation is not claimed. |
| Impurity/defect setup | RESTRICTED | Impurity label/count semantics validate; no broad defect workflow is claimed. |
| Impurity stage and zone growth (`rsutil impurity`) | EXPERIMENTAL | Bulk and surface hosts; tested against simulated RS-LMTO outputs only. Layered hosts (`calctype='L'`) are refused: RS-LMTO-ASA has no cluster pre-processing for them. |
| Spin-lattice couplings, sECA (`rsutil slc`) | RESTRICTED | Reproduces the upstream bcc Fe validation (nsp=2, one spin axis) to 5e-5 relative; collinear textures only; bulk hosts only. |
| Spin-lattice couplings, ECA and zone series | EXPERIMENTAL | The ECA SCF needs stable mixing (bcc Fe: linear, β ≲ 0.08); non-converged runs are used only on request and only with a small, non-growing residual. |
| Spin-lattice couplings with several spin axes (nsp=4), AFM | EXPERIMENTAL | Symmetry and unfolding are tested on simulated outputs; no real nsp=4 multi-axis or antiferromagnetic run has been validated (see `docs/SLC_DESIGN.md` Q4). |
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
| Conductivity | UNSUPPORTED | Insufficient machine-readable unit/operator context; the parser refuses such input. |
| Damping | UNSUPPORTED | Insufficient validated format/context. |
| Older interaction output formats | RESTRICTED | Audited scalar/DMI current formats are ready; older or unverified tensor variants require explicit review. |
| Versioned current interaction formats | READY | Versioned result schemas preserve source units, provenance and tensor meaning for the supported scalar/DMI paths. |
| Versioned TB | READY | Versioned metadata, index base, units and provenance are preserved on export. |
| Older tight-binding formats | RESTRICTED | Conversion and geometry checks are exact and fail closed; older source formats require explicit review. |
| ASE structure interop | READY | `Atoms <-> RSStructure` conversion preserves identity and units. |
| ASE automatic setup | EXPERIMENTAL | Requires explicit opt-in; a placeholder policy, not a production setup generator. |
| Campaign generation | READY | Deterministic identity, collision detection and seeded reproducibility. |
| Authoritative campaign/exchange reuse | READY | Fresh regeneration rejects coordinated tampering of scientific files and historical manifests. |
| Slurm rendering | READY | Shell-safe array script and run-list rendering. |
| Slurm execution | RESTRICTED | Validated only with controlled local execution; execution through a real scheduler or remote cluster is not validated. |
| Convergence-aware status/collection | READY | Filesystem-only status; handles parse failures, sidecars, hashes, stale reports and execution state. |
| Collection | READY | Result collection and sidecar/provenance handling. |
| AiiDA integration | UNSUPPORTED | Outside the validated boundary. |
| UppASD workflow integration | UNSUPPORTED | Outside the validated boundary; UppASD export remains available. |
| Database backend | UNSUPPORTED | Not implemented. |
| ML training | UNSUPPORTED | Not implemented. |

## Known limitations

- Transport/damping parsers and full tensor writer support are fail-closed
  or experimental because no upstream format specification is available for
  them.
- The setup kernel can report `lld=21` for the default setup while the
  normalized spec carries `rec_steps=20`; this is reported as a warning.
- Electronic reports can contain explicit `Not converged!` markers and do not
  establish units for every energy/moment field; the parser does not infer
  convergence or units.
- Tight-binding overlap data is not provided by the upstream versioned writer
  and is absent from the model. `control%nsp` is recorded only when supplied by
  the input/metadata contract.
- Generic noncollinear magnetic symmetry, scheduler submission/retry/restart,
  database backends, ML training, AiiDA integration and automated UppASD
  workflow integration are not part of the campaign workflow.
