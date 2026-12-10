# Transport and damping outputs

This page states which RS-LMTO transport (conductivity) and damping outputs
RS-utils can and cannot read today, and what the files contain.

## What RS-utils reads

| Output | Read by RS-utils? |
| --- | --- |
| Exchange tables `jijso.out`, `dijso.out`, `aijso.out` (and `fo`/plain variants) | Yes, see [Exchange results](exchange_results) |
| Pair damping table `alldampings.out` | Plotting only: `rsutil` exchange plots can draw it as a table of pair values (`alpha`); it is not converted to a result model |
| Conductivity files (`cond_total.out`, `<element>_cond.out`, orbital-resolved files) | No. Recognised by name, never parsed |
| Energy-resolved damping `damping-energy.out` | No. Recognised by name, never parsed |
| Magnetic-inertia files | No |

`rsutil.results.transport.parse_transport_result(path)` inspects a file or a
run directory. When it finds one of the recognised transport or damping
file names it returns an *unsupported* result: the source files and their
SHA-256 hashes are recorded together with a diagnostic, and no numeric values
are returned. A missing path raises a missing-file error. No units are
assumed and no values are guessed.

The reason is that the RS-LMTO text writers emit bare numeric columns. Units,
the operator channel, normalisation and the calculation options are not
written into the files, so a number cannot be labelled as, for example, an
electrical conductivity in SI units.

## File contents

### Conductivity

Conductivity is requested with `&calculation post_processing='conductivity'`;
`&control` selects `cond_type` (`charge`, `spin`, `orbital`, and
accumulation/torque modes), `cond_calctype`, `cond_ll` and `random_vec_num`.

* `cond_total.out` and `<element>_cond.out` (per type): three columns,
  `E-Ef`, integrated real response, integrated imaginary response.
* `cond_total_orb_real.out`, `cond_total_orb_im.out` and the per-type
  `<element>_cond_orb_real.out` / `<element>_cond_orb_im.out`: `E-Ef`
  followed by the orbital-resolved components in 19-field formatted rows.

The files carry no header. The channel (`charge`, `spin`, `orbital`) is not
recorded in the output, only in the input of the run that produced it. The
energy axis is energy relative to the Fermi level on the calculation's energy
mesh; it is not a frequency, so these files are not an optical-conductivity
spectrum.

### Gilbert damping

Damping is requested with `&calculation do_damping=.true.` and needs a
spin-polarised calculation with spin-orbit coupling.

* `alldampings.out`: header `i j`, then nine tensor components (row-major
  over the two Cartesian indices), the transverse average `0.5*(xx+yy)`, the
  pair distance and the three Cartesian components of `rij`. Site indices are
  one-based. `rij` is `ri - rj`.
* `damping-energy.out`: `E-Ef` followed by nine real tensor components,
  summed over pairs.

No units or normalisation are written.

### Other files that are not damping

The experimental magnetic-inertia files (`inertia-energy.out`,
`allinertias.out`, `example-real.out`, `example-imag.out`) are raw
torque-correlation data, not Gilbert damping. The `alpha` parameter and the
`output.lammpstrj` trajectory of the atomistic spin-dynamics module are
phenomenological inputs/outputs of a different calculation and are not
computed damping.

## Notes for RS-LMTO developers

For RS-utils to read these files, each result would need a versioned header
or sidecar giving: the observable and format version; the Green-function
route, method options (Chebyshev order, broadening, temperature) and input
hash; the energy axis and its unit (`E-Ef`, `E` or `omega`); the conductivity
channel, component order and units; the site/pair index convention and
orbital map; and, for damping, the tensor order, normalisation and units,
kept distinct from magnetic inertia and generic imaginary response.
