# Exchange result parsing

This page describes how RS-utils reads RS-LMTO exchange tables and what it
exports.

RS-utils represents magnetic interactions as an `ExchangeSet` of
`InteractionRecord` objects keyed by the canonical
`PairKey(i, j, R)`.  `i` and `j` are zero-based reference-cell sites and `R`
is an integer translation in the reference lattice basis.  The output table's
`itype` and `jtype` columns are one-based and are converted only at this
boundary.

## Supported tables

RS-LMTO writes the following headerless tables (an example is in
`examples/export/MnSi`). The column names are the same as in
[RS-LMTO file formats](file_formats_rslmto).

| File family | Columns, in order | Parsed field | Unit |
| --- | --- | --- | --- |
| `jijso.out`, `jijfo.out`, `jij.out` | `itype jtype r_ij[3] j_ij |r_ij|` | isotropic exchange `J` | mRy |
| `dijso.out`, `dijfo.out`, `dij.out` | `itype jtype r_ij[3] d_ij[3] |r_ij|` | DMI vector `D` | mRy |
| `aijso.out`, `aijfo.out`, `aij.out` | `itype jtype r_ij[3] A_ij[3x3] |r_ij|` | anisotropic component `A` | mRy |
| generic explicitly identified tensor file | `itype jtype r_ij[3] A_ij[3x3] [|r_ij|]` | anisotropic tensor only when the file contract says so | unknown unless an explicit unit header is present |

The first five fields after the two indices are Cartesian displacement
coordinates in the same scale as the supplied `RSStructure`; `|r_ij|` is a
redundant distance check. RS-LMTO writes scalar exchange, DMI, and `aij`
tensor values in mRy. Parsed values keep the numeric value and source unit;
no conversion is performed during parsing. For a standard RS-LMTO filename, a
contradictory `# unit:` header is rejected with `SOURCE_UNIT_MISMATCH`.

The three source observables are kept separate:

```text
J_iso          scalar isotropic exchange from jij*.out
D_vector       DMI vector from dij*.out
A_anisotropic  raw anisotropic tensor from aij*.out
J_full         derived complete tensor, only when J_iso, D_vector, and
               A_anisotropic all have compatible known energy units
```

The derived tensor follows the RS-LMTO convention:

\[
\mathsf{J}^{full}_{ij} = J_{ij}\mathsf{I} +
\begin{pmatrix}
0 & D_z & -D_y\\
-D_z & 0 & D_x\\
D_y & -D_x & 0
\end{pmatrix} + \mathsf{A}_{ij}.
\]

The Python operation is `InteractionRecord.full_exchange_tensor()` (or its
raising counterpart `require_full_exchange_tensor()`). A raw `aij*.out` row
is not a full exchange tensor and missing components are not zero-filled.

The nine `aij` values are serialized by Fortran in column-major array order.
Thus a row containing `1 2 3 4 5 6 7 8 9` reconstructs as
`((1,4,7),(2,5,8),(3,6,9))`.

Tensor-shaped rows are accepted only when the filename or header explicitly
identifies a tensor, so a widened scalar table cannot be silently
reinterpreted. A generic tensor filename without a source-unit declaration
is retained with `unknown` units rather than being assigned mRy by shape or
filename similarity.

The suffix/channel (`so` or `fo`) is retained as metadata.  SOC is retained
only when a header explicitly states it; it is not inferred from a filename.

## Geometry units

`ExchangePair` carries `length_unit` alongside its Cartesian displacement and
distance. Exchange JSON and `R_ij` mapping artifacts preserve this
field; data with no recoverable physical scale is labeled `unknown` or
`lattice`, never assumed to be Angstrom.

## Pair mapping and validation

Chemical element, RS type, and primitive-cell site are different identities.
The primitive site is identified geometrically by `PairKey(i,j,R)` and carries
the source RS type from `izp`; exchange-output `itype`/`jtype` are RS type
identities, never primitive-site indices. Rows are mapped using those type
values plus Cartesian displacement against the self-contained pair evidence in
`rsutil_exchange_manifest.json` and, when available, the supplied reference
structure. A missing, mismatched, or ambiguous mapping is fatal. Unambiguous
older manifests remain readable. RS-utils does not independently merge or
split chemically identical RS sites.

Parser failures are raised as result-parser errors.  Physics validation is
stored separately in `ExchangeSet.validation`: when both directions are
present, isotropic exchange is checked as symmetric, DMI as antisymmetric,
and a full tensor against the transpose relation.  These are warnings by
default and can be made errors with `strict_physics=True`.  No inversion or
crystal-symmetry constraint is applied without explicit structure/symmetry
proof.

## Export

`ExchangeSet.to_json()` and `write_exchange_json()` emit
`rsutil-exchange-result-v1`.  Every populated magnetic quantity contains its
value and unit, and the export retains source hashes, source rows, format
metadata, the canonical pair key, and optional derived geometry.

For human-readable interoperability, the canonical JSON can be rendered as a
deterministic TSV report:

```bash
rsutil exchange export-text exchange-result.json --output jij_report.txt
```

The report includes explicit J/D/A and distance units, RS labels and types,
Cartesian displacement, and the integer `PairKey(i,j,R)` components.  It is a
convenience/interop product generated from the parsed `ExchangeSet`; it does
not reparse raw exchange output.  Structured versioned RS-utils exchange
results remain the authoritative representation.

The raw tensor is serialized under `anisotropic_exchange_tensor`; the older
`exchange_tensor` key is still accepted when reading.

## Units of headerless tables

Headerless tables such as the MnSi example carry no unit; RS-utils assigns mRy
from the RS-LMTO writer convention. Exported records state their unit per
quantity, and a record saved with a different unit keeps that unit when
loaded. Reparse the raw output file to regenerate the result.
