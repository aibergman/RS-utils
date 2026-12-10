# ASE interoperability

This page describes converting between ASE `Atoms` objects and RS-utils structures.

ASE is an optional boundary adapter.  `RSStructure` remains the native
RS-utils contract, and ASE objects are not stored in manifests or result
models.  Install the optional dependency with:

```bash
pip install 'rslmto-utils[ase]'
```

Conversion preserves cell-row orientation, Cartesian positions in Å, PBC
flags, species, atom order, and JSON-compatible ASE metadata/arrays:

```python
from ase.io import read

from rsutil.ase import from_ase, to_ase

atoms = read("structure.cif")
structure = from_ase(atoms)
round_tripped = to_ase(structure)
```

When present, numeric RS type identity is preserved through the
`rsutil_rs_type_indices` metadata key. It is separate from free-text RS labels
and from the primitive-cell site index.

The `Atoms <-> RSStructure` conversion above is the supported ASE
interface. Generating a full RS-LMTO setup directly from an ASE structure is
an opt-in, experimental convenience: it emits placeholder LMTO parameters
(`rc`, `ct`, recursion dimensions, and related values), not reviewed
defaults, and it does not create RS-LMTO element potential files. To use it,
pass `experimental=True` and provide the potential resources explicitly:

```python
from ase.io import read

from rsutil.ase import run_setup_from_ase
from rsutil.core import SetupSpec

atoms = read("structure.cif")
result = run_setup_from_ase(
    atoms,
    "runs/structure-setup",
    SetupSpec(seed=42),
    resources=["potentials/Fe.nml", "potentials/Pt.nml"],
    experimental=True,
    collision_policy="error",
)
if not result.success:
    raise RuntimeError(result.to_dict())
```

The adapter accepts fractional `RSStructure` coordinates when converting to
ASE, and supports `angstrom`, `bohr`, `nm`, and `pm` length units.  Unknown
units fail explicitly instead of being silently interpreted as Å.

The experimental helper derives the initial Wigner-Seitz radius as
`(3 V_atom / (4 pi))^(1/3)`; check this value and the other generated
parameters before running a calculation.
