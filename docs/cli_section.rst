.. _cli_section:

Command-Line Interface (CLI)
=============================

The **RS-utils CLI** (``rsutil``) provides single-run ``setup`` workflows
(bulk, surface, impurity, CIF conversion), band structure and DOS analysis,
plotting of calculation output (``viz``), campaign workflows for many
calculations, and flag-style commands for exchange-job generation and for
export to UppASD and LMTO47.  Every command is listed here with all of its
options; ``rsutil <command> --help`` prints the same information.

Where to go next: :doc:`quickstart` (first run and cluster use),
:doc:`campaigns` (campaign specification and Slurm), :doc:`cif_conversion`
(CIF conventions), :doc:`setup_safety` (non-destructive setup behaviour),
:doc:`support_matrix` (what is supported and what is experimental) and
:doc:`compatibility` (legacy flags and stable file layouts).

Top-level usage:

.. code-block:: bash

    rsutil {setup,bands,dos,exchange,campaign,viz} [options]
    rsutil [--setup|--exchange|--export|--lmto47|--lattice|--clust] [options]

``visualize`` is accepted as an alias of ``viz``.  The flag-style forms in the
second line are the legacy interface (see `Legacy flags`_).

Common Tasks
------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Task
     - Command
   * - Convert a CIF into ``lattice.nml`` + ``input.nml``
     - ``rsutil setup cif structure.cif -o run``
   * - Convert a CIF and run the setup in one step
     - ``rsutil setup bulk --cif structure.cif``
   * - Setup from ``input.nml`` + ``lattice.nml``
     - ``rsutil setup bulk``
   * - Setup and validate generated files
     - ``rsutil setup bulk --validate --summary``
   * - Supercell setup (non-destructive default)
     - ``rsutil setup bulk --supercell 2 2 2``
   * - 2D slab setup with isotropic margin
     - ``rsutil setup bulk --2d --z-iso-factor 0.5``
   * - Override recursion controls in ``&control``
     - ``rsutil setup bulk --rec-method chebyshev --rec-steps 200``
   * - Build exchange map
     - ``rsutil --exchange --cutoff 2.5 --unique``
   * - Export UppASD input set
     - ``rsutil --export --jij jijso.out --out uppasd_out``
   * - Export LMTO47 CTRL
     - ``rsutil --lmto47 --nspin 2 --lmx 3 --out lmto47_out``
   * - Plot band structure
     - ``rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 100 --output bands.png``
   * - Prepare a surface setup from converged bulk files
     - ``rsutil setup surface --bulk bulk_run --output surface_run``
   * - Prepare an impurity in a converged bulk or surface host
     - ``rsutil setup impurity --host host_run --xyz impurity.xyz --output impurity_run``
   * - Run an impurity stage with automatic zone growth
     - ``rsutil impurity prepare host_run --xyz impurity.xyz --destination imp-runs --expand``
   * - Plan a spin-lattice coupling stage
     - ``rsutil slc plan host_run --config slc.json``
   * - Compute DOS + moments
     - ``rsutil dos --lattice lattice.nml --hamiltonian rs2txt.dat --mesh 6 6 6 --electrons 16 --moments``
   * - Plot DOS files of a finished calculation
     - ``rsutil viz dos ./calc --output dos.png``
   * - Create a campaign of setup runs
     - ``rsutil campaign create examples/campaigns/pilot.json --destination campaign-runs``
   * - Export a structured exchange result as text
     - ``rsutil exchange export-text result.json --output exchange.tsv``

Surface preparation
--------------------

Prepare an RS-LMTO-ASA ``buildsurf`` calculation from an existing converged
bulk directory:

.. code-block:: bash

    rsutil setup surface --bulk tmp/fccCu --output tmp/fccCu001 \
        --hkl 0 0 1 --layers 6 --empty-spheres 1

The command creates a new output directory, copies the bulk host potential and
radial ground-state files, carries over ``lattice.nml`` for ``crystal_sym='file'``,
and writes ``input.nml`` plus ``surface_setup.json``. It sets
``pre_processing='buildsurf'``, ``calctype='S'``, and the bulk Fermi level with
``fix_fermi=.true.``. RS-LMTO generates the surface cluster when it runs.
RS-utils clones the converged host atom file for both the self-consistent
surface types. It generates empty-sphere radial parameters with the existing
Fortran setup kernel, then assigns a small starting occupancy while preserving
the kernel's native namelist array indexing. It does not need to discover
empty spheres in the bulk geometry. The ES seed uses the lowest-branch
free-electron PL values ``1.5``, ``2.25``, and ``3.1476`` for s, p, and d,
respectively, in both spin channels.

Options:

* ``--bulk DIR`` (the converged bulk directory) or ``--from-surface DIR`` (an
  existing RS-utils surface setup to expand) is required, exactly one of the
  two. ``--output DIR`` is required and names the new surface directory.
* ``--crystal-sym fcc|bcc|hcp|file`` selects or overrides the bulk symmetry.
  ``file`` requires ``lattice.nml`` in the bulk directory.
* ``--hkl INDEX [INDEX ...]`` selects a nonzero integer surface normal. For hcp, this is
  expanded to Miller-Bravais ``H K -(H+K) L``; four values can also be supplied
  directly as ``H K I L`` with ``I=-(H+K)``.
* ``--layers`` sets ``nlay``. RS-LMTO uses these near-surface planes as
  self-consistent representatives, and the output sets
  ``ntype_surface = ntype_bulk + nlay``.
* ``--empty-spheres`` assigns that many of the added representative types the
  empty-sphere label. It controls type labels, not extra geometric sites;
  ``buildsurf`` constructs the geometry and maps its planes to those labels.
* ``--empty-sphere-charge`` sets the initial occupancy per empty-sphere
  type. The default is 0.2 electrons; the same total amount is removed from
  interface-layer starting potentials when interface types are present.
* ``--charge-sigma`` sets the width, in layer spacings, of the erf-derived
  transfer profile. The default is 0.5; larger values spread the compensation
  farther into the interface. The weights are normalized over the available
  interface layers, so the net initial transfer is charge balanced.
* ``--orientation preserve`` keeps the input orientation and writes the
  requested normal to ``surftype``. ``--orientation global-z`` rigidly rotates
  the lattice and basis so the normal is global Z, writes ``lattice.nml``, and
  sets ``crystal_sym='file'`` and ``surftype='0 0 1'``.
* With ``--orientation global-z``, ``--align-bond X Y Z`` and
  ``--align-bond-to U V W`` remove the remaining in-plane rotation ambiguity.
  The first vector is a Cartesian bond direction in the original bulk frame
  (the units do not matter); the second is its desired Cartesian direction in
  the rotated frame and must lie in global XY. The source bond must lie in the
  selected surface plane. For example, for fcc(111),
  ``--align-bond 0 0.5 -0.5 --align-bond-to 1 -1 0`` aligns that bond with the
  global ``(1,-1,0)`` direction. The resulting Cartesian rotation matrix and
  alignment are recorded in ``surface_setup.json``. If omitted, the existing
  minimal normal-to-Z rotation is used.
* ``--n1``, ``--n2``, ``--n3``, ``--rc``, ``--self-steps``, and
  ``--mixing-beta`` set surface calculation controls. Defaults are 32, 32, 32,
  100, 15, and 0.01 respectively.
* Defaults when building from ``--bulk``: ``--hkl 0 0 1``, ``--layers 6``,
  ``--empty-spheres 1``, ``--orientation preserve``. When extending with
  ``--from-surface``, ``--layers`` is required and the geometry and
  charge-seed options (``--hkl``, ``--crystal-sym``, ``--orientation``,
  ``--align-bond``, ``--align-bond-to``, ``--n1``, ``--n2``, ``--n3``, ``--rc``,
  ``--empty-sphere-charge``, ``--charge-sigma``) are rejected because they are
  inherited from the source setup.

To expand an existing RS-utils surface setup, use it as the restart source:

.. code-block:: bash

    rsutil setup surface --from-surface tmp/fccCu001_3plus1 \
        --output tmp/fccCu001_5plus2 --layers 7 --empty-spheres 2

This example expands from three interface types plus one empty-sphere type to
five interface types plus two empty-sphere types. ``--layers`` is total ``nlay``
and includes empty-sphere types, so the expanded setup has ``nlay=7`` and
``ntype = ntype_bulk + 7``. Existing type restarts are preserved by label;
additional interface types are seeded from the deepest existing interface
restart, and additional empty-sphere types from the existing ES restart. The
surface normal, rotation, lattice, fixed Fermi level, charge-seed settings,
and other surface controls are inherited from ``surface_setup.json``. Pass
``--self-steps`` or ``--mixing-beta`` only when you want to override those
inherited SCF controls. The source manifest's original bulk directory must
remain available for rebuilding the input bundle. The source surface is left
unchanged and RS-LMTO regenerates the larger surface cluster when the new
calculation runs.

The source and destination must be separate directories; the destination must
not already exist. Built-in fcc/bcc/hcp inputs can use ``global-z`` without a
bulk ``lattice.nml``. Hcp uses the bulk ``celldm`` value when available and
otherwise uses ``c/a=1.633``.

Impurity preparation
--------------------

Prepare an embedded impurity calculation from a converged bulk or surface
calculation. The XYZ file uses standard XYZ structure: atom count, comment,
then one element symbol and Cartesian position in Å per row. Each listed atom
must coincide with a site in the host calculation's ``clust`` file. Coordinates
use the host calculation's Cartesian frame and origin.

.. code-block:: bash

    rsutil setup impurity --host tmp/fccCu --xyz impurity.xyz \
        --output tmp/Cu_imp --scf-radius 4.0

Without ``--scf-radius`` or ``--scf-shells``, only the XYZ impurity sites are
self-consistent. With a positive radius (or a number of neighbour shells), the
host sites within that distance (or in those shells) of any listed impurity are
added to the ``inclu`` list and each receives its own host-like atom type.
Empty spheres are excluded from the grown host region. The deck inherits every
solver setting of the host (``nsp``, ``lld``, ``recur``, ``hoh``, ...) and changes
only the embedding keys: it sets ``calctype='I'``, chooses ``newclubulk`` or
``newclusurf`` from the host, fixes the host Fermi level (``fix_fermi``),
stages converged host potentials, and generates seed atom files for impurity
elements the host does not contain. Layered hosts (``calctype='L'``) are
refused: rslmtoasa has no cluster pre-processing for them yet. The output
includes ``impurity_sites.xyz`` with the resolved site positions and
``impurity_setup.json`` with a setup manifest.

The host ``clust`` file defines the available sites and limits the largest
usable growth radius. Every selected site becomes a distinct self-consistent
type, so larger radii increase the number of types and atom files.

Options:

* ``--host DIR`` (required): converged bulk or surface calculation directory.
* ``--xyz FILE`` (required): XYZ file with the impurity element symbols and
  positions in Å.
* ``--output DIR`` (required): new impurity calculation directory.
* ``--scf-radius R``: also make host sites within ``R`` Å of an impurity
  self-consistent (default 0: none).
* ``--scf-shells N``: alternatively, the first ``N`` neighbour shells.
* ``--self-steps N``: impurity SCF steps (default 100).
* ``--mixing-beta B``: impurity mixing parameter (default 0.1).
* ``--mixtype linear|broyden``: impurity mixing scheme (default: the host's).

Impurity stages
---------------

``rsutil impurity`` runs the same setup as an HT stage (manifest with
provenance, Slurm arrays, file-based status with SCF convergence checks):

.. code-block:: bash

    rsutil impurity prepare HOST --xyz impurity.xyz --destination imp-runs --expand
    rsutil impurity render-slurm STAGE --executable rslmto.x --partition main
    rsutil impurity status STAGE
    rsutil impurity advance STAGE       # check the newest run; plan the next shell if needed
    rsutil impurity collect STAGE --output impurity.json

With ``--expand`` the self-consistent zone grows by one neighbour shell (the
new run restarts from the previous potentials) while the moments or charge
transfers of its outermost shell still differ from the host by more than
``--moment-tolerance`` (default 0.01 μB) or ``--charge-tolerance`` (default
0.005 e), up to ``--max-shells`` (default 4). A run whose SCF ended
``converged=F`` is used only with ``--accept-not-converged`` and only when its
last residual is at most 1e-6 and not growing. ``collect`` reports the
moments and charges of every self-consistent site and their deviation from
the host.

Options of ``rsutil impurity``:

* ``prepare HOST``: ``--xyz FILE`` (required), ``--destination DIR`` (parent of
  ``<stage_id>/``, default ``impurity-stage``), ``--scf-radius R`` or
  ``--scf-shells N`` (first zone), ``--self-steps N``, ``--mixing-beta B``,
  ``--mixtype linear|broyden`` (default: the host's), ``--expand``,
  ``--max-shells N``, ``--moment-tolerance M`` (μB), ``--charge-tolerance Q``
  (e), ``--json``.
* ``advance STAGE``: ``--accept-not-converged``.
* ``render-slurm STAGE`` (alias ``render``): ``--all`` also renders runs that
  already finished (default: pending runs only), plus the Slurm options below.
* ``status STAGE``: ``--json``, ``--verbose`` (also list converged runs).
* ``collect STAGE``: ``--output FILE`` (JSON), ``--accept-not-converged``,
  ``--json``.

Slurm options shared by every ``render-slurm`` command (``impurity``, ``slc``,
``slc zone``):

* ``--executable PATH`` (required): RS-LMTO-ASA executable; ``--launcher CMD``
  prefixes it (e.g. ``srun``).
* ``--job-name``, ``--partition``, ``--account``, ``--time``: ``#SBATCH``
  directives; ``--resource KEY=VALUE`` (repeatable) adds any other directive
  (e.g. ``--resource ntasks=4``).
* ``--env-preamble TEXT``: shell lines inserted before the run (module loads).

Spin-lattice couplings (``slc``)
--------------------------------

``rsutil slc`` computes the spin-lattice coupling tensor
``Γ_ijk^{αβμ} = ∂T_ij^{αβ}/∂u_k^μ`` (mRy/Å) by finite displacements in
RS-LMTO-ASA impurity runs (sECA or ECA), with crystal and magnetic symmetry
reduction. It needs RS-LMTO-ASA ``main`` from ``d932369``. The host must be a
converged bulk run; every embedded run inherits its solver settings (``nsp`` and
with it SOC, ``lld``, ``recur``, ``hoh``, ...). The configuration is a JSON file
with ``SLCConfig`` fields (lengths in Å); see :doc:`api/slc` and
``docs/SLC_DESIGN.md``.

.. code-block:: bash

    rsutil slc plan HOST --config slc.json            # symmetry plan and job counts; writes nothing
    rsutil slc prepare HOST --config slc.json --destination slc-runs
    rsutil slc render-slurm STAGE --phase reference --executable rslmto.x
    rsutil slc status STAGE
    rsutil slc advance STAGE                          # materialize jobs whose parents converged
    rsutil slc collect STAGE --output slc.h5 --report report.txt --uppasd uppasd/

Phases are ``host_axis`` (derived nsp=4 bulk runs, only with SOC when the host
cannot serve a spin axis), ``reference`` and ``displaced``; run them in this
order, calling ``advance`` after each.

Options:

* ``plan HOST``: ``--config FILE`` (required).
* ``prepare HOST``: ``--config FILE`` (required), ``--destination DIR`` (parent
  of ``<stage_id>/``, default ``slc-stage``), ``--json``.
* ``advance STAGE``: ``--accept-not-converged`` also uses parents whose SCF
  ended ``converged=F`` with a final residual ≤ 1e-6 that is not growing
  (recorded in the manifest).
* ``render-slurm STAGE`` (alias ``render``): ``--phase
  host_axis|reference|displaced`` (required), ``--all`` also renders converged
  jobs (default: pending jobs only, so the same command resubmits failures),
  plus the Slurm options above.
* ``status STAGE``: ``--phase PHASE``, ``--json``, ``--verbose``.
* ``collect STAGE``: builds, validates and exports the tensor.
  ``--output FILE`` (HDF5), ``--report FILE`` (text validation report),
  ``--uppasd DIR`` (UppASD-style ``mmlfile`` and ``mmlfile_diag``),
  ``--enforce-asr uniform|self_site`` (impose the acoustic sum rule),
  ``--allow-partial`` (build from the converged jobs only),
  ``--accept-not-converged``. Exits 2 when the validation fails.

ECA zone convergence (``slc zone``)
-----------------------------------

``rsutil slc zone`` runs one ECA stage per zone size (``scf_shells = n, n+1,
...``; the configuration's ``scf_shells`` is the first), each warm-started from
the previous zone's converged potentials, until
``max|Γ(n) − Γ(n−1)| / max|Γ(n)|`` is at most ``--gamma-tolerance``.

.. code-block:: bash

    rsutil slc zone prepare HOST --config eca.json --destination zone --gamma-tolerance 0.02 --max-shells 3
    rsutil slc zone render-slurm SERIES --executable rslmto.x   # first phase with pending jobs
    rsutil slc zone advance SERIES                               # after each array
    rsutil slc zone status SERIES
    rsutil slc zone collect SERIES --output gamma.h5 --summary zone.json

Options:

* ``prepare HOST``: ``--config FILE`` (required; ``mode`` must be ``ECA``),
  ``--destination DIR`` (default ``slc-zone``), ``--gamma-tolerance T``
  (default 0.02), ``--max-shells N`` (default 3), ``--cold-start`` (do not
  start a zone from the previous zone's potentials).
* ``advance SERIES``: ``--accept-not-converged``.
* ``render-slurm SERIES`` (alias ``render``): ``--phase PHASE`` (default: the
  first phase of the active stage with pending jobs), plus the Slurm options
  above.
* ``status SERIES``: ``--json``.
* ``collect SERIES``: ``--output FILE`` (HDF5 of the final zone),
  ``--summary FILE`` (JSON convergence table), ``--report FILE``,
  ``--accept-not-converged``.

Band and DOS
------------

**Bands**

.. code-block:: bash

    # Band structure (high-symmetry path)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 100 --output bands.png

    # Projected bands
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 100 \
                 --projections --projection orbital

**DOS**

.. code-block:: bash

    # DOS with tetrahedron method
    rsutil dos --lattice lattice.nml --hamiltonian rs2txt.dat --mesh 6 6 6

    # DOS moments + Fermi level from electron count
    rsutil dos --lattice lattice.nml --hamiltonian rs2txt.dat --mesh 6 6 6 \
               --electrons 16 --moments

Both commands read the Hamiltonian written by RS-LMTO (``rs2txt.dat``, see
:doc:`tight_binding_data`) and need the ``bands`` extra
(``pip install 'rslmto-utils[bands]'``).  ``rsutil dos`` computes a DOS from a
Hamiltonian; ``rsutil viz dos`` plots DOS files that a calculation already wrote.

**Options shared by** ``bands`` **and** ``dos``

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--lattice FILE``                    Lattice file (default: ``lattice.nml``)
``--hamiltonian FILE``                Hamiltonian file (default: ``rs2txt.dat``)
``--lattice-format``                  ``rs-lmto``, ``paoflow`` or ``kite`` (default: auto-detect)
``--hamiltonian-format``              ``rs-lmto``, ``paoflow`` or ``kite`` (default: auto-detect)
``--energy-range EMIN EMAX``          Energy window (y-axis of band plots, range of the DOS grid)
``--fermi-energy E``                  Fermi energy in eV (default: 0.0)
``--temperature T``                   Temperature in K (``bands``: thermal effects, default 0.0;
                                      ``dos``: default 300.0)
``--output-prefix PREFIX``            Output file prefix (``bands``: ``bands``; ``dos``: ``dos``)
====================================  ============================================================

**bands options**

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--nk N``                            Number of k-points along the path (default: 100)
``--output FILE``                     Band plot file (default: ``band_structure.png``)
``--projections``                     Compute projected bands instead of total bands
``--projection``                      ``orbital``, ``site``, ``spin`` or ``all`` (default: ``all``)
``--projections-mode``                Spin projection display, with ``--projections --projection
                                      spin``: ``expectation`` (default, <S_z> in [-0.5, 0.5]),
                                      ``weight_up``, ``weight_down`` (in [0, 1]) or
                                      ``polarization`` (in [-1, 1])
``--num-bands N``                     Number of bands to analyse (default: all)
====================================  ============================================================

The k-path, degenerate-band, Brillouin-zone and export options are described
under `Advanced Band Structure Features`_; altermagnet, Berry-curvature, spin
texture and fat-band options under `Band-Related Properties`_.

**dos options**

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--mesh NX NY NZ``                   k-point mesh (default: 6 6 6)
``--num-energies N``                  Number of energy points (default: 1000)
``--electrons N``                     Electron count; the Fermi level is determined from it
``--no-symmetry``                     Disable symmetry reduction of the k-mesh
``--no-tetrahedron``                  Use Gaussian broadening instead of the tetrahedron method
``--gaussian-smearing W``             Gaussian width in eV (default: 0.1; with
                                      ``--no-tetrahedron``)
``--moments``                         Compute DOS moments instead of the DOS plot
====================================  ============================================================

.. code-block:: bash

    # Gaussian broadening on a coarse mesh, no symmetry reduction
    rsutil dos --mesh 4 4 4 --no-tetrahedron --gaussian-smearing 0.05 --no-symmetry

    # Restrict the energy window and use more energy points
    rsutil dos --mesh 8 8 8 --energy-range -10 10 --num-energies 2000 --electrons 8.0


Advanced Band Structure Features
---------------------------------

**K-Path Generation Modes**

The ``--kpath-mode`` option controls how high-symmetry k-paths are generated:

.. code-block:: bash

    # Auto mode (simple, fast; default)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200

    # Seekpath mode (explicit high-symmetry path)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --kpath-mode seekpath

    # Custom path with specific labels
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 300 \
                 --kpath-mode custom --custom-path "K-Gamma-K"

    # Interactive mode: prompts for seekpath vs custom
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --kpath-mode interactive

**Seekpath Configuration**

Fine-tune seekpath behavior:

.. code-block:: bash

    # Stricter symmetry tolerance
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --kpath-mode seekpath --seekpath-symprec 1e-6

    # Finer Brillouin zone sampling
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --kpath-mode seekpath --seekpath-distance 0.01

**Custom K-Paths with Prime Convention**

Define custom paths and optionally apply the prime convention (K' = -K):

.. code-block:: bash

    # Simple custom path (K → Γ → M)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 300 \
                 --kpath-mode custom --custom-path "K-Gamma-M"

    # With prime points (K' is K with in-plane flip)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 300 \
                 --kpath-mode custom --custom-path "K-Prime-Gamma-K" --prime-points

**Degenerate Band Stabilization**

For materials with degenerate bands, choose a stabilization strategy for smooth color projections:

.. code-block:: bash

    # Block average (recommended; default)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --projections --projection spin \
                 --stabilize-degenerate block_average

    # Pair cancellation (heuristic; useful for many degeneracies)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --projections --projection spin \
                 --stabilize-degenerate pair_cancel

    # No stabilization (raw values; for debugging)
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --projections --projection spin \
                 --stabilize-degenerate none

**Brillouin Zone Visualization**

Plot the 3D Brillouin zone polyhedron with high-symmetry points labeled:

.. code-block:: bash

    # Plot BZ alongside bands
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --plot-bz

    # With prime points labeled
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --kpath-mode custom --custom-path "K-Gamma-M" \
                 --plot-bz --prime-points

**K-Path Export for Reproducibility**

Save the exact k-path used for future reference or use with other tools:

.. code-block:: bash

    # Export k-path to file
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 200 \
                 --export-kpath kpath_band_structure.dat

Output file format (space-separated columns):

::

    x_linearcoord  kx  ky  kz
    0.000000e+00   0.000000e+00   0.000000e+00   0.000000e+00
    1.234567e-02  -1.234567e-02   2.345678e-03   0.000000e+00
    ...

**Complete Workflow Example**

Combine seekpath, spin projections, degenerate stabilization, BZ plot, and k-path export:

.. code-block:: bash

    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 250 \
                 --projections --projection spin \
                 --projections-mode expectation \
                 --kpath-mode seekpath \
                 --stabilize-degenerate block_average \
                 --plot-bz \
                 --export-kpath kpath_seekpath.dat \
                 --output-prefix band_analysis_spin

This command:
1. Generates a seekpath k-path with 250 points
2. Computes spin projections with ⟨S_z⟩ expectation values
3. Stabilizes degenerate manifolds using block averaging
4. Plots the Brillouin zone
5. Saves the k-path to ``kpath_seekpath.dat``
6. Outputs plots to ``band_analysis_spin_*.png``

**Available Options Summary**

=================================  ============================================  ================================================================
Option                             Values                                        Description
=================================  ============================================  ================================================================
``--kpath-mode``                   auto, seekpath, custom, interactive           K-path generation method (default: auto)
``--seekpath-symprec``             float [0.00001, 0.1]                          Symmetry tolerance for seekpath (default: 1e-5)
``--seekpath-distance``            float [0.001, 0.1]                            Reference distance for BZ sampling in Å^-1 (default: 0.025)
``--custom-path``                  string (e.g., "K-Gamma-K")                    Labels for custom k-path (required with --kpath-mode custom)
``--prime-points``                 flag                                          Apply prime convention to k-points
``--stabilize-degenerate``         none, block_average, pair_cancel               Degenerate band handling (default: block_average)
``--plot-bz``                      flag                                          Plot Brillouin zone polyhedron (requires pymatgen)
``--export-kpath``                 filename                                      Export k-path to file for reproducibility
=================================  ============================================  ================================================================

Band-Related Properties
-----------------------

Further analyses are switched on with flags of ``rsutil bands``.

**Altermagnetism**

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--altermagnetic``                   Analyse spin splitting without net magnetization
``--mag-threshold X``                 Magnetization threshold for detection (default: 0.1)
``--plot-splitting``                  Plot the k-space spin-splitting map
``--plot-character``                  Plot altermagnetic character (magnetization against
                                      splitting)
``--plot-bands``                      Plot the band structure (with ``--altermagnetic`` or
                                      ``--berry``)
====================================  ============================================================

**Berry curvature and topology** (``--berry``)

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--berry``                           Compute Berry curvature and topological properties
``--chern-bands I [I ...]``           Band indices for the Chern number
``--chern-tol X``                     Chern number quantization tolerance (default: 0.1)
``--ahc``                             Anomalous Hall conductivity of the first 5 bands
``--orbital-mag``                     Orbital magnetization of the first 5 bands
``--plot-berry BAND``                 Plot the Berry curvature of one band
``--plot-chern``                      Plot a histogram of Chern numbers
====================================  ============================================================

``--fermi-energy`` and ``--temperature`` (see above) apply here.

**Spin texture** (``--spin-texture``)

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--spin-texture``                    Compute and plot the spin texture
``--spin-band N``                     Band index to analyse
``--spin-plane``                      ``xy`` (default), ``xz`` or ``yz``: k-space plane of the plot
``--spin-component``                  ``x``, ``y``, ``z`` (default) or ``magnitude``: colour by
``--rashba-analysis``                 Extract Rashba/Dresselhaus parameters
``--plot-spin-fermi``                 Plot a 3D Fermi surface with spin texture
====================================  ============================================================

**Fat bands**

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--fat-bands``                       Plot fat bands showing orbital/spin projections
``--fat-type``                        ``linewidth``, ``color`` or ``spin`` (default: ``spin``)
``--fat-orbitals I [I ...]``          Orbital indices to project on
``--fat-orbital-groups JSON``         Orbital groups as JSON, for example
                                      ``'{"s":[0,9],"p":[1,2,3,10,11,12]}'``
``--fat-scale X``                     Linewidth scale factor (default: 5.0)
====================================  ============================================================

.. code-block:: bash

    rsutil bands --altermagnetic --nk 100 --plot-splitting --plot-bands
    rsutil bands --berry --nk 150 --ahc --orbital-mag --plot-chern
    rsutil bands --berry --nk 150 --chern-bands 0 1 2 --plot-berry 0
    rsutil bands --spin-texture --spin-band 4 --spin-plane xy --spin-component z
    rsutil bands --fat-bands --fat-type color \
                 --fat-orbital-groups '{"s":[0,9],"d":[4,5,6,7,8]}'

CIF conversion
--------------

``rsutil setup cif`` converts an ordered CIF file into the ``lattice.nml`` and
``input.nml`` pair used by ``setup bulk``; it replaces the external
``cif2cell`` step. ``rsutil setup bulk --cif FILE`` does the conversion in the
current directory and then runs the normal validated setup.

.. code-block:: bash

    # Convert only (writes lattice.nml and input.nml into run/)
    rsutil setup cif Ni2MnGa.cif -o run

    # Convert, then set up, in the current directory
    rsutil setup bulk --cif Ni2MnGa.cif --validate --summary

    # Keep the conventional (cubic) cell instead of the primitive cell
    rsutil setup cif FeN.cif -o run --cell conventional

    # Larger neighbour cluster, or an explicit cutoff
    rsutil setup cif Ni2MnGa.cif -o run --ct-neighbors 19
    rsutil setup cif Ni2MnGa.cif -o run --ct 4.3

**Flags:**

- ``setup cif CIF [-o DIR]``: the CIF file is a positional argument; ``-o`` /
  ``--output`` is the directory for the two files (default: current directory).
  ``setup bulk --cif FILE`` always writes into the current directory.
- ``--cell {primitive,conventional}``: centred cells are reduced to the standard
  primitive cell by default, as ``cif2cell`` does; ``conventional`` keeps the CIF cell.
- ``--ct``: neighbour cutoff in Å. By default it is chosen so that every atom has at
  least ``--ct-neighbors`` atoms (itself included, default 15, as for bcc; use
  19 for fcc) within it.
- ``--r2``, ``--rc``, ``--alat``, ``--wav``: override ``r2`` (default ``ct**2``),
  ``rc`` (default 50), ``alat`` (default: length of the first lattice vector of the cell as given in the CIF, in Å) and ``wav``
  (Wigner-Seitz radius in Å, omitted when not given).
- ``--template input.nml``: reuse the non-structural namelist groups of an existing input.
- ``--supercell N1 N2 N3`` (``setup cif`` only): ordered supercell. With
  ``setup bulk --cif`` use setup's own ``--supercell``.
- ``--overwrite`` (``setup cif``) / ``--overwrite-source`` (``setup bulk --cif``):
  replace existing ``lattice.nml``/``input.nml``.

Every atom of the cell becomes its own RS electronic type. Partially occupied
(disordered) CIFs are rejected. See :doc:`cif_conversion` for the conventions, the
cutoff rule, and the cif2cell comparison.

Lattice Processing
-------------------

The ``setup bulk`` command processes lattice structures and calculates
Wigner-Seitz radii and starting parameters. It reads ``lattice.nml`` and
``input.nml`` from the current directory. ``rsutil -S`` and ``rsutil --setup``
remain as compatibility shortcuts for this command.

**Flags:**

- ``rsutil setup bulk``: Process lattice and generate optimized atomic parameters.
- ``--cluster``: Cluster type: ``periodic`` (default) or ``free``.
- ``--empty_spheres``: Enable empty sphere calculations.
- ``--min_empty_radius``: Minimum empty sphere radius (default: 1.2).
- ``--max_empty_radius``: Maximum empty sphere radius (default: 2.5).
- ``--supercell NX NY NZ``: Repeat the input unit cell along the lattice vectors.
- ``--validate``: Validate output files after processing.
- ``--summary``: Print a summary of file changes after processing.
- ``--backup``: Create .bak backups of input files before processing.
- ``--in-place``: Replace input files with generated outputs (creates .bak backups).
- ``--lmx``: Override maximum l-channel used in setup path (default: ``2``; supported range ``0..3``).
- ``--preset KS``: Enable ``use_kspace = .true.`` in the ``&self`` namelist.
- ``--lattice-dist``: Gaussian std.dev for lattice-vector distortion in units of ``alat``.
- ``--basis-dist``: Gaussian std.dev for basis-vector distortion in units of ``alat``.
- ``--alat-scale``: Scalar factor applied to ``alat`` before distortion.
- ``--seed``: Integer seed for reproducible random distortions.
- ``--2d``: Enable 2D slab mode for setup/export geometry handling.
- ``--z-iso-factor``: Surface-margin factor for density-aware 2D ``Lz`` (requires ``--2d``).
- ``--rec-method``: Override ``&control recur`` in ``input_new.nml`` (``block``, ``chebyshev``, ``lanczos``).
- ``--rec-steps``: Override ``&control lld`` in ``input_new.nml``.
- ``--sqs``: Enable SQS assignment on all sites, e.g. ``"Fe=0.5,Ni=0.5"`` (requires ``--supercell``).
- ``--sqs-shells``: Number of pair-distance shells in the SQS objective.
- ``--sqs-steps``: Number of MC swap steps for SQS optimization.
- ``--sqs-seed``: Integer seed for reproducible SQS optimization.
- ``--verbose``, ``-v``: Show detailed progress while processing.
- ``--json-report PATH``: Write a versioned machine-readable setup report to ``PATH``.
- ``--cif FILE``: Convert a CIF into ``lattice.nml``/``input.nml`` in the current
  directory first (see `CIF conversion`_). ``--ct``, ``--ct-neighbors``,
  ``--r2``, ``--rc``, ``--alat``, ``--wav``, ``--cell``, ``--template`` and
  ``--overwrite-source`` then apply as described there; they have no effect
  without ``--cif``.

Generated ``input_new.nml`` uses ``strux_backend = 'strux_lib'`` in its
``&lattice`` namelist unless the input specifies a backend explicitly.

**Example:**

.. code-block:: bash

    # Basic lattice processing
    rsutil setup bulk

    # Enable the KS setup preset
    rsutil setup bulk --preset KS

    # With empty spheres
    rsutil setup bulk --empty_spheres --min_empty_radius 1.0 --max_empty_radius 3.0

    # Free cluster calculation
    rsutil setup bulk --cluster free

    # Create a 1x1x2 supercell with broken symmetry labels
    rsutil setup bulk --supercell 1 1 2

    # Supercell plus empty spheres (use in-place updates and validation)
    rsutil setup bulk --supercell 1 1 2 --empty_spheres --in-place --validate

    # Distort lattice/basis vectors reproducibly and scale alat
    rsutil setup bulk --lattice-dist 0.01 --basis-dist 0.02 --alat-scale 1.01 --seed 1234

    # 2D mode with simple z-rule
    rsutil setup bulk --2d

    # 2D mode with isotropic-density margins
    rsutil setup bulk --2d --z-iso-factor 0.5

    # Override recursion controls in &control
    rsutil setup bulk --rec-method chebyshev
    rsutil setup bulk --rec-method lanczos --rec-steps 64

    # SQS on all supercell sites
    rsutil setup bulk --supercell 2 2 2 --sqs "Fe=0.5,Ni=0.3,Co=0.2" \
           --sqs-shells 3 --sqs-steps 5000 --sqs-seed 1234

Defaults and value ranges: ``--cluster periodic``, ``--min_empty_radius 1.2``,
``--max_empty_radius 2.5``, ``--lmx 2``, ``--rec-method block``,
``--lattice-dist 0``, ``--basis-dist 0``, ``--alat-scale 1``, ``--sqs-shells 3``,
``--sqs-steps 5000``. ``--seed`` and ``--sqs-seed`` default to a random seed.
The same options are accepted by the legacy ``rsutil -S`` form (see
`Legacy flags`_).

SQS notes
~~~~~~~~~

- ``--sqs`` requires ``--supercell``.
- Fractions are normalized internally if they do not sum to 1.
- Integer site counts are chosen to match the requested fractions as closely as
  possible for the given supercell size.
- Distortions and scaling can be combined with SQS and are applied after the
  SQS assignment.

Supercell Notes
~~~~~~~~~~~~~~~

- Supercells are generated with broken symmetry indexing (arrays run 1..N).
- Labels in input.nml are expanded into unique species (e.g., Fe1, N1, Fe2, N2).
- ntype and ct(i) are expanded to match the unique labels.
- Per-species .nml files are created by copying from the original label files.
- By default, ``--supercell`` is staged internally and original input files are restored after setup.
- Use ``--in-place`` if you explicitly want to replace ``lattice.nml``/``input.nml``.
- In ``--in-place`` mode, backups with ``.bak`` extension are created first.
- The same staged supercell behavior also applies when using ``--lmto47``.

2D Notes
~~~~~~~~

- ``--2d`` modifies setup/export geometry before WS/ASA steps.
- Default 2D z-length (when ``--z-iso-factor`` is omitted):
  - ``Lz = (zmax-zmin) + 1.0*alat``.
- Isotropic-density mode:
  - ``Lz = (zmax-zmin) + X*sqrt(A/n_bottom) + X*sqrt(A/n_top)`` with ``X = --z-iso-factor``.
- The third lattice vector is built from the surface normal, not forced to global z:
  - ``a3 || cross(a1,a2)``, sign chosen so ``a3·z >= 0``.
- In setup output, 2D mode enforces ``b3=F`` and ``n3=1`` in ``input_new.nml``.
- ``--z-iso-factor`` is only valid together with ``--2d``.
- Surface-layer counting for isotropic mode uses a small z-tolerance; strongly
  rumpled surfaces may need manual verification.
- This is a practical ASA setup heuristic, not a full electrostatic vacuum
  convergence protocol; verify the sensitivity for production runs.

Recursion Control Notes
~~~~~~~~~~~~~~~~~~~~~~~

- ``--rec-method`` maps to ``recur`` in the ``&control`` namelist.
- ``--rec-steps`` maps to ``lld`` in the ``&control`` namelist.
- Defaults:
  - method: ``block``
  - steps: ``21``
- Special default:
  - if ``--rec-method chebyshev`` is selected and ``--rec-steps`` is omitted, steps default to ``200``.

Setup Safety Workflow
~~~~~~~~~~~~~~~~~~~~~

See :doc:`setup_safety` for the full description. For robust setup runs, prefer:

.. code-block:: bash

    # dry-style run with checks
    rsutil setup bulk --validate --summary

    # if happy with output, replace files and keep backups
    rsutil setup bulk --in-place --backup

Extended Lattice Key Compatibility
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The setup reader/writer supports selected extended ``&lattice`` keys used by RS-LMTO variants:

- ``strux_backend``
- ``strux_want_sdot``
- ``strux_solve_scale``

These keys are only written to output if present in the input.


Visualization
--------------

The ``viz`` command group plots existing RS-LMTO output and visualizes
structures. It never runs a calculation.

**Commands:**

- ``rsutil viz dos [FOLDER]``: Plot existing RS-LMTO DOS output files.
- ``rsutil viz exchange [FOLDER]``: Jij, DMI and pair damping against pair distance.
- ``rsutil viz exchange-map [FOLDER]``: Real-space 2D maps of Jij, Dij and ``|D/J|``.
- ``rsutil viz exchange-q [FOLDER]``: Lattice Fourier transforms J(q), D(q) and
  alpha(q) along a high-symmetry path.
- ``rsutil viz exchange-compare FOLDER [FOLDER ...]``: Overlay cumulative J0 and
  alpha of several exchange calculations.
- ``rsutil viz schematic [FOLDER]``: Static 3D structure figures, with and without
  exchange paths.
- ``rsutil viz scf [FOLDER ...]``: SCF convergence traces.
- ``rsutil viz campaign {status,overview,runtime,exchange}``: High-throughput
  campaign monitoring.
- ``rsutil viz lattice [FOLDER]``: Open the interactive lattice viewer.
- ``rsutil viz clust [FOLDER]``: Open the interactive cluster viewer.

All plotting commands write PNG files and need Matplotlib
(``pip install 'rslmto-utils[bands]'``); the interactive viewers need the
``visualization`` extra. Every plotting command accepts ``--dpi``. Commands
that write into the result folder (``exchange``, ``exchange-map``,
``exchange-q``, ``schematic``) take ``--output-prefix PREFIX``: a relative
prefix is placed in the result folder, an absolute one is used as given, and
the filenames become ``PREFIX_<name>.png``. ``dos``, ``exchange-compare``,
``scf`` and ``campaign`` take ``--output FILE`` instead.

DOS plotting
~~~~~~~~~~~~

DOS plotting defaults to a filled overlay plot. Use ``--layout stack`` for one
panel per DOS file, or ``--no-fill`` to turn off curve filling. The energy
values are in Ry. By default, ``--fermi`` is read from ``&energy fermi`` in
``FOLDER/input.nml``; supplying ``--fermi VALUE`` overrides it. In an
interactive overlay plot, click a legend entry to hide or show that DOS
file's curves. This interaction is unavailable in saved images.

**Options** of ``rsutil viz dos [FOLDER]`` (``FOLDER`` defaults to ``.``):

- ``--no-spin``: plot the non-spin-polarized DOS (``totaldos.out``).
- ``-s``, ``--species NAME [NAME ...]``: plot only these species (default: all).
- ``--no-system``: skip the full-system DOS; ``--no-species``: skip the species DOS.
- ``--layout {stack,overlay}``: one panel per curve set, or everything in one
  axes (default ``overlay``).
- ``--fermi E``: Fermi energy in Ry (default: ``&energy fermi`` of ``input.nml``).
- ``--xlim MIN MAX``, ``--ylim MIN MAX``: axis limits; ``--xlabel TEXT``: x label.
- ``--smooth N``: moving-average window in points.
- ``--fill`` / ``--no-fill``: fill under the curves (default: fill).
- ``-o``, ``--output FILE``: save the figure instead of showing it; ``--dpi N``.

**DOS plotting examples:**

.. code-block:: bash

    rsutil viz dos .
    rsutil viz dos ./calc --fermi 0.7 --species Ni-S Ni-S-1 --output dos.png
    rsutil viz dos ./calc --layout stack --no-fill --xlim -0.5 0.2

Exchange, DMI and damping against distance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rsutil viz exchange [FOLDER]`` reads ``jijso.out``, ``dijso.out`` and
``alldampings.out`` from the ``Atom_<N>`` folders of ``FOLDER`` (or from
``FOLDER`` itself when it holds the tables). Only folders named ``Atom_`` plus
a number are origins; variant folders such as ``Atom_1_lp`` are ignored (use
``exchange-compare`` for them). Element labels come from ``input.nml`` and
``lattice.nml`` in the folder or a parent.

- ``--observables {jij,dmi,alpha} ...``: tables to plot when present (default: all).
- ``--view {pairs,cumulative,both}``: every pair, cumulative shell sums, or both
  (default: both).
- ``--projection {total,atom}``: group series by pair species (``J^Fe-Ni``) or keep
  each origin site distinct. ``--atom Atom_1`` selects one origin and implies
  ``atom``.
- ``--alpha-component``: ``xx`` ... ``zz`` or ``transverse`` (default) column of
  ``alldampings.out``.
- ``--dmi-component {norm,x,y,z}``: ``|D_ij|`` (default) or one component.
- ``--exclude-onsite``: leave the onsite damping out of the cumulative alpha.
- ``--shell-tolerance``: radii closer than this (default ``1e-3`` alat) form one
  shell in the cumulative sums.

Outputs: ``Jij_pairs.png``, ``Jij_cumulative.png``, ``Dij_pairs.png``,
``alpha_pairs.png`` and ``alpha_cumulative.png``, each written only when its
table exists.

Conventions:

- Zero-distance exchange terms are omitted. The pair damping plot shows
  intersite terms and quotes the onsite value in a note; the cumulative damping
  includes it at r = 0.
- In the total cumulative J, a mixed-species bond is counted once, from the
  origin whose element sorts first alphabetically (Fe for Fe-Ni). Use
  ``--projection atom`` to see both sides.
- When the ``rsutil_exchange_manifest.json`` of an origin records symmetry
  reduction, each printed pair is weighted by its exact orbit multiplicity
  (centre multiplicity for per-site sums). Without a manifest every printed row
  counts once and a warning is printed: cumulative sums are then only correct
  for complete, unreduced pair lists.
- A manifest that does not match the output (for example generated for another
  lattice) is an error naming the file, row and distance range.
- Very small values (damping, DMI) are scaled and the power of ten is shown in
  the axis label.

.. code-block:: bash

    rsutil viz exchange ./calc/LS
    rsutil viz exchange ./calc/LS --atom Atom_1 --alpha-component xx
    rsutil viz exchange ./calc/LS --observables dmi --dmi-component z --view pairs

Real-space exchange maps
~~~~~~~~~~~~~~~~~~~~~~~~

``rsutil viz exchange-map [FOLDER]`` draws each neighbour at its in-plane
displacement from the origin atom (marked ×), one figure per origin, with up to
three panels: ``J_ij``, ``D_ij`` and ``|D_ij/J_ij|``. Fill colour is the value on
a diverging scale (J, D) or a logarithmic scale centred at 1 (ratio; open
markers mean D = 0). Marker shape and size encode the out-of-plane layer, so
neighbours stacked above each other appear as nested markers. Axes are in Å
when ``alat`` is known, and unit-cell outlines are drawn when two lattice
vectors lie in the plane.

RS-LMTO prints one representative pair per symmetry orbit, so the map completes
each shell with the origin site's point-group operations that map the
magnetization axis onto itself or its reverse (J and D are time-even, so both
apply). J is invariant; D transforms as an axial vector,
``D' = det(R) R D``. Printed pairs always take precedence over generated images.

- ``--atom Atom_1``: map one origin only.
- ``--plane {xy,xz,yz}``: projection plane (default ``xy``).
- ``--panels {J,D,ratio} ...``: panels to draw (default: all available).
- ``--dmi-component {x,y,z,norm}``: D component for the D and ratio panels
  (default: the plane normal).
- ``--rmax``: half-width of the window in ``--units`` (default: 3 × nearest
  neighbour distance).
- ``--max-layers``: out-of-plane layers to draw (default 3);
  ``--layers signed`` keeps +h and −h apart instead of grouping by ``|h|``.
- ``--units {angstrom,alat}``, ``--vmax`` (symmetric colour limit in mRy),
  ``--cmap`` (default ``PiYG``), ``--no-cell``.
- ``--no-unfold``: draw only the printed pairs.
- ``--magnetic-axis X Y Z``: axis used for the symmetry completion (default: the
  manifest value, else z).

Output: ``exchange_map_<origin>.png``.

.. code-block:: bash

    rsutil viz exchange-map ./calc/LS
    rsutil viz exchange-map ./calc/LS --atom Atom_2 --plane xz --max-layers 2 --rmax 6

Exchange, DMI and damping in reciprocal space
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rsutil viz exchange-q [FOLDER]`` Fourier transforms the pair tables of all
``Atom_<N>`` origins on the lattice of ``lattice.nml`` and plots them along a
high-symmetry path. For basis sites s and t,

``J_st(q) = Σ_{j∈t} J_sj exp(i q·(r_j − r_s))``

and likewise for each Cartesian component of the DMI vectors and for the pair
damping, including the onsite term. Each panel shows the eigenvalues of this
sublattice matrix, one branch per magnetic site, so a cell with one magnetic
site gives J(q) itself. These are lattice transforms only, not magnon
energies: no moment lengths or spin-wave normalization enter.

- Shells are completed with the origin site's symmetry, as in ``exchange-map``.
  A completed image is used only if it lands on a site of the same RS type.
  Equivalent sites without their own ``Atom_<N>`` folder take the couplings of
  a computed site through a space-group operation. Origins are placed on basis
  sites from the exchange manifest, otherwise in order of their RS type.
- Couplings to sites without exchange data (non-magnetic or not computed) are
  left out with a warning.
- The J panel quotes J(Γ) and the mean-field ``T_c = 2/3 J(Γ) / k_B``, the same
  estimate as ``viz campaign exchange``. If J(q) peaks away from Γ by more than
  2% of its range, the peak is marked and T_c is not quoted: the reference
  magnetic state is then not the mean-field ground state on this path.
- DMI vectors are antisymmetric, ``D_ji = −D_ij``, so each component of
  ``D_st(q)`` is anti-Hermitian; the D panel plots the eigenvalues of the
  Hermitian ``−i D^a_st(q)`` for ``a`` = x, y, z, one colour per component.
  With one site per cell this is ``D^a(q) = Σ_R D^a_R sin(q·R)``: real, odd in
  q and zero at Γ. Shells are completed with D as an axial vector,
  ``det(R) R D``, so with inversion symmetry the pair vectors cancel and D(q)
  vanishes. Only the antisymmetric part of the printed D_ij contributes, so
  noise-level D_ij of centrosymmetric crystals is not flagged. The panel quotes
  the largest ``|D^a(q)|`` and where it occurs, or reports D(q) as negligible
  (below ``1e-4`` of the largest ``|J_ij|``) and fixes the axis to ±1% of that
  value so noise is not magnified.
- ``alldampings.out`` normalizes alpha_ij by the moment of the origin atom, so
  the damping matrix is not Hermitian across inequivalent sites; its
  eigenvalues are still real and are plotted. The alpha panel quotes alpha(Γ),
  the total site damping, and says so when the table has no onsite term.
- A warning is printed if the J matrices of different origins disagree by more
  than 2%, for example origins computed with different cutoffs.

Options:

- ``--observables {jij,dmi,alpha} ...``: transforms to plot when their tables
  (``jijso.out``, ``dijso.out``, ``alldampings.out``) exist (default: all).
- ``--dmi-component {x,y,z} ...``: DMI components to plot (default: all three).
- ``--alpha-component``: ``transverse`` (default) or a tensor component ``xx`` ...
  ``zz``; tensor components are rotated with the shell (``R alpha Rᵀ``).
- ``--path POINT ...``: high-symmetry points to visit, e.g. ``GAMMA X M GAMMA R``
  (``G`` is accepted for Γ); ``'|'`` starts a new segment. Point names are those
  seekpath gives for the cell. Default: the seekpath path.
- ``--npoints``: q points along the whole path (default 300).
- ``--energy-unit {mRy,meV}``: unit of J(q) and D(q) (default mRy).
- ``--no-unfold``, ``--magnetic-axis X Y Z``: as for ``exchange-map``.
- ``--save-data``: also write ``exchange_q.dat`` with the path distance, q in
  reciprocal-lattice units, and every branch.

Output: ``exchange_q.png`` (and ``exchange_q.dat``).

.. code-block:: bash

    rsutil viz exchange-q ./calc/LS
    rsutil viz exchange-q ./calc/LS --observables jij --energy-unit meV --save-data
    rsutil viz exchange-q ./calc/LS --observables dmi --dmi-component z
    rsutil viz exchange-q ./calc/LS --path GAMMA X M GAMMA R '|' X R

Comparing exchange calculations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rsutil viz exchange-compare FOLDER [FOLDER ...]`` overlays the cumulative site
exchange J0(r) and, when damping tables exist, the cumulative alpha_i(r) of up
to eight calculations, for example variants of one origin or convergence
parameters. Each folder may be a single ``Atom_<N>`` (or variant) folder or a
folder of ``Atom_<N>``. The legend lists the final J0 and alpha of each series.

- ``--labels``: one legend label per folder (default: folder names).
- ``--alpha-component``, ``--shell-tolerance``: as for ``viz exchange``.
- ``--output``: image path (default ``exchange_compare.png``, in the folder when
  one is given, otherwise the current directory).

.. code-block:: bash

    rsutil viz exchange-compare LS/Atom_1 LS/Atom_1_lp LS/Atom_1_oneshot \
        --labels default lp oneshot --output compare.png

Static structure schematics
~~~~~~~~~~~~~~~~~~~~~~~~~~~

``rsutil viz schematic [FOLDER]`` draws the lattice of ``FOLDER``
(``lattice.nml`` and ``input.nml``) with Matplotlib, for papers and reports.
It writes ``structure.png`` (unit cell, atoms in CPK colours, optional moment
arrows) and, when exchange output is found, ``structure_exchange.png`` with the
leading exchange paths from each computed origin atom. Bond width scales with
``|J|``; the legend gives each shell's species pair, distance (alat) and J. Origins
are processed strongest first, and a bond already drawn from the other end is
not repeated; shells are numbered per origin.

- ``--exchange DIR``: exchange result folder (default: ``FOLDER`` or ``FOLDER/LS``).
- ``--shells N``: shells per origin (default 3).
- ``--origin-species EL ...``: draw paths only from origins of these elements.
- ``--bond-color {shell,value}``: colour by shell, or by J on a diverging scale.
- ``--dmi``: add DMI vectors at the bond midpoints.
- ``--moments``: draw spin moments from ``report.out`` in ``structure.png``.
- ``--repeat NA NB NC``: unit cells to draw (default 1 1 1).
- ``--view ELEV AZIM``: camera angles in degrees (default 18 −58).
- ``--no-structure``: write only the exchange figure.

.. code-block:: bash

    rsutil viz schematic ./calc --moments
    rsutil viz schematic ./calc --exchange ./calc/LS --origin-species Fe --shells 4 --dmi

SCF convergence
~~~~~~~~~~~~~~~

``rsutil viz scf [FOLDER ...]`` reads ``out.scf`` (or ``out.cold``) and plots
the charge difference per iteration. For one run it adds panels with the spin
moment of each atom and the Fermi energy, sharing the iteration axis. For
several runs, or ``--campaign INDEX`` (``campaign_index.json`` or its folder),
all traces are overlaid on one logarithmic panel; converged runs are grey and
runs that did not converge are highlighted and named.

- ``--tolerance``: draw a reference line at this convergence threshold.
- ``--output``: image path (default ``scf_convergence.png`` in the first folder
  or the campaign root).

.. code-block:: bash

    rsutil viz scf ./calc --tolerance 1e-8
    rsutil viz scf --campaign campaign_root/

Campaign monitoring
~~~~~~~~~~~~~~~~~~~

``rsutil viz campaign VIEW`` turns the filesystem evidence of a campaign
(see :doc:`api/campaign`) into one figure per view. Each view takes
``--output`` (default ``campaign_<view>.png`` beside the index or stage) and
``--dpi``.

- ``status INDEX [--stage STAGE]``: entries per status as labelled bars, and a
  grid of all entries in array order coloured by status, so failed array tasks
  are easy to locate. ``--stage`` adds the same for an exchange stage. Status
  colours: completed and valid (green), running or unknown (yellow), not
  converged or invalid output (orange), failed (red), generated but not run
  (grey).
- ``overview INDEX [--results FILE]``: one strip plot per metric across all
  entries (Fermi energy, spin and orbital moment, SCF iterations, final charge
  difference) with robust outliers (modified z-score above 3.5) highlighted and
  named. Reads ``campaign_results.json``; run ``rsutil campaign collect`` first.
- ``runtime INDEX``: the cumulative distribution of wall time with the
  requested Slurm time limits marked, and wall time against system size with
  failed runs named. Wall times come from ``rsutil_execution.json``.
- ``exchange STAGE``: materials ranked by the mean-field Curie temperature, and
  the site-averaged damping when ``alldampings.out`` exists. Incomplete parents
  are skipped and reported.

The mean-field estimate treats each RS type as a sublattice:
``M_ab = Σ_j∈b J_aj`` (centre-weighted, averaged over the origins of type a)
and ``T_c = 2/3 λ_max(M) / k_B`` for ``H = −Σ_{i≠j} J_ij e_i·e_j`` with J in mRy
(1 mRy/k_B = 157.89 K). Without exchange manifests the sums inherit the
caveat above.

.. code-block:: bash

    rsutil viz campaign status campaign_root/ --stage campaign_root/exchange
    rsutil viz campaign overview campaign_root/
    rsutil viz campaign runtime campaign_root/
    rsutil viz campaign exchange campaign_root/exchange

Structure viewers
~~~~~~~~~~~~~~~~~

``rsutil viz lattice [FOLDER]`` and ``rsutil viz clust [FOLDER]`` (``FOLDER``
defaults to ``.``) open the interactive viewers. The older flags below remain
supported. Both structure viewers require the ``visualization`` extra; DOS
plotting requires the ``bands`` extra.

**Flags:**

- ``--lattice, -L``: Run visualizer for lattice input.
- ``--clust, -C``: Run visualizer for clust file.
- ``--data``: Directory containing data files (default: current directory).

**Examples:**

.. code-block:: bash

    # Visualize lattice structure
    rsutil --lattice --data /path/to/data
    rsutil viz lattice /path/to/data

    # Visualize clust file
    rsutil --clust --data /path/to/data
    rsutil viz clust /path/to/data

Visualizer Controls
~~~~~~~~~~~~~~~~~~~

- Mouse/trackpad: rotate, pan, and zoom the scene (PyVista defaults)
- Toggles: show/hide spins, bonds, and unit cell guides
- Colors: CPK element colors are used by default (see ``rsutil/viz/cpk_colors.json``)
- Snapshots: save screenshots from the window menu (platform dependent)

Data Conventions
~~~~~~~~~~~~~~~~

- Expected files in ``--data``: ``lattice.nml`` and ``input.nml`` for lattice view; ``clust`` for cluster view
- Magnetic moments and bonds are derived from RS-LMTO inputs when available
- Periodic vs free cluster visualization follows the underlying input setup


Exchange Interactions
----------------------

The ``--exchange`` flag creates exchange interaction input files (J_ij) for spin dynamics simulations.

**Flags:**

- ``--exchange, -J``: Create exchange input files.
- ``--cutoff``: Cutoff distance for exchange interactions in lattice units (default: 1.0).
- ``--unique``: Find one representative per exact periodic pair orbit.
- ``--shell-width``: Retained for compatibility; it does not define pair equivalence (default: 0.1).
- ``--soc``: Use conservative symmetry for the legacy collinear +z magnetic reference.
- ``--full-pairs``: Disable symmetry reduction and generate the complete pair set.
- ``--include-onsite``: Also generate each recursion site's zero-displacement (onsite) pair.
  Its geometry and symmetry multiplicities are recorded in the exchange manifest.
- ``--max-pairs-per-job N`` (alias ``--max-pairs``): Split the exchange pairs of each atom into
  jobs of at most ``N`` pairs, written as ``Atom_1a``, ``Atom_1b``, ... instead of one ``Atom_1``.
  Use this to keep a single RS-LMTO-ASA run within memory limits. ``0`` (default) keeps all pairs
  of an atom in one ``Atom_<n>`` directory. Pairs are sliced in neighbor order, so the slices
  together contain exactly the pairs of the unsliced job. Remove or ignore any earlier
  ``Atom_<n>`` directory when switching layouts.
- ``--magnetic-reference {unknown,collinear_fm,afm,ferrimagnetic,noncollinear,magnetic_space_group}``:
  magnetic context used for symmetry reduction (default ``collinear_fm``;
  ``unknown`` when the input is noncollinear).
- ``--magnetic-axis X Y Z``: global magnetization axis for the collinear-FM SOC
  reduction (default ``0 0 1``).
- ``--force-legacy-collision``: allow replacing an existing unmarked legacy
  ``Atom_*`` directory (without it, such a directory is never overwritten).
- ``--data``: Directory for input files (default: current directory).
- ``--rij-out``: Path to write R_ij neighbor mappings (optional). Use with ``--exchange``.
- ``--rij-format``: Format for R_ij output; supported values: ``json`` (machine readable) and
    ``txt`` (human readable, fixed-width columns). Default: ``json``.

**Example:**

.. code-block:: bash

    # Basic exchange calculation
    rsutil --exchange --cutoff 2.5

    # With unique neighbor selection and SOC
    rsutil --exchange --cutoff 3.0 --unique --soc --shell-width 0.15

    # From a specific directory
    rsutil --exchange --data /path/to/data --cutoff 2.0

    # Write R_ij mapping to a JSON file
    rsutil --exchange --cutoff 3.0 --rij-out rij_map.json --rij-format json

    # Write human-readable fixed-width R_ij table
    rsutil --exchange --cutoff 3.0 --rij-out rij_map.txt --rij-format txt --unique

    # Disable reduction for validation
    rsutil --exchange --cutoff 3.0 --unique --full-pairs


Exchange result export (``exchange``)
-------------------------------------

``rsutil exchange export-text RESULT`` writes a structured ``ExchangeSet`` JSON
result (see :doc:`exchange_results`) as deterministic tab-separated text.

- ``RESULT`` (positional): structured exchange-result JSON.
- ``--output FILE``: output path (default: standard output).
- ``--dmi``: include the DMI columns even when no DMI record is populated.
- ``--tensor``: include the anisotropic A-tensor columns even when no tensor is
  populated.

.. code-block:: bash

    rsutil exchange export-text collected/exchange.json --output exchange.tsv --dmi

Export to UppASD
----------------

The ``--export`` flag exports RS-LMTO inputs to the UppASD (Uppsala Atomistic Spin Dynamics) simulation format. This includes structural information, exchange interactions, and optionally DM vectors and spin-orbit coupling.

**Flags:**

- ``--export, -E``: Export RS-LMTO inputs to UppASD format.
- ``--data``: Directory containing input files and exchange data (default: current directory).
- ``--out``: Output directory for exported files relative to ``--data`` (default: ``uppasd_out``).
- ``--jij``: Path to ``jijso.out`` file containing exchange interactions.
- ``--report``: Path to ``report.out`` providing the atomic spin moments (muB) for the ``momfile`` (default: ``report.out`` in ``--data``). Moments fall back to 1.0 with a warning if the file or an atom entry is missing.
- ``--dmi``: Path to ``dijso.out`` or ``dmi`` file containing DM vector interactions.

**Example:**

.. code-block:: bash

    # Basic export
    rsutil --export --data /path/to/simulation

    # With exchange and DM data
    rsutil --export --data /path/to/simulation \\
           --jij /path/to/jijso.out \\
           --dmi /path/to/dmi \\
           --out my_uppasd_output


Export to LMTO47 CTRL
---------------------

The ``--lmto47`` flag exports RS-LMTO structure/input data into an LMTO47 ``CTRL`` file.

**Flags:**

- ``--lmto47``: Enable LMTO47 CTRL export.
- ``--data``: Directory containing ``lattice.nml`` and ``input.nml``.
- ``--out``: Output directory for generated ``CTRL`` file.
- ``--nspin``: ``NSPIN`` value in LMTO47 output (default: ``2``).
- ``--lmx``: ``LMX`` value written for each LMTO47 ``CLASS`` entry.
- ``--lattice-dist``: Gaussian std.dev for lattice-vector distortion in units of ``alat``.
- ``--basis-dist``: Gaussian std.dev for basis-vector distortion in units of ``alat``.
- ``--alat-scale``: Scalar factor applied to ``alat`` before distortion.
- ``--seed``: Integer seed for reproducible random distortions.
- ``--supercell NX NY NZ``: Build CTRL from a repeated supercell input.
- ``--sqs``: Enable SQS assignment on all sites (requires ``--supercell``).
- ``--sqs-shells`` / ``--sqs-steps`` / ``--sqs-seed``: SQS optimization controls.

**Example:**

.. code-block:: bash

    # Basic LMTO47 export
    rsutil --lmto47 --data /path/to/simulation --out lmto47_out

    # Explicit NSPIN/LMX
    rsutil --lmto47 --data /path/to/simulation --nspin 2 --lmx 3 --out lmto47_out

    # Distorted/scaled LMTO47 export with reproducible seed
    rsutil --lmto47 --data /path/to/simulation --lattice-dist 0.01 --basis-dist 0.02 \
           --alat-scale 1.01 --seed 1234 --out lmto47_out

    # Supercell-aware LMTO47 export (non-destructive unless --in-place is set)
    rsutil --lmto47 --data /path/to/simulation --supercell 2 2 2 --out lmto47_out

    # LMTO47 export from SQS supercell
    rsutil --lmto47 --data /path/to/simulation --supercell 2 2 2 \
           --sqs "Fe=0.5,Ni=0.5" --sqs-shells 3 --sqs-steps 5000 --sqs-seed 1234 \
           --out lmto47_out


LMAX Semantics
--------------

The ``--lmx`` option has two contexts:

- Setup context (``--setup``): overrides RS-LMTO generation ``lmax``.
- LMTO47 context (``--lmto47``): writes LMTO47 ``LMX`` in ``CLASS`` entries.

Current RS-LMTO backend support in this repository is ``0 <= lmax <= 3``.


High-throughput campaigns
-------------------------

The ``campaign`` command group prepares deterministic, setup-owned run trees
for review and external execution.  It is independent of the legacy ``-S``
and ``-J`` flags and does not submit jobs or query Slurm.  The specification
format, status semantics and Slurm resource model are described in
:doc:`campaigns`; the support boundaries in :doc:`support_matrix`.

.. code-block:: bash

    # Validate without touching the destination
    rsutil campaign validate examples/campaigns/pilot.json

    # Materialize isolated setup runs and manifests
    rsutil campaign create examples/campaigns/pilot.json \
        --destination campaign-runs

    # Render, but do not submit, a site-specific array helper
    rsutil campaign render-slurm campaign-runs/campaign_index.json \
        --executable /opt/rs-lmto/bin/rs-lmto \
        --launcher 'srun --exclusive' \
        --partition compute --account project --time 02:00:00 \
        --resource cpus_per_task=8 --env-preamble 'module load gcc'

    # Inspect local evidence and collect structured results
    rsutil campaign status campaign-runs
    rsutil campaign collect campaign-runs \
        --csv campaign-runs/results.csv --jsonl campaign-runs/results.jsonl

The generated ``campaign_index.json``, ``run_manifest.json``,
``slurm_run_list.tsv``, ``submit_array.sbatch``, ``rsutil_execution.json``,
and ``campaign_results.json`` artifacts are versioned and relocatable.  Status
keeps execution, parser/output validity, and scientific convergence separate;
``COMPLETED_VALID`` requires all three success conditions.  Collection keeps
full parsed models in JSON sidecars and records per-entry errors without
stopping the campaign.

**campaign validate SPEC**

Validates a campaign specification (JSON; YAML when PyYAML is installed)
without writing anything.

**campaign create SPEC**

Generates one setup run directory per entry plus ``campaign_index.json``.
Jobs are not executed.

- ``--destination DIR``: campaign output directory (default: the destination in
  the specification, else ``<name>-campaign``).
- ``--collision-policy {reuse_if_identical,error}``: existing identical runs are
  reused (``reuse_if_identical``) or treated as an error (``error``).
  Incompatible existing runs always fail.

**campaign scaffold SOURCE_ROOT**

Builds a specification from RS-LMTO source bundles: every ``input.nml`` /
``lattice.nml`` pair found recursively below ``SOURCE_ROOT`` becomes an entry.

- ``--name NAME`` (required): campaign name.
- ``--output FILE`` (required): path of the campaign JSON to write.
- ``--include GLOB`` / ``--exclude GLOB``: keep or drop sources whose alias or
  relative path matches (repeatable).
- ``--dry-run``: discover and validate without writing the JSON.
- ``--overwrite``: replace an existing campaign JSON.

.. code-block:: bash

    rsutil campaign scaffold sources/ --name my-campaign --output my-campaign.json \
        --include 'Fe*' --dry-run

**campaign render-slurm INDEX** (alias ``render``)

Renders a Slurm array script and a stable run list; nothing is submitted.
``INDEX`` is the campaign directory or its ``campaign_index.json``.

====================================  ============================================================
Option                                Description
====================================  ============================================================
``--executable CMD``                  Calculation executable or shell-word command (required)
``--launcher CMD``                    Launcher, for example ``'srun --exclusive'``
``--argument ARG``                    Static argument for the executable (repeatable)
``--output-dir DIR``                  Directory for the rendered files (default: campaign root)
``--job-name NAME``                   Slurm job name (default: campaign name)
``--partition NAME``                  Slurm partition
``--account NAME``                    Slurm account
``--time LIMIT``                      Wall-time limit, for example ``02:00:00``
``--resource KEY=VALUE``              Additional ``#SBATCH`` resource (repeatable)
``--cpus-per-task N``                 ``#SBATCH`` CPUs per task
``--mem``, ``--memory SIZE``          ``#SBATCH`` memory request
``--gpus N``                          ``#SBATCH`` GPU request
``--nodes N``                         ``#SBATCH`` node count
``--ntasks N``                        ``#SBATCH`` task count
``--resource-aware``                  One Slurm array and run list per effective resource class
``--env-preamble``,                   Shell line run before the executable, for example
``--environment-preamble LINE``       ``'module load gcc'`` (repeatable)
====================================  ============================================================

Entry-level Slurm resources in the specification are optional operational
metadata.  When overrides are present, rendering groups entries into
homogeneous resource classes and writes ``resource_plan.json`` plus
``submit_all.sh``; ``--resource-aware`` requests that layout explicitly.
Resource allocation is operational policy, not scientific calculation
identity.

**campaign status INDEX**

Classifies every entry from local filesystem evidence (no Slurm query).

- ``--json``: print the machine-readable status report.
- ``--output FILE``: also write the machine-readable report to ``FILE``.

**campaign collect INDEX**

Parses and aggregates results.

- ``--output FILE``: aggregate JSON (default: ``campaign_results.json`` in the
  campaign root).
- ``--sidecar-dir DIR``: directory for the structured result sidecars (default:
  ``collected``).
- ``--csv FILE``: optional scalar summary CSV.
- ``--jsonl FILE``: optional per-entry JSONL summary.

Exchange stage (``campaign exchange``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Exchange is a separate, explicit second stage.  Inspect convergence first: by
default only successfully executed, parse-valid, explicitly converged parents
are eligible, and full pairs are the conservative starting policy.  Each stage
has its own persistent manifest and artifacts.  RS-utils does not implement an
automatic SCF-to-exchange pipeline or retry engine.  See :doc:`exchange_jobs`.

.. code-block:: bash

    rsutil campaign exchange prepare campaign-runs/campaign_index.json \
        --destination campaign-runs/exchange-stage --cutoff 3.0 --full-pairs
    rsutil campaign exchange render-slurm campaign-runs/exchange-stage/<stage-id> \
        --executable /path/to/rs-lmto-exchange \
        --launcher 'srun --exclusive' --time 02:00:00 \
        --resource cpus_per_task=8
    cd campaign-runs/exchange-stage/<stage-id> && sbatch exchange_submit_array.sbatch && cd ../../..
    rsutil campaign exchange status campaign-runs/exchange-stage/<stage-id>
    rsutil campaign exchange collect campaign-runs/exchange-stage/<stage-id>

**campaign exchange prepare CAMPAIGN**

Generates exchange ``Atom_*`` jobs from eligible parent runs.  ``CAMPAIGN`` is the
parent campaign directory or ``campaign_index.json``.

- ``--cutoff X``: pair cutoff in lattice units (default 1.0).
- ``--full-pairs`` (default) / ``--unique``: complete conservative pair set, or
  explicitly supported symmetry reduction (mutually exclusive).  Use
  ``--unique`` only with an explicitly supported magnetic context.
- ``--shell-width X``: legacy shell metadata (default 0.1; does not define
  equivalence).
- ``--max-pairs-per-job N`` (alias ``--max-pairs``): split each atom's pairs into
  jobs of at most ``N`` pairs; ``0`` (default) keeps one job per atom.
- ``--soc``: request SOC; must agree with the parent input.
- ``--magnetic-reference {unknown,collinear_fm,afm,ferrimagnetic,noncollinear,magnetic_space_group}``:
  default ``collinear_fm`` (``unknown`` for noncollinear parents).
- ``--magnetic-axis X Y Z``: magnetization axis for the collinear-FM SOC
  reduction (default ``0 0 1``).
- ``--destination DIR``: stage directory (default: ``exchange-stage`` under the
  parent campaign).

**campaign exchange render-slurm STAGE** (alias ``render``)

Renders a Slurm array for the exchange jobs.  ``STAGE`` is the stage directory or
manifest.  Options are those of ``campaign render-slurm`` (``--executable``
required, ``--launcher``, ``--argument``, ``--output-dir`` defaulting to the stage
root, ``--job-name``, ``--partition``, ``--account``, ``--time``, ``--resource``,
``--cpus-per-task``, ``--mem``/``--memory``, ``--gpus``, ``--nodes``, ``--ntasks``,
``--env-preamble``/``--environment-preamble``) except ``--resource-aware``.

**campaign exchange status STAGE**

Classifies exchange jobs from filesystem evidence: ``--json`` prints the
machine-readable report, ``--output FILE`` also writes it.

**campaign exchange collect STAGE**

Collects canonical exchange results: ``--output FILE`` (default
``exchange_stage_results.json`` in the stage root) and ``--sidecar-dir DIR``
(default ``collected``).


Legacy flags
------------

The flag-style commands ``-S``/``--setup`` (same as ``setup bulk``),
``-J``/``--exchange``, ``-E``/``--export``, ``--lmto47``, ``-L``/``--lattice`` and
``-C``/``--clust`` remain supported for existing scripts; they are documented in
the sections above.  :doc:`compatibility` lists which legacy forms and file
layouts are kept and what you can rely on.  ``--setup`` accepts the same options
as ``setup bulk`` (except the ``--cif`` family, which belongs to ``setup``).


Quick Reference
----------------

.. code-block:: bash

    # Help for any command
    rsutil --help
    rsutil setup bulk --help

    # Setup
    rsutil setup cif structure.cif -o run              # CIF -> lattice.nml + input.nml
    rsutil setup bulk [--cif structure.cif] [--validate --summary]
    rsutil setup surface --bulk bulk_run --output surface_run --hkl 0 0 1
    rsutil setup impurity --host host_run --xyz impurity.xyz --output imp_run

    # Analysis and plots
    rsutil bands --lattice lattice.nml --hamiltonian rs2txt.dat --nk 100
    rsutil dos --mesh 6 6 6 --electrons 16 --moments
    rsutil viz {dos,exchange,exchange-map,exchange-q,exchange-compare,schematic,scf,campaign,lattice,clust} ...

    # Exchange and export
    rsutil --exchange --unique --cutoff 2.5            # legacy exchange jobs
    rsutil exchange export-text result.json            # structured result -> text
    rsutil --export --jij jijso.out                    # UppASD
    rsutil --lmto47 --nspin 2 --lmx 3                  # LMTO47 CTRL

    # Campaigns
    rsutil campaign validate|create|scaffold|render-slurm|status|collect SPEC_OR_INDEX
    rsutil campaign exchange prepare|render-slurm|status|collect ...
