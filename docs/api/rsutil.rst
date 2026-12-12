.. _rsutil_module:

The ``rsutil`` package
======================

Overview
--------

The top-level :mod:`rsutil` package is the entry point of the Python API.  It
keeps the Fortran setup wrapper :func:`rsutil.process_lattice` and exposes the
setup, campaign, result, analysis and export packages:

- :doc:`core`: shared data contracts, hashing and safe paths.
- :doc:`setup`: isolated setup execution, validation, manifests.
- :doc:`cif`: CIF to RS-LMTO input conversion.
- :doc:`campaign`: deterministic campaigns and Slurm helpers.
- :doc:`results`: versioned result models and parsers.
- :doc:`ase`: optional ASE interoperability.
- :doc:`bands`: band structure, DOS, projections.
- :doc:`viz`: structure, exchange and campaign plots.
- :doc:`exchange` and :doc:`exchange_map`: exchange-interaction mapping.
- :doc:`export`: UppASD and LMTO47 export.

Lattice processing
------------------

.. autofunction:: rsutil.process_lattice

``process_lattice`` accepts ``lmx`` (``0 <= lmax <= 3`` in the current
backend), ``lattice_dist``, ``basis_dist``, ``alat_scale`` and ``seed`` for
reproducible perturbations, ``mode_2d`` with ``z_iso_factor`` for slabs, and
``rec_method``/``rec_steps`` for the recursion controls.  For batch work prefer
:doc:`setup`, because the legacy call can terminate the interpreter.

Surface and impurity preparation
--------------------------------

These functions mirror ``rsutil setup surface`` (see :doc:`../cli_section`).
They write to a new output directory and return a manifest describing the
staged files and settings:

.. autoclass:: rsutil.SurfaceSpec
   :members:

.. autofunction:: rsutil.prepare_surface

.. autofunction:: rsutil.extend_surface

``extend_surface(surface_dir, output_dir, nlay=..., empty_spheres=...)``
inherits the existing surface geometry and settings, carries forward matching
restart potentials, and seeds newly added types from the deepest available
interface or empty-sphere restart.  The source surface must have been prepared
by RS-utils, and its recorded bulk source directory must remain accessible.

For ``SurfaceSpec``, ``orientation="global-z"`` rotates the requested surface
normal onto global Z and writes a file-based lattice.  The optional
``align_bond`` and ``align_bond_to`` vectors select the remaining in-plane
rotation: ``align_bond`` is a Cartesian bond direction in the original bulk
frame, and ``align_bond_to`` is its target direction in the rotated XY plane.
Both must be supplied together and the source must lie in the requested
surface plane.  The rotation matrix and alignment vectors are recorded in the
returned manifest and in ``surface_setup.json``.  With neither vector, the
minimal normal-to-Z rotation is used.

.. autoclass:: rsutil.ImpuritySpec
   :members:

.. autofunction:: rsutil.prepare_impurity

Impurity stages (``rsutil impurity ...``) and the embedded-cluster layer they
share with :ref:`the slc submodule <slc_submodule>`:

.. autofunction:: rsutil.impurity.prepare_impurity_stage

.. autofunction:: rsutil.impurity.advance_impurity_stage

.. autofunction:: rsutil.impurity.impurity_stage_status

.. autofunction:: rsutil.impurity.render_impurity_slurm

.. autofunction:: rsutil.impurity.collect_impurity_stage

.. automodule:: rsutil.embedding

.. autoclass:: rsutil.embedding.ZonePolicy
   :members:

.. autofunction:: rsutil.embedding.read_embedding_host

.. autofunction:: rsutil.embedding.embedded_input

Command-line entry points
-------------------------

The console commands are implemented in :mod:`rsutil.cli`; their usage is
documented in :doc:`../cli_section`.

.. automodule:: rsutil.cli
   :members:

UppASD export
-------------

.. automodule:: rsutil.export.uppasd
   :members:
   :noindex:
