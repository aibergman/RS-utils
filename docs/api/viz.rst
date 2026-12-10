.. _viz_submodule:

The ``viz`` submodule
=====================

Overview
--------

The :mod:`rsutil.viz` package plots RS-LMTO data: interactive 3D structures
(PyVista), DOS, exchange/DMI/damping tables, 2D exchange maps, J(q), D(q)
and alpha(q) in reciprocal space, static 3D schematics, SCF convergence and campaign monitoring figures (Matplotlib).  The
commands that drive these plots, with all options and output files, are in the
*Visualization* section of :doc:`../cli_section`.  This page documents the
Python interface.

Features
--------

- Interactive 3D visualization of crystal structures
- Magnetic moment (spin) vectors and glyphs
- Bond visualization with adjustable styling
- Periodic lattice rendering and cluster views
- RS-LMTO input support: ``lattice.nml``, ``input.nml``, and ``clust`` files
- CPK color schemes for element visualization
- Total and species/site projected DOS plots with spin and layout options
- Pairwise and cumulative Jij, DMI and alpha plots against pair distance
- Real-space 2D maps of Jij, Dij and ``|D/J|`` with symmetry-completed shells
- Lattice Fourier transforms J(q), D(q) and alpha(q) along high-symmetry paths
- Static 3D structure schematics with and without exchange paths
- SCF convergence traces and campaign status, overview, runtime and T_c plots

Core Classes
------------

.. autoclass:: rsutil.viz.glyphs.Atom
   :members:
   :undoc-members:

.. autoclass:: rsutil.viz.glyphs.Bond
   :members:
   :undoc-members:

.. autoclass:: rsutil.viz.glyphs.Spin
   :members:
   :undoc-members:

Input and Structure
-------------------

.. autoclass:: rsutil.viz.inputreader.InputReader
   :members:
   :undoc-members:

.. autoclass:: rsutil.viz.structure.Structure
   :members:
   :undoc-members:

Main Visualizer
---------------

.. autoclass:: rsutil.viz.visualizer.Visualizer
   :members:
   :undoc-members:

Usage Examples
--------------

Exchange plotting reads ``jijso.out``, ``dijso.out`` and
``alldampings.out`` from ``Atom_<N>`` folders (variant folders such as
``Atom_1_lp`` are ignored) or directly from a single output folder.  All
exchange plots share one loader, :mod:`rsutil.viz.exchange_tables`, which
resolves species, onsite terms and symmetry multiplicities from the exchange
manifest.  Without a manifest each printed row counts once and a warning is
printed.  ``viz exchange-map`` completes printed pairs to full shells with the
origin site's point group restricted to operations mapping the magnetization
axis to +/- itself (D transforms as an axial vector).  ``viz campaign
exchange`` reports the multi-sublattice mean-field
T_c = 2/3 lambda_max(J0)/k_B for H = -sum_{i!=j} J_ij e_i.e_j.

DOS plotting needs ``pip install 'rsutil[bands]'``; the interactive viewer
needs ``pip install 'rsutil[visualization]'``.

The plotting data can be used directly from Python, for example to compute J0
and the mean-field T_c of a calculation:

.. code-block:: python

    from pathlib import Path
    from rsutil.viz._common import origin_dirs
    from rsutil.viz.exchange_tables import load_exchange_pairs, site_sums, mean_field_tc

    rows = load_exchange_pairs(origin_dirs(Path("calc/LS")))
    print(site_sums(rows, "J"))            # J0 per origin folder, mRy
    tc, matrix, sublattices = mean_field_tc(rows)
    print(f"T_c(MFA) = {tc:.0f} K for sublattices {sublattices}")

J(q) at any wave vector, with q in units of the reciprocal lattice vectors of
``lattice.nml``:

.. code-block:: python

    import numpy as np
    from rsutil.viz._common import RunInputs
    from rsutil.viz.plot_exchange_q import site_couplings, lattice_fourier

    origins = origin_dirs(Path("calc/LS"))
    couplings = site_couplings(load_exchange_pairs(origins), RunInputs.find(origins[0][1]), "J")
    q = np.array([[0, 0, 0], [0.5, 0.5, 0.5]])
    print(np.linalg.eigvalsh(lattice_fourier(couplings, q)))   # branches in mRy

The interactive viewer:

.. code-block:: python

    from rsutil.viz.rs_visualizer import rs_visualizer

    # Launch interactive visualizer for lattice
    rs_visualizer(data_dir='/path/to/data', clust=False)

    # Launch visualizer for clust file
    rs_visualizer(data_dir='/path/to/data', clust=True)


Plotting API
------------

The plotting modules import Matplotlib only when a figure is drawn, so the
data functions below work without it.

DOS plots
~~~~~~~~~

.. automodule:: rsutil.viz.plot_dos
   :members: plot_dos, get_curves, read_fermi_energy

Exchange tables
~~~~~~~~~~~~~~~

.. automodule:: rsutil.viz.exchange_tables
   :members: PairRow, load_exchange_pairs, load_damping_pairs, site_sums, mean_field_tc

Exchange, DMI and damping plots
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. automodule:: rsutil.viz.plot_exchange
   :members: plot_exchange, exchange_groups, dmi_groups, damping_groups, shell_sums

.. automodule:: rsutil.viz.plot_exchange_map
   :members: plot_exchange_map, plot_map, site_operations, unfold

.. automodule:: rsutil.viz.plot_exchange_compare
   :members: plot_exchange_compare

.. automodule:: rsutil.viz.plot_exchange_q
   :members: plot_exchange_q, site_couplings, SiteCouplings, lattice_fourier, dmi_branches, damping_branches,
             hermiticity_error, high_symmetry_path, QPath

Structure schematics
~~~~~~~~~~~~~~~~~~~~

.. automodule:: rsutil.viz.plot_schematic
   :members: plot_schematic, cell_atoms

SCF convergence
~~~~~~~~~~~~~~~

.. automodule:: rsutil.viz.plot_scf
   :members: plot_scf, ScfTrace, find_scf_log, parse_scf_log, plot_single_trace, plot_trace_overlay

Campaign monitoring
~~~~~~~~~~~~~~~~~~~

.. automodule:: rsutil.viz.plot_campaign
   :members: plot_campaign, plot_status, plot_overview, overview_metrics, plot_runtime, runtime_rows,
             parse_slurm_time, plot_exchange_summary, exchange_rows

Shared helpers
~~~~~~~~~~~~~~

.. automodule:: rsutil.viz._common
   :members: origin_dirs, atom_dirs, RunInputs, robust_outliers
