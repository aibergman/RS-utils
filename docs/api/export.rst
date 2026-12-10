.. _export_submodule:

The ``export`` submodule
========================

Overview
--------

:mod:`rsutil.export` converts RS-LMTO-ASA data into the input formats of other
codes: UppASD (lattice, structure, exchange and optional
Dzyaloshinskii-Moriya interactions, periodic and free clusters) and the LMTO47
``CTRL`` file (configurable ``NSPIN`` and ``LMX``).  The command-line options
are described in :doc:`../cli_section`.

.. _uppasd_export:

UppASD export
-------------

.. automodule:: rsutil.export.uppasd
   :members:

.. code-block:: python

    from rsutil.export.uppasd import export_from_files

    export_from_files(
        lattice_nml='path/to/lattice.nml',
        input_nml='path/to/input.nml',
        clust='path/to/clust',
        out_dir='output',
        jij_file='path/to/jijso.out',
        dij_file='path/to/dmi'
    )

.. _lmto47_export:

LMTO47 CTRL export
------------------

.. automodule:: rsutil.export.lmto47
   :members:
