.. _exchange_submodule:

The ``exchange`` submodule
==========================

Overview
--------

:mod:`rsutil.exchange` maps magnetic exchange interactions between atoms of a
crystal structure and prepares the inputs for exchange calculations.  The API
separates reference interpretation, canonical pair mapping, symmetry
reduction, job generation, manifests and execution plans.  The identity of a
periodic pair is ``PairKey(i, j, R)``; source site identity and RS type
identity are retained separately.  Symmetry handling uses exact periodic pair
operations and conservative SOC filtering.

For the file formats and qualification contracts see :doc:`../exchange_jobs`,
:doc:`../exchange_results` and :doc:`../exchange_symmetry`; for the command
line see :doc:`../cli_section`.  The legacy pair-mapping entry point is
documented in :doc:`exchange_map`.

Example
-------

.. code-block:: python

    from rsutil.exchange.exchange_map import exchange_map

    # All neighbors within a cutoff of 2.5 (lattice units)
    exchange_map(cutoff=2.5)

    # One representative per exact periodic pair orbit, legacy SOC reference
    exchange_map(cutoff=3.0, unique=True, soc=True)

Public API
----------

.. automodule:: rsutil.exchange.pairs
   :members:
   :exclude-members: ExchangePair, PairKey
   :show-inheritance:

.. automodule:: rsutil.exchange.reference
   :members:
   :show-inheritance:

.. automodule:: rsutil.exchange.symmetry
   :members:
   :show-inheritance:

.. automodule:: rsutil.exchange.jobs
   :members:
   :show-inheritance:

.. automodule:: rsutil.exchange.service
   :members:
   :show-inheritance:

.. automodule:: rsutil.exchange.neighbors
   :members:

.. automodule:: rsutil.exchange.fermi
   :members:
