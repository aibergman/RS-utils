.. _exchange_map_module:

The ``exchange_map`` module
===========================

Overview
--------

:mod:`rsutil.exchange.exchange_map` maps the neighbors of each atom in a
structure and writes the exchange-interaction files used by spin-dynamics
codes.  It reads ``lattice.nml``, finds all neighbors within a cutoff,
optionally selects exact periodic-symmetry representatives, applies
conservative axial-vector filtering for SOC, and writes the output files.  See
:doc:`exchange` for the higher-level exchange API and :doc:`../cli_section` for
the command line.

Key parameters:

- ``cutoff``: maximum distance (in lattice units) for exchange interactions.
- ``unique``: if ``True``, keep one representative per exact periodic pair
  orbit.
- ``shell_width``: accepted for backward compatibility only; it does not
  define pair equivalence.
- ``soc``: if ``True``, apply the legacy collinear +z magnetic-reference
  policy.

Example
-------

.. code-block:: python

    from rsutil.exchange.exchange_map import exchange_map

    exchange_map(cutoff=2.5)                 # all neighbors
    exchange_map(cutoff=3.0, unique=True)    # exact symmetry representatives
    exchange_map(cutoff=2.5, soc=True)       # legacy +z reference policy

API
---

.. automodule:: rsutil.exchange.exchange_map
   :members:
