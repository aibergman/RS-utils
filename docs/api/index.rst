Python API reference
====================

.. note::

   This section is for developers who script RS-utils from Python or extend
   it.  If you only want to run RS-utils, start from the :doc:`../quickstart`
   and the :doc:`../cli_section`; you do not need anything on these pages.

The public API consists of the names importable from :mod:`rsutil` and the
submodules documented here.  Names that start with an underscore, and modules
or functions not listed in this reference, are internal and may change without
notice.  Result and manifest schemas that carry a version string (for example
``rsutil-campaign-v1``) are versioned separately from the Python classes that
read and write them.

.. toctree::
   :maxdepth: 1

   rsutil
   core
   setup
   cif
   campaign
   slc
   mope
   results
   ase
   bands
   viz
   exchange
   exchange_map
   export
