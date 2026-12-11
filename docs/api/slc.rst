.. _slc_submodule:

The ``slc`` submodule
=====================

Finite-displacement spin-lattice couplings
``Γ_ijk^{αβμ} = ∂T_ij^{αβ}/∂u_k^μ`` from RS-LMTO-ASA impurity runs (sECA/ECA),
following Miranda *et al.*, Phys. Rev. Materials **9**, 024409 (2025).  The
design contract, the RS-LMTO interface and the open questions are in
``docs/SLC_DESIGN.md``.

Lifecycle (an explicit stage, like ``campaign exchange``; nothing is submitted
or chained automatically):

.. code-block:: text

    rsutil slc plan HOST --config slc.json          # symmetry plan, job counts
    rsutil slc prepare HOST --config slc.json --destination slc-runs
    rsutil slc render-slurm STAGE --phase host_axis|reference|displaced --executable rslmto.x
    rsutil slc status STAGE                          # converged/missing/running/failed/...
    rsutil slc advance STAGE                         # materialize jobs whose parents converged
    rsutil slc collect STAGE --output slc.h5 --report report.txt --uppasd uppasd/

A minimal configuration (``SLCConfig`` fields; ``lld`` and ``hoh`` are required):

.. code-block:: json

    {"soc": true, "mode": "sECA", "amplitudes": [0.01],
     "pair_cutoff": 1.0, "site_cutoff": 1.0,
     "rslmto": {"lld": 100, "hoh": true}}

Public API
----------

.. automodule:: rsutil.slc.config
   :members:

.. automodule:: rsutil.slc.symmetry
   :members:

.. automodule:: rsutil.slc.generator
   :members:

.. automodule:: rsutil.slc.parser
   :members:

.. automodule:: rsutil.slc.tensor
   :members:

.. automodule:: rsutil.slc.analysis
   :members:

.. automodule:: rsutil.slc.export
   :members:
