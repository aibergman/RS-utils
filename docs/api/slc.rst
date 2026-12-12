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

For ECA, ``rsutil slc zone prepare|advance|render-slurm|status|collect`` runs
one stage per zone size (``scf_shells = n, n+1, ...``), each warm-started from
the previous one, until Γ changes by less than ``--gamma-tolerance`` (relative
to the largest component) between successive zones (see
``docs/SLC_DESIGN.md`` §9).

A minimal configuration (``SLCConfig`` fields; lengths in Å). Solver settings
(``nsp`` and with it SOC, ``lld``, ``recur``, ``hoh``, ...) come from the host
deck, so the embedded runs always match their host:

.. code-block:: json

    {"mode": "ECA", "amplitudes": [0.005, 0.01],
     "bond_cutoff": 2.9, "displacement_cutoff": 3.4, "scf_shells": 1,
     "embedded": {"mixtype": "linear", "mixing_beta": 0.07, "self_steps": 300}}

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

.. automodule:: rsutil.slc.zone_series
   :members:
