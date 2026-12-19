.. _mope_submodule:

The ``mope`` submodule
======================

Bridge between the frozen-magnon (spin-spiral) fit of the ``mope`` package and
RS-LMTO-ASA's ``frozen_magnon`` post-processing.  ``mope`` is not a dependency;
only its text formats are read and written.  For the command line see
:doc:`../cli_section`.

.. code-block:: text

    rsutil mope spiral prepare DECK --qpoints qpoints.txt --output run --theta-ss 30
    rsutil mope spiral collect run --output fit

The fitted model is ``ΔE(q) = s Σ_n J_n Σ_{R in star_n} [1 - cos(2π q·R)]``
with ``s = sin²θ/2`` for a cone spiral of angle ``θ`` and one magnetic site per
cell, so ``J`` follows ``E = -Σ_pairs J_ij e_i·e_j`` with each pair counted
once.  Energies are relative to the first row, which must be Γ.  ``ΔE`` is
``etot(q) - etot(Γ)`` in mode ``scf`` and ``eband(q) - eband(Γ)`` in the
``mft`` modes; ``collect`` checks it against the ``omega`` column of
``frozen_magnon.dat`` and the printed q points against the q file.

Runs with ``use_kspace = .true.`` in ``&self`` are read from ``frozen_magnon_kspace.dat`` instead (modes ``mft`` and ``scf`` only; ``output_file`` is not used). In ``mft`` the energies are ``Omega(q,theta)`` differences at fixed chemical potential; in ``scf`` they are ``E_tot`` differences and every q point must have converged. The metadata records ``route`` (``kspace`` or ``real-space``).

Constraining fields
-------------------

``rsutil mope fields`` runs the constraining-field calculations of a ``mope``
exchange plan (``mope native plan``, model ``exchange``) and converts them into
the arguments of ``mope.codes.rslmto_asa.collect_rslmto_asa_arrays``.

.. code-block:: text

    rsutil mope fields prepare plan.npz --deck deck --output stage
    # run every job in stage/<snapshot id>/ with RS-LMTO-ASA
    rsutil mope fields collect stage --output obs --field-sign 1

.. code-block:: python

    from mope.core import Dataset
    from mope.codes.rslmto_asa import collect_rslmto_asa_arrays
    from rsutil.mope import load_mope_observations
    collect_rslmto_asa_arrays(Dataset.load("plan.npz"), **load_mope_observations("obs/mope_observations.json")).save("observations.npz")

The sign relating RS-LMTO-ASA's Hamiltonian field to the applied field of
``mope`` is not yet calibrated, which is why ``--field-sign`` has no default.
Before fitting, run ``mope``'s ``check_torque`` on a three-point rotation of
one site for each sign and keep the sign that passes.  The sign and the
conversion factor are recorded in the provenance of ``mope_observations.json``.

Public API
----------

.. automodule:: rsutil.mope.fields
   :members:


.. automodule:: rsutil.mope.spiral
   :members:
