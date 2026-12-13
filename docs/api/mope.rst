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

Public API
----------

.. automodule:: rsutil.mope.spiral
   :members:
