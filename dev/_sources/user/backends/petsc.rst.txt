.. _petsc-backend-options:

**********************
PETSc backend settings
**********************

:doc:`Back to the backend overview <../backend>`

About this backend
==================

PETSc supplies distributed vectors and matrices together with scalable linear
solvers and preconditioners; its concise
`architecture overview <https://petsc.org/release/overview/nutshell/>`__
introduces the ``Vec``, ``Mat``, ``KSP``, and ``PC`` objects.  Python programs
access them through the official
`petsc4py API <https://petsc.org/release/petsc4py/reference/petsc4py.PETSc.html>`__.
For eigenvalue problems, SLEPc builds on PETSc and exposes its ``EPS`` solver
through the
`SLEPc eigenvalue guide <https://slepc.upv.es/release/documentation/manual/eps.html>`__
and the
`slepc4py EPS API <https://slepc.upv.es/release/slepc4py/reference/slepc4py.SLEPc.EPS.html>`__.

EDRIXS constructs distributed PETSc ``Mat`` objects, obtains low-energy
eigenpairs with SLEPc's Krylov--Schur method, and evaluates XAS and RIXS with
distributed Lanczos and KSP solves.  Importing EDRIXS does not import PETSc;
``petsc4py`` and ``slepc4py`` are loaded only when this backend is used.

``build_op`` and ``get_ops`` return factories labeled with
``.backend == 'petsc'``. Calling a factory assembles its distributed matrix;
public ``ed``, ``xas``, and ``rixs`` read the labels and pass the factories to
the PETSc backend. All MPI ranks in the matrix communicator must participate
in construction and solver calls. See :ref:`lazy-operators`.

Options are specific to the stage where they are supplied.

Matrix lifetime
===============

PETSc ``xas`` and ``rixs`` accept ``matrix_lifetime`` in ``backend_kws``:

* ``'retain'`` (default) builds each required factory on first use, keeps its
  matrix for reuse during the calculation, and destroys it before returning.
* ``'recompute'`` builds a matrix for each operation and destroys it immediately
  afterward, rebuilding it for later uses. This reduces peak memory usage at the
  cost of more CPU time. This can be useful for the largest jobs.


``build_op`` and ``get_ops``
============================

.. backend-options:: petsc get_ops

Two matrix construction options are available. ``assembly_method='row'`` is
the default and inserts entries by row in bounded chunks.
``assembly_method='coo'`` counts contributions in a first pass, then generates
them again into exact-sized coordinate and value arrays for bulk PETSc COO
assembly. PETSc combines duplicate coordinates and communicates remote entries.
Both options produce AIJ (CSR) matrices before optional ``mat_type`` conversion;
COO describes the assembly interface, rather than the final storage format.
Both options support the same solver lifetime policies.
COO avoids the Python row-insertion loop but requires full local entry buffers
and PETSc's COO mappings, so compare assembly time and peak memory for your
problem. ``assembly_chunk_cols`` bounds individual kernel calls for both
methods; COO still collects all local contributions before insertion.

``nnz_guess_per_row`` controls PETSc matrix preallocation.  Leaving it unset
uses an estimate from the retained one- and two-body coefficients. With multiple
MPI ranks, the hint is applied separately to the local-column and remote-column
blocks of each rank's matrix rows. With one rank it applies to the sequential
matrix. Larger hints reserve more memory but can avoid reallocations during
row assembly; they do not change the matrix values. COO computes its pattern
directly and ignores this hint. A
``mat_type`` such as ``'aijcusparse'`` can select an accelerated matrix format;
see PETSc's `matrix type overview
<https://petsc.org/release/manual/mat/#basic-matrix-operations>`__.

``ed``
======

Pass the final model output as ``ed(hmat_i, shift=shift)`` to subtract the
filled-core shell energy from the factory-created distributed Hamiltonian before
diagonalization. Returned eigenvalues retain the original energy reference.
With a nonzero ``shift``, ``eigval_tol`` is an absolute residual tolerance for
the shifted problem, avoiding division by a near-zero centered eigenvalue.
With ``shift=0``, it is a relative residual tolerance, scaled by the eigenvalue
magnitude.

ED calls its factory once and destroys the matrix before returning.
``matrix_lifetime`` is not accepted for ED.

.. backend-options:: petsc ed

The eigensolver uses SLEPc ``EPS`` with a Hermitian problem type and requests
the smallest-real eigenpairs.  ``ncv`` sets the Krylov subspace size described
by `EPS.setDimensions
<https://slepc.upv.es/release/slepc4py/reference/slepc4py.SLEPc.EPS.html#slepc4py.SLEPc.EPS.setDimensions>`__.

``xas``
=======

XAS accepts ``matrix_lifetime`` in ``backend_kws``. The default ``'retain'``
builds required transition components and the intermediate Hamiltonian on first
use and keeps them until calculation exit. With ``'recompute'``, each transition
component is destroyed after its application, and the intermediate Hamiltonian
is rebuilt and destroyed for each nonzero seed's Lanczos calculation. At most
one factory-created matrix is alive at a time in this mode. Components with
zero polarization coefficients and Hamiltonians for zero seeds are skipped.
Both policies destroy factory-created matrices before returning, including on
failure; initial-state eigenvectors remain owned by the caller.

XAS and RIXS center factory-created distributed matrices using the lowest retained initial
energy and the first incident energy, which should lie near resonance. RIXS
also centers the final Hamiltonian. Spectra are evaluated on these relative
energies before restoring the original reference in returned pole dictionaries.
Factory-created Hamiltonians are shifted in place.

.. backend-options:: petsc xas

``rixs``
========

.. backend-options:: petsc rixs

The default solver is selected by ``method='pminres'``. ``linsys_tol`` sets KSP's absolute
tolerance, ``atol``, and the default relative tolerance is zero. Other KSP
types retain PETSc's default relative tolerance unless overridden through
its options database.

EDRIXS calls KSP's ``setFromOptions()`` after applying ``backend_kws``.
Corresponding PETSc options-database entries, such as ``ksp_atol``, ``ksp_rtol``,
``ksp_max_it``, and ``ksp_type``, take precedence over these settings.

The public ``method`` argument accepts a PETSc KSP type such as ``'gmres'``; the available
algorithms and their tradeoffs are listed in the `KSP solver table
<https://petsc.org/release/manual/ksp/#tab-kspdefaults>`__.

To select GMRES instead of the default shifted PMINRES, pass::

    edrixs.rixs(*args, method='gmres', backend_kws={'linsys_tol': 1e-10})

The older ``backend_kws['ksp_type']`` spelling is deprecated.

.. _petsc-msbicg:

MSBiCG
------

``method='msbicg'`` shares a solve across incident energies and uses SLEPc
basis vectors for the batched final-state Lanczos calculation. All ranks
participate and MSBiCG requires positive core-hole broadening (``gamma_c``)::

    spectrum = edrixs.rixs(*args, method='msbicg',
                           backend_kws={'batch_size': 16, 'linsys_tol': 1e-10})

For MSBiCG, ``linsys_tol`` (default ``1e-8``) bounds the absolute Euclidean
norm of the recomputed residual for **each** shifted system.
``linsys_maxiter`` (2000) limits iterations per pass and ``nkryl`` (200)
limits the final-state Lanczos dimension. Increasing ``batch_size`` (16)
shares the seed recurrence across more energies and increases vector memory
in proportion to the batch width.

Advanced MSBiCG options
~~~~~~~~~~~~~~~~~~~~~~~

* ``mode`` defaults to ``'auto'``; explicit choices are ``'bicg'`` and ``'cocg'``.
  COCG requires a real symmetric Hamiltonian and a real source.
  MSBiCG probes Hermiticity with random vectors. For ``'auto'`` and ``'cocg'``,
  it also checks the imaginary part of the products with real probe vectors.
  This randomized check avoids copying the sparse matrix. ``'auto'`` selects
  COCG only when both the Hamiltonian and the source pass the reality checks.
* ``max_reseeds`` (5) limits additional passes on unresolved shifts.
  Failure to meet the absolute tolerance raises ``RuntimeError``.
* ``seed`` (``'central'``) chooses the incident energy that drives the shared
  recurrence of each batch; the other energies in the batch are solved as
  shifts of it. See :ref:`msbicg-seed`.
* ``breakdown_tol`` (1e-14) is the relative threshold for unsafe recurrence denominators.
* Pass a list as ``diagnostics`` to collect iteration counts, passes and absolute
  residual norms (``estimated_absolute`` and ``true_absolute``) per solve.
  Each pass records ``seed_index``, the zero-based position of its seed within
  the batch.

.. _msbicg-seed:

Choosing the MSBiCG seed
~~~~~~~~~~~~~~~~~~~~~~~~

MSBiCG splits ``ominc`` into batches of ``batch_size`` consecutive incident
energies and solves each batch with one shared recurrence, driven by one seed
energy. ``seed`` selects that energy **within each batch**:

* ``'central'`` (default) uses the middle energy of the batch (the lower of the
  two middle energies when the batch has an even number of energies).
* ``'first'`` and ``'last'`` use the first and last energy of the batch.
* An integer is a zero-based position within every batch, not an index into the
  whole of ``ominc``. With ``batch_size=16``, ``seed=3`` seeds the first batch
  at ``ominc[3]``, the second at ``ominc[19]``, the third at ``ominc[35]``, and
  so on. The integer must be less than ``batch_size``; if a shorter final batch
  has no such position, its last energy is used.

Positions follow the order of ``ominc``, so ``'last'`` is the highest incident
energy of each batch only when ``ominc`` is in ascending order. If a pass
leaves some energies unresolved, each reseeding pass (``max_reseeds``) ignores
``seed`` and uses the unresolved energy with the largest residual.

The seed affects how many iterations are needed, not the result: every energy
is accepted only when its own residual meets ``linsys_tol``. As a guide:

* If the spectrum has essentially one pole, it is usually best to seed at the
  incident energy nearest that pole.
* If the spectrum has many poles, consider seeding at the highest incident
  energy in the batch.

To compare choices, pass a list as ``diagnostics`` and check ``iterations``.
