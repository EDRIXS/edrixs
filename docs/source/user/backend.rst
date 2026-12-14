.. _backend:

*******
Backend
*******

The :ref:`introduction` describes the four stages of a calculation.  Stages two
to four -- building operators, diagonalizing, and assembling spectra --
delegate their numerical work to a backend selected with ``backend`` when
calling ``build_op`` or ``get_ops``:

* ``'dense'`` builds full NumPy matrices and uses exact dense
  diagonalization and explicit eigenstate sums.  It is intended for small
  problems, reference calculations, and pedagogy.
* ``'scipy'`` builds SciPy CSR matrices and uses LOBPCG, Lanczos, and GMRES.
  It is the default backend.
* ``'fortran'`` uses the native MPI solvers and communicates through files in
  the current working directory.  We provide the function
  :func:`edrixs.get_ops_disk <edrixs.solvers.get_ops_disk>` to load the setup
  from disk if desired.
* ``'petsc'`` uses distributed PETSc matrices, SLEPc eigensolvers, and PETSc
  Krylov solvers.  It is intended for larger Hilbert spaces and MPI runs.

Backend-specific numerical controls belong in a ``backend_kws`` mapping. The
mapping is specific to both the backend *and the operation*.

.. _lazy-operators:

Preparing and using operators
=============================

Choose the backend when preparing operators, then pass the returned objects
directly to the solvers::

    hmat_i, hmat_n, trans_ops = edrixs.get_ops(*problem, backend='scipy')
    eval_i, evec_i = edrixs.ed(hmat_i, shift=shift, num_evals=3)

Here ``problem`` and ``shift`` come from a model constructor as shown in
:ref:`physical-model`. You do not repeat the backend choice in ``ed``, ``xas``,
or ``rixs``. The operators carry that choice in their ``.backend`` labels;
prepare all operators for a calculation with the same backend.

For dense, SciPy, and PETSc calculations, these objects are instructions for
building a matrix, rather than matrices already occupying memory. In Python
they are callables (functions you can call with no arguments), also called
*operator factories*. The solvers call them when needed, and each call builds
a fresh matrix. This lets the backend release large matrices and reconstruct
them later. PETSc offers a memory-versus-computation choice through
``matrix_lifetime``; see :doc:`backends/petsc`.

Fortran instead uses handles to solver input files. Pass those handles to the
same solver functions; see :doc:`backends/fortran` for its file-based workflow.

For matrix arithmetic or direct access to matrix methods, call the factory
explicitly::

    number_op = edrixs.build_op(number_coefficients, None, basis, backend='dense')
    number_matrix = number_op()

Numerical precision
===================

XAS and RIXS thermally average over the retained initial eigenstates.  Request
enough eigenpairs from ``ed`` to keep every thermally populated state in the
ground-state manifold, including complete degenerate or nearly degenerate
multiplets; otherwise the Boltzmann average is incomplete.

EDRIXS uses established numerical linear-algebra packages, but floating-point
and iterative solvers are not exact.  If numerical accuracy is a concern,
repeat the calculation with varied solver settings and check that the result
is unchanged.  Relevant settings include ``tol`` or ``eigval_tol``,
``maxiter``, ``blocksize`` or ``ncv``, ``nkryl``, and the RIXS ``linsys_*``
options documented below.

MSBiCG RIXS with PETSc operators
================================

Use the ``method`` argument of :func:`edrixs.solvers.rixs` to select the
intermediate solver for PETSc operators. Shifted PMINRES is the default.
MSBiCG shares a solve across incident energies and uses SLEPc basis vectors
for the batched final-state Lanczos calculation. All ranks participate and
MSBiCG requires positive core-hole broadening (``gamma_c``)::

    args = (eval_i, evec_i, hmat_i, hmat_n, trans_ops, ominc, eloss)
    spectrum = edrixs.rixs(*args, method='pminres')
    spectrum = edrixs.rixs(*args, method='msbicg',
                           backend_kws={'batch_size': 16, 'linsys_tol': 1e-10})

For MSBiCG, ``linsys_tol`` (default ``1e-8``) bounds the absolute Euclidean
norm of the recomputed residual for **each** shifted system.
``linsys_maxiter`` (2000) limits iterations per pass and ``nkryl`` (200)
limits the final-state Lanczos dimension. Increasing ``batch_size`` (16)
shares the seed recurrence across more energies and increases vector memory
in proportion to the batch width.

Advanced MSBiCG options
-----------------------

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
------------------------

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

.. _backend-options:

Backend settings reference
==========================

Choose the backend whose solver and matrix settings you need:

* :doc:`backends/scipy`
* :doc:`backends/dense`
* :doc:`backends/fortran`
* :doc:`backends/petsc`

These references apply to the staged ``get_ops`` / ``ed`` / ``xas`` / ``rixs``
interface.  The legacy ``ed_*_fort``, ``xas_*_fort``, and ``rixs_*_fort``
functions retain their existing explicit parameters.

.. toctree::
   :hidden:

   backends/scipy
   backends/dense
   backends/fortran
   backends/petsc
