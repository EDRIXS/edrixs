===============
Release History
===============

This page summarizes the user-visible changes in each tagged release.  See the
`GitHub releases page <https://github.com/EDRIXS/edrixs/releases>`_ for the
complete release notes and downloadable artifacts.

Unreleased: Fortran removal
---------------------------

* Remove the Fortran backend, native extension, file-based solver workflows,
  and ``ed.x``, ``xas.x``, ``rixs.x``, and ``opavg.x`` executables. Migrate
  calculations to model constructors and the staged ``get_ops``, ``ed``,
  ``xas``, and ``rixs`` interface with Dense, SciPy, or PETSc.
* Distribute a pure-Python EDRIXS package. Linux and macOS users can install
  complex PETSc/SLEPc through conda-forge; Dense and SciPy also work on Windows.
  Function backend defaults are unchanged. The conda-forge EDRIXS recipe must
  be updated separately before it can provide this release.
* Remove the Fortran input/output helpers ``write_emat``, ``write_umat``,
  ``write_config``, ``read_poles_from_file``, ``write_spectrum``, and
  ``write_fock_dec_by_N`` from the ``edrixs`` namespace. ``ed_1v1c_py`` with
  ``verbose > 0`` now writes only ``eval_i.dat`` and ``eval_n.dat``.
* Expose the installed package version as ``edrixs.__version__``.
* Deprecate :func:`~edrixs.manybody_operator.two_fermion` and
  :func:`~edrixs.manybody_operator.four_fermion` in favor of
  :func:`~edrixs.solvers.build_op` with ``backend='dense'``.

v0.6.0 (2026-12-15)
--------------------

PETSc RIXS
~~~~~~~~~~

* Use ``edrixs.rixs(..., method='msbicg')`` to solve for multiple incident
  energies together. MSBiCG shares a recurrence across each batch of energies
  and checks the residual for each energy individually. It requires positive
  core-hole broadening (``gamma_c``). See :ref:`petsc-msbicg` for batch size,
  seed selection, and convergence settings.
* Shifted PMINRES remains the default. To select another PETSc KSP solver,
  pass its name directly, for example ``method='gmres'``. The older
  ``backend_kws['ksp_type']`` spelling is deprecated.
* The default absolute linear-solver tolerance for PETSc RIXS changes from
  ``1e-10`` to ``1e-8``. Pass ``backend_kws={'linsys_tol': 1e-10}`` to retain
  the previous tolerance.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.6.0>`__ |
`Changes since v0.5.0 <https://github.com/EDRIXS/edrixs/compare/v0.5.0...v0.6.0>`__

v0.5.0 (2026-12-12)
--------------------

Fock spaces and operators
~~~~~~~~~~~~~~~~~~~~~~~~~

* Add :func:`~edrixs.fock_basis.get_basis` as the standard way to construct a
  Fock basis. Give alternating group sizes and electron counts, for example
  ``get_basis(10, 8, 6, 6)`` for :math:`3d^8 2p^6`, and optionally bound the
  total occupation of selected spin-orbitals with ``orbitals``,
  ``min_electrons`` and ``max_electrons``. The basis is implicit
  (``method='combinadic'``) by default; ``method='explicit'`` stores the
  determinants in the same order. The documentation and examples now use
  ``get_basis``.
* Store restricted bases without listing their determinants. With a selection,
  ``get_basis`` returns a :class:`~edrixs.fock_basis.FockBasisDirectSum`: the
  direct sum of the allowed fixed-occupation sectors, ordered by increasing
  holes on the selected orbitals. It is built without enumerating the parent
  Fock space, and the basis stores only sector metadata.
  ``restrict_fock_basis(..., method='combinadic')`` builds the same basis and
  can restrict a direct sum again. Dense, SciPy, and PETSc
  operators, including those built with Numba, act on it, with hopping between
  sectors. The Fortran backend rejects it with a clear error.
* Add a ``basis=`` keyword to ``get_fock_basis_by_NLz``, ``get_fock_basis_by_NSz``,
  ``get_fock_basis_by_NJz``, ``get_fock_basis_by_N_abelian`` and
  ``get_fock_basis_by_N_LzSz`` to group the states of any :math:`N`-electron
  basis, including a restricted one, in that basis's order. These helpers now
  raise ``ValueError`` unless they receive one label per spin-orbital.

Compatibility and migration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``FockBasisSpec.from_args`` and ``restrict_fock_basis`` still work as
  before. ``restrict_fock_basis`` keeps its explicit default, and ``method`` is
  keyword-only. New code should use ``get_basis``.
* The PETSc backend requires PETSc, SLEPc, petsc4py and slepc4py 3.24 or newer,
  the first petsc4py release with ``Mat.setPreallocationCOO``. CI and the
  installation guide now require these versions.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.5.0>`__ |
`Changes since v0.4.0 <https://github.com/EDRIXS/edrixs/compare/v0.4.0...v0.5.0>`__

v0.4.0 (2026-12-05)
--------------------

Atomic data
~~~~~~~~~~~

* Recompute every Slater integral and spin-orbit coupling in the bundled atomic
  data with Cowan's relativistic Hartree-Fock code for the free ion, and extend
  it from 14 to 62 elements: every element from K to Cf. The data cover charges
  +1 to +8, every core level below the valence shell, and two-shell
  configurations with a 4p, 5p, 6p, 5d, or 6d second shell.
* Fix entries that held copies of other configurations: Ni and Cu
  :math:`3d^9`/:math:`3d^{10}` held the :math:`d^8` values, and Sm
  :math:`4f^6`/:math:`4f^7` held the :math:`4f^5` values, which matters for
  :math:`\mathrm{Sm}^{2+}`. Entries that were already correct change by less
  than 1 meV.

Fock spaces and operators
~~~~~~~~~~~~~~~~~~~~~~~~~

* Add :func:`~edrixs.fock_basis.restrict_fock_basis` to keep only the
  configurations whose occupation of selected spin-orbitals lies within a
  window, for example to limit the number of ligand holes in an impurity
  model. Restricted states are generated directly from a ``FockBasisSpec``, so
  the cost scales with the restricted basis. :ref:`conventions` explains when to
  restrict the Fock space and how to check convergence.
* Add ``expectation`` to compute :math:`\langle v_k|O|v_k\rangle` for each
  eigenstate from dense, SciPy, or PETSc operators and ``build_op`` factories
  without densifying sparse or distributed operators.
* Raise a clear ``TypeError`` from ``build_op`` when ``use_numba=True`` and
  one basis is explicit and the other combinadic. The Fortran backend rejects
  restricted bases with a clear error.

Fixes
~~~~~

* Fix ``rmat_to_euler`` for rotations with :math:`\beta = 0` or :math:`\pi`.
  Rotations about :math:`z` by a negative angle and two-fold rotations about
  in-plane axes other than :math:`x` and :math:`y` were returned as a different
  rotation. Local axes related to the global axes by such a rotation, for
  example axes turned by :math:`-45^\circ` about :math:`z`, were rotated
  incorrectly; rerun calculations that used them.
* Warn instead of raising when a PETSc ED eigenpair misses ``eigval_tol``,
  reporting the residuals and returning the computed eigenpairs.

Compatibility and migration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Deprecate ``cb_op2``, which now emits a ``DeprecationWarning``. Use
  ``cb_op(O, TL, TR)``, which is identical.

Documentation and packaging
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Install PETSc/SLEPc for the stable documentation build so the gallery
  examples that use the PETSc backend build.
* Update the soupsieve pin in the Docker image and the ``docker/login-action``
  CI action.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.4.0>`__ |
`Changes since v0.3.0 <https://github.com/EDRIXS/edrixs/compare/v0.3.0...v0.4.0>`__

v0.3.0 (2026-11-29)
--------------------

PETSc backend and deferred operators
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Provide a PETSc/SLEPc backend with distributed operator construction, ED,
  XAS, and RIXS, shipped as part of the packaged installation.
* Return labeled matrix factories from ``build_op`` and numerical ``get_ops``.
  Call a factory explicitly for matrix arithmetic. ``ed``, ``xas``, and ``rixs``
  now dispatch using ``.backend`` labels and no longer accept ``backend=``.
* Construct matrices inside the numerical backends. Dense and SciPy eagerly
  materialize inputs at calculation start, as does PETSc ED. PETSc XAS and
  RIXS accept ``matrix_lifetime`` with ``'retain'`` (default) and
  ``'recompute'`` policies for reusing matrices or releasing and rebuilding
  them between operations.
* Support the energy-reference shift in PETSc diagonalization.

Numerical methods
~~~~~~~~~~~~~~~~~~

* Use unitary Givens rotations in the shifted PMINRES solver, avoiding
  breakdown from complex cancellation in well-conditioned problems.
* Warn instead of raising when a PETSc RIXS linear solve misses its
  tolerance, reporting the solver state and continuing.
* Increase the staged SciPy ED ``maxiter`` default from 200 to 1000 and the
  staged Fortran RIXS ``linsys_max`` default from 1000 to 5000.

Compatibility and migration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``build_op`` and numerical ``get_ops`` now return factories rather than
  matrices. Call a factory to obtain a matrix for arithmetic. Public ``ed``,
  ``xas``, and ``rixs`` require labeled factories or Fortran disk handles and
  reject the removed ``backend`` keyword. Backend-specific staged solvers also
  require factories. See :ref:`lazy-operators`.

Documentation and packaging
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Combine the overview and reading guide into a "Start here" page and clarify
  model inputs, custom Hamiltonians, and calculation conventions.
* Update the SciPy examples for the deferred-operator API and remove
  superseded RIXS examples. Warn that ``CT_imp_bath_core_hole`` is intended
  for the legacy solvers.
* Fix version metadata in source distributions, use PEP 440-compliant versions
  for development builds, and make PyPI publication retries safe.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.3.0>`__ |
`Changes since v0.2.0 <https://github.com/EDRIXS/edrixs/compare/v0.2.0...v0.3.0>`__

v0.2.0 (2026-10-08)
--------------------

New calculation interface
~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Introduce a staged workflow that separates physical model construction,
  many-body operator construction, diagonalization, and spectral calculations:
  ``model_*`` → ``get_ops`` → ``ed`` → ``xas`` / ``rixs``.
* Add backend-independent ``model_1v1c``, ``model_2v1c``, ``model_siam``, and
  ``model_siam_2d1p`` constructors, including sparse Coulomb tensors and a
  charge-transfer parameterization for a d impurity, bath, and p core.
* Make SciPy the default backend, with sparse operator construction and Krylov
  methods for ED, XAS, and RIXS. Dense calculations and native Fortran/MPI
  solvers are also available through the staged interface.
* Add compact Fock-basis specifications with interchangeable combinadic and
  explicit basis construction. Operator construction uses Numba by default;
  ``use_numba=False`` selects Python construction.
* Validate ``backend_kws`` by backend and operation, with typo suggestions,
  documented defaults, and value constraints.

Numerical methods and utilities
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Support an energy-reference shift for SciPy and dense diagonalization while
  returning eigenvalues in the original reference. Models return the shift
  alongside their operator inputs. The Fortran backend warns and continues
  when a nonzero shift is supplied.
* Reuse SciPy RIXS intermediate-state solves across outgoing polarization
  channels sharing the same incoming polarization.
* Add conversions between Racah parameters and d-shell Slater integrals.
* Expand tests for model construction, basis ordering, fermionic signs,
  backend consistency, and XAS/RIXS spectra.

Compatibility and migration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Deprecate the legacy model-specific Python and Fortran solver wrappers in
  favor of the staged interface. Existing wrappers emit deprecation warnings.
* Reject isotropic RIXS polarization; specify incoming and outgoing
  polarization channels explicitly. Isotropic XAS remains supported.

Documentation and packaging
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Update the examples for the staged workflow and document the SciPy, dense,
  and Fortran backend options and numerical-precision considerations.
* Clarify Slater-integral normalization and add versioned documentation and
  stricter documentation validation.
* Correct the CMake extension name used by packaging, automate Docker Hub
  release publishing, and update installation guidance and dependencies.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.2.0>`__ |
`Changes since v0.1.3 <https://github.com/EDRIXS/edrixs/compare/v0.1.3...v0.2.0>`__

v0.1.3 (2026-09-08)
--------------------

* Updated the build system to support installation on Apple silicon.  This
  release does not change the physics functionality.
* Revised the charge-transfer examples and documentation and made minor
  example-maintenance improvements.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.1.3>`__ |
`Changes since v0.1.2 <https://github.com/EDRIXS/edrixs/compare/v0.1.2...v0.1.3>`__

v0.1.2 (2026-05-06)
--------------------

* Fixed several small issues in the solvers, examples, and documentation,
  including a missing spinor and outdated ``pkg_resources`` usage.
* Improved wheel generation, supported Python versions, development-container
  setup, installation guidance, and documentation publishing.
* Added and clarified examples for scattering geometry, NiO, and execution-time
  estimates.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.1.2>`__ |
`Changes since v0.1.1 <https://github.com/EDRIXS/edrixs/compare/v0.1.1...v0.1.2>`__

v0.1.1 (2024-06-05)
--------------------

* Fixed the ``end_indx`` handling in the Fortran expectation-value driver and
  corrected macOS compilation.
* Updated Docker packaging, installation documentation, and the publication
  list.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.1.1>`__ |
`Changes since v0.1.0 <https://github.com/EDRIXS/edrixs/compare/v0.1.0...v0.1.1>`__

v0.1.0 (2023-10-13)
--------------------

* Added a CMake-based build and improved macOS support.
* Added examples covering Hund's coupling and charge-transfer excitons, and
  refreshed the existing examples and Binder setup.
* Expanded the documentation and publication list.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.1.0>`__ |
`Changes since v0.0.8 <https://github.com/EDRIXS/edrixs/compare/v0.0.8...v0.1.0>`__

v0.0.8 (2022-10-28)
--------------------

* Fixed polarization normalization in the Python XAS solver.
* Added and revised RIXS, Hubbard-model, crystal-field, and transition examples,
  along with substantial documentation and continuous-integration updates.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.0.8>`__ |
`Changes since v0.0.7 <https://github.com/EDRIXS/edrixs/compare/v0.0.7...v0.0.8>`__

v0.0.7 (2020-09-07)
--------------------

* Improved the examples, documentation, and installation instructions.
* Added the missing Cu ``d10_2p5`` Slater parameters and fixed several small
  issues.

`Changes since v0.0.6 <https://github.com/EDRIXS/edrixs/compare/v0.0.6...v0.0.7>`__

v0.0.6 (2020-07-08)
--------------------

* Added three gallery examples, including a charge-transfer calculation.
* Added utilities that derive impurity and bath energy levels from the
  charge-transfer energy and ``U``, and fixed several bugs.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.0.6>`__ |
`Changes since v0.0.5 <https://github.com/EDRIXS/edrixs/compare/v0.0.5...v0.0.6>`__

v0.0.5 (2020-06-03)
--------------------

* Updated the documentation and examples, including expectation-value and
  Python-tips material.

`Release notes <https://github.com/EDRIXS/edrixs/releases/tag/v0.0.5>`__ |
`Changes since v0.0.4 <https://github.com/EDRIXS/edrixs/compare/v0.0.4...v0.0.5>`__

v0.0.4 (2019-07-01)
--------------------

* Corrected the source distribution and extension-linker configuration for
  packaging, including Conda packaging.

`Changes since v0.0.3 <https://github.com/EDRIXS/edrixs/compare/v0.0.3...v0.0.4>`__

v0.0.3 (2019-06-28)
--------------------

* Included ``requirements.txt`` in the source distribution.

`Changes since v0.0.2 <https://github.com/EDRIXS/edrixs/compare/v0.0.2...v0.0.3>`__

v0.0.2 (2019-06-27)
--------------------

* Added simpler APIs for angular-momentum and many-body operators.
* Corrected isotropic XAS calculations and improved Docker/Jupyter support.

`Changes since v0.0.1 <https://github.com/EDRIXS/edrixs/compare/v0.0.1...v0.0.2>`__

v0.0.1 (2019-05-15)
--------------------

* Initial tagged release of EDRIXS.

`Source at v0.0.1 <https://github.com/EDRIXS/edrixs/tree/v0.0.1>`__
