"""PETSc backend interface.

This module implements the EDRIXS backend contract on top of petsc4py and
slepc4py. Importing EDRIXS does not require petsc4py; the heavy modules are
imported lazily inside the functions that need them, so simply importing this
module stays cheap and side-effect free.
"""

from __future__ import annotations

import warnings
from types import SimpleNamespace

import numpy as np

from .options import OPTIONS, validate_options

__all__ = [
    'build_op_petsc',
    'ed_petsc', 'xas_petsc', 'rixs_petsc',
]


def ed_petsc(hmat_i, num_evals=1, *, shift=0.0, backend_kws=None):
    """Obtain the lowest-lying eigenpairs with SLEPc/PETSc.

    Diagonalize the Hermitian operator ``hmat_i`` for its ``num_evals``
    smallest-real eigenpairs using a Krylov-Schur solver.

    Parameters
    ----------
    hmat_i : callable
        Factory returning a fresh square Hermitian PETSc matrix. The matrix
        is destroyed before returning; returned eigenvectors belong to the caller.
    num_evals : int, optional
        Number of lowest eigenpairs to return.
    shift : float, optional
        Real offset subtracted before diagonalization and restored to the
        returned eigenvalues. The factory-created matrix is shifted in place.
        A nonzero shift selects an absolute residual tolerance; with zero
        shift the residual tolerance is relative to the eigenvalue magnitude.
    backend_kws : mapping, optional
        Extra options. Recognized keys:

        - ``eigval_tol`` : residual tolerance (default ``1e-8``), relative
          when ``shift`` is zero and absolute otherwise.
        - ``maxiter`` : maximum solver iterations (default ``1000``).
        - ``ncv`` : number of column vectors (Krylov subspace size).
        - ``verbose`` : print convergence diagnostics (default ``False``).

    Returns
    -------
    eval_i : 1d float ndarray
        The ``num_evals`` lowest eigenvalues.
    evec_i : list of petsc4py.PETSc.Vec
        The corresponding eigenvectors (independent copies).
    """
    kws = validate_options('ed', backend_kws)
    SLEPc = _slepc_module()

    eigval_tol = kws.pop('eigval_tol', OPTIONS['ed']['eigval_tol'].default)
    maxiter = kws.pop('maxiter', OPTIONS['ed']['maxiter'].default)
    ncv = kws.pop('ncv', OPTIONS['ed']['ncv'].default)
    verbose = kws.pop('verbose', OPTIONS['ed']['verbose'].default)

    num_evals = int(num_evals)
    if num_evals < 1:
        raise ValueError("num_evals must be a positive integer")

    hmat_i = hmat_i()
    comm = hmat_i.getComm()
    rank = comm.getRank()

    centered = hmat_i
    if shift != 0:
        centered.shift(-shift)

    eps = SLEPc.EPS().create(comm=comm)
    vr = hmat_i.createVecLeft()
    try:
        eps.setOperators(centered)
        if shift != 0:
            eps.setConvergenceTest(SLEPc.EPS.Conv.ABS)
        eps.setType(SLEPc.EPS.Type.KRYLOVSCHUR)
        eps.setProblemType(SLEPc.EPS.ProblemType.HEP)
        eps.setWhichEigenpairs(SLEPc.EPS.Which.SMALLEST_REAL)
        eps.setTolerances(tol=eigval_tol, max_it=maxiter)
        if ncv is not None:
            eps.setDimensions(num_evals, int(ncv))
        else:
            eps.setDimensions(num_evals)

        eps.solve()

        nconv = eps.getConverged()
        if verbose and rank == 0:
            print("edrixs >>> PETSc ED converged {} of {} requested "
                  "(reason={})".format(nconv, num_evals, eps.getConvergedReason()),
                  flush=True)
        if nconv < num_evals:
            raise RuntimeError(
                "SLEPc converged only {} of the requested {} eigenpairs".format(
                    nconv, num_evals
                )
            )

        eval_i = np.zeros(num_evals, dtype=float)
        evec_i = [None] * num_evals
        errors = np.zeros(num_evals, dtype=float)
        error_type = (SLEPc.EPS.ErrorType.ABSOLUTE if shift != 0
                      else SLEPc.EPS.ErrorType.RELATIVE)
        for index in range(num_evals):
            eigenvalue = eps.getEigenpair(index, vr)
            eval_i[index] = eigenvalue.real + shift
            evec_i[index] = vr.copy()  # copy is crucial; vr is reused each pass
            errors[index] = eps.computeError(index, error_type)

        if np.any(errors > eigval_tol):
            warnings.warn(f"PETSc ED residuals exceed tolerance {eigval_tol}: {errors}",
                          RuntimeWarning, stacklevel=2)

        return eval_i, evec_i
    finally:
        vr.destroy()
        eps.destroy()
        centered.destroy()


def xas_petsc(eval_i, evec_i, hmat_n, trans_op, ominc, *,
              gamma_c=0.1, thin=1.0, phi=0.0, pol_type=None,
              temperature=1.0, scatter_axis=None, backend_kws=None):
    """Calculate XAS with a PETSc Lanczos continued-fraction solver.

    ``eval_i`` and ``evec_i`` are the retained initial states, normally
    returned by :func:`ed_petsc`. For every retained initial state the
    transition operator is applied in the original Fock basis, and a Lanczos
    tridiagonalization of the intermediate Hamiltonian ``hmat_n`` generates
    the pole representation consumed by
    :func:`edrixs.poles.get_spectra_from_poles`.

    The lowest initial energy and first incident energy center internal
    matrices near resonance. Public energy references are preserved.
    Matrices are built on first use and destroyed before returning. The
    matrix_lifetime option controls reuse between operations.

    Parameters
    ----------
    eval_i : 1d array
        Energies of the retained initial states.
    evec_i : sequence of petsc4py.PETSc.Vec
        Retained initial-state eigenvectors (e.g. from :func:`ed_petsc`).
        ``evec_i[k]`` corresponds to ``eval_i[k]``.
    hmat_n : callable
        Factory returning a fresh intermediate-state PETSc matrix.
    trans_op : sequence of callables
        Factories returning fresh transition matrices mapping the initial Hilbert space to the
        intermediate Hilbert space. The sequence length must be 3 (dipole)
        or 5 (quadrupole).
    ominc : 1d array
        Incident photon-energy grid.
    gamma_c : float or 1d array, optional
        Core-hole lifetime broadening. Scalar or same shape as ``ominc``.
    thin, phi : float, optional
        Incoming and azimuthal angles, in radians.
    pol_type : sequence of tuple, optional
        Incoming polarizations. Each entry is ``(kind, alpha)`` where ``kind``
        is ``'linear'``, ``'left'``, ``'right'``, or ``'isotropic'``. The
        default is a single isotropic polarization.
    temperature : float, optional
        Temperature in kelvin used for the Boltzmann weights of ``eval_i``.
    scatter_axis : (3, 3) array, optional
        Scattering coordinate axes. Defaults to the identity matrix.
    backend_kws : mapping, optional
        Extra options. Recognized keys:

        - ``matrix_lifetime`` : ``'retain'`` (default) caches matrices on first
          use until return; ``'recompute'`` rebuilds each transition component
          per application and the Hamiltonian per nonzero Lanczos seed.
        - ``nkryl`` : maximum intermediate-state Lanczos dimension
          (default ``200``).

    Returns
    -------
    xas : 2d ndarray
        Spectrum with shape ``(len(ominc), len(pol_type))``.
    """
    kws = validate_options('xas', backend_kws)
    _petsc_module()
    from .lanczos import lanczos_tridiagonal
    from ..poles import get_spectra_from_poles
    from .._solvers_helpers import _expand_broadening
    from ..photon_transition import (
        dipole_polvec_xas, quadrupole_polvec, unit_wavevector,
    )

    nkryl = int(kws.pop('nkryl', OPTIONS['xas']['nkryl'].default))
    matrix_lifetime = kws.pop('matrix_lifetime', OPTIONS['xas']['matrix_lifetime'].default)

    eval_i = np.asarray(eval_i, dtype=float)
    ominc = np.asarray(ominc, dtype=float)
    evec_i = list(evec_i)
    if len(eval_i) != len(evec_i):
        raise ValueError("len(eval_i) must equal len(evec_i)")

    ntrans = len(trans_op)
    if ntrans not in (3, 5):
        raise ValueError(
            "len(trans_op) must be 3 for dipole or 5 for quadrupole transitions"
        )

    if pol_type is None:
        pol_type = [('isotropic', 0)]
    if scatter_axis is None:
        scatter_axis = np.eye(3)
    else:
        scatter_axis = np.asarray(scatter_axis, dtype=float)
    if scatter_axis.shape != (3, 3):
        raise ValueError("scatter_axis must have shape (3, 3)")

    n_om = len(ominc)
    gamma_core = _expand_broadening(gamma_c, n_om, 'gamma_c')
    kvec = unit_wavevector(thin, phi, scatter_axis, direction='in')

    energy_ref = min(eval_i, default=0.0)
    omega_ref = ominc[0] if n_om else 0.0
    eval_i = eval_i - energy_ref
    ominc = ominc - omega_ref
    centered = None
    matrices = [None] * ntrans

    xas = np.zeros((n_om, len(pol_type)), dtype=float)
    try:
        for it, (pt, alpha) in enumerate(pol_type):
            kind = pt.strip().lower()
            if kind == 'isotropic':
                # Average spectra from individual Cartesian or spherical components.
                coefficient_vectors = np.eye(ntrans, dtype=complex)
            elif kind in ('linear', 'left', 'right'):
                pol = dipole_polvec_xas(thin, phi, alpha, scatter_axis, pt)
                polvec = pol if ntrans == 3 else quadrupole_polvec(pol, kvec)
                coefficient_vectors = [polvec]
            else:
                raise ValueError("Unknown XAS polarization type: {}".format(pt))

            for coefficients in coefficient_vectors:
                pole_dict = {'npoles': [], 'eigval': [], 'norm': [],
                             'alpha': [], 'beta': []}
                for energy, vector in zip(eval_i, evec_i):
                    seed = None
                    try:
                        for index, coefficient in enumerate(coefficients):
                            if coefficient == 0:
                                continue
                            matrix = None
                            term = None
                            try:
                                if matrix_lifetime == 'retain':
                                    if matrices[index] is None:
                                        matrices[index] = trans_op[index]()
                                    matrix = matrices[index]
                                else:
                                    matrix = trans_op[index]()
                                term = matrix.createVecLeft()
                                matrix.mult(vector, term)
                                if seed is None:
                                    term.scale(coefficient)
                                    seed, term = term, None
                                else:
                                    seed.axpy(coefficient, term)
                            finally:
                                if term is not None:
                                    term.destroy()
                                if matrix_lifetime == 'recompute' and matrix is not None:
                                    matrix.destroy()

                        alpha_i, beta_i, norm_i = np.array([0.0]), np.array([]), 0.0
                        if seed is not None and seed.norm() != 0:
                            if centered is None:
                                centered = hmat_n()
                                centered.shift(-energy_ref)
                                centered.shift(-omega_ref)
                            try:
                                alpha_i, beta_i, norm_i = lanczos_tridiagonal(
                                    centered, seed, nkryl=nkryl
                                )
                            finally:
                                if matrix_lifetime == 'recompute':
                                    centered.destroy()
                                    centered = None
                        pole_dict['npoles'].append(len(alpha_i))
                        pole_dict['eigval'].append(float(energy))
                        pole_dict['norm'].append(norm_i)
                        pole_dict['alpha'].append(alpha_i)
                        pole_dict['beta'].append(beta_i)
                    finally:
                        if seed is not None:
                            seed.destroy()
                xas[:, it] += get_spectra_from_poles(
                    pole_dict, ominc, gamma_core, temperature
                ) / len(coefficient_vectors)

        return xas
    finally:
        if centered is not None:
            centered.destroy()
        for matrix in matrices:
            if matrix is not None:
                matrix.destroy()


def _rixs_method(method, backend_kws):
    """Select a PETSc RIXS implementation and translate the legacy KSP selector."""
    from collections.abc import Mapping

    if backend_kws is not None and not isinstance(backend_kws, Mapping):
        raise TypeError("backend_kws must be a mapping or None")
    kws = dict(backend_kws or {})
    if 'ksp_type' in kws:
        legacy = kws.pop('ksp_type')
        if not isinstance(legacy, str):
            raise TypeError("ksp_type must be a string")
        if legacy == 'shifted_pminres':
            legacy = 'pminres'
        if method is not None and legacy != method:
            raise ValueError("Conflicting method and ksp_type. Pass only method.")
        warnings.warn("Pass method to rixs instead of backend_kws['ksp_type'].",
                      DeprecationWarning, stacklevel=3)
        method = legacy
    if method == 'msbicg':
        from .msbicg_rixs import rixs_msbicg_petsc
        return rixs_msbicg_petsc, kws
    if method is not None:
        kws['ksp_type'] = 'shifted_pminres' if method == 'pminres' else method
    return rixs_petsc, kws


def _prepare_rixs_inputs(eval_i, evec_i, trans_op, ominc, eloss, *,
                         gamma_c, gamma_f, thin, thout, phi, pol_type, scatter_axis):
    """Prepare the energy grids, states and polarization groups for both PETSc solvers."""
    from .._solvers_helpers import _expand_broadening, _group_rixs_incoming

    eval_i = np.asarray(eval_i, dtype=float)
    ominc = np.asarray(ominc, dtype=float)
    eloss = np.asarray(eloss, dtype=float)
    evec_i = list(evec_i)
    if len(eval_i) != len(evec_i):
        raise ValueError("len(eval_i) must equal len(evec_i)")

    ntrans = len(trans_op)
    if ntrans not in (3, 5):
        raise ValueError(
            "len(trans_op) must be 3 for dipole or 5 for quadrupole transitions"
        )

    if pol_type is None:
        pol_type = [('linear', 0, 'linear', 0)]
    if scatter_axis is None:
        scatter_axis = np.eye(3)
    else:
        scatter_axis = np.asarray(scatter_axis, dtype=float)
    if scatter_axis.shape != (3, 3):
        raise ValueError("scatter_axis must have shape (3, 3)")

    n_om = len(ominc)
    neloss = len(eloss)
    gamma_core = _expand_broadening(gamma_c, n_om, 'gamma_c')
    gamma_final = _expand_broadening(gamma_f, neloss, 'gamma_f')

    polarizations = [
        _rixs_polarization_vectors(
            ntrans, thin, thout, phi,
            incoming_kind, alpha, outgoing_kind, beta, scatter_axis,
        )
        for incoming_kind, alpha, outgoing_kind, beta in pol_type
    ]
    incoming_groups = _group_rixs_incoming(polarizations)

    energy_ref = min(eval_i, default=0.0)
    omega_ref = ominc[0] if n_om else 0.0
    relative_evals = eval_i - energy_ref
    return SimpleNamespace(
        eval_i=eval_i, evec_i=evec_i, ominc=ominc, eloss=eloss,
        gamma_core=gamma_core, gamma_final=gamma_final,
        energy_ref=energy_ref, omega_ref=omega_ref, relative_evals=relative_evals,
        incoming_groups=incoming_groups, npol=len(polarizations),
    )


def rixs_petsc(eval_i, evec_i, hmat_i, hmat_n, trans_op, ominc, eloss, *,
               gamma_c=0.1, gamma_f=0.01, thin=1.0, thout=1.0, phi=0.0,
               pol_type=None, temperature=1.0, scatter_axis=None,
               skip_gs=False, return_poles=False, backend_kws=None):
    """Calculate RIXS with the PETSc Krylov correction-vector solver.

    For every incident energy, distinct incoming polarization, and retained
    initial state, the intermediate correction vector solves the shifted linear
    system ``(omega + E_i + i*gamma_c - H_n) x = D_k |i>`` with a PETSc KSP
    (shifted PMINRES by default), and a Lanczos tridiagonalization of
    ``hmat_i`` seeded by
    ``D_k'^dagger x`` produces the pole representation consumed by
    :func:`edrixs.poles.get_spectra_from_poles`.

    Outgoing channels with identical incoming coefficients share the correction
    vector, but retain separate final-state Lanczos calculations and poles.

    The lowest initial energy and first incident energy center internal
    matrices near resonance. Public energy references are preserved.
    Factory-created matrices are shifted in place and destroyed before returning.

    Parameters
    ----------
    eval_i : 1d array
        Energies of the retained initial states.
    evec_i : sequence of petsc4py.PETSc.Vec
        Retained initial-state eigenvectors (e.g. from :func:`ed_petsc`).
        ``evec_i[k]`` corresponds to ``eval_i[k]``.
    hmat_i, hmat_n : callable
        Factories returning fresh initial/final and intermediate PETSc matrices.
    trans_op : sequence of callables
        Factories returning fresh transition matrices mapping the initial Hilbert space to the
        intermediate Hilbert space. The sequence length must be 3 (dipole)
        or 5 (quadrupole).
    ominc, eloss : 1d arrays
        Incident-energy and energy-loss grids.
    gamma_c, gamma_f : float or 1d array, optional
        Core-hole and final-state broadenings.
    thin, thout, phi : float, optional
        Scattering angles in radians.
    pol_type : sequence of tuple, optional
        Incoming and outgoing polarization specifications.
    temperature : float, optional
        Temperature in kelvin used for Boltzmann weights.
    scatter_axis : (3, 3) array, optional
        Scattering coordinate axes.
    skip_gs : bool, optional
        If true, project the retained initial-state subspace out of the
        final-state seed vector (removes the elastic line).
    return_poles : bool, optional
        Return the nested pole dictionaries together with the spectrum.
    backend_kws : mapping, optional
        Extra options. Recognized keys:

        - ``matrix_lifetime`` : ``'retain'`` (default) builds required matrices
          on first use and keeps them until return. ``'recompute'`` builds,
          uses, and destroys one operator at a time, rebuilding between phases.
          Each complete solve or Lanczos run keeps its matrix throughout.
        - ``nkryl`` : maximum final-state Lanczos dimension (default ``200``).
        - ``linsys_tol`` : KSP absolute tolerance ``atol`` (default ``1e-8``).
          For standard KSP types the relative tolerance remains at PETSc's
          default; shifted PMINRES defaults to ``rtol=0``. PETSc options
          can override these tolerances.
        - ``linsys_maxiter`` : maximum KSP iterations (default ``1000``).
        - ``ksp_type`` : KSP method (default ``'shifted_pminres'``), using
          the reusable Python shifted solver.
          This selects PCNONE and ``rtol=0`` by default.
        - ``pminres_library`` : optional native shifted-PMINRES library path.
          Only valid with ``ksp_type='shifted_pminres'``.

        KSP ``setFromOptions()`` is called after applying these settings.
        Corresponding PETSc options-database entries override ``backend_kws``.

    Returns
    -------
    rixs : 3d ndarray
        Spectrum with shape ``(len(ominc), len(eloss), len(pol_type))``.
    poles : list, optional
        Returned only when ``return_poles`` is true.
    """
    kws = validate_options('rixs', backend_kws)
    PETSc = _petsc_module()
    from .lanczos import lanczos_tridiagonal
    from ..poles import get_spectra_from_poles

    nkryl = int(kws.pop('nkryl', OPTIONS['rixs']['nkryl'].default))
    linsys_tol = float(
        kws.pop('linsys_tol', OPTIONS['rixs']['linsys_tol'].default)
    )
    linsys_maxiter = int(
        kws.pop('linsys_maxiter', OPTIONS['rixs']['linsys_maxiter'].default)
    )
    ksp_type = kws.pop('ksp_type', OPTIONS['rixs']['ksp_type'].default)
    pminres_library = kws.pop('pminres_library', None)
    if pminres_library is not None and ksp_type != 'shifted_pminres':
        raise ValueError('pminres_library requires ksp_type=shifted_pminres')

    data = _prepare_rixs_inputs(
        eval_i, evec_i, trans_op, ominc, eloss, gamma_c=gamma_c, gamma_f=gamma_f,
        thin=thin, thout=thout, phi=phi, pol_type=pol_type, scatter_axis=scatter_axis,
    )
    matrix_lifetime = kws.pop('matrix_lifetime', OPTIONS['rixs']['matrix_lifetime'].default)
    matrices = [None] * len(trans_op)
    centered_i = None
    shifted = None
    ksp = None
    solution = None
    rhs = None
    previous_z = 0.0
    try:
        rixs = np.zeros((len(data.ominc), len(data.eloss), data.npol), dtype=float)
        poles = []
        for iom, omega in enumerate(data.ominc):
            poles_per_om = [
                {'npoles': [], 'eigval': [], 'norm': [], 'alpha': [], 'beta': []}
                for _ in range(data.npol)
            ]
            for ig, energy in enumerate(data.relative_evals):
                if not data.incoming_groups:
                    continue
                z = (omega - data.omega_ref) + energy + 1j * data.gamma_core[iom]

                for polvec_i, channels in data.incoming_groups:
                    # Absorption: assemble only components with nonzero coefficients.
                    rhs = None
                    for index, coefficient in enumerate(polvec_i):
                        if coefficient == 0:
                            continue
                        if matrix_lifetime == 'retain':
                            if matrices[index] is None:
                                matrices[index] = trans_op[index]()
                            matrix = matrices[index]
                        if matrix_lifetime == 'recompute':
                            matrix = trans_op[index]()
                        term = matrix.createVecLeft()
                        matrix.mult(data.evec_i[ig], term)
                        term.scale(coefficient)
                        if matrix_lifetime == 'recompute':
                            matrix.destroy()
                        if rhs is None:
                            rhs = term
                        else:
                            rhs.axpy(1.0, term)
                            term.destroy()

                    # Keep the correction vector for all matching outgoing channels.
                    sol = None
                    if rhs is not None and rhs.norm() != 0:
                        if shifted is None:
                            shifted = hmat_n()
                            shifted.shift(-data.energy_ref)
                            shifted.shift(-data.omega_ref)
                            shifted.scale(-1.0)
                            previous_z = 0.0
                            ksp = PETSc.KSP().create(shifted.getComm())
                            _configure_rixs_ksp(
                                ksp, ksp_type, linsys_tol, linsys_maxiter, pminres_library,
                            )
                        shifted.shift(z - previous_z)
                        previous_z = z
                        ksp.setOperators(shifted)
                        if solution is None:
                            solution = shifted.createVecRight()
                        sol = solution
                        sol.zeroEntries()
                        ksp.solve(rhs, sol)
                        reason = ksp.getConvergedReason()
                        if reason < 0:
                            rtol, atol, _, max_it = ksp.getTolerances()
                            warnings.warn(
                                "PETSc KSP linear solve did not converge for "
                                "omega={}, ig={} (reason={}, iterations={}, "
                                "residual norm={:.3e}, atol={:.3e}, rtol={:.3e}, "
                                "max_it={}). Consider increasing linsys_maxiter "
                                "or relaxing linsys_tol.".format(
                                    omega, ig, reason, ksp.getIterationNumber(),
                                    ksp.getResidualNorm(), atol, rtol, max_it,
                                ),
                                RuntimeWarning,
                                stacklevel=2,
                            )
                        if matrix_lifetime == 'recompute':
                            ksp.destroy()
                            ksp = None
                            shifted.destroy()
                            shifted = None
                    if rhs is not None:
                        rhs.destroy()
                        rhs = None

                    for ip, polvec_f in channels:
                        alpha_i, beta_i, norm_i = np.array([0.0]), np.array([]), 0.0
                        if sol is not None:
                            seed = data.evec_i[ig].duplicate()
                            seed.set(0)
                            # Emission: apply and release each component separately.
                            for index, coefficient in enumerate(np.conj(polvec_f)):
                                if coefficient == 0:
                                    continue
                                if matrix_lifetime == 'retain':
                                    if matrices[index] is None:
                                        matrices[index] = trans_op[index]()
                                    matrix = matrices[index]
                                if matrix_lifetime == 'recompute':
                                    matrix = trans_op[index]()
                                term = matrix.createVecRight()
                                matrix.multHermitian(sol, term)
                                seed.axpy(coefficient, term)
                                term.destroy()
                                if matrix_lifetime == 'recompute':
                                    matrix.destroy()
                            try:
                                if skip_gs:
                                    for gs_vec in data.evec_i:
                                        # PETSc dot conjugates its second argument.
                                        seed.axpy(-seed.dot(gs_vec), gs_vec)
                                if seed.norm() != 0:
                                    if centered_i is None:
                                        centered_i = hmat_i()
                                        centered_i.shift(-data.energy_ref)
                                    alpha_i, beta_i, norm_i = lanczos_tridiagonal(
                                        centered_i, seed, nkryl=nkryl
                                    )
                                    if matrix_lifetime == 'recompute':
                                        centered_i.destroy()
                                        centered_i = None
                            finally:
                                seed.destroy()

                        pole_dict = poles_per_om[ip]
                        pole_dict['npoles'].append(len(alpha_i))
                        pole_dict['eigval'].append(energy)
                        pole_dict['norm'].append(norm_i)
                        pole_dict['alpha'].append(alpha_i)
                        pole_dict['beta'].append(beta_i)

            for ip, pole_dict in enumerate(poles_per_om):
                if data.evec_i:
                    rixs[iom, :, ip] = get_spectra_from_poles(
                        pole_dict, data.eloss, data.gamma_final, temperature
                    )
                if return_poles:
                    pole_dict['eigval'] = list(data.eval_i)
                    pole_dict['alpha'] = [
                        alpha + data.energy_ref if norm != 0 else alpha
                        for alpha, norm in zip(pole_dict['alpha'], pole_dict['norm'])
                    ]
            if return_poles:
                poles.append(poles_per_om)

        return (rixs, poles) if return_poles else rixs
    finally:
        if ksp is not None:
            ksp.destroy()
        if solution is not None:
            solution.destroy()
        if rhs is not None:
            rhs.destroy()
        if shifted is not None:
            shifted.destroy()
        if centered_i is not None:
            centered_i.destroy()
        for matrix in matrices:
            if matrix is not None:
                matrix.destroy()


# -----------------------------------------------------------------------------
# Many-body operator construction
# -----------------------------------------------------------------------------


def build_op_petsc(emat, umat, lb, rb=None, *, use_numba=True, backend_kws=None):
    """Build a distributed PETSc many-body operator.

    Assemble ``H = sum_ij emat_ij f_i^dagger f_j
    + sum_lkji umat_lkji f_l^dagger f_k^dagger f_j f_i`` in the Fock basis
    ``lb`` (rows) and ``rb`` (columns). For a square operator omit ``rb``;
    ``lb`` is then used on both sides. For a rectangular transition operator
    ``rb`` is the column (right) basis and ``lb`` is the row (left) basis.

    Parameters
    ----------
    emat : 2d complex array or None
        One-body coefficients. ``None`` skips the one-body term.
    umat : 4d complex array or None
        Two-body Coulomb tensor. ``None`` skips the two-body term.
    lb : FockBasis
        Left (row) many-body basis.
    rb : FockBasis, optional
        Right (column) many-body basis. Defaults to ``lb``.
    use_numba : bool, optional
        JIT-compile matrix-entry construction. The default is True and requires
        Numba. Pass False to use Python construction without Numba.
    backend_kws : mapping, optional
        Extra options. Recognized keys:

        - ``comm`` : PETSc communicator (default ``PETSc.COMM_WORLD``).
        - ``tol_e`` : threshold for retaining ``emat`` entries.
        - ``tol_u`` : threshold for retaining ``umat`` entries.
        - ``assembly_method`` : ``'row'`` (default) inserts bounded chunks by
          row. ``'coo'`` uses two passes through the entry kernel and bulk COO
          insertion, requiring full local coordinate and value buffers. Both
          options produce AIJ (CSR) matrices before optional type conversion.
        - ``nnz_guess_per_row`` : nonzeros per row to reserve, separately for
          local and remote column blocks under MPI. Larger hints use more
          memory but can avoid reallocations during row assembly. Ignored by COO.
        - ``mat_type`` : optional PETSc matrix type to convert to after
          assembly, e.g. ``'aijcusparse'``.
        - ``assembly_chunk_cols`` : number of owned basis columns generated
          per kernel call (default ``4096``). COO collects the resulting entries
          into full local buffers before insertion.

    Returns
    -------
    petsc4py.PETSc.Mat
        The assembled many-body operator.
    """
    kws = validate_options('build_op', backend_kws)
    PETSc = _petsc_module()
    from .hash_basis_methods import build_op_petsc_matrix

    comm = kws.pop('comm', PETSc.COMM_WORLD)
    tol_e = kws.pop('tol_e', OPTIONS['build_op']['tol_e'].default)
    tol_u = kws.pop('tol_u', OPTIONS['build_op']['tol_u'].default)
    nnz_guess_per_row = kws.pop(
        'nnz_guess_per_row', OPTIONS['build_op']['nnz_guess_per_row'].default
    )
    mat_type = kws.pop('mat_type', OPTIONS['build_op']['mat_type'].default)
    assembly_chunk_cols = kws.pop(
        'assembly_chunk_cols', OPTIONS['build_op']['assembly_chunk_cols'].default
    )
    assembly_method = kws.pop(
        'assembly_method', OPTIONS['build_op']['assembly_method'].default
    )

    return build_op_petsc_matrix(
        emat, umat, lb, rb,
        comm=comm,
        tol_e=tol_e,
        tol_u=tol_u,
        nnz_guess_per_row=nnz_guess_per_row,
        mat_type=mat_type,
        assembly_chunk_cols=assembly_chunk_cols,
        assembly_method=assembly_method,
        use_numba=use_numba,
    )


# -----------------------------------------------------------------------------
# Solver helpers
# -----------------------------------------------------------------------------


def _petsc_module():
    """
    Import petsc4py lazily and return its PETSc module.
    """
    try:
        from petsc4py import PETSc
    except ImportError as exc:
        raise ImportError(
            "The PETSc backend requires petsc4py and a working PETSc installation"
        ) from exc
    return PETSc


def _slepc_module():
    """
    Import slepc4py lazily and return its SLEPc module.
    """
    try:
        from slepc4py import SLEPc
    except ImportError as exc:
        raise ImportError(
            "The PETSc backend eigensolver requires slepc4py and a working "
            "SLEPc installation"
        ) from exc
    return SLEPc


def _configure_rixs_ksp(ksp, ksp_type, atol, maxiter, pminres_library=None):
    """Configure a newly created RIXS KSP, then apply PETSc option overrides.

    Shifted PMINRES uses a Python context with no preconditioner and an
    absolute residual tolerance. Other solver types retain PETSc defaults
    for the preconditioner and relative tolerance. The caller owns the KSP
    and must destroy it, including if configuration fails.
    """
    if ksp_type == 'shifted_pminres':
        from .petsc_shifted_pminres import ShiftedPMINRES
        ksp.setType('python')
        ksp.setPythonContext(ShiftedPMINRES(pminres_library))
        ksp.getPC().setType('none')
        ksp.setTolerances(rtol=0)
    else:
        ksp.setType(ksp_type)
    ksp.setTolerances(atol=atol, max_it=maxiter)
    ksp.setFromOptions()


def _rixs_polarization_vectors(
        ntrans, thin, thout, phi, incoming_kind, alpha,
        outgoing_kind, beta, scatter_axis):
    """
    Return incoming and outgoing polarization vectors in transition-operator space.
    """
    from ..photon_transition import (
        dipole_polvec_rixs, quadrupole_polvec, unit_wavevector,
    )

    incoming, outgoing = dipole_polvec_rixs(
        thin, thout, phi, alpha, beta, scatter_axis,
        (incoming_kind, outgoing_kind),
    )

    incoming_vector = np.zeros(ntrans, dtype=complex)
    outgoing_vector = np.zeros(ntrans, dtype=complex)
    if ntrans == 3:
        incoming_vector[:] = incoming
        outgoing_vector[:] = outgoing
    elif ntrans == 5:
        incoming_wavevector = unit_wavevector(
            thin, phi, scatter_axis, direction='in'
        )
        outgoing_wavevector = unit_wavevector(
            thout, phi, scatter_axis, direction='out'
        )
        incoming_vector[:] = quadrupole_polvec(incoming, incoming_wavevector)
        outgoing_vector[:] = quadrupole_polvec(outgoing, outgoing_wavevector)
    else:
        raise ValueError("ntrans must be 3 or 5")
    return incoming_vector, outgoing_vector


def _apply_trans_combination(operators, coefficients, vector, *, out=None, work=None):
    """Apply a transition combination, optionally using caller-owned buffers.

    Compute ``sum_k coefficients[k] * operators[k] @ vector``. ``out`` and
    ``work`` must be distinct intermediate-space vectors and must not alias
    ``vector``. Supplied buffers are overwritten but never destroyed. Without
    ``out``, return a new vector owned by the caller; without ``work``, allocate
    and release one temporary vector for this application.
    """
    result = operators[0].createVecLeft() if out is None else out
    temporary = operators[0].createVecLeft() if work is None else work
    try:
        result.set(0)
        for coefficient, operator in zip(coefficients, operators):
            if coefficient != 0:
                operator.mult(vector, temporary)
                result.axpy(coefficient, temporary)
        return result
    except Exception:
        if out is None:
            result.destroy()
        raise
    finally:
        if work is None:
            temporary.destroy()


def _xas_pole_dict(hmat_n, seeds, eval_i, nkryl, lanczos_tridiagonal):
    """
    Build an EDRIXS-compatible XAS pole dictionary from seed vectors.

    ``seeds[k]`` is the transition-operator-applied initial state associated
    with energy ``eval_i[k]`` and living in the intermediate Hilbert space.
    """
    pole_dict = {'npoles': [], 'eigval': [], 'norm': [],
                 'alpha': [], 'beta': []}
    for energy, seed in zip(eval_i, seeds):
        if seed.norm() == 0:
            alpha_i = np.array([0.0], dtype=float)
            beta_i = np.array([], dtype=float)
            norm_i = 0.0
        else:
            alpha_i, beta_i, norm_i = lanczos_tridiagonal(
                hmat_n, seed, nkryl=nkryl
            )
        pole_dict['npoles'].append(len(alpha_i))
        pole_dict['eigval'].append(float(energy))
        pole_dict['norm'].append(norm_i)
        pole_dict['alpha'].append(alpha_i)
        pole_dict['beta'].append(beta_i)
    return pole_dict
