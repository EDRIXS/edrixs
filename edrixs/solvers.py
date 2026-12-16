"""Backend-neutral solver interface and deprecated legacy workflows.

Physical model construction lives in :mod:`edrixs.models`. Numerical operator
construction and spectral solvers are implemented in ``*_backend.py`` modules.
"""

from __future__ import annotations

from functools import partial
import warnings

import numpy as np
import scipy

from .iostream import write_tensor
from .angular_momentum import (
    get_sx, get_sy, get_sz, get_lx, get_ly, get_lz,
    rmat_to_euler, get_wigner_dmat,
)
from .photon_transition import (
    get_trans_oper, quadrupole_polvec, dipole_polvec_xas,
    dipole_polvec_rixs, unit_wavevector,
)
from .coulomb_utensor import get_umat_slater
from .manybody_operator import _two_fermion, _four_fermion
from .fock_basis import (
    FockBasis, build_fock_basis, get_fock_bin_by_N
)
from .basis_transform import tmat_r2c, cb_op
from .utils import info_atomic_shell, slater_integrals_name, boltz_dist
from .rixs_utils import scattering_mat
from .soc import atom_hsoc
from .petsc_backend import petsc_backend
from .scipy_backend import scipy_backend
from .dense_backend import dense_backend

__all__ = [
    # Backend-neutral staged interface.
    'build_op', 'get_ops', 'ed', 'expectation', 'xas', 'rixs',

    # Legacy dense-Python interface.
    'ed_1v1c_py', 'xas_1v1c_py', 'rixs_1v1c_py',


]


# -----------------------------------------------------------------------------
# Backend-neutral staged interface
# -----------------------------------------------------------------------------


def build_op(emat, umat, lb, rb=None, *, backend='scipy',
             basis_method='combinadic', use_numba=True, backend_kws=None):
    """
    Prepare a labeled callable that builds a many-body operator.

    Parameters
    ----------
    emat : array-like or None
        Coefficients of the one-body part. Pass ``None`` when the operator has
        no one-body contribution.
    umat : array-like, sparse matrix, or None
        Coefficients of the two-body part. Pass ``None`` when the operator has
        no two-body contribution.
    lb : FockBasisSpec, FockBasis, FockBinByN or FockBasisDirectSum
        Basis metadata or realized basis for the output (left) many-body space.
    rb : FockBasisSpec, FockBasis, FockBinByN, FockBasisDirectSum or None, optional
        Basis metadata or realized basis for the input (right) many-body space.
        When omitted, ``lb`` is
        used for both sides.
    backend : str, optional
        Backend name. The default is ``'scipy'``.
    basis_method : {'combinadic', 'explicit'}, optional
        Representation used when ``lb``/``rb`` are compact basis specifications.
        The default is the implicit combinadic representation.
    use_numba : bool, optional
        JIT-compile matrix-entry construction. The default is True and requires
        Numba. Pass False to use Python construction without Numba.
    backend_kws : mapping, optional
        Backend-specific construction options. Accepted names, defaults, and
        constraints are in the EDRIXS backend keyword reference:
        https://edrixs.github.io/edrixs/dev/user/backend.html#backend-options

    Returns
    -------
    functools.partial
        Zero-argument matrix factory with a ``backend`` attribute. Each call
        builds a fresh matrix. Coefficient arrays are retained by reference;
        later edits affect subsequent builds. Matrix construction and its
        backend-specific validation run when the factory is called.
    """
    match backend:
        case 'scipy':
            build_op_backend = scipy_backend.build_op_scipy
        case 'dense':
            build_op_backend = dense_backend.build_op_dense
        case 'petsc':
            build_op_backend = petsc_backend.build_op_petsc
        case _:
            raise ValueError(
                "Unknown backend {!r}; expected 'scipy', 'dense', or 'petsc'".format(backend)
            )

    lb = build_fock_basis(lb, method=basis_method)
    if rb is not None:
        rb = build_fock_basis(rb, method=basis_method)
        if use_numba:
            input_basis = 'explicit' if isinstance(rb, FockBasis) else 'combinadic'
            output_basis = 'explicit' if isinstance(lb, FockBasis) else 'combinadic'
            if input_basis != output_basis:
                raise TypeError(
                    "With use_numba=True, the input and output bases must use the same "
                    f"representation. The input basis is {input_basis} and the output "
                    f"basis is {output_basis}. Pass basis_method='explicit' when using "
                    "a FockBasisSpec with an explicit basis, or pass use_numba=False "
                    "to use this combination."
                )

    factory = partial(
        build_op_backend,
        emat,
        umat,
        lb,
        rb,
        use_numba=use_numba,
        backend_kws=backend_kws,
    )
    factory.backend = backend
    return factory


def get_ops(
    emat_i, umat_i, basis_i, emat_n, umat_n, basis_n, trans_mat, *,
    backend='scipy', basis_method='combinadic', use_numba=True,
    backend_kws=None,
):
    """
    Build initial/intermediate Hamiltonians and transition operators.

    Parameters
    ----------
    emat_i, umat_i, basis_i, emat_n, umat_n, basis_n, trans_mat
        Backend-neutral problem definition returned by :mod:`edrixs.models`
        model functions. Both sectors use the full orbital space, with a
        filled initial core. Transitions act directly between these bases.
        Either sector can use a basis returned by
        :func:`~edrixs.fock_basis.restrict_fock_basis`.
    backend : {'scipy', 'dense', 'petsc'}, optional
        Backend used for the returned operators. The default is ``'scipy'``.
    basis_method : {'combinadic', 'explicit'}, optional
        Basis representation constructed from the model metadata. The default
        is ``'combinadic'``.
    use_numba : bool, optional
        JIT-compile matrix-entry construction. The default is True and requires
        Numba. Pass False to use Python construction without Numba.
    backend_kws : mapping, optional
        Backend-specific operator-construction options. Accepted names,
        defaults, and constraints are in the EDRIXS backend keyword reference:
        https://edrixs.github.io/edrixs/dev/user/backend.html#backend-options

    Returns
    -------
    hmat_i, hmat_n, trans_ops
        Initial/final Hamiltonian, intermediate Hamiltonian, and transition
        labeled factories for the selected numerical backend.
        Call a factory to obtain its matrix.
    """
    basis_i = build_fock_basis(basis_i, method=basis_method)
    basis_n = build_fock_basis(basis_n, method=basis_method)

    hmat_i = build_op(
        emat_i, umat_i, basis_i, backend=backend,
        use_numba=use_numba, backend_kws=backend_kws,
    )
    hmat_n = build_op(
        emat_n, umat_n, basis_n, backend=backend,
        use_numba=use_numba, backend_kws=backend_kws,
    )

    trans_mat = np.asarray(trans_mat)
    if trans_mat.ndim != 3:
        raise ValueError("trans_mat must be a three-dimensional array")

    trans_ops = [
        build_op(
            component,
            None,
            basis_n,
            basis_i,
            backend=backend,
            use_numba=use_numba, backend_kws=backend_kws,
        )
        for component in trans_mat
    ]
    return hmat_i, hmat_n, trans_ops


def ed(hmat_i, num_evals=1, *, shift=0.0, backend_kws=None):
    """
    Compute low-energy initial states through a numerical backend.

    Read ``hmat_i.backend`` and pass the factory to that backend.

    Parameters
    ----------
    hmat_i : labeled operator factory
        Initial/final Hamiltonian.
    num_evals : int, optional
        Number of lowest eigenpairs to return.
    shift : float, optional
        Real energy offset, normally the final output of a model
        constructor. Dense, SciPy, and PETSc ED diagonalize ``hmat_i - shift * I``
        and add the offset back to the returned eigenvalues. The supplied
        Hamiltonian is not modified. Default zero.
    backend_kws : mapping, optional
        Backend-specific eigensolver options. Accepted names, defaults, and
        constraints are in the EDRIXS backend keyword reference:
        https://edrixs.github.io/edrixs/dev/user/backend.html#backend-options

    Returns
    -------
    eigenvalues, eigenvectors
        Lowest retained eigenpairs, with eigenvalues on the original energy
        reference even when a nonzero ``shift`` is supplied.
    """
    ed_backend = {
        'scipy': scipy_backend.ed_scipy,
        'dense': dense_backend.ed_dense,
        'petsc': petsc_backend.ed_petsc,
    }[hmat_i.backend]

    return ed_backend(
        hmat_i,
        num_evals=num_evals,
        shift=shift,
        backend_kws=backend_kws,
    )


def expectation(op, evecs):
    """
    Compute the expectation value of an operator in each of a set of states.

    .. math::

        \\langle O \\rangle_k = \\langle v_k | O | v_k \\rangle

    The operator is applied to the states directly, so the full
    :math:`v^{\\dagger} O v` matrix is never formed and sparse and distributed
    operators are never converted to dense arrays.

    Parameters
    ----------
    op : factory or matrix
        The operator, either as a factory returned by :func:`build_op` or as a
        concrete matrix: a NumPy array, a SciPy sparse matrix or array, a SciPy
        ``LinearOperator``, or a ``petsc4py.PETSc.Mat``. A factory is called
        once, and a PETSc matrix it builds is destroyed before returning.
        The operator is assumed to be Hermitian.
    evecs : ndarray or list of petsc4py.PETSc.Vec
        The states, as returned by :func:`ed`: an ``(N, k)`` array whose
        columns are states, a 1-D array holding a single state, or a list of
        PETSc vectors for a PETSc operator.

    Returns
    -------
    values : 1d float ndarray
        The real part of :math:`\\langle v_k | O | v_k \\rangle` for each state,
        in the order the states were given. The states are not normalized
        here; eigenvectors from :func:`ed` already are.
    """
    is_factory = callable(op) and hasattr(op, 'backend')
    matrix = op() if is_factory else op
    try:
        if hasattr(matrix, 'createVecLeft'):  # petsc4py.PETSc.Mat
            if hasattr(evecs, 'getSize'):  # a single PETSc.Vec
                evecs = [evecs]
            values = np.empty(len(evecs))
            work = matrix.createVecLeft()
            try:
                for k, psi in enumerate(evecs):
                    matrix.mult(psi, work)
                    values[k] = work.dot(psi).real  # dot gives psi^H (O psi)
            finally:
                work.destroy()
            return values

        vectors = np.asarray(evecs)
        if vectors.ndim == 1:
            vectors = vectors[:, np.newaxis]
        return np.real(np.sum(vectors.conj() * (matrix @ vectors), axis=0))
    finally:
        if is_factory and hasattr(matrix, 'destroy'):
            matrix.destroy()


def xas(eval_i, evec_i, hmat_n, trans_op, ominc, *,
        gamma_c=0.1, thin=1.0, phi=0.0, pol_type=None,
        temperature=1.0, scatter_axis=None,
        backend_kws=None):
    """
    Calculate X-ray absorption spectra through a numerical backend.

    Backend-neutral physical arguments are passed directly. Numerical
    controls belong in ``backend_kws``.
    The backend is read from ``hmat_n.backend``. The backend controls matrix
    construction and lifetime.

    Parameters
    ----------
    eval_i : array-like of float, shape (nstate,)
        Energies of the retained initial states, normally returned by
        :func:`~edrixs.solvers.ed`.
    evec_i : backend-owned eigenvector representation
        Retained initial-state eigenvectors returned by
        :func:`~edrixs.solvers.ed`.  For the ``'dense'`` and ``'scipy'``
        backends this is a two-dimensional array whose column ``i`` belongs to
        ``eval_i[i]``.
    hmat_n : labeled operator factory
        Intermediate-state Hamiltonian, normally returned by
        :func:`~edrixs.solvers.get_ops`.
    trans_op : sequence of labeled operator factories
        Transition operators from the initial to the intermediate Hilbert
        space.  There must be three components for a dipole transition or five
        for a quadrupole transition.
    ominc : array-like of float, shape (n_ominc,)
        Incident photon-energy grid.
    gamma_c : float or array-like of float, optional
        Core-hole lifetime broadening.  An array must have the same shape as
        ``ominc``.  Default is ``0.1``.
    thin, phi : float, optional
        Incident and azimuthal angles in radians.  Defaults are ``1.0`` and
        ``0.0``, respectively.
    pol_type : sequence of tuple or None, optional
        Polarization channels.  Each entry is ``(kind, alpha)``, where
        ``kind`` is ``'linear'``, ``'left'``, ``'right'``, or ``'isotropic'``
        and ``alpha`` is the linear-polarization angle in radians.  The angle
        is ignored for circular and isotropic polarization.  The default is
        ``[('isotropic', 0.0)]``.
    temperature : float, optional
        Temperature in kelvin used for the Boltzmann weights of the retained
        initial states.  Default is ``1.0``.
    scatter_axis : array-like of float, shape (3, 3), or None, optional
        Cartesian axes defining the scattering frame.  The identity matrix is
        used by default.
    backend_kws : mapping or None, optional
        Backend-specific solver settings. Accepted names, defaults, and
        constraints are in the EDRIXS backend keyword reference:
        https://edrixs.github.io/edrixs/dev/user/backend.html#backend-options

    Returns
    -------
    numpy.ndarray
        XAS intensity with shape ``(len(ominc), len(pol_type))``.  When
        ``pol_type`` is ``None``, the second dimension has length one.

    See Also
    --------
    edrixs.solvers.ed
        Compute the retained initial-state eigenpairs.
    edrixs.solvers.rixs
        Calculate a resonant inelastic X-ray scattering spectrum.

    Examples
    --------
    After constructing the operators and retained eigenstates, calculate an
    isotropic spectrum on an incident-energy grid:

    >>> import numpy as np
    >>> import edrixs
    >>> ominc = np.linspace(-5.0, 5.0, 201)
    >>> spectrum = edrixs.xas(  # doctest: +SKIP
    ...     eval_i, evec_i, hmat_n, trans_ops, ominc,
    ...     pol_type=[('isotropic', 0.0)]
    ... )
    """
    xas_backend = {
        'scipy': scipy_backend.xas_scipy,
        'dense': dense_backend.xas_dense,
        'petsc': petsc_backend.xas_petsc,
    }[hmat_n.backend]

    return xas_backend(
        eval_i, evec_i, hmat_n, trans_op, ominc,
        gamma_c=gamma_c,
        thin=thin,
        phi=phi,
        pol_type=pol_type,
        temperature=temperature,
        scatter_axis=scatter_axis,
        backend_kws=backend_kws,
    )


def rixs(eval_i, evec_i, hmat_i, hmat_n, trans_op, ominc, eloss, *,
         gamma_c=0.1, gamma_f=0.01, thin=1.0, thout=1.0, phi=0.0,
         pol_type=None, temperature=1.0, scatter_axis=None,
         skip_gs=False, return_poles=False, method=None, backend_kws=None):
    """
    Calculate resonant inelastic X-ray scattering spectra through a backend.

    Backend-neutral physical arguments are passed directly. Numerical
    controls belong in
    ``backend_kws``. The backend is read from ``hmat_i.backend`` and controls
    matrix construction and lifetime.

    If ``skip_gs`` is true, transitions into the retained initial-state
    subspace are omitted from the final-state spectrum, matching the legacy
    ``skip_gs`` behavior.

    Parameters
    ----------
    eval_i : array-like of float, shape (nstate,)
        Energies of the retained initial states, normally returned by
        :func:`~edrixs.solvers.ed`.
    evec_i : backend-owned eigenvector representation
        Retained initial-state eigenvectors returned by
        :func:`~edrixs.solvers.ed`.  For the ``'dense'`` and ``'scipy'``
        backends this is a two-dimensional array whose column ``i`` belongs to
        ``eval_i[i]``.
    hmat_i : labeled operator factory
        Initial- and final-state Hamiltonian.
    hmat_n : labeled operator factory
        Intermediate-state Hamiltonian.  Both Hamiltonians are normally
        returned by :func:`~edrixs.solvers.get_ops`.
    trans_op : sequence of labeled operator factories
        Transition operators from the initial/final Hilbert space to the
        intermediate Hilbert space.  There must be three components for a
        dipole transition or five for a quadrupole transition.
    ominc : array-like of float, shape (n_ominc,)
        Incident photon-energy grid.
    eloss : array-like of float, shape (n_eloss,)
        Energy-loss grid.
    gamma_c : float or array-like of float, optional
        Core-hole lifetime broadening.  An array must have the same shape as
        ``ominc``.  Default is ``0.1``.
    gamma_f : float or array-like of float, optional
        Final-state broadening.  An array must have the same shape as
        ``eloss``.  Default is ``0.01``.
    thin, thout, phi : float, optional
        Incident, scattered, and azimuthal angles in radians.  Defaults are
        ``1.0``, ``1.0``, and ``0.0``, respectively.
    pol_type : sequence of tuple or None, optional
        Polarization channels.  Each entry is
        ``(in_kind, alpha, out_kind, beta)``, where each kind is ``'linear'``,
        ``'left'``, or ``'right'`` and ``alpha`` and ``beta`` are the linear
        polarization angles in radians.  The angles are ignored for circular
        polarization.  Isotropic RIXS polarization is not supported.  The
        default is ``[('linear', 0.0, 'linear', 0.0)]``.
    temperature : float, optional
        Temperature in kelvin used for the Boltzmann weights of the retained
        initial states.  Default is ``1.0``.
    scatter_axis : array-like of float, shape (3, 3), or None, optional
        Cartesian axes defining the scattering frame.  The identity matrix is
        used by default.
    skip_gs : bool, optional
        If True, project the retained initial-state subspace out of the final
        states. Default is False.
    return_poles : bool, optional
        If True, also return the continued-fraction pole data.  Default is
        False.
    method : str or None, optional
        PETSc intermediate solver: pminres (default), msbicg, or a PETSc KSP
        type such as gmres. linsys_tol is an absolute residual tolerance.
    backend_kws : mapping or None, optional
        Backend-specific solver settings. Accepted names, defaults, and
        constraints are in the EDRIXS backend keyword reference:
        https://edrixs.github.io/edrixs/dev/user/backend.html#backend-options

    Returns
    -------
    spectrum : numpy.ndarray
        RIXS intensity with shape
        ``(len(ominc), len(eloss), len(pol_type))``.  When ``pol_type`` is
        ``None``, the third dimension has length one.
    poles : list of list of dict, optional
        Continued-fraction poles indexed first by incident energy and then by
        polarization.  Returned together with ``spectrum`` only when
        ``return_poles`` is True.

    See Also
    --------
    edrixs.solvers.ed
        Compute the retained initial-state eigenpairs.
    edrixs.solvers.xas
        Calculate an X-ray absorption spectrum.

    Examples
    --------
    After constructing the operators and retained eigenstates, calculate a
    linear-polarization RIXS spectrum:

    >>> import numpy as np
    >>> import edrixs
    >>> ominc = np.linspace(-1.0, 1.0, 11)
    >>> eloss = np.linspace(0.0, 5.0, 501)
    >>> spectrum = edrixs.rixs(  # doctest: +SKIP
    ...     eval_i, evec_i, hmat_i, hmat_n, trans_ops, ominc, eloss,
    ...     pol_type=[('linear', 0.0, 'linear', 0.0)]
    ... )
    """
    if method is not None and getattr(hmat_i, 'backend', None) != 'petsc':
        raise ValueError("method requires operators built with backend='petsc'")
    rixs_backend = {
        'scipy': scipy_backend.rixs_scipy,
        'dense': dense_backend.rixs_dense,
        'petsc': petsc_backend.rixs_petsc,
    }[hmat_i.backend]

    if hmat_i.backend == 'petsc':
        if any(getattr(op, 'backend', 'petsc') != 'petsc' for op in (hmat_n, *trans_op)):
            raise ValueError("PETSc RIXS requires consistent backend='petsc' operators")
        rixs_backend, backend_kws = petsc_backend._rixs_method(method, backend_kws)
    return rixs_backend(
        eval_i, evec_i, hmat_i, hmat_n, trans_op, ominc, eloss,
        gamma_c=gamma_c,
        gamma_f=gamma_f,
        thin=thin,
        thout=thout,
        phi=phi,
        pol_type=pol_type,
        temperature=temperature,
        scatter_axis=scatter_axis,
        skip_gs=skip_gs,
        return_poles=return_poles,
        backend_kws=backend_kws,
    )


def _warn_legacy(name, replacement):
    """Emit the standard warning for a deprecated legacy solver workflow."""
    warnings.warn(
        "{} is deprecated; use {} instead.".format(name, replacement),
        DeprecationWarning,
        stacklevel=3,
    )


# -----------------------------------------------------------------------------
# Legacy dense-Python workflows
# -----------------------------------------------------------------------------


def ed_1v1c_py(shell_name, *, shell_level=None, v_soc=None, c_soc=0,
               v_noccu=1, slater=None, ext_B=None, on_which='spin',
               v_cfmat=None, v_othermat=None, loc_axis=None, verbose=0):
    """
    Perform ED for the case of two atomic shells, one valence plus one Core
    shell with pure Python solver.
    For example, for Ni-:math:`L_3` edge RIXS, they are 3d valence and 2p core shells.

    It will use scipy.linalg.eigh to exactly diagonalize both the initial and intermediate
    Hamiltonians to get all the eigenvalues and eigenvectors, and the transition operators
    will be built in the many-body eigenvector basis.

    This solver is only suitable for small size of Hamiltonian, typically the dimension
    of both initial and intermediate Hamiltonian are smaller than 10,000.

    Parameters
    ----------
    shell_name: tuple of two strings
        Names of valence and core shells. The 1st (2nd) string in the tuple is for the
        valence (core) shell.

        - The 1st string can only be 's', 'p', 't2g', 'd', 'f',

        - The 2nd string can be 's', 'p', 'p12', 'p32', 'd', 'd32', 'd52',
          'f', 'f52', 'f72'.

        For example: shell_name=('d', 'p32') indicates a :math:`L_3` edge transition from
        core :math:`p_{3/2}` shell to valence :math:`d` shell.
    shell_level: tuple of two float numbers
        Energy level of valence (1st element) and core (2nd element) shells.

        They will be set to zero if not provided.
    v_soc: tuple of two float numbers
        Spin-orbit coupling strength of valence electrons, for the initial (1st element)
        and intermediate (2nd element) Hamiltonians.

        They will be set to zero if not provided.
    c_soc: a float number
        Spin-orbit coupling strength of core electrons.
    v_noccu: int number
        Number of electrons in valence shell.
    slater: tuple of two lists
        Slater integrals for initial (1st list) and intermediate (2nd list) Hamiltonians.
        The order of the elements in each list should be like this:

        [FX_vv, FX_vc, GX_vc, FX_cc],

        where X are integers with ascending order, it can be X=0, 2, 4, 6 or X=1, 3, 5.
        One can ignore all the continuous zeros at the end of the list.

        For example, if the full list is: [F0_dd, F2_dd, F4_dd, 0, F2_dp, 0, 0, 0, 0], one can
        just provide [F0_dd, F2_dd, F4_dd, 0, F2_dp]

        All the Slater integrals will be set to zero if slater=None.
    ext_B: tuple of three float numbers
        Vector of external magnetic field with respect to global :math:`xyz`-axis.

        They will be set to zero if not provided.
    on_which: string
        Apply Zeeman exchange field on which sector. Options are 'spin', 'orbital' or 'both'.
    v_cfmat: 2d complex array
        Crystal field splitting Hamiltonian of valence electrons. The dimension and the orbital
        order should be consistent with the type of valence shell.

        They will be zeros if not provided.
    v_othermat: 2d complex array
        Other possible Hamiltonian of valence electrons. The dimension and the orbital order
        should be consistent with the type of valence shell.

        They will be zeros if not provided.
    loc_axis: 3*3 float array
        The local axis with respect to which local orbitals are defined.

        - x: local_axis[:,0],

        - y: local_axis[:,1],

        - z: local_axis[:,2].

        It will be an identity matrix if not provided.
    verbose: int
        Level of writing data to files. The eigenvalues (``eval_i.dat`` and
        ``eval_n.dat``) will be written if verbose > 0.

    Returns
    -------
    eval_i:  1d float array
        The eigenvalues of initial Hamiltonian.
    eval_n: 1d float array
        The eigenvalues of intermediate Hamiltonian.
    trans_op: 3d complex array
        The matrices of transition operators in the eigenvector basis.
        Their components are defined with respect to the global :math:`xyz`-axis.
    """
    _warn_legacy(
        'ed_1v1c_py',
        'edrixs.models.model_1v1c + edrixs.solvers.get_ops/ed',
    )
    print("edrixs >>> Running ED ...")
    v_name_options = ['s', 'p', 't2g', 'd', 'f']
    c_name_options = ['s', 'p', 'p12', 'p32', 't2g', 'd', 'd32', 'd52', 'f', 'f52', 'f72']
    v_name = shell_name[0].strip()
    c_name = shell_name[1].strip()
    if v_name not in v_name_options:
        raise Exception("NOT supported type of valence shell: ", v_name)
    if c_name not in c_name_options:
        raise Exception("NOT supported type of core shell: ", c_name)

    info_shell = info_atomic_shell()

    # Quantum numbers of angular momentum
    v_orbl = info_shell[v_name][0]

    # number of orbitals including spin degree of freedom
    v_norb = info_shell[v_name][1]
    c_norb = info_shell[c_name][1]

    # total number of orbitals
    ntot = v_norb + c_norb

    emat_i = np.zeros((ntot, ntot), dtype=complex)
    emat_n = np.zeros((ntot, ntot), dtype=complex)

    # Coulomb interaction
    # Get the names of all the required slater integrals
    slater_name = slater_integrals_name((v_name, c_name), ('v', 'c'))
    nslat = len(slater_name)

    slater_i = np.zeros(nslat, dtype=float)
    slater_n = np.zeros(nslat, dtype=float)

    if slater is not None:
        if nslat > len(slater[0]):
            slater_i[0:len(slater[0])] = slater[0]
        else:
            slater_i[:] = slater[0][0:nslat]
        if nslat > len(slater[1]):
            slater_n[0:len(slater[1])] = slater[1]
        else:
            slater_n[:] = slater[1][0:nslat]

    # print summary of slater integrals
    print()
    print("    Summary of Slater integrals:")
    print("    ------------------------------")
    print("    Terms,   Initial Hamiltonian,  Intermediate Hamiltonian")
    for i in range(nslat):
        print("    ", slater_name[i], ":  {:20.10f}{:20.10f}".format(slater_i[i], slater_n[i]))
    print()

    case = v_name + c_name
    umat_i = get_umat_slater(case, *slater_i)
    umat_n = get_umat_slater(case, *slater_n)

    # SOC
    if v_soc is not None:
        emat_i[0:v_norb, 0:v_norb] += atom_hsoc(v_name, v_soc[0])
        emat_n[0:v_norb, 0:v_norb] += atom_hsoc(v_name, v_soc[1])

    # when the core-shell is any of p12, p32, d32, d52, f52, f72,
    # do not need to add SOC for core shell
    if c_name in ['p', 'd', 'f']:
        emat_n[v_norb:ntot, v_norb:ntot] += atom_hsoc(c_name, c_soc)

    # crystal field
    if v_cfmat is not None:
        emat_i[0:v_norb, 0:v_norb] += np.array(v_cfmat)
        emat_n[0:v_norb, 0:v_norb] += np.array(v_cfmat)

    # other hopping matrix
    if v_othermat is not None:
        emat_i[0:v_norb, 0:v_norb] += np.array(v_othermat)
        emat_n[0:v_norb, 0:v_norb] += np.array(v_othermat)

    # energy of shells
    if shell_level is not None:
        emat_i[0:v_norb, 0:v_norb] += np.eye(v_norb) * shell_level[0]
        emat_i[v_norb:ntot, v_norb:ntot] += np.eye(c_norb) * shell_level[1]
        emat_n[0:v_norb, 0:v_norb] += np.eye(v_norb) * shell_level[0]
        emat_n[v_norb:ntot, v_norb:ntot] += np.eye(c_norb) * shell_level[1]

    # external magnetic field
    if v_name == 't2g':
        lx, ly, lz = get_lx(1, True), get_ly(1, True), get_lz(1, True)
        sx, sy, sz = get_sx(1), get_sy(1), get_sz(1)
        lx, ly, lz = -lx, -ly, -lz
    else:
        lx, ly, lz = get_lx(v_orbl, True), get_ly(v_orbl, True), get_lz(v_orbl, True)
        sx, sy, sz = get_sx(v_orbl), get_sy(v_orbl), get_sz(v_orbl)

    if ext_B is not None:
        if on_which.strip() == 'spin':
            zeeman = ext_B[0] * (2 * sx) + ext_B[1] * (2 * sy) + ext_B[2] * (2 * sz)
        elif on_which.strip() == 'orbital':
            zeeman = ext_B[0] * lx + ext_B[1] * ly + ext_B[2] * lz
        elif on_which.strip() == 'both':
            zeeman = ext_B[0] * (lx + 2 * sx) + ext_B[1] * (ly + 2 * sy) + ext_B[2] * (lz + 2 * sz)
        else:
            raise Exception("Unknown value of on_which", on_which)
        emat_i[0:v_norb, 0:v_norb] += zeeman
        emat_n[0:v_norb, 0:v_norb] += zeeman

    basis_i = get_fock_bin_by_N(v_norb, v_noccu, c_norb, c_norb)
    basis_n = get_fock_bin_by_N(v_norb, v_noccu+1, c_norb, c_norb - 1)
    ncfg_i, ncfg_n = len(basis_i), len(basis_n)
    print("edrixs >>> Dimension of the initial Hamiltonian: ", ncfg_i)
    print("edrixs >>> Dimension of the intermediate Hamiltonian: ", ncfg_n)

    # Build many-body Hamiltonian in Fock basis
    print("edrixs >>> Building Many-body Hamiltonians ...")
    hmat_i = np.zeros((ncfg_i, ncfg_i), dtype=complex)
    hmat_n = np.zeros((ncfg_n, ncfg_n), dtype=complex)
    hmat_i[:, :] += _two_fermion(emat_i, basis_i, basis_i)
    hmat_i[:, :] += _four_fermion(umat_i, basis_i)
    hmat_n[:, :] += _two_fermion(emat_n, basis_n, basis_n)
    hmat_n[:, :] += _four_fermion(umat_n, basis_n)
    print("edrixs >>> Done !")

    # Do exact-diagonalization to get eigenvalues and eigenvectors
    print("edrixs >>> Exact Diagonalization of Hamiltonians ...")
    eval_i, evec_i = scipy.linalg.eigh(hmat_i)
    eval_n, evec_n = scipy.linalg.eigh(hmat_n)
    print("edrixs >>> Done !")

    if verbose > 0:
        write_tensor(eval_i, 'eval_i.dat')
        write_tensor(eval_n, 'eval_n.dat')

    # Build dipolar transition operators in local-xyz axis
    if loc_axis is not None:
        local_axis = np.array(loc_axis)
    else:
        local_axis = np.eye(3)
    tmp = get_trans_oper(case)
    npol, n, m = tmp.shape
    tmp_g = np.zeros((npol, n, m), dtype=complex)
    # Transform the transition operators to global-xyz axis
    # dipolar transition
    if npol == 3:
        for i in range(3):
            for j in range(3):
                tmp_g[i] += local_axis[i, j] * tmp[j]

    # quadrupolar transition
    elif npol == 5:
        alpha, beta, gamma = rmat_to_euler(local_axis)
        wignerD = get_wigner_dmat(4, alpha, beta, gamma)
        rotmat = np.dot(np.dot(tmat_r2c('d'), wignerD), np.conj(np.transpose(tmat_r2c('d'))))
        for i in range(5):
            for j in range(5):
                tmp_g[i] += rotmat[i, j] * tmp[j]
    else:
        raise Exception("Have NOT implemented this case: ", npol)

    tmp2 = np.zeros((npol, ntot, ntot), dtype=complex)
    trans_op = np.zeros((npol, ncfg_n, ncfg_i), dtype=complex)
    for i in range(npol):
        tmp2[i, 0:v_norb, v_norb:ntot] = tmp_g[i]
        trans_op[i] = _two_fermion(tmp2[i], basis_n, basis_i)
        trans_op[i] = cb_op(trans_op[i], evec_n, evec_i)

    print("edrixs >>> ED Done !")

    return eval_i, eval_n, trans_op


def xas_1v1c_py(eval_i, eval_n, trans_op, ominc, *, gamma_c=0.1, thin=1.0, phi=0,
                pol_type=None, gs_list=None, temperature=1.0, scatter_axis=None):

    """
    Calculate XAS for the case of one valence shell plus one core shell with Python solver.

    This solver is only suitable for small size of Hamiltonian, typically the dimension
    of both initial and intermediate Hamiltonian are smaller than 10,000.

    Parameters
    ----------
    eval_i: 1d float array
        The eigenvalues of the initial Hamiltonian.
    eval_n: 1d float array
        The eigenvalues of the intermediate Hamiltonian.
    trans_op: 3d complex array
        The transition operators in the eigenstates basis.
    ominc: 1d float array
        Incident energy of photon.
    gamma_c: a float number or a 1d float array with the same shape as ominc.
        The core-hole life-time broadening factor. It can be a constant value
        or incident energy dependent.
    thin: float number
        The incident angle of photon (in radian).
    phi: float number
        Azimuthal angle (in radian), defined with respect to the
        :math:`x`-axis of the scattering axis: scatter_axis[:,0].
    pol_type: list of tuples
        Type of polarization, options can be:

        - ('linear', alpha), linear polarization, where alpha is the angle between the
          polarization vector and the scattering plane in radians.

        - ('left', 0), left circular polarization.

        - ('right', 0), right circular polarization.

        - ('isotropic', 0). isotropic polarization.

        It will set pol_type=[('isotropic', 0)] if not provided.
    gs_list: 1d list of ints
        The indices of initial states which will be used in XAS calculations.

        It will set gs_list=[0] if not provided.
    temperature: float number
        Temperature (in K) for boltzmann distribution.
    scatter_axis: 3*3 float array
        The local axis defining the scattering plane. The scattering plane is defined in
        the local :math:`zx`-plane.

        local :math:`x`-axis: scatter_axis[:,0]

        local :math:`y`-axis: scatter_axis[:,1]

        local :math:`z`-axis: scatter_axis[:,2]

        It will be set to an identity matrix if not provided.

    Returns
    -------
    xas: 2d float array
        The calculated XAS spectra. The 1st dimension is for the incident energy, and the
        2nd dimension is for different polarizations.
    """
    _warn_legacy(
        'xas_1v1c_py',
        'edrixs.models.model_1v1c + edrixs.solvers.get_ops/ed/xas',
    )

    print("edrixs >>> Running XAS ...")
    n_om = len(ominc)
    npol, ncfg_n = trans_op.shape[0], trans_op.shape[1]
    if pol_type is None:
        pol_type = [('isotropic', 0)]
    if gs_list is None:
        gs_list = [0]
    if scatter_axis is None:
        scatter_axis = np.eye(3)
    else:
        scatter_axis = np.array(scatter_axis)

    xas = np.zeros((n_om, len(pol_type)), dtype=float)
    gamma_core = np.zeros(n_om, dtype=float)
    prob = boltz_dist([eval_i[i] for i in gs_list], temperature)
    if np.isscalar(gamma_c):
        gamma_core[:] = np.ones(n_om) * gamma_c
    else:
        gamma_core[:] = gamma_c

    kvec = unit_wavevector(thin, phi, scatter_axis, 'in')
    for i, om in enumerate(ominc):
        for it, (pt, alpha) in enumerate(pol_type):
            if pt.strip() not in ['left', 'right', 'linear', 'isotropic']:
                raise Exception("Unknown polarization type: ", pt)
            polvec = np.zeros(npol, dtype=complex)
            if pt.strip() == 'left' or pt.strip() == 'right' or pt.strip() == 'linear':
                pol = dipole_polvec_xas(thin, phi, alpha, scatter_axis, pt)
                if npol == 3:  # dipolar transition
                    polvec[:] = pol
                if npol == 5:  # quadrupolar transition
                    polvec[:] = quadrupole_polvec(pol, kvec)

            # loop over all the initial states
            for j, igs in enumerate(gs_list):
                if pt.strip() == 'isotropic':
                    for k in range(npol):
                        xas[i, it] += (
                            prob[j] * np.sum(np.abs(trans_op[k, :, igs])**2 * gamma_core[i] /
                                             np.pi / ((om - (eval_n[:] - eval_i[igs]))**2 +
                                             gamma_core[i]**2))
                        ) / npol
                else:
                    F_mag = np.zeros(ncfg_n, dtype=complex)
                    for k in range(npol):
                        F_mag += trans_op[k, :, igs] * polvec[k]
                    xas[i, it] += (
                        prob[j] * np.sum(np.abs(F_mag)**2 * gamma_core[i] / np.pi /
                                         ((om - (eval_n[:] - eval_i[igs]))**2 + gamma_core[i]**2))
                    )

    print("edrixs >>> XAS Done !")

    return xas


def rixs_1v1c_py(eval_i, eval_n, trans_op, ominc, eloss, *,
                 gamma_c=0.1, gamma_f=0.01, thin=1.0, thout=1.0, phi=0.0,
                 pol_type=None, gs_list=None, temperature=1.0, scatter_axis=None,
                 skip_gs=False):
    """
    Calculate RIXS for the case of one valence shell plus one core shell with Python solver.

    This solver is only suitable for small size of Hamiltonian, typically the dimension
    of both initial and intermediate Hamiltonian are smaller than 10,000.

    Parameters
    ----------
    eval_i: 1d float array
        The eigenvalues of the initial Hamiltonian.
    eval_n: 1d float array
        The eigenvalues of the intermediate Hamiltonian.
    trans_op: 3d complex array
        The transition operators in the eigenstates basis.
    ominc: 1d float array
        Incident energy of photon.
    eloss: 1d float array
        Energy loss.
    gamma_c: a float number or a 1d float array with same shape as ominc.
        The core-hole life-time broadening factor. It can be a constant value
        or incident energy dependent.
    gamma_f: a float number or a 1d float array with same shape as eloss.
        The final states life-time broadening factor. It can be a constant value
        or energy loss dependent.
    thin: float number
        The incident angle of photon (in radian).
    thout: float number
        The scattered angle of photon (in radian).
    phi: float number
        Azimuthal angle (in radian), defined with respect to the
        :math:`x`-axis of scattering axis: scatter_axis[:,0].
    pol_type: list of 4-elements-tuples
        Type of polarizations. It has the following form:

        (str1, alpha, str2, beta)

        where, str1 (str2) can be 'linear', 'left', or 'right' and alpha (beta) is
        the angle (in radians) between the linear polarization vector and the scattering plane.

        ``'isotropic'`` is not supported for RIXS; passing it emits a
        :class:`UserWarning` and raises :class:`ValueError`.

        It will set pol_type=[('linear', 0, 'linear', 0)] if not provided.
    gs_list: 1d list of ints
        The indices of initial states which will be used in RIXS calculations.

        It will set gs_list=[0] if not provided.
    temperature: float number
        Temperature (in K) for boltzmann distribution.
    scatter_axis: 3*3 float array
        The local axis defining the scattering plane. The scattering plane is defined in
        the local :math:`zx`-plane.

        - local :math:`x`-axis: scatter_axis[:,0]

        - local :math:`y`-axis: scatter_axis[:,1]

        - local :math:`z`-axis: scatter_axis[:,2]

        It will be an identity matrix if not provided.
    skip_gs: bool
        If True, transitions to the ground state(s) (forming the elastic peak)
        are omitted from the calculation.

    Returns
    -------
    rixs: 3d float array
        The calculated RIXS spectra. The 1st dimension is for the incident energy,
        the 2nd dimension is for the energy loss and the 3rd dimension is for
        different polarizations.
    """
    _warn_legacy(
        'rixs_1v1c_py',
        'edrixs.models.model_1v1c + edrixs.solvers.get_ops/ed/rixs',
    )

    print("edrixs >>> Running RIXS ... ")
    n_ominc = len(ominc)
    n_eloss = len(eloss)
    gamma_core = np.zeros(n_ominc, dtype=float)
    gamma_final = np.zeros(n_eloss, dtype=float)
    if np.isscalar(gamma_c):
        gamma_core[:] = np.ones(n_ominc) * gamma_c
    else:
        gamma_core[:] = gamma_c

    if np.isscalar(gamma_f):
        gamma_final[:] = np.ones(n_eloss) * gamma_f
    else:
        gamma_final[:] = gamma_f

    if pol_type is None:
        pol_type = [('linear', 0, 'linear', 0)]
    if gs_list is None:
        gs_list = [0]
    if scatter_axis is None:
        scatter_axis = np.eye(3)
    else:
        scatter_axis = np.array(scatter_axis)

    prob = boltz_dist([eval_i[i] for i in gs_list], temperature)
    rixs = np.zeros((len(ominc), len(eloss), len(pol_type)), dtype=float)
    npol, n, m = trans_op.shape
    trans_emi = np.zeros((npol, m, n), dtype=np.complex128)
    for i in range(npol):
        trans_emi[i] = np.conj(np.transpose(trans_op[i]))
    polvec_i = np.zeros(npol, dtype=complex)
    polvec_f = np.zeros(npol, dtype=complex)

    # Calculate RIXS
    for i, om in enumerate(ominc):
        F_fi = scattering_mat(eval_i, eval_n, trans_op[:, :, 0:max(gs_list)+1],
                              trans_emi, om, gamma_core[i])

        for j, (it, alpha, jt, beta) in enumerate(pol_type):
            ei, ef = dipole_polvec_rixs(thin, thout, phi, alpha, beta,
                                        scatter_axis, (it, jt))
            # dipolar transition
            if npol == 3:
                polvec_i[:] = ei
                polvec_f[:] = ef
            # quadrupolar transition
            elif npol == 5:
                ki = unit_wavevector(thin, phi, scatter_axis, direction='in')
                kf = unit_wavevector(thout, phi, scatter_axis, direction='out')
                polvec_i[:] = quadrupole_polvec(ei, ki)
                polvec_f[:] = quadrupole_polvec(ef, kf)
            else:
                raise Exception("Have NOT implemented this type of transition operators")
            # scattering magnitude with polarization vectors
            F_mag = np.zeros((len(eval_i), len(gs_list)), dtype=complex)
            for m in range(npol):
                for n in range(npol):
                    F_mag[:, :] += np.conj(polvec_f[m]) * F_fi[m, n] * polvec_i[n]

            fs_list = np.arange(len(eval_i))
            if skip_gs:
                fs_list = np.delete(fs_list, gs_list)
            for m, igs in enumerate(gs_list):
                for n in fs_list:
                    rixs[i, :, j] += (
                        prob[m] * np.abs(F_mag[n, igs])**2 * gamma_final / np.pi /
                        ((eloss - (eval_i[n] - eval_i[igs]))**2 + gamma_final**2)
                    )
    print("edrixs >>> RIXS Done !")

    return rixs
