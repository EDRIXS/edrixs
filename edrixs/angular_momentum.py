__all__ = ['get_ladd', 'get_lminus', 'get_lx', 'get_ly', 'get_lz', 'get_orb_momentum',
           'get_pauli', 'get_sx', 'get_sy', 'get_sz', 'get_spin_momentum', 'euler_to_rmat',
           'rmat_to_euler', 'where_is_angle', 'dmat_spinor', 'zx_to_rmat', 'get_wigner_dmat',
           'cf_cubic_d', 'cf_tetragonal_d', 'cf_square_planar_d', 'cf_trigonal_t2g',
           'cf_tetragonal_t2g', 'cf_tetrahedral_d', 'cf_trigonal_d', 'cf_trigonal_irrep_d',
           'cf_trigonal_prismatic_d', 'cf_cubic_f', 'cf_tetrahedral_f', 'cf_tetragonal_f',
           'cf_trigonal_prismatic_f', 'cf_trigonal_f']

import numpy as np
from .basis_transform import cb_op, tmat_r2c


def get_ladd(ll, ispin=False):
    """
    Get the matrix form of the raising operator :math:`l^+` in the
    complex spherical harmonics basis

    .. math::

        l^+|ll,m> = \\sqrt{(ll-m)(ll+m+1)} |ll,m+1>

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    ladd: 2d complex array
        The matrix form of :math:`l^+`.

        If ispin=True, the dimension will be :math:`2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`(2ll+1) \\times (2ll+1)`.
    """

    norbs = 2 * ll + 1
    ladd = np.zeros((norbs, norbs), dtype=np.complex128)
    cone = np.complex128(1.0 + 0.0j)
    for m in range(-ll, ll):
        ladd[ll + m + 1, ll + m] = np.sqrt((ll - m) * (ll + m + 1.0) * cone)
    if ispin:
        ladd_spin = np.zeros((2 * norbs, 2 * norbs), dtype=np.complex128)
        ladd_spin[0:2 * norbs:2, 0:2 * norbs:2] = ladd
        ladd_spin[1:2 * norbs:2, 1:2 * norbs:2] = ladd
        return ladd_spin
    else:
        return ladd


def get_lminus(ll, ispin=False):
    """
    Get the matrix form of the lowering operator :math:`l^-` in the
    complex spherical harmonics basis

    .. math::

        l^-|ll,m> = \\sqrt{(ll+m)(ll-m+1)} |ll,m-1>

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    lminus: 2d complex array
        The matrix form of :math:`l^-`.

        If ispin=True, the dimension will be :math:`2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`(2ll+1) \\times (2ll+1)`.
    """

    norbs = 2 * ll + 1
    lminus = np.zeros((norbs, norbs), dtype=np.complex128)
    cone = np.complex128(1.0 + 0.0j)
    for m in range(-ll + 1, ll + 1):
        lminus[ll + m - 1, ll + m] = np.sqrt((ll + m) * (ll - m + 1.0) * cone)
    if ispin:
        lminus_spin = np.zeros((2 * norbs, 2 * norbs), dtype=np.complex128)
        lminus_spin[0:2 * norbs:2, 0:2 * norbs:2] = lminus
        lminus_spin[1:2 * norbs:2, 1:2 * norbs:2] = lminus
        return lminus_spin
    else:
        return lminus


def get_lx(ll, ispin=False):
    """
    Get the matrix form of the orbital angular momentum
    operator :math:`l_x` in the complex spherical harmonics basis,

    .. math::

        l_x = \\frac{1}{2} (l^+ + l^-)

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    lx: 2d complex array
        The matrix form of :math:`l_x`.

        If ispin=True, the dimension will be :math:`2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`(2ll+1) \\times (2ll+1)`.
    """

    if ispin:
        return (get_ladd(ll, True) + get_lminus(ll, True)) / 2.0
    else:
        return (get_ladd(ll) + get_lminus(ll)) / 2.0


def get_ly(ll, ispin=False):
    """
    Get the matrix form of the orbital angular momentum
    operator :math:`l_y` in the complex spherical harmonics basis,

    .. math::

        l_y = \\frac{-i}{2} (l^+ - l^-)

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    ly: 2d complex array
        The matrix form of :math:`l_y`.

        If ispin=True, the dimension will be :math:`2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`(2ll+1) \\times (2ll+1)`.
    """

    if ispin:
        return (get_ladd(ll, True) - get_lminus(ll, True)) / 2.0 * -1j
    else:
        return (get_ladd(ll) - get_lminus(ll)) / 2.0 * -1j


def get_lz(ll, ispin=False):
    """
    Get the matrix form of the orbital angular momentum
    operator :math:`l_z` in the complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    lz: 2d complex array
        The matrix form of :math:`l_z`.

        If ispin=True, the dimension will be :math:`2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`(2ll+1) \\times (2ll+1)`.
    """
    norbs = 2 * ll + 1
    lz = np.zeros((norbs, norbs), dtype=np.complex128)
    for m in range(-ll, ll + 1):
        lz[ll + m, ll + m] = m
    if ispin:
        lz_spin = np.zeros((2 * norbs, 2 * norbs), dtype=np.complex128)
        lz_spin[0:2 * norbs:2, 0:2 * norbs:2] = lz
        lz_spin[1:2 * norbs:2, 1:2 * norbs:2] = lz
        return lz_spin
    else:
        return lz


def get_orb_momentum(ll, ispin=False):
    """
    Get the matrix form of the orbital angular momentum
    operator :math:`l_x, l_y, l_z` in the complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.
    ispin: logical
        Whether including spin or not (default: False).

    Returns
    -------
    res: 3d complex array
        The matrix form of

        - res[0]: :math:`l_x`

        - res[1]: :math:`l_y`

        - res[2]: :math:`l_z`

        If ispin=True, the dimension will be :math:`3 \\times 2(2ll+1) \\times 2(2ll+1)`,

        otherwise, it will be :math:`3 \\times (2ll+1) \\times (2ll+1)`.
    """
    norbs = 2 * ll + 1
    if ispin:
        res = np.zeros((3, 2*norbs, 2*norbs), dtype=np.complex128)
    else:
        res = np.zeros((3, norbs, norbs), dtype=np.complex128)
    res[0] = get_lx(ll, ispin)
    res[1] = get_ly(ll, ispin)
    res[2] = get_lz(ll, ispin)

    return res


def get_pauli():
    """
    Get the Pauli matrix

    Returns
    -------
    sigma: 3d complex array, shape=(3, 2, 2)

        - sigma[0] is :math:`\\sigma_x`,

        - sigma[1] is :math:`\\sigma_y`,

        - sigma[2] is :math:`\\sigma_z`,
    """

    sigma = np.zeros((3, 2, 2), dtype=np.complex128)
    sigma[0, 0, 1] = 1.0
    sigma[0, 1, 0] = 1.0
    sigma[1, 0, 1] = -1.0j
    sigma[1, 1, 0] = 1.0j
    sigma[2, 0, 0] = 1.0
    sigma[2, 1, 1] = -1.0

    return sigma


def get_sx(ll):
    """
    Get the matrix form of spin angular momentum operator :math:`s_x` in the
    complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Quantum number of orbital angular momentum.

    Returns
    -------
    sx: 2d complex array.
        Matrix form of :math:`s_x`, the dimension
        is :math:`2(2ll+1) \\times 2(2ll+1)`,

        Orbital order is: \\|-ll,up\\>, \\|-ll,down\\>, ...,
        \\|+ll, up\\>, \\|+ll,down\\>.
    """

    norbs = 2 * (2 * ll + 1)
    sx = np.zeros((norbs, norbs), dtype=np.complex128)
    sigma = get_pauli()
    for i in range(2 * ll + 1):
        sx[2 * i:2 * i + 2, 2 * i:2 * i + 2] = sigma[0, :, :] / 2.0

    return sx


def get_sy(ll):
    """
    Get the matrix form of spin angular momentum operator :math:`s_y` in the
    complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Quantum number of orbital angular momentum.

    Returns
    -------
    sy: 2d complex array.
        Matrix form of :math:`s_y`, the dimension
        is :math:`2(2ll+1) \\times 2(2ll+1)`, spin order is:

        Orbital order is: \\|-ll,up\\>, \\|-ll,down\\>, ...,
        \\|+ll, up\\>, \\|+ll,down\\>
    """

    norbs = 2 * (2 * ll + 1)
    sy = np.zeros((norbs, norbs), dtype=np.complex128)
    sigma = get_pauli()
    for i in range(2 * ll + 1):
        sy[2 * i:2 * i + 2, 2 * i:2 * i + 2] = sigma[1, :, :] / 2.0

    return sy


def get_sz(ll):
    """
    Get the matrix form of spin angular momentum operator :math:`s_z` in the
    complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Quantum number of orbital angular momentum.

    Returns
    -------
    sz: 2d complex array.
        Matrix form of :math:`s_z`, the dimension
        is :math:`2(2ll+1) \\times 2(2ll+1)`.

        Orbital order is: \\|-ll,up\\>, \\|-ll,down\\>, ...,
        \\|+ll, up\\>, \\|+ll,down\\>
    """

    norbs = 2 * (2 * ll + 1)
    sz = np.zeros((norbs, norbs), dtype=np.complex128)
    sigma = get_pauli()
    for i in range(2 * ll + 1):
        sz[2 * i:2 * i + 2, 2 * i:2 * i + 2] = sigma[2, :, :] / 2.0

    return sz


def get_spin_momentum(ll):
    """
    Get the matrix form of the spin angular momentum
    operator :math:`s_x, s_y, s_z` in the complex spherical harmonics basis.

    Parameters
    ----------
    ll: int
        Orbital angular momentum number.

    Returns
    -------
    res: 3d complex array
        The matrix form of

        - res[0]: :math:`s_x`

        - res[1]: :math:`s_y`

        - res[2]: :math:`s_z`

        the dimension is :math:`3 \\times 2(2ll+1) \\times 2(2ll+1)`,

        Orbital order is: \\|-ll,up\\>, \\|-ll,down\\>, ...,
        \\|+ll, up\\>, \\|+ll,down\\>
    """
    norbs = 2 * (2 * ll + 1)
    res = np.zeros((3, norbs, norbs), dtype=np.complex128)
    res[0] = get_sx(ll)
    res[1] = get_sy(ll)
    res[2] = get_sz(ll)

    return res


def euler_to_rmat(alpha, beta, gamma):
    """
    Given Euler angle: :math:`\\alpha, \\beta, \\gamma`,
    generate the :math:`3 \\times 3` rotational matrix :math:`R`.

    Parameters
    ----------
    alpha: float
        Euler angle, in radian, [0, :math:`2\\pi`]
    beta: float
        Euler angle, in radian, [0, :math:`\\pi`]
    gamma: float
        Euler angle, in radian, [0, :math:`2\\pi`]

    Returns
    -------
    rmat: 2d float array
        The :math:`3 \\times 3` rotational matrix.
    """

    rmat = np.zeros((3, 3), dtype=np.float64)
    rmat[0, 0] = np.cos(alpha) * np.cos(beta) * np.cos(gamma) - np.sin(alpha) * np.sin(gamma)
    rmat[0, 1] = -np.sin(gamma) * np.cos(alpha) * np.cos(beta) - np.sin(alpha) * np.cos(gamma)
    rmat[0, 2] = np.cos(alpha) * np.sin(beta)
    rmat[1, 0] = np.sin(alpha) * np.cos(beta) * np.cos(gamma) + np.cos(alpha) * np.sin(gamma)
    rmat[1, 1] = -np.sin(gamma) * np.sin(alpha) * np.cos(beta) + np.cos(alpha) * np.cos(gamma)
    rmat[1, 2] = np.sin(alpha) * np.sin(beta)
    rmat[2, 0] = -np.cos(gamma) * np.sin(beta)
    rmat[2, 1] = np.sin(beta) * np.sin(gamma)
    rmat[2, 2] = np.cos(beta)
    return rmat


def rmat_to_euler(rmat):
    """
    Given the :math:`3 \\times 3` rotational matrix :math:`R`, return the Euler
    angles: :math:`\\alpha, \\beta, \\gamma`.

    Parameters
    ----------
    rmat:  2d float array
        The :math:`3 \\times 3` rotational matrix :math:`R`.

    Returns
    -------
    alpha: float
        Euler angle :math:`\\alpha` in radian, [0, :math:`2\\pi`].
    beta: float
        Euler angle :math:`\\beta` in radian, [0, :math:`\\pi`].
    gamma: float
        Euler angle :math:`\\gamma` in radian, [0, :math:`2\\pi`]

    Notes
    -----
    This is the inverse of :func:`euler_to_rmat`. When :math:`\\beta` is 0 or
    :math:`\\pi` only :math:`\\alpha \\pm \\gamma` is defined, and
    :math:`\\gamma = 0` is returned.

    """

    sin_beta = np.hypot(rmat[2, 0], rmat[2, 1])
    if sin_beta > 1e-12:
        beta = np.arctan2(sin_beta, rmat[2, 2])
        alpha = np.arctan2(rmat[1, 2], rmat[0, 2])
        gamma = np.arctan2(rmat[2, 1], -rmat[2, 0])
    elif rmat[2, 2] > 0:
        # R = Rz(alpha)
        beta, gamma = 0.0, 0.0
        alpha = np.arctan2(rmat[1, 0], rmat[0, 0])
    else:
        # R = Rz(alpha) Ry(pi)
        beta, gamma = np.pi, 0.0
        alpha = np.arctan2(-rmat[1, 0], -rmat[0, 0])
    return np.mod(alpha, 2 * np.pi), beta, np.mod(gamma, 2 * np.pi)


def where_is_angle(sina, cosa):
    """
    Given sine and cosine of an angle :math:`\\alpha`, return the
    angle :math:`\\alpha` range from [0, :math:`2\\pi`].

    Parameters
    ----------
    sina:  float
        :math:`\\sin(\\alpha)`.
    cosa:  float
        :math:`\\cos(\\alpha)`.

    Returns
    -------
    alpha: float
        The angle :math:`\\alpha` in radian [0, :math:`2\\pi`].
    """

    if cosa > 1.0:
        cosa = 1.0
    elif cosa < -1.0:
        cosa = -1.0
    alpha = np.arccos(cosa)
    if sina < 0.0:
        alpha = 2.0 * np.pi - alpha
    return alpha


def dmat_spinor(alpha, beta, gamma):
    """
    Given three Euler angle: :math:`\\alpha, \\beta, \\gamma`,
    return the transformation
    matrix for :math:`\\frac{1}{2}`-spinor.

    Parameters
    ----------
    alpha: float
        Euler angle :math:`\\alpha` in radian [0, :math:`2\\pi`].
    beta: float
        Euler angle :math:`\\beta` in radian [0, :math:`\\pi`].
    gamma: float
        Euler angle :math:`\\gamma` in radian [0, :math:`2\\pi`].

    Returns
    -------
    dmat:  2d complex array
        The :math:`2 \\times 2` transformation matrix.
    """

    dmat = np.zeros((2, 2), dtype=np.complex128)
    dmat[0, 0] = np.exp(-(alpha + gamma) / 2.0 * 1j) * np.cos(beta / 2.0)
    dmat[0, 1] = -np.exp(-(alpha - gamma) / 2.0 * 1j) * np.sin(beta / 2.0)
    dmat[1, 0] = np.exp((alpha - gamma) / 2.0 * 1j) * np.sin(beta / 2.0)
    dmat[1, 1] = np.exp((alpha + gamma) / 2.0 * 1j) * np.cos(beta / 2.0)
    return dmat


def zx_to_rmat(z, x):
    """
    Given :math:`z` vector and :math:`x` vector, calculate :math:`y` vector
    which satisfies the right-hand Cartesian coordinate and normalize them to
    unit if needed, and then return the :math:`3 \\times 3`
    rotational matrix :math:`R`.

    Parameters
    ----------
    z: 1d float array
        The :math:`z` vector.
    x: 1d float array
        The :math:`x` vector.

    Returns
    -------
    rmat: 2d float array
        The :math:`3 \\times 3` rotational matrix :math:`R`.
    """

    z = np.array(z, dtype=np.float64)
    x = np.array(x, dtype=np.float64)
    xx = x / np.sqrt(np.dot(x, x))
    zz = z / np.sqrt(np.dot(z, z))
    yy = np.cross(zz, xx)

    rmat = np.zeros((3, 3), dtype=np.float64)
    rmat[:, 0] = xx
    rmat[:, 1] = yy
    rmat[:, 2] = zz

    return rmat


def get_wigner_dmat(quant_2j, alpha, beta, gamma):
    """
    Given quantum number and Euler angles, return the Wigner-D matrix.

    Parameters
    ----------
    quant_2j: int
        Twice of the quantum number j: 2j, for example, quant_2j=1 means j=1/2,
        quant_2j=2 means j=1
    alpha: float number
        The first Euler angle :math:`\\alpha` in radian [0, :math:`2\\pi`].
    beta: float number
        The second Euler angle :math:`\\beta` in radian [0, :math:`\\pi`].
    gamma: float number
        The third Euler angle :math:`\\gamma` in radian [0, :math:`2\\pi`].

    Returns
    -------
    result: 2d complex array, shape(quant_2j+1, quant_2j+1)
        The Wigner D-matrix.
        For :math:`j=1/2`, the orbital order is: +1/2 (spin up), -1/2 (spin down).
        For :math:`j>1/2`, the orbital order is: :math:`-j, -j+1, ..., +j`

    Examples
    --------
    >>> import edrixs
    spin-1/2 D-matrix
    >>> edrixs.get_wigner_dmat(1, 1, 2, 3)
    array([[-0.224845-0.491295j, -0.454649-0.708073j],
           [ 0.454649-0.708073j, -0.224845+0.491295j]])
    j=1 D-matrix
    >>> edrixs.get_wigner_dmat(2, 1, 2, 3)
    array([[-0.190816-0.220931j,  0.347398+0.541041j, -0.294663-0.643849j],
           [ 0.636536-0.090736j, -0.416147+0.j      , -0.636536-0.090736j],
           [-0.294663+0.643849j, -0.347398+0.541041j, -0.190816+0.220931j]])
    """

    from sympy.physics.quantum.spin import Rotation
    from sympy import N, S
    ndim = quant_2j + 1
    result = np.zeros((ndim, ndim), dtype=complex)
    # For j=1/2, we use different orbital order: first +1/2, then -1/2
    if quant_2j == 1:
        for i, mi in enumerate(range(quant_2j, -quant_2j-1, -2)):
            for j, mj in enumerate(range(quant_2j, -quant_2j-1, -2)):
                rot = Rotation.D(S(quant_2j)/2, S(mi)/2, S(mj)/2, alpha, beta, gamma)
                result[i, j] = N(rot.doit())
    # For j > 1/2, the order is -j, -j+1, ..., +j
    else:
        for i, mi in enumerate(range(-quant_2j, quant_2j+1, 2)):
            for j, mj in enumerate(range(-quant_2j, quant_2j+1, 2)):
                rot = Rotation.D(S(quant_2j)/2, S(mi)/2, S(mj)/2, alpha, beta, gamma)
                result[i, j] = N(rot.doit())

    return result


def cf_cubic_d(ten_dq):
    """
    Given 10Dq, return cubic crystal field matrix for d orbitals
    in the complex harmonics basis.

    Parameters
    ----------
    ten_dq: float scalar
        The splitting between :math:`eg` and :math:`t2g` orbitals.

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
    """

    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = 0.6 * ten_dq  # dz2
    tmp[1, 1] = -0.4 * ten_dq  # dzx
    tmp[2, 2] = -0.4 * ten_dq  # dzy
    tmp[3, 3] = 0.6 * ten_dq  # dx2-y2
    tmp[4, 4] = -0.4 * ten_dq  # dxy
    cf = np.zeros((10, 10), dtype=complex)
    cf[0:10:2, 0:10:2] = tmp
    cf[1:10:2, 1:10:2] = tmp

    cf[:, :] = cb_op(cf, tmat_r2c('d', True))

    return cf


def cf_tetragonal_d(ten_dq, d1, d3):
    """
    Given 10Dq, d1, d3, return tetragonal crystal field matrix for d orbitals
    in the complex harmonics basis.

    Parameters
    ----------
    ten_dq: float scalar
        Parameter used to label cubic crystal splitting.
    d1: float scalar
        Parameter used to label tetragonal splitting.
    d3: float scalar
        Parameter used to label tetragonal splitting.

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
    """

    dt = (3.0 * d3 - 4.0 * d1) / 35
    ds = (d3 + d1) / 7.0
    dq = ten_dq / 10.0

    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = 6 * dq - 2 * ds - 6 * dt  # d3z2-r2
    tmp[1, 1] = -4 * dq - 1 * ds + 4 * dt  # dzx
    tmp[2, 2] = -4 * dq - 1 * ds + 4 * dt  # dzy
    tmp[3, 3] = 6 * dq + 2 * ds - 1 * dt  # dx2-y2
    tmp[4, 4] = -4 * dq + 2 * ds - 1 * dt  # dxy

    cf = np.zeros((10, 10), dtype=complex)
    cf[0:10:2, 0:10:2] = tmp
    cf[1:10:2, 1:10:2] = tmp

    cf[:, :] = cb_op(cf, tmat_r2c('d', True))

    return cf


def cf_trigonal_t2g(delta):
    """
    Given delta, return trigonal crystal field matrix for t2g orbitals
    in the complex harmonics basis.

    Parameters
    ----------
    delta: float scalar
        Parameter used to label trigonal crystal splitting.

    Returns
    -------
    cf: 2d complex array, shape=(6, 6)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
    """

    tmp = np.array([[0, delta, delta],
                    [delta, 0, delta],
                    [delta, delta, 0]])
    cf = np.zeros((6, 6), dtype=complex)
    cf[0:6:2, 0:6:2] += tmp
    cf[1:6:2, 1:6:2] += tmp
    cf[:, :] = cb_op(cf, tmat_r2c('t2g', True))

    return cf


def cf_square_planar_d(ten_dq, ds):
    """
    Given 10Dq, ds, return square planar crystal field matrix for d orbitals
    in the complex harmonics basis. This is the limit of strong tetragonal
    distortion with two axial ligands at infinity. Note that in this case the
    three parameters, ten_dq, ds, and dt, are no longer independent:
    dt = 2/35*ten_dq and the levels depend on only two parameters
    ten_dq and ds.

    Parameters
    ----------
    ten_dq: float scalar
        Parameter associated with eg-t2g splitting.
    ds: float scalar
        Parameter associated with splitting orbitals with
        z-components.

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
    """
    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = 9/35*ten_dq - 2*ds  # d3z2-r2
    tmp[1, 1] = -6/35*ten_dq - ds  # dzx
    tmp[2, 2] = -6/35*ten_dq - ds  # dzy
    tmp[3, 3] = 19/35*ten_dq + 2*ds  # dx2-y2
    tmp[4, 4] = -16/35*ten_dq + 2*ds  # dxy

    cf = np.zeros((10, 10), dtype=complex)
    cf[0:10:2, 0:10:2] = tmp
    cf[1:10:2, 1:10:2] = tmp

    cf[:, :] = cb_op(cf, tmat_r2c('d', True))

    return cf


def cf_tetragonal_t2g(ten_dq, d1, d3):
    """
    Given 10Dq, d1, d3, return tetragonal crystal field matrix for t2g orbitals
    in the complex harmonics basis.

    Parameters
    ----------
    ten_dq: float scalar
        Parameter used to label cubic crystal splitting.
    d1: float scalar
        Parameter used to label tetragonal splitting.
    d3: float scalar
        Parameter used to label tetragonal splitting.

    Returns
    -------
    cf: 2d complex array, shape=(6, 6)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
    """
    dt = (3.0 * d3 - 4.0 * d1) / 35
    ds = (d3 + d1) / 7.0
    dq = ten_dq / 10.0

    tmp = np.zeros((3, 3), dtype=complex)
    tmp[0, 0] = -4 * dq - 1 * ds + 4 * dt  # dxz
    tmp[1, 1] = -4 * dq - 1 * ds + 4 * dt  # dyz
    tmp[2, 2] = -4 * dq + 2 * ds - 1 * dt  # dxy

    cf = np.zeros((6, 6), dtype=complex)
    cf[0:6:2, 0:6:2] += tmp
    cf[1:6:2, 1:6:2] += tmp
    cf[:, :] = cb_op(cf, tmat_r2c('t2g', True))
    return cf


def _real_cf_to_complex(tmp, case):
    """
    Spin-double a real-harmonic crystal-field matrix and transform it to the
    complex-harmonic basis.
    """
    norbs = tmp.shape[0]
    cf = np.zeros((2 * norbs, 2 * norbs), dtype=complex)
    cf[0::2, 0::2] = tmp
    cf[1::2, 1::2] = tmp
    cf[:, :] = cb_op(cf, tmat_r2c(case, True))
    return cf


def cf_tetrahedral_d(ten_dq):
    """
    Given 10Dq, return tetrahedral (:math:`T_d`) crystal field matrix for d
    orbitals in the complex harmonics basis.

    The five d orbitals split into :math:`e` (:math:`d_{3z^2-r^2}`,
    :math:`d_{x^2-y^2}`) at :math:`-0.6 \\cdot 10Dq` and :math:`t_2`
    (:math:`d_{xz}`, :math:`d_{yz}`, :math:`d_{xy}`) at
    :math:`+0.4 \\cdot 10Dq`, so a positive ``ten_dq`` puts :math:`e` below
    :math:`t_2`. This is the same matrix as ``cf_cubic_d(-ten_dq)``.

    Axes: cube-axis setting. The ligands sit at
    :math:`(1,1,1)`, :math:`(1,-1,-1)`, :math:`(-1,1,-1)` and
    :math:`(-1,-1,1)` (up to normalization), so the :math:`S_4` and
    :math:`C_2` axes lie along x, y and z and the :math:`C_3` axes along the
    cube body diagonals.

    Parameters
    ----------
    ten_dq: float scalar
        The splitting between :math:`t_2` and :math:`e` orbitals.

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = -0.6 * ten_dq  # dz2
    tmp[1, 1] = 0.4 * ten_dq  # dzx
    tmp[2, 2] = 0.4 * ten_dq  # dzy
    tmp[3, 3] = -0.6 * ten_dq  # dx2-y2
    tmp[4, 4] = 0.4 * ten_dq  # dxy

    return _real_cf_to_complex(tmp, 'd')


def cf_trigonal_d(ten_dq, d_sigma, d_tau):
    """
    Given 10Dq, Dsigma and Dtau, return trigonal (:math:`C_{3v}` or
    :math:`D_{3d}`) crystal field matrix for d orbitals in the complex
    harmonics basis.

    This is the parametrization of a trigonally distorted octahedron used by
    König & Kremer. A d shell cannot distinguish
    :math:`C_{3v}` from :math:`D_{3d}`, so this function covers both.
    ``cf_trigonal_d(ten_dq, 0, 0)`` is ``cf_cubic_d(ten_dq)`` expressed in the
    trigonal frame described below.

    Axes: z is along the three-fold axis. The xz plane is a mirror plane
    (:math:`\\sigma_v` of :math:`C_{3v}`), and y is a two-fold axis
    (:math:`C_2'` of :math:`D_{3d}`). In the coordinates of the parent
    octahedron, whose ligands lie along the cubic axes,

    * :math:`\\hat{z} = [1, 1, 1]/\\sqrt{3}`,
    * :math:`\\hat{x} = [-1, -1, 2]/\\sqrt{6}`,
    * :math:`\\hat{y} = [1, -1, 0]/\\sqrt{2}`,

    so the upper three ligands sit at polar angle
    :math:`\\arccos(1/\\sqrt{3}) \\approx 54.74^\\circ` and azimuths
    0°, 120° and 240°. Note that this differs from
    :func:`cf_trigonal_t2g`, which keeps the cubic axes and puts the
    three-fold axis along [1, 1, 1].

    In this frame the d orbitals split into :math:`a_1` (:math:`d_{3z^2-r^2}`)
    and two :math:`e` doublets, (:math:`d_{xz}`, :math:`d_{yz}`) and
    (:math:`d_{x^2-y^2}`, :math:`d_{xy}`), which are mixed by the cubic part of
    the field. The trigonal states descending from the cubic :math:`t_{2g}` and
    :math:`e_g` levels are, with the phases used here,

    * :math:`e(t_{2g})`: :math:`\\sqrt{1/3}\\,d_{xz} - \\sqrt{2/3}\\,d_{x^2-y^2}`
      and :math:`\\sqrt{1/3}\\,d_{yz} + \\sqrt{2/3}\\,d_{xy}`
    * :math:`e(e_g)`: :math:`\\sqrt{2/3}\\,d_{xz} + \\sqrt{1/3}\\,d_{x^2-y^2}`
      and :math:`\\sqrt{2/3}\\,d_{yz} - \\sqrt{1/3}\\,d_{xy}`

    In this basis the diagonal energies are

    * :math:`a_1(t_{2g}) = -4Dq - 2D_\\sigma - 6D_\\tau`
    * :math:`e(t_{2g}) = -4Dq + D_\\sigma + \\frac{2}{3}D_\\tau`
    * :math:`e(e_g) = 6Dq + \\frac{7}{3}D_\\tau`

    with the off-diagonal element between corresponding partners
    :math:`\\langle e(t_{2g})|H|e(e_g)\\rangle =
    -\\frac{\\sqrt{2}}{3}(3D_\\sigma - 5D_\\tau)`.

    Parameters
    ----------
    ten_dq: float scalar
        Parameter associated with the cubic :math:`e_g`-:math:`t_{2g}`
        splitting.
    d_sigma: float scalar
        Trigonal parameter :math:`D_\\sigma` (rank-2 term).
    d_tau: float scalar
        Trigonal parameter :math:`D_\\tau` (rank-4 axial term).

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.

    See Also
    --------
    cf_trigonal_irrep_d: the same field parametrized by irrep energies.
    """
    dq = ten_dq / 10.0
    off = 10.0 * np.sqrt(2.0) / 3.0 * dq

    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = -4 * dq - 2 * d_sigma - 6 * d_tau  # dz2
    tmp[1, 1] = 8 / 3 * dq - d_sigma + 4 * d_tau  # dzx
    tmp[2, 2] = 8 / 3 * dq - d_sigma + 4 * d_tau  # dzy
    tmp[3, 3] = -2 / 3 * dq + 2 * d_sigma - d_tau  # dx2-y2
    tmp[4, 4] = -2 / 3 * dq + 2 * d_sigma - d_tau  # dxy
    tmp[1, 3] = tmp[3, 1] = off  # dzx-dx2-y2
    tmp[2, 4] = tmp[4, 2] = -off  # dzy-dxy

    return _real_cf_to_complex(tmp, 'd')


def cf_trigonal_irrep_d(e_a1g, e_eg_sigma, e_eg_pi, m_eg):
    """
    Return trigonal (:math:`D_{3d}` or :math:`C_{3v}`) crystal field matrix
    for d orbitals, parametrized by irreducible-representation energies, in
    the complex harmonics basis.

    This is a :math:`D_{3d}` parametrization. It describes the same
    family of matrices as :func:`cf_trigonal_d`, with the same axes.

    Axes: z is along the three-fold axis, y is a two-fold axis
    (:math:`C_2'`) and the xz plane is a mirror plane. See
    :func:`cf_trigonal_d` for the relation to the cubic axes of a parent
    octahedron.

    In this frame the orbitals are grouped as

    * :math:`a_{1g}`: :math:`d_{3z^2-r^2}`
    * :math:`e_g^\\sigma`: (:math:`d_{xz}`, :math:`d_{yz}`)
    * :math:`e_g^\\pi`: (:math:`d_{x^2-y^2}`, :math:`d_{xy}`)

    and the two :math:`e_g` doublets are coupled by ``m_eg``. The returned
    matrix is traceless: the degeneracy-weighted mean
    :math:`(E_{a_{1g}} + 2E_{e_g^\\sigma} + 2E_{e_g^\\pi})/5` is subtracted.

    ``cf_trigonal_d(ten_dq, d_sigma, d_tau)`` is reproduced by
    ``e_a1g = -4Dq - 2Dsigma - 6Dtau``,
    ``e_eg_sigma = 8/3 Dq - Dsigma + 4Dtau``,
    ``e_eg_pi = -2/3 Dq + 2Dsigma - Dtau`` and
    ``m_eg = -10*sqrt(2)/3 Dq``.

    Parameters
    ----------
    e_a1g: float scalar
        Energy of the :math:`a_{1g}` orbital.
    e_eg_sigma: float scalar
        Diagonal energy of the :math:`e_g^\\sigma` doublet.
    e_eg_pi: float scalar
        Diagonal energy of the :math:`e_g^\\pi` doublet.
    m_eg: float scalar
        Off-diagonal element :math:`\\langle e_g^\\sigma|H|e_g^\\pi\\rangle`,
        with the sign convention
        :math:`\\langle d_{yz}|H|d_{xy}\\rangle = m_{eg}` and
        :math:`\\langle d_{xz}|H|d_{x^2-y^2}\\rangle = -m_{eg}`.

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    eav = (e_a1g + 2 * e_eg_sigma + 2 * e_eg_pi) / 5.0

    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = e_a1g - eav  # dz2
    tmp[1, 1] = e_eg_sigma - eav  # dzx
    tmp[2, 2] = e_eg_sigma - eav  # dzy
    tmp[3, 3] = e_eg_pi - eav  # dx2-y2
    tmp[4, 4] = e_eg_pi - eav  # dxy
    tmp[1, 3] = tmp[3, 1] = -m_eg  # dzx-dx2-y2
    tmp[2, 4] = tmp[4, 2] = m_eg  # dzy-dxy

    return _real_cf_to_complex(tmp, 'd')


def cf_trigonal_prismatic_d(d_mu, d_nu):
    """
    Given Dmu and Dnu, return trigonal prismatic (:math:`D_{3h}`) crystal
    field matrix for d orbitals in the complex harmonics basis.

    The d orbitals split into

    * :math:`a_1'`: :math:`d_{3z^2-r^2}` at :math:`-2D_\\mu - 6D_\\nu`
    * :math:`e''`: (:math:`d_{xz}`, :math:`d_{yz}`) at :math:`-D_\\mu + 4D_\\nu`
    * :math:`e'`: (:math:`d_{x^2-y^2}`, :math:`d_{xy}`) at
      :math:`2D_\\mu - D_\\nu`

    Axes: z is along the three-fold axis, the xy plane is the horizontal mirror
    plane :math:`\\sigma_h`, and x is a two-fold axis (:math:`C_2'`). For a d
    shell the :math:`D_{3h}` field is axial, so the in-plane orientation does
    not change the matrix.

    Parameters
    ----------
    d_mu: float scalar
        Parameter :math:`D_\\mu` (rank-2 term).
    d_nu: float scalar
        Parameter :math:`D_\\nu` (rank-4 term).

    Returns
    -------
    cf: 2d complex array, shape=(10, 10)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    tmp = np.zeros((5, 5), dtype=complex)
    tmp[0, 0] = -2 * d_mu - 6 * d_nu  # dz2
    tmp[1, 1] = -d_mu + 4 * d_nu  # dzx
    tmp[2, 2] = -d_mu + 4 * d_nu  # dzy
    tmp[3, 3] = 2 * d_mu - d_nu  # dx2-y2
    tmp[4, 4] = 2 * d_mu - d_nu  # dxy

    return _real_cf_to_complex(tmp, 'd')


def cf_cubic_f(e_a2u, e_t1u, e_t2u):
    """
    Return octahedral (:math:`O_h`) crystal field matrix for f orbitals,
    parametrized by irreducible-representation energies, in the complex
    harmonics basis.

    Axes: cube-axis setting, with the four-fold axes along x, y and z.

    The f orbitals split into (see :func:`~edrixs.basis_transform.tmat_r2cub_f`)

    * :math:`a_{2u}`: :math:`f_{xyz}`
    * :math:`t_{1u}`: :math:`f_{x^3}`, :math:`f_{y^3}`, :math:`f_{z^3}`
    * :math:`t_{2u}`: :math:`f_{x(y^2-z^2)}`, :math:`f_{y(z^2-x^2)}`,
      :math:`f_{z(x^2-y^2)}`

    The returned matrix is traceless: the degeneracy-weighted mean
    :math:`(E_{a_{2u}} + 3E_{t_{1u}} + 3E_{t_{2u}})/7` is subtracted.

    Parameters
    ----------
    e_a2u: float scalar
        Energy of the :math:`a_{2u}` orbital.
    e_t1u: float scalar
        Energy of the :math:`t_{1u}` orbitals.
    e_t2u: float scalar
        Energy of the :math:`t_{2u}` orbitals.

    Returns
    -------
    cf: 2d complex array, shape=(14, 14)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    eav = (e_a2u + 3 * e_t1u + 3 * e_t2u) / 7.0
    a2u, t1u, t2u = e_a2u - eav, e_t1u - eav, e_t2u - eav
    off = np.sqrt(15.0) / 8.0 * (t2u - t1u)

    tmp = np.zeros((7, 7), dtype=complex)
    tmp[0, 0] = t1u  # fz3
    tmp[1, 1] = 3 / 8 * t1u + 5 / 8 * t2u  # fxz2
    tmp[2, 2] = 3 / 8 * t1u + 5 / 8 * t2u  # fyz2
    tmp[3, 3] = t2u  # fz(x2-y2)
    tmp[4, 4] = a2u  # fxyz
    tmp[5, 5] = 5 / 8 * t1u + 3 / 8 * t2u  # fx(x2-3y2)
    tmp[6, 6] = 5 / 8 * t1u + 3 / 8 * t2u  # fy(3x2-y2)
    tmp[1, 5] = tmp[5, 1] = off  # fxz2-fx(x2-3y2)
    tmp[2, 6] = tmp[6, 2] = -off  # fyz2-fy(3x2-y2)

    return _real_cf_to_complex(tmp, 'f')


def cf_tetrahedral_f(e_a1, e_t1, e_t2):
    """
    Return tetrahedral (:math:`T_d`) crystal field matrix for f orbitals,
    parametrized by irreducible-representation energies, in the complex
    harmonics basis.

    Axes: cube-axis setting, as in :func:`cf_tetrahedral_d`. The ligands sit
    at :math:`(1,1,1)`, :math:`(1,-1,-1)`, :math:`(-1,1,-1)` and
    :math:`(-1,-1,1)`, so the :math:`S_4` axes lie along x, y and z.

    The f orbitals split into

    * :math:`a_1`: :math:`f_{xyz}`
    * :math:`t_1`: :math:`f_{x(y^2-z^2)}`, :math:`f_{y(z^2-x^2)}`,
      :math:`f_{z(x^2-y^2)}`
    * :math:`t_2`: :math:`f_{x^3}`, :math:`f_{y^3}`, :math:`f_{z^3}`

    This is ``cf_cubic_f(e_a1, e_t2, e_t1)``. The returned matrix is
    traceless: the degeneracy-weighted mean is subtracted.

    Parameters
    ----------
    e_a1: float scalar
        Energy of the :math:`a_1` orbital.
    e_t1: float scalar
        Energy of the :math:`t_1` orbitals.
    e_t2: float scalar
        Energy of the :math:`t_2` orbitals.

    Returns
    -------
    cf: 2d complex array, shape=(14, 14)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    return cf_cubic_f(e_a1, e_t2, e_t1)


def cf_tetragonal_f(e_a2u, e_b1u, e_b2u, e_eu1, e_eu2, m_eu):
    """
    Return tetragonal (:math:`D_{4h}`) crystal field matrix for f orbitals,
    parametrized by irreducible-representation energies, in the complex
    harmonics basis.

    Axes: z is along the four-fold axis, and x and y are two-fold axes
    (:math:`C_2'`).

    The f orbitals split into

    * :math:`a_{2u}`: :math:`f_{z^3}`
    * :math:`b_{1u}`: :math:`f_{xyz}`
    * :math:`b_{2u}`: :math:`f_{z(x^2-y^2)}`
    * :math:`e_u^{(1)}`: (:math:`f_{x^3}`, :math:`f_{y^3}`)
    * :math:`e_u^{(2)}`: (:math:`f_{x(y^2-z^2)}`, :math:`f_{y(z^2-x^2)}`)

    where the cubic f orbitals are those of
    :func:`~edrixs.basis_transform.tmat_r2cub_f`. The two :math:`e_u` doublets
    are coupled by ``m_eu``. With ``m_eu = 0``, ``e_a2u = e_eu1 = e_t1u``,
    ``e_b2u = e_eu2 = e_t2u`` and ``e_b1u = e_a2u`` (cubic), this reduces to
    :func:`cf_cubic_f`. The returned matrix is traceless: the
    degeneracy-weighted mean is subtracted.

    Parameters
    ----------
    e_a2u: float scalar
        Energy of the :math:`a_{2u}` orbital.
    e_b1u: float scalar
        Energy of the :math:`b_{1u}` orbital.
    e_b2u: float scalar
        Energy of the :math:`b_{2u}` orbital.
    e_eu1: float scalar
        Diagonal energy of the :math:`e_u^{(1)}` doublet.
    e_eu2: float scalar
        Diagonal energy of the :math:`e_u^{(2)}` doublet.
    m_eu: float scalar
        Off-diagonal element :math:`\\langle f_{x^3}|H|f_{x(y^2-z^2)}\\rangle
        = -\\langle f_{y^3}|H|f_{y(z^2-x^2)}\\rangle` coupling the two
        :math:`e_u` doublets.

    Returns
    -------
    cf: 2d complex array, shape=(14, 14)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    eav = (e_a2u + e_b1u + e_b2u + 2 * e_eu1 + 2 * e_eu2) / 7.0
    a2u, b1u, b2u = e_a2u - eav, e_b1u - eav, e_b2u - eav
    eu1, eu2 = e_eu1 - eav, e_eu2 - eav
    s15 = np.sqrt(15.0)
    off = s15 / 8.0 * (eu2 - eu1) - m_eu / 4.0

    tmp = np.zeros((7, 7), dtype=complex)
    tmp[0, 0] = a2u  # fz3
    tmp[1, 1] = 3 / 8 * eu1 + 5 / 8 * eu2 + s15 / 4 * m_eu  # fxz2
    tmp[2, 2] = 3 / 8 * eu1 + 5 / 8 * eu2 + s15 / 4 * m_eu  # fyz2
    tmp[3, 3] = b2u  # fz(x2-y2)
    tmp[4, 4] = b1u  # fxyz
    tmp[5, 5] = 5 / 8 * eu1 + 3 / 8 * eu2 - s15 / 4 * m_eu  # fx(x2-3y2)
    tmp[6, 6] = 5 / 8 * eu1 + 3 / 8 * eu2 - s15 / 4 * m_eu  # fy(3x2-y2)
    tmp[1, 5] = tmp[5, 1] = off  # fxz2-fx(x2-3y2)
    tmp[2, 6] = tmp[6, 2] = -off  # fyz2-fy(3x2-y2)

    return _real_cf_to_complex(tmp, 'f')


def cf_trigonal_prismatic_f(e_a1p, e_a2p, e_a2pp, e_ep, e_epp):
    """
    Return trigonal prismatic (:math:`D_{3h}`) crystal field matrix for f
    orbitals, parametrized by irreducible-representation energies, in the
    complex harmonics basis.

    Axes: z is along the three-fold axis, the xy plane is the horizontal mirror
    plane :math:`\\sigma_h`, and x is a two-fold axis (:math:`C_2'`), so the
    xz plane is a vertical mirror plane.

    The f orbitals split into

    * :math:`a_1'`: :math:`f_{x(x^2-3y^2)}`
    * :math:`a_2'`: :math:`f_{y(3x^2-y^2)}`
    * :math:`a_2''`: :math:`f_{z^3}`
    * :math:`e'`: (:math:`f_{xz^2}`, :math:`f_{yz^2}`)
    * :math:`e''`: (:math:`f_{z(x^2-y^2)}`, :math:`f_{xyz}`)

    The returned matrix is traceless: the degeneracy-weighted mean is
    subtracted.

    Parameters
    ----------
    e_a1p: float scalar
        Energy of the :math:`a_1'` orbital.
    e_a2p: float scalar
        Energy of the :math:`a_2'` orbital.
    e_a2pp: float scalar
        Energy of the :math:`a_2''` orbital.
    e_ep: float scalar
        Energy of the :math:`e'` orbitals.
    e_epp: float scalar
        Energy of the :math:`e''` orbitals.

    Returns
    -------
    cf: 2d complex array, shape=(14, 14)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    eav = (e_a1p + e_a2p + e_a2pp + 2 * e_ep + 2 * e_epp) / 7.0

    tmp = np.zeros((7, 7), dtype=complex)
    tmp[0, 0] = e_a2pp - eav  # fz3
    tmp[1, 1] = e_ep - eav  # fxz2
    tmp[2, 2] = e_ep - eav  # fyz2
    tmp[3, 3] = e_epp - eav  # fz(x2-y2)
    tmp[4, 4] = e_epp - eav  # fxyz
    tmp[5, 5] = e_a1p - eav  # fx(x2-3y2)
    tmp[6, 6] = e_a2p - eav  # fy(3x2-y2)

    return _real_cf_to_complex(tmp, 'f')


def cf_trigonal_f(e_a2, e_a1a, e_a1b, e_e1, e_e2, m_a1, m_e):
    """
    Return trigonal (:math:`C_{3v}` or :math:`D_{3d}`) crystal field matrix for
    f orbitals, parametrized by irreducible-representation energies, in the
    complex harmonics basis.

    Axes: the same as :func:`cf_trigonal_d`. z is along the three-fold axis,
    the xz plane is a mirror plane (:math:`\\sigma_v` of :math:`C_{3v}`) and y
    is a two-fold axis (:math:`C_2'` of :math:`D_{3d}`).

    The f orbitals are grouped as

    * :math:`a_2`: :math:`f_{y(3x^2-y^2)}`
    * :math:`a_1^{(A)}`: :math:`f_{x(x^2-3y^2)}`
    * :math:`a_1^{(B)}`: :math:`f_{z^3}`
    * :math:`e^{(1)}`: (:math:`f_{xz^2}`, :math:`f_{yz^2}`)
    * :math:`e^{(2)}`: (:math:`f_{z(x^2-y^2)}`, :math:`f_{xyz}`)

    with the two :math:`a_1` orbitals coupled by ``m_a1`` and the two :math:`e`
    doublets coupled by ``m_e``. The labels are those of :math:`C_{3v}`. In
    :math:`D_{3d}` the same matrix applies with :math:`a_{1u}`,
    :math:`a_{2u}^{(A)}`, :math:`a_{2u}^{(B)}`, :math:`e_u^{(1)}` and
    :math:`e_u^{(2)}` in place of :math:`a_2`, :math:`a_1^{(A)}`,
    :math:`a_1^{(B)}`, :math:`e^{(1)}` and :math:`e^{(2)}`. The returned
    matrix is traceless: the degeneracy-weighted mean is subtracted.

    Parameters
    ----------
    e_a2: float scalar
        Energy of the :math:`a_2` orbital.
    e_a1a: float scalar
        Diagonal energy of the :math:`a_1^{(A)}` orbital.
    e_a1b: float scalar
        Diagonal energy of the :math:`a_1^{(B)}` orbital.
    e_e1: float scalar
        Diagonal energy of the :math:`e^{(1)}` doublet.
    e_e2: float scalar
        Diagonal energy of the :math:`e^{(2)}` doublet.
    m_a1: float scalar
        Off-diagonal element :math:`\\langle a_1^{(B)}|H|a_1^{(A)}\\rangle`.
    m_e: float scalar
        Off-diagonal element coupling :math:`e^{(1)}` and :math:`e^{(2)}`,
        with the sign convention
        :math:`\\langle f_{yz^2}|H|f_{xyz}\\rangle = m_e` and
        :math:`\\langle f_{xz^2}|H|f_{z(x^2-y^2)}\\rangle = -m_e`.

    Returns
    -------
    cf: 2d complex array, shape=(14, 14)
        The matrix form of crystal field Hamiltonian in complex harmonics basis.
        The orbital and spin order is described in :ref:`orbital_ordering`.
    """
    eav = (e_a2 + e_a1a + e_a1b + 2 * e_e1 + 2 * e_e2) / 7.0

    tmp = np.zeros((7, 7), dtype=complex)
    tmp[0, 0] = e_a1b - eav  # fz3
    tmp[1, 1] = e_e1 - eav  # fxz2
    tmp[2, 2] = e_e1 - eav  # fyz2
    tmp[3, 3] = e_e2 - eav  # fz(x2-y2)
    tmp[4, 4] = e_e2 - eav  # fxyz
    tmp[5, 5] = e_a1a - eav  # fx(x2-3y2)
    tmp[6, 6] = e_a2 - eav  # fy(3x2-y2)
    tmp[0, 5] = tmp[5, 0] = m_a1  # fz3-fx(x2-3y2)
    tmp[1, 3] = tmp[3, 1] = -m_e  # fxz2-fz(x2-y2)
    tmp[2, 4] = tmp[4, 2] = m_e  # fyz2-fxyz

    return _real_cf_to_complex(tmp, 'f')
