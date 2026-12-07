import functools

import numpy as np
import pytest
import edrixs


@pytest.mark.parametrize("ll", [0, 1, 2, 3])
def test_lz_diagonal_eigenvalues(ll):
    """Lz is diagonal with eigenvalues -l, -l+1, ..., +l."""
    lz = edrixs.get_lz(ll)
    expected_diag = np.arange(-ll, ll + 1, dtype=float)
    assert np.allclose(np.diag(lz).real, expected_diag)
    off_diag = lz - np.diag(np.diag(lz))
    assert np.allclose(off_diag, 0)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_l2_equals_ll_plus1_identity(ll):
    """L² = Lx² + Ly² + Lz² = l(l+1)·I."""
    lx = edrixs.get_lx(ll)
    ly = edrixs.get_ly(ll)
    lz = edrixs.get_lz(ll)
    L2 = lx @ lx + ly @ ly + lz @ lz
    norbs = 2 * ll + 1
    expected = ll * (ll + 1) * np.eye(norbs, dtype=complex)
    assert np.allclose(L2, expected)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_commutation_lx_ly(ll):
    """[Lx, Ly] = i·Lz."""
    lx, ly, lz = edrixs.get_lx(ll), edrixs.get_ly(ll), edrixs.get_lz(ll)
    assert np.allclose(lx @ ly - ly @ lx, 1j * lz)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_commutation_ly_lz(ll):
    """[Ly, Lz] = i·Lx."""
    lx, ly, lz = edrixs.get_lx(ll), edrixs.get_ly(ll), edrixs.get_lz(ll)
    assert np.allclose(ly @ lz - lz @ ly, 1j * lx)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_commutation_lz_lx(ll):
    """[Lz, Lx] = i·Ly."""
    lx, ly, lz = edrixs.get_lx(ll), edrixs.get_ly(ll), edrixs.get_lz(ll)
    assert np.allclose(lz @ lx - lx @ lz, 1j * ly)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_ladd_lminus_are_adjoint(ll):
    """L⁺ and L⁻ are adjoint: (L⁺)† = L⁻."""
    ladd = edrixs.get_ladd(ll)
    lminus = edrixs.get_lminus(ll)
    assert np.allclose(ladd, np.conj(lminus.T))


@pytest.mark.parametrize("ll", [0, 1, 2, 3])
def test_lx_ly_lz_hermitian(ll):
    """Lx, Ly, Lz are Hermitian matrices."""
    for op in [edrixs.get_lx(ll), edrixs.get_ly(ll), edrixs.get_lz(ll)]:
        assert np.allclose(op, np.conj(op.T))


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_lx_is_half_ladd_plus_lminus(ll):
    """Lx = (L⁺ + L⁻) / 2."""
    ladd = edrixs.get_ladd(ll)
    lminus = edrixs.get_lminus(ll)
    assert np.allclose(edrixs.get_lx(ll), (ladd + lminus) / 2)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_ly_is_minus_i_half_ladd_minus_lminus(ll):
    """Ly = -i(L⁺ - L⁻) / 2."""
    ladd = edrixs.get_ladd(ll)
    lminus = edrixs.get_lminus(ll)
    assert np.allclose(edrixs.get_ly(ll), -1j * (ladd - lminus) / 2)


@pytest.mark.parametrize("ll", [1, 2, 3])
def test_lz_with_spin_diagonal_structure(ll):
    """Lz with ispin=True has each Lz eigenvalue appearing twice (once per spin)."""
    lz_spin = edrixs.get_lz(ll, ispin=True)
    diag = np.diag(lz_spin).real
    expected = np.repeat(np.arange(-ll, ll + 1, dtype=float), 2)
    # Sort both since ordering interleaves up/down
    assert np.allclose(np.sort(diag), np.sort(expected))


@pytest.mark.parametrize("ll", [1, 2])
def test_lx_with_spin_shape(ll):
    """get_lx(ll, ispin=True) has shape (2*(2ll+1), 2*(2ll+1))."""
    lx_spin = edrixs.get_lx(ll, ispin=True)
    norbs = 2 * (2 * ll + 1)
    assert lx_spin.shape == (norbs, norbs)


def test_pauli_matrices_squared_is_identity():
    """Each Pauli matrix squares to the identity."""
    sigma = edrixs.get_pauli()
    I2 = np.eye(2, dtype=complex)
    for i in range(3):
        assert np.allclose(sigma[i] @ sigma[i], I2)


def test_pauli_matrices_traceless():
    """Pauli matrices are traceless."""
    sigma = edrixs.get_pauli()
    for i in range(3):
        assert np.isclose(np.trace(sigma[i]), 0)


def test_pauli_algebra():
    """σx σy = iσz, σy σz = iσx, σz σx = iσy."""
    sigma = edrixs.get_pauli()
    assert np.allclose(sigma[0] @ sigma[1], 1j * sigma[2])
    assert np.allclose(sigma[1] @ sigma[2], 1j * sigma[0])
    assert np.allclose(sigma[2] @ sigma[0], 1j * sigma[1])


def test_pauli_hermitian():
    """Pauli matrices are Hermitian."""
    sigma = edrixs.get_pauli()
    for i in range(3):
        assert np.allclose(sigma[i], np.conj(sigma[i].T))


@pytest.mark.parametrize("ll", [1, 2])
def test_sz_eigenvalues_are_half_integers(ll):
    """Sz has eigenvalues ±1/2, each appearing (2ll+1) times."""
    sz = edrixs.get_sz(ll)
    evals = np.sort(np.linalg.eigvalsh(sz))
    n_orbs = 2 * ll + 1
    expected = np.sort(np.array([-0.5] * n_orbs + [0.5] * n_orbs))
    assert np.allclose(evals, expected)


@pytest.mark.parametrize("ll", [1, 2])
def test_spin_operators_commutation(ll):
    """[Sx, Sy] = i·Sz."""
    sx, sy, sz = edrixs.get_sx(ll), edrixs.get_sy(ll), edrixs.get_sz(ll)
    assert np.allclose(sx @ sy - sy @ sx, 1j * sz)


@pytest.mark.parametrize("ll", [1, 2])
def test_spin_operators_hermitian(ll):
    """Sx, Sy, Sz are Hermitian."""
    for op in [edrixs.get_sx(ll), edrixs.get_sy(ll), edrixs.get_sz(ll)]:
        assert np.allclose(op, np.conj(op.T))


def test_euler_to_rmat_identity_angles():
    """Euler angles (0, 0, 0) produce the identity matrix."""
    rmat = edrixs.euler_to_rmat(0, 0, 0)
    assert np.allclose(rmat, np.eye(3))


def test_euler_to_rmat_is_proper_rotation():
    """Rotation matrix satisfies R·R^T = I and det(R) = +1."""
    rmat = edrixs.euler_to_rmat(0.3, 0.7, 1.1)
    assert np.allclose(rmat @ rmat.T, np.eye(3))
    assert np.isclose(np.linalg.det(rmat), 1.0)


def test_euler_rmat_roundtrip():
    """euler_to_rmat then rmat_to_euler recovers an equivalent rotation."""
    alpha, beta, gamma = 0.4, 0.9, 1.5
    rmat = edrixs.euler_to_rmat(alpha, beta, gamma)
    alpha2, beta2, gamma2 = edrixs.rmat_to_euler(rmat)
    rmat2 = edrixs.euler_to_rmat(alpha2, beta2, gamma2)
    assert np.allclose(rmat, rmat2)


def _axis_angle_rmat(axis, angle):
    """Rotation matrix about axis by angle (Rodrigues formula)."""
    u = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    k = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


@pytest.mark.parametrize("axis, angle", [
    ((0, 0, 1), np.pi / 2), ((0, 0, 1), -np.pi / 2), ((0, 0, 1), -np.pi / 4),
    ((0, 0, -1), 2.0),
    ((1, 0, 0), np.pi), ((0, 1, 0), np.pi), ((1, 1, 0), np.pi),
    ((np.cos(np.pi / 6), np.sin(np.pi / 6), 0), np.pi),
    ((np.cos(-1.0), np.sin(-1.0), 0), np.pi),
    ((1, 1, 1), 2 * np.pi / 3), ((1, -2, 0.5), 0.7),
])
def test_rmat_to_euler_roundtrip_including_beta_zero_and_pi(axis, angle):
    """Rotations about z (beta = 0) and two-fold axes in the xy plane (beta = pi)
    have Euler angles that euler_to_rmat maps back to the same rotation, also
    when floating-point noise puts |R_zz| just below 1."""
    rmat = _axis_angle_rmat(axis, angle)
    alpha, beta, gamma = edrixs.rmat_to_euler(rmat)
    assert np.allclose(edrixs.euler_to_rmat(alpha, beta, gamma), rmat)
    assert 0 <= alpha <= 2 * np.pi and 0 <= beta <= np.pi and 0 <= gamma <= 2 * np.pi


def test_dmat_spinor_unitary():
    """Wigner D-matrix for j=1/2 spinor is unitary."""
    dmat = edrixs.dmat_spinor(0.3, 0.5, 0.7)
    assert np.allclose(dmat @ np.conj(dmat.T), np.eye(2))


def test_dmat_spinor_identity_angles():
    """dmat_spinor at (0, 0, 0) gives identity for zero rotation."""
    dmat = edrixs.dmat_spinor(0.0, 0.0, 0.0)
    assert np.allclose(dmat, np.eye(2))


def test_zx_to_rmat_orthogonal():
    """zx_to_rmat produces a proper orthogonal matrix."""
    rmat = edrixs.zx_to_rmat([0, 0, 1], [1, 0, 0])
    assert np.allclose(rmat @ rmat.T, np.eye(3))
    assert np.isclose(np.linalg.det(rmat), 1.0)


def test_zx_to_rmat_standard_axes():
    """Standard z=[0,0,1], x=[1,0,0] produces identity rotation."""
    rmat = edrixs.zx_to_rmat([0, 0, 1], [1, 0, 0])
    assert np.allclose(rmat, np.eye(3))


def test_cf_cubic_d_eigenvalues():
    """Cubic CF has 6 eigenvalues at -0.4·10Dq and 4 at +0.6·10Dq."""
    ten_dq = 2.0
    cf = edrixs.cf_cubic_d(ten_dq)
    evals = np.sort(np.linalg.eigvalsh(cf))
    expected = np.sort([-0.4 * ten_dq] * 6 + [0.6 * ten_dq] * 4)
    assert np.allclose(evals, expected)


def test_cf_tetragonal_d_reduces_to_cubic_when_distortion_zero():
    """cf_tetragonal_d(ten_dq, 0, 0) equals cf_cubic_d(ten_dq)."""
    ten_dq = 2.0
    cf_tet = edrixs.cf_tetragonal_d(ten_dq, 0.0, 0.0)
    cf_cub = edrixs.cf_cubic_d(ten_dq)
    assert np.allclose(cf_tet, cf_cub)


# --- Independent regression oracles ---

def test_euler_to_rmat_known_quarter_turn_about_z():
    """A nonzero known rotation catches an implementation that always returns I."""
    expected = np.array([[0.0, -1.0, 0.0],
                         [1.0, 0.0, 0.0],
                         [0.0, 0.0, 1.0]])
    assert np.allclose(edrixs.euler_to_rmat(np.pi / 2, 0.0, 0.0), expected)


def test_dmat_spinor_known_quarter_turn_about_z():
    """Pin the spinor phase convention for a simple nonzero rotation."""
    phase = np.exp(-1j * np.pi / 4)
    expected = np.diag([phase, np.conj(phase)])
    assert np.allclose(edrixs.dmat_spinor(np.pi / 2, 0.0, 0.0), expected)


def test_zx_to_rmat_nontrivial_axes_and_normalization():
    """Nonstandard nonunit axes catch an identity-only implementation."""
    expected = np.array([[1.0, 0.0, 0.0],
                         [0.0, 0.0, 1.0],
                         [0.0, -1.0, 0.0]])
    assert np.allclose(edrixs.zx_to_rmat([0, 2, 0], [3, 0, 0]), expected)


@pytest.mark.parametrize("name", ["get_lx", "get_ly", "get_lz"])
def test_orbital_operator_spin_embedding_matches_spinless_blocks(name):
    """ispin=True must duplicate the actual operator, not merely have the right shape."""
    op = getattr(edrixs, name)(2)
    op_spin = getattr(edrixs, name)(2, ispin=True)
    assert np.allclose(op_spin[0::2, 0::2], op)
    assert np.allclose(op_spin[1::2, 1::2], op)
    assert np.allclose(op_spin[0::2, 1::2], 0)
    assert np.allclose(op_spin[1::2, 0::2], 0)


def test_cf_tetragonal_d_nonzero_distortion_spectrum():
    """A fixed distorted case catches implementations that ignore d1 and d3."""
    evals = np.sort(np.linalg.eigvalsh(edrixs.cf_tetragonal_d(2.0, 0.7, -0.4)))
    expected = np.sort([-1.3] * 4 + [-0.6] * 2 + [1.4] * 2 + [1.8] * 2)
    assert np.allclose(evals, expected)


# --- Point-group crystal fields checked against their multipole (A_km) expansion ---

def _akm_to_cf(ll, akm):
    """Independent oracle: H = sum_km A_km C^k_m, spin-doubled.

    C^k_m = sqrt(4pi/(2k+1)) Y_k^m are renormalized spherical harmonics.
    """
    gaunt = edrixs.get_gaunt(ll, ll)
    norbs = 2 * ll + 1
    ham = np.zeros((norbs, norbs), dtype=complex)
    for k, m, a in akm:
        if k == 0:
            ham += a * np.eye(norbs)
            continue
        for i1, m1 in enumerate(range(-ll, ll + 1)):
            for i2, m2 in enumerate(range(-ll, ll + 1)):
                if m1 - m2 == m:
                    ham[i1, i2] += a * gaunt[k, i1, i2]
    cf = np.zeros((2 * norbs, 2 * norbs), dtype=complex)
    cf[0::2, 0::2] = ham
    cf[1::2, 1::2] = ham
    return cf


def _traceless(mat):
    return mat - np.trace(mat) / mat.shape[0] * np.eye(mat.shape[0])


S = np.sqrt


def _akm_trigonal_d(ten_dq, dsig, dtau):
    dq = ten_dq / 10
    return [(4, 0, -14 * dq), (4, 3, -2 * S(70) * dq), (4, -3, 2 * S(70) * dq),
            (2, 0, -7 * dsig), (4, 0, -21 * dtau)]


def _akm_trigonal_irrep_d(ea, es, ep, m):
    return [(2, 0, ea + es - 2 * ep), (4, 0, 3 / 5 * (3 * ea - 4 * es + ep)),
            (4, -3, -3 * S(7 / 5) * m), (4, 3, 3 * S(7 / 5) * m)]


def _akm_cubic_f(a, t1, t2):
    x, y = 2 * a - 3 * t1 + t2, 4 * a + 5 * t1 - 9 * t2
    return [(4, 0, -3 / 4 * x), (4, -4, -3 / 4 * S(5 / 14) * x), (4, 4, -3 / 4 * S(5 / 14) * x),
            (6, 0, 39 / 280 * y), (6, -4, -39 / 40 / S(14) * y), (6, 4, -39 / 40 / S(14) * y)]


def _akm_tetrahedral_f(a1, t1, t2):
    x, y = 2 * a1 + t1 - 3 * t2, 4 * a1 - 9 * t1 + 5 * t2
    return [(4, 0, -3 / 4 * x), (4, -4, -3 / 4 * S(5 / 14) * x), (4, 4, -3 / 4 * S(5 / 14) * x),
            (6, 0, 39 / 280 * y), (6, -4, -39 / 40 / S(14) * y), (6, 4, -39 / 40 / S(14) * y)]


def _akm_tetragonal_f(a, b1, b2, e1, e2, m):
    s70, s42, s15 = S(70), S(42), S(15)
    a44 = -3 / 56 * (2 * s70 * b1 - 2 * s70 * b2 - 3 * s70 * e1 + 3 * s70 * e2 - 2 * s42 * m)
    a64 = -13 / 560 * S(3) * (4 * s42 * b1 - 4 * s42 * b2 + 5 * s42 * e1 - 5 * s42 * e2
                              + 2 * s70 * m)
    return [(2, 0, 5 / 7 * (a - e1 + s15 * m)),
            (4, 0, 3 / 28 * (12 * a - 14 * b1 - 14 * b2 + 9 * e1 + 7 * e2 - 2 * s15 * m)),
            (4, -4, a44), (4, 4, a44),
            (6, 0, 13 / 280 * (40 * a + 12 * b1 + 12 * b2 - 25 * e1 - 39 * e2 - 14 * s15 * m)),
            (6, -4, a64), (6, 4, a64)]


def _akm_trigonal_prismatic_f(a1p, a2p, a2pp, ep, epp):
    a66 = 13 / 20 * S(33 / 7) * (a1p - a2p)
    return [(2, 0, -5 / 28 * (5 * a1p + 5 * a2p - 4 * a2pp - 6 * ep)),
            (4, 0, 3 / 14 * (3 * a1p + 3 * a2p + 2 * (3 * a2pp + ep - 7 * epp))),
            (6, 0, -13 / 140 * (a1p + a2p - 20 * a2pp + 30 * ep - 12 * epp)),
            (6, -6, a66), (6, 6, a66)]


def _akm_trigonal_f(a2, a1a, a1b, e1, e2, ma1, me):
    a66 = -13 / 20 * S(33 / 7) * (a2 - a1a)
    return [(2, 0, -5 / 28 * (5 * a2 + 5 * a1a - 4 * a1b - 6 * e1)),
            (4, 0, 3 / 14 * (3 * a2 + 3 * a1a + 2 * (3 * a1b + e1 - 7 * e2))),
            (4, 3, (9 * ma1 + 6 * me) / S(14)), (4, -3, -3 / S(14) * (3 * ma1 + 2 * me)),
            (6, 0, -13 / 140 * (a2 + a1a - 20 * a1b + 30 * e1 - 12 * e2)),
            (6, 3, -13 / 5 * S(3 / 14) * (ma1 - 3 * me)),
            (6, -3, 13 / 5 * S(3 / 14) * (ma1 - 3 * me)),
            (6, -6, a66), (6, 6, a66)]


AKM_CASES = [
    # (function, parameters, l, A_km expansion of the point-group potential)
    (edrixs.cf_tetrahedral_d, (1.3,), 2,
     [(4, 0, -2.1 * 1.3), (4, -4, -1.5 * S(0.7) * 1.3), (4, 4, -1.5 * S(0.7) * 1.3)]),
    (edrixs.cf_trigonal_d, (1.3, 0.11, -0.07), 2, _akm_trigonal_d(1.3, 0.11, -0.07)),
    (edrixs.cf_trigonal_irrep_d, (0.4, -0.3, 0.2, 0.15), 2,
     _akm_trigonal_irrep_d(0.4, -0.3, 0.2, 0.15)),
    (edrixs.cf_trigonal_prismatic_d, (0.21, -0.05), 2,
     [(2, 0, -7 * 0.21), (4, 0, -21 * -0.05)]),
    (edrixs.cf_cubic_f, (0.3, -0.1, 0.05), 3, _akm_cubic_f(0.3, -0.1, 0.05)),
    (edrixs.cf_tetrahedral_f, (0.3, -0.1, 0.05), 3, _akm_tetrahedral_f(0.3, -0.1, 0.05)),
    (edrixs.cf_tetragonal_f, (0.3, -0.2, 0.1, 0.05, -0.04, 0.07), 3,
     _akm_tetragonal_f(0.3, -0.2, 0.1, 0.05, -0.04, 0.07)),
    (edrixs.cf_trigonal_prismatic_f, (0.3, -0.2, 0.1, 0.05, -0.04), 3,
     _akm_trigonal_prismatic_f(0.3, -0.2, 0.1, 0.05, -0.04)),
    (edrixs.cf_trigonal_f, (0.3, -0.2, 0.1, 0.05, -0.04, 0.07, -0.03), 3,
     _akm_trigonal_f(0.3, -0.2, 0.1, 0.05, -0.04, 0.07, -0.03)),
]


@pytest.mark.parametrize("func, params, ll, akm", AKM_CASES,
                         ids=[c[0].__name__ for c in AKM_CASES])
def test_cf_matches_akm_akm(func, params, ll, akm):
    """Each crystal field equals its A_km multipole expansion (up to a constant)."""
    cf = func(*params)
    assert np.allclose(_traceless(cf), _traceless(_akm_to_cf(ll, akm)))


@pytest.mark.parametrize("func, params, ll, akm", AKM_CASES,
                         ids=[c[0].__name__ for c in AKM_CASES])
def test_cf_generic_properties(func, params, ll, akm):
    """Hermitian, traceless, spin-diagonal with identical spin blocks."""
    cf = func(*params)
    norbs = 2 * (2 * ll + 1)
    assert cf.shape == (norbs, norbs)
    assert np.allclose(cf, cf.conj().T)
    assert np.isclose(np.trace(cf), 0)
    assert np.allclose(cf[0::2, 1::2], 0)
    assert np.allclose(cf[0::2, 0::2], cf[1::2, 1::2])


def test_cf_tetrahedral_d_is_inverted_cubic():
    assert np.allclose(edrixs.cf_tetrahedral_d(1.7), edrixs.cf_cubic_d(-1.7))


def test_cf_trigonal_d_cubic_limit_is_rotated_cubic_d():
    """With no trigonal distortion, the field is cf_cubic_d seen from the trigonal frame."""
    ten_dq = 1.5
    cf = edrixs.cf_trigonal_d(ten_dq, 0.0, 0.0)
    evals = np.sort(np.linalg.eigvalsh(cf))
    assert np.allclose(evals, np.sort([-0.4 * ten_dq] * 6 + [0.6 * ten_dq] * 4))

    # Rows are the trigonal axes x', y', z' in cubic coordinates.
    rmat = np.array([[-1, -1, 2] / np.sqrt(6),
                     [1, -1, 0] / np.sqrt(2),
                     [1, 1, 1] / np.sqrt(3)])
    alpha, beta, gamma = edrixs.rmat_to_euler(rmat.T)
    dmat = edrixs.get_wigner_dmat(4, alpha, beta, gamma)
    dmat_spin = np.zeros((10, 10), dtype=complex)
    dmat_spin[0::2, 0::2] = dmat
    dmat_spin[1::2, 1::2] = dmat
    assert np.allclose(edrixs.cb_op(edrixs.cf_cubic_d(ten_dq), dmat_spin), cf)


def test_cf_trigonal_irrep_d_matches_cf_trigonal_d():
    ten_dq, dsig, dtau = 1.2, 0.13, -0.04
    dq = ten_dq / 10
    irrep = edrixs.cf_trigonal_irrep_d(-4 * dq - 2 * dsig - 6 * dtau,
                                       8 / 3 * dq - dsig + 4 * dtau,
                                       -2 / 3 * dq + 2 * dsig - dtau,
                                       -10 * np.sqrt(2) / 3 * dq)
    assert np.allclose(irrep, edrixs.cf_trigonal_d(ten_dq, dsig, dtau))


def test_cf_trigonal_d_irrep_basis_matches_docstring():
    """Energies and t2g-eg mixing in the documented trigonal e(t2g), e(eg) basis."""
    dq, dsig, dtau = 0.13, 0.07, -0.03
    real = edrixs.cb_op(edrixs.cf_trigonal_d(10 * dq, dsig, dtau)[::2, ::2],
                        edrixs.tmat_c2r('d')).real
    a, b = np.sqrt(1 / 3), np.sqrt(2 / 3)
    # real-orbital order: dz2, dzx, dzy, dx2-y2, dxy
    pairs = [(np.array([0, a, 0, -b, 0]), np.array([0, b, 0, a, 0])),
             (np.array([0, 0, a, 0, b]), np.array([0, 0, b, 0, -a]))]
    assert np.isclose(real[0, 0], -4 * dq - 2 * dsig - 6 * dtau)
    for e_t2g, e_eg in pairs:
        assert np.isclose(e_t2g @ real @ e_t2g, -4 * dq + dsig + 2 / 3 * dtau)
        assert np.isclose(e_eg @ real @ e_eg, 6 * dq + 7 / 3 * dtau)
        assert np.isclose(e_t2g @ real @ e_eg, -np.sqrt(2) / 3 * (3 * dsig - 5 * dtau))


def test_cf_cubic_f_diagonal_in_cubic_basis():
    """In the cubic f basis of tmat_r2cub_f the field is diag(t1u x3, t2u x3, a2u)."""
    a2u, t1u, t2u = 0.6, -0.2, 0.1
    cf = edrixs.cf_cubic_f(a2u, t1u, t2u)
    tmat = np.dot(edrixs.tmat_c2r('f', True), edrixs.tmat_r2cub_f(True))
    cub = edrixs.cb_op(cf, tmat)
    eav = (a2u + 3 * t1u + 3 * t2u) / 7
    expected = np.repeat(np.array([t1u] * 3 + [t2u] * 3 + [a2u]) - eav, 2)
    assert np.allclose(cub, np.diag(expected))


def test_cf_tetragonal_f_cubic_limit():
    a2u, t1u, t2u = 0.6, -0.2, 0.1
    tet = edrixs.cf_tetragonal_f(t1u, a2u, t2u, t1u, t2u, 0.0)
    assert np.allclose(tet, edrixs.cf_cubic_f(a2u, t1u, t2u))


def test_cf_tetragonal_f_mixing_in_cubic_basis():
    m_eu = 0.25
    cf = edrixs.cf_tetragonal_f(0, 0, 0, 0, 0, m_eu)
    tmat = edrixs.tmat_c2r('f') @ edrixs.tmat_r2cub_f()
    cub = edrixs.cb_op(cf[::2, ::2], tmat)
    assert np.isclose(cub[0, 3], m_eu)   # fx3 and fx(y2-z2)
    assert np.isclose(cub[1, 4], -m_eu)  # fy3 and fy(z2-x2)


@pytest.mark.parametrize("func, params, levels", [
    (edrixs.cf_trigonal_prismatic_d, (0.2, 0.05),
     [-2 * 0.2 - 6 * 0.05] + [-0.2 + 4 * 0.05] * 2 + [2 * 0.2 - 0.05] * 2),
    (edrixs.cf_trigonal_prismatic_f, (0.3, -0.2, 0.1, 0.05, -0.04),
     [0.3, -0.2, 0.1, 0.05, 0.05, -0.04, -0.04]),
    (edrixs.cf_tetrahedral_f, (0.3, -0.1, 0.05), [0.3] + [-0.1] * 3 + [0.05] * 3),
])
def test_cf_diagonal_fields_reproduce_levels(func, params, levels):
    """Fields without mixing terms give the input energies (centered) with spin degeneracy."""
    levels = np.array(levels)
    expected = np.sort(np.repeat(levels - levels.mean(), 2))
    assert np.allclose(np.sort(np.linalg.eigvalsh(func(*params))), expected)


# --- Point-group symmetry of the crystal fields under Wigner D rotations ---
#
# A single-shell crystal field holds only even-rank multipoles, so it is
# inversion symmetric. An improper operation (mirror, S_n) therefore leaves it
# invariant exactly when its product with inversion, a proper rotation, does:
# a mirror normal to n acts as C2 about n, S4 as C4, S6 as C3. Each point group
# is tested through the rotations of its Laue class: Oh and Td through O, D4h
# through D4, D3h through D6, and C3v and D3d through D3.

@functools.lru_cache(maxsize=None)
def _wigner(ll, axis, n):
    """Wigner D matrix (complex harmonics) for a 2*pi/n turn about axis."""
    euler = edrixs.rmat_to_euler(_axis_angle_rmat(axis, 2 * np.pi / n))
    return edrixs.get_wigner_dmat(2 * ll, *euler)


def _rotate(cf, ll, axis, n):
    """Rotate an orbital matrix in complex harmonics by 2*pi/n about axis."""
    return edrixs.cb_op(cf, _wigner(ll, axis, n))


def _t2g_in_d(cf):
    """Embed a t2g crystal field (spin up block) into the d shell, complex harmonics."""
    real = edrixs.cb_op(cf[::2, ::2], edrixs.tmat_c2r('t2g'))  # dzx, dzy, dxy
    full = np.zeros((5, 5), dtype=complex)
    full[np.ix_([1, 2, 4], [1, 2, 4])] = real
    return edrixs.cb_op(full, edrixs.tmat_r2c('d'))


def _phi(deg):
    return (np.cos(np.radians(deg)), np.sin(np.radians(deg)), 0)


# Rotations as (axis, n) for a 2*pi/n turn.
O_GROUP = [((0, 0, 1), 4), ((1, 0, 0), 4), ((0, 1, 0), 4), ((1, 1, 1), 3), ((-1, 1, 1), 3),
           ((1, -1, 1), 3), ((1, 1, 0), 2), ((1, -1, 0), 2), ((0, 1, 1), 2), ((1, 0, -1), 2)]
D4_Z = [((0, 0, 1), 4), ((1, 0, 0), 2), ((0, 1, 0), 2), ((1, 1, 0), 2), ((1, -1, 0), 2)]
D6_Z = [((0, 0, 1), 6), ((1, 0, 0), 2), ((0, 1, 0), 2), (_phi(30), 2), (_phi(60), 2),
        (_phi(120), 2)]
# Trigonal, z along C3 with the C2' axes along y and at 210 and 330 degrees.
D3_Z = [((0, 0, 1), 3), ((0, 1, 0), 2), (_phi(210), 2), (_phi(330), 2)]
# Trigonal in the cubic frame, C3 along [111].
D3_111 = [((1, 1, 1), 3), ((1, -1, 0), 2), ((0, 1, -1), 2), ((-1, 0, 1), 2)]

CF_SYMMETRY_CASES = [
    # (label, orbital crystal field, l, symmetry rotations, rotations outside the group)
    ("cubic_d", edrixs.cf_cubic_d(1.1)[::2, ::2], 2, O_GROUP,
     [((0, 0, 1), 8), ((0, 0, 1), 3)]),
    ("tetrahedral_d", edrixs.cf_tetrahedral_d(1.1)[::2, ::2], 2, O_GROUP,
     [((0, 0, 1), 8), ((0, 0, 1), 3)]),
    ("tetragonal_d", edrixs.cf_tetragonal_d(1.3, 0.05, 0.2)[::2, ::2], 2, D4_Z,
     [((1, 0, 0), 4), ((1, 1, 1), 3)]),
    ("square_planar_d", edrixs.cf_square_planar_d(1.3, 0.1)[::2, ::2], 2, D4_Z,
     [((1, 0, 0), 4), ((1, 1, 1), 3)]),
    ("trigonal_d", edrixs.cf_trigonal_d(1.2, 0.07, -0.03)[::2, ::2], 2, D3_Z,
     [((1, 0, 0), 2), ((0, 0, 1), 6)]),
    ("trigonal_irrep_d", edrixs.cf_trigonal_irrep_d(0.4, -0.3, 0.2, 0.15)[::2, ::2], 2, D3_Z,
     [((1, 0, 0), 2), ((0, 0, 1), 6)]),
    ("trigonal_prismatic_d", edrixs.cf_trigonal_prismatic_d(0.21, -0.05)[::2, ::2], 2, D6_Z,
     [((1, 0, 0), 4), ((1, 0, 1), 2)]),
    ("trigonal_t2g", _t2g_in_d(edrixs.cf_trigonal_t2g(-0.15)), 2, D3_111,
     [((0, 0, 1), 4), ((1, 1, 0), 2)]),
    ("tetragonal_t2g", _t2g_in_d(edrixs.cf_tetragonal_t2g(1.0, 0.1, 0.2)), 2, D4_Z,
     [((1, 0, 0), 4), ((1, 1, 1), 3)]),
    ("cubic_f", edrixs.cf_cubic_f(0.3, -0.1, 0.05)[::2, ::2], 3, O_GROUP,
     [((0, 0, 1), 8), ((0, 0, 1), 3)]),
    ("tetrahedral_f", edrixs.cf_tetrahedral_f(0.3, -0.1, 0.05)[::2, ::2], 3, O_GROUP,
     [((0, 0, 1), 8), ((0, 0, 1), 3)]),
    ("tetragonal_f", edrixs.cf_tetragonal_f(0.3, -0.2, 0.1, 0.05, -0.04, 0.07)[::2, ::2], 3, D4_Z,
     [((1, 0, 0), 4), ((1, 1, 1), 3)]),
    ("trigonal_prismatic_f",
     edrixs.cf_trigonal_prismatic_f(0.3, -0.2, 0.1, 0.05, -0.04)[::2, ::2], 3, D6_Z,
     [((0, 0, 1), 4), (_phi(15), 2)]),
    ("trigonal_f",
     edrixs.cf_trigonal_f(0.3, -0.2, 0.1, 0.05, -0.04, 0.07, -0.03)[::2, ::2], 3, D3_Z,
     [((1, 0, 0), 2), ((0, 0, 1), 6)]),
]


@pytest.mark.parametrize("label, cf, ll, symmetric, broken", CF_SYMMETRY_CASES,
                         ids=[c[0] for c in CF_SYMMETRY_CASES])
def test_cf_invariant_under_point_group_rotations(label, cf, ll, symmetric, broken):
    """D(R) H D(R)^dagger = H for every rotation R of the field's Laue group."""
    for axis, n in symmetric:
        assert np.allclose(_rotate(cf, ll, axis, n), cf), (axis, n)


@pytest.mark.parametrize("label, cf, ll, symmetric, broken", CF_SYMMETRY_CASES,
                         ids=[c[0] for c in CF_SYMMETRY_CASES])
def test_cf_not_invariant_outside_point_group(label, cf, ll, symmetric, broken):
    """Rotations outside the group change the field, which pins its orientation."""
    for axis, n in broken:
        assert not np.allclose(_rotate(cf, ll, axis, n), cf), (axis, n)
