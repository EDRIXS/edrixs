"""Private implementation helpers for :mod:`edrixs.solvers`."""

import numpy as np
import scipy.sparse as sp

from .angular_momentum import (
    get_sx, get_sy, get_sz, get_lx, get_ly, get_lz, rmat_to_euler, get_wigner_dmat
)
from .photon_transition import get_trans_oper
from .basis_transform import tmat_r2c


def _group_rixs_incoming(polarizations):
    """Group exactly equal incoming vectors, retaining original channel indices.

    Use the computed dipole/quadrupole coefficients, without approximate or
    phase-equivalent matching. Groups follow first occurrence order on every
    MPI rank; each outgoing channel still gets its own final-state calculation.
    """
    groups = []
    for index, (incoming, outgoing) in enumerate(polarizations):
        for representative, channels in groups:
            if np.array_equal(incoming, representative):
                channels.append((index, outgoing))
                break
        else:
            groups.append((incoming, [(index, outgoing)]))
    return groups


def _rotated_transition_blocks(case, loc_axis=None):
    """
    Build transition blocks in global coordinates for a shell-transition case.
    """
    if loc_axis is None:
        loc_axis = np.eye(3)
    else:
        loc_axis = np.asarray(loc_axis)

    tmp = get_trans_oper(case)
    npol, n, m = tmp.shape
    tmp_g = np.zeros((npol, n, m), dtype=complex)

    if npol == 3:
        for i in range(3):
            for j in range(3):
                tmp_g[i] += loc_axis[i, j] * tmp[j]
    elif npol == 5:
        alpha, beta, gamma = rmat_to_euler(loc_axis)
        wignerD = get_wigner_dmat(4, alpha, beta, gamma)
        rotmat = np.dot(
            np.dot(tmat_r2c('d'), wignerD),
            np.conj(np.transpose(tmat_r2c('d')))
        )
        for i in range(5):
            for j in range(5):
                tmp_g[i] += rotmat[i, j] * tmp[j]
    else:
        raise Exception("Have NOT implemented this case: ", npol)

    return tmp_g


def _valence_zeeman_matrix(shell_name, orbl, ext_B, on_which):
    """
    Build a Zeeman matrix for a valence shell.
    """
    if shell_name == 't2g':
        lx, ly, lz = get_lx(1, True), get_ly(1, True), get_lz(1, True)
        sx, sy, sz = get_sx(1), get_sy(1), get_sz(1)
        lx, ly, lz = -lx, -ly, -lz
    else:
        lx, ly, lz = get_lx(orbl, True), get_ly(orbl, True), get_lz(orbl, True)
        sx, sy, sz = get_sx(orbl), get_sy(orbl), get_sz(orbl)

    if on_which.strip() == 'spin':
        return ext_B[0] * (2 * sx) + ext_B[1] * (2 * sy) + ext_B[2] * (2 * sz)

    if on_which.strip() == 'orbital':
        return ext_B[0] * lx + ext_B[1] * ly + ext_B[2] * lz

    if on_which.strip() == 'both':
        return (
            ext_B[0] * (lx + 2 * sx)
            + ext_B[1] * (ly + 2 * sy)
            + ext_B[2] * (lz + 2 * sz)
        )

    raise Exception("Unknown value of on_which", on_which)


def _umat_dense_to_sparse(umat):
    """
    Convert a dense rank-4 Coulomb tensor to a sparse flattened matrix.

    The flattening convention is

        row = lorb * norbs + korb
        col = jorb * norbs + iorb

    corresponding to tensor entry umat[lorb, korb, jorb, iorb].
    """
    umat = np.asarray(umat)

    if umat.ndim != 4:
        raise ValueError("dense umat must be a rank-4 tensor")

    norbs = umat.shape[0]
    if umat.shape != (norbs, norbs, norbs, norbs):
        raise ValueError("dense umat must have shape (n, n, n, n)")

    lorb, korb, jorb, iorb = np.nonzero(umat)

    rows = lorb * norbs + korb
    cols = jorb * norbs + iorb
    data = umat[lorb, korb, jorb, iorb]

    return sp.coo_matrix(
        (data, (rows, cols)),
        shape=(norbs * norbs, norbs * norbs),
        dtype=np.complex128
    ).tocsr()


def _embed_impurity_core_umat_sparse(umat_tmp, v_norb, c_norb, ntot_v):
    """
    Embed an impurity+core Coulomb tensor into full SIAM space sparsely.

    The input umat_tmp is the dense tensor for the compact impurity+core
    orbital space of size v_norb + c_norb. The returned object is a sparse
    flattened matrix for the full SIAM space of size ntot_v + c_norb.

    No dense full-space rank-4 tensor is allocated.
    """
    umat_tmp = np.asarray(umat_tmp)

    nsmall = v_norb + c_norb
    if umat_tmp.shape != (nsmall, nsmall, nsmall, nsmall):
        raise ValueError(
            "umat_tmp has shape {}, expected {}".format(
                umat_tmp.shape, (nsmall, nsmall, nsmall, nsmall)
            )
        )

    ntot = ntot_v + c_norb
    index_map = np.array(
        list(range(v_norb)) + [ntot_v + i for i in range(c_norb)],
        dtype=int
    )

    a, b, c, d = np.nonzero(umat_tmp)

    lorb = index_map[a]
    korb = index_map[b]
    jorb = index_map[c]
    iorb = index_map[d]

    rows = lorb * ntot + korb
    cols = jorb * ntot + iorb
    data = umat_tmp[a, b, c, d]

    return sp.coo_matrix(
        (data, (rows, cols)),
        shape=(ntot * ntot, ntot * ntot),
        dtype=np.complex128
    ).tocsr()


def _embed_impurity_core_umat(umat_tmp, v_norb, c_norb, ntot_v):
    """
    Embed an impurity+core Coulomb tensor into the full SIAM orbital space.

    The bath orbitals do not carry local Coulomb interactions in this SIAM
    representation, so only impurity and core indices are populated.
    """
    ntot = ntot_v + c_norb
    umat = np.zeros((ntot, ntot, ntot, ntot), dtype=complex)

    idx = list(range(v_norb)) + [ntot_v + i for i in range(c_norb)]

    for i in range(v_norb + c_norb):
        for j in range(v_norb + c_norb):
            for k in range(v_norb + c_norb):
                for m in range(v_norb + c_norb):
                    umat[idx[i], idx[j], idx[k], idx[m]] = umat_tmp[i, j, k, m]

    return umat


def _expand_broadening(gamma, n, name):
    """Return gamma as a length-n float array."""
    out = np.empty(n, dtype=float)
    if np.isscalar(gamma):
        out[:] = gamma
    else:
        gamma = np.asarray(gamma, dtype=float)
        if gamma.shape != (n,):
            raise ValueError("{} must be scalar or have shape ({},)".format(name, n))
        out[:] = gamma
    return out
