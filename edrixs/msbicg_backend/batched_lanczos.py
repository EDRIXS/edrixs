"""Batched energy-loss Lanczos on PETSc matrices (the RIXS final-state solver of
``rixs_msbicg``).

The final-state Hamiltonian ``H_i`` is the same for every incident energy; only
the emitted seed ``s(omega)`` changes. Every seed of an incident batch is
advanced in the same loop, and each step is ONE PETSc ``MatMatMult`` of ``H_i``
with a dense block holding all seeds (instead of one ``MatMult`` per seed and
per step).

Every column is still an independent Lanczos run with its own alpha and beta.
The recurrence and the lucky-breakdown rule follow
:func:`edrixs.petsc_backend.lanczos.lanczos_tridiagonal`; the column dot products
and norms are global reductions over the MPI processes. The spectra come from
:func:`continued_fraction_spectra`, the continued fraction of
``get_spectra_from_poles`` evaluated for all seeds at once.
"""

from __future__ import annotations

import numpy as np


__all__ = ['batched_lanczos_distributed', 'continued_fraction_spectra']


def batched_lanczos_distributed(ops, S, m):
    """Independent Lanczos runs of ``ops.H`` for every column of the local block ``S``.

    Parameters
    ----------
    ops : DistributedOps
        Operations for the (centered) final-state Hamiltonian ``ops.H``.
    S : (nlocal, k) complex array
        Local rows of the seed vectors, one per column; every column must have
        nonzero global norm.
    m : int
        Maximum Krylov dimension (clipped to the global dimension).

    Returns
    -------
    alphas, betas, npoles, norms
        ``alphas`` (k, m) and ``betas`` (k, m-1) Lanczos coefficients, ``npoles``
        (k,) the number of valid steps of each run, ``norms`` (k,) the squared
        seed norms. Identical on every process.
    """
    S = np.asarray(S)
    if S.ndim != 2 or S.shape[0] != ops.nlocal:
        raise ValueError("S must have shape (local rows of H, k)")
    k = S.shape[1]
    m = min(int(m), ops.nglobal)
    if m < 1:
        raise ValueError("m must be a positive integer")
    seed_norms = ops.col_norms(S)
    if np.any(seed_norms == 0):
        raise ValueError("every seed must have nonzero norm")

    V = np.asfortranarray(S.astype(complex) / seed_norms)
    V_old = np.zeros_like(V)
    alphas = np.zeros((k, m))
    betas = np.zeros((k, max(m - 1, 0)))
    npoles = np.full(k, m)
    live = np.ones(k, dtype=bool)

    for j in range(m):
        W = ops.matmat(V)                                # one product for all seeds
        if j > 0:
            W -= betas[:, j - 1] * V_old
        alpha = ops.col_dots(V, W).real
        alphas[live, j] = alpha[live]
        W -= alpha * V
        if j == m - 1:
            break
        beta = ops.col_norms(W)
        stopped = live & (beta == 0)                     # lucky breakdown of a column
        npoles[stopped] = j + 1
        live &= ~stopped
        if not np.any(live):
            break
        betas[live, j] = beta[live]
        V_old = V
        V = np.asfortranarray(np.where(live, W / np.where(live, beta, 1.0), 0.0))
    return alphas, betas, npoles, seed_norms ** 2


def continued_fraction_spectra(alphas, betas, npoles, norms, x):
    """``-Im G(x) / pi`` for every Lanczos run, as in ``get_spectra_from_poles``.

    ``G(x) = norm / (x - a0 - b0^2 / (x - a1 - b1^2 / (x - a2 - ...)))``.

    Parameters
    ----------
    alphas, betas, npoles, norms
        Output of :func:`batched_lanczos_distributed`.
    x : (nloss,) complex array
        ``loss + 1j*gamma_f + E_i`` on the same energy reference as the
        Hamiltonian used for the Lanczos runs.

    Returns
    -------
    (k, nloss) float array
        Spectrum of each seed (without thermal weights).
    """
    k, m = alphas.shape
    x = np.asarray(x)
    tail = np.zeros((k, len(x)), dtype=complex)
    with np.errstate(divide='ignore', invalid='ignore'):     # rows past their npoles are discarded
        for j in range(m - 1, 0, -1):
            active = (j < npoles)[:, None]
            if not np.any(active):
                continue
            step = betas[:, j - 1, None]**2 / (x - alphas[:, j, None] - tail)
            tail = np.where(active, step, tail)
    return -(1.0 / (x - alphas[:, 0, None] - tail)).imag / np.pi * norms[:, None]
