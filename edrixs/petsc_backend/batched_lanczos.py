"""Batched energy-loss Lanczos on PETSc matrices (the RIXS final-state solver of
``rixs(method="msbicg")``).

The final-state Hamiltonian ``H_i`` is the same for every incident energy; only
the emitted seed ``s(omega)`` changes. Every seed of an incident batch is
advanced in the same loop, using one SLEPc ``BV.matMult`` call per step.

Every column is still an independent Lanczos run with its own alpha and beta.
The recurrence and the lucky-breakdown rule follow
:func:`edrixs.petsc_backend.lanczos.lanczos_tridiagonal`; the column dot products
and norms are global reductions over the MPI processes. The spectra come from
:func:`continued_fraction_spectra`, the continued fraction of
``get_spectra_from_poles`` evaluated for all seeds at once.
"""

from __future__ import annotations

import numpy as np

from .msbicg import column


__all__ = ['batched_lanczos_distributed', 'continued_fraction_spectra']


def batched_lanczos_distributed(ops, seeds, m):
    """Independent Lanczos runs of ``ops.H`` for every column of ``seeds``.

    Parameters
    ----------
    ops : DistributedOps
        Operations for the (centered) final-state Hamiltonian ``ops.H``.
    seeds : SLEPc.BV
        Distributed seeds, overwritten during iteration. A zero seed
        produces a single pole of zero weight.
    m : int
        Maximum Krylov dimension (clipped to the global dimension).

    Returns
    -------
    alphas, betas, npoles, norms
        ``alphas`` (k, m) and ``betas`` (k, m-1) Lanczos coefficients, ``npoles``
        (k,) the number of valid steps of each run, ``norms`` (k,) the squared
        seed norms. Identical on every process.
    """
    k = seeds.getSizes()[1]
    m = min(int(m), ops.nglobal)
    if m < 1:
        raise ValueError("m must be a positive integer")
    seed_norms = np.array([seeds.normColumn(i) for i in range(k)])
    live = seed_norms != 0
    alphas = np.zeros((k, m))
    betas = np.zeros((k, m - 1))
    npoles = np.where(live, m, 1)
    V = seeds
    for i in np.flatnonzero(live):
        V.scaleColumn(i, 1 / seed_norms[i])
    with ops.block(k) as previous, ops.block(k) as W:
        for j in range(m):
            if not np.any(live):
                break
            V.matMult(ops.H, W)
            for i in np.flatnonzero(live):
                with column(W, i) as w, column(V, i) as v:
                    if j:
                        with column(previous, i) as old:
                            w.axpy(-betas[i, j - 1], old)
                    alphas[i, j] = w.dot(v).real
                    w.axpy(-alphas[i, j], v)
                if j + 1 == m:
                    continue
                beta = W.normColumn(i)
                if beta == 0:
                    live[i] = False
                    npoles[i] = j + 1
                else:
                    betas[i, j] = beta
                    W.scaleColumn(i, 1 / beta)
            previous, V, W = V, W, previous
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
