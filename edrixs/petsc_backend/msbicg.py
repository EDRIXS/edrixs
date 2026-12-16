"""Multi-shifted BiCG (MSBiCG) on row-distributed PETSc data.

Solves, for a whole family of complex energies ``z_k`` at once,

    (z_k I - H) x_k = b,        Im(z_k) > 0,

where ``H`` is a Hermitian PETSc ``Mat`` (AIJ, possibly distributed over MPI)
and ``b`` is a distributed PETSc ``Vec``.

Shift-dependent vectors are stored in SLEPc basis-vector blocks.
The seed recurrence uses PETSc vector operations.

Reference: P. Sharma, L. Xu, F. Xue and Y. Wang, Phys. Rev. B 112, 115113 (2025).
"""

from __future__ import annotations

from contextlib import ExitStack, contextmanager
from math import isfinite
from numbers import Integral
from types import SimpleNamespace

import numpy as np
from slepc4py import SLEPc

from .msbicg_options import validate_options

FLOATMIN = np.finfo(np.float64).tiny    # tiny positive lower bound in denominator checks
EPS = np.finfo(np.float64).eps          # detects an exhausted seed residual


def finite(z):
    return isfinite(z.real) and isfinite(z.imag)


def small(z, scale, tol):
    return not finite(z) or abs(z) <= tol * max(scale, FLOATMIN)


@contextmanager
def basis_block(H, width):
    """Allocate a distributed BV with the Hamiltonian's column layout."""
    bv = SLEPc.BV().create(comm=H.getComm())
    try:
        bv.setType(SLEPc.BV.Type.MAT)
        bv.setSizes(H.getSizes()[1], width)
        yield bv
    finally:
        bv.destroy()


@contextmanager
def _work_vectors(create, count):
    with ExitStack() as stack:
        vectors = []
        for _ in range(count):
            vec = create()
            stack.callback(vec.destroy)
            vectors.append(vec)
        yield vectors


@contextmanager
def column(bv, index):
    vec = bv.getColumn(index)
    try:
        yield vec
    finally:
        bv.restoreColumn(index, vec)


def matrix_checks(H, *, check_real=True):
    """Probe Hermiticity and, if requested, eligibility for the real recurrence.

    For standard normal real v, E[||Im(Hv)||²] = ||Im(H)||_F². Reuse the
    Hermiticity products so the probes need no access to matrix storage.
    Return False when the reality check is disabled for explicit BiCG.
    """
    hnorm = H.norm()
    if not np.isfinite(hnorm):
        raise ValueError("nonfinite H")
    rng = np.random.default_rng(1234 + H.getComm().getRank())
    real_h = check_real
    with _work_vectors(H.createVecRight, 3) as (u, v, product):
        n = u.getLocalSize()
        for _ in range(2):
            u.getArray()[:] = rng.standard_normal(n) + 1j * rng.standard_normal(n)
            v.getArray()[:] = rng.standard_normal(n)
            H.mult(v, product)
            lhs = product.dot(u)
            if real_h:
                # The next matvec overwrites product. Its norm is global under MPI.
                product.getArray().real.fill(0)
                real_h = product.norm() <= 1e-14 * hnorm
            H.mult(u, product)
            rhs = v.dot(product)
            if abs(lhs - rhs) > 1e-12 * max(hnorm, 1.0) * u.norm() * v.norm():
                raise ValueError("physical H must be Hermitian")
    return real_h


def _select_mode(real_h, b, mode):
    """Resolve a validated mode once for all batches sharing this source."""
    if mode == 'bicg':
        return mode
    if real_h:
        with _work_vectors(b.duplicate, 1) as (imag,):
            imag.getArray()[:] = b.getArray(readonly=True).imag
            if imag.norm() <= 1e-14 * max(b.norm(), FLOATMIN):
                return 'cocg'
    if mode == 'cocg':
        raise ValueError("cocg requires real symmetric H and a real source; "
                         "use bicg for complex inputs")
    return 'bicg'


def _ms_pass(H, b, z, values, directions, *, seed=0, mode='bicg', atol=1e-6, maxiter=1000, breakdown_tol=1e-14):
    """Advance the seed and all shifted systems with one reusable set of vectors."""
    ns = len(z)
    with _work_vectors(b.duplicate, 5 if mode == 'bicg' else 3) as vectors:
        r, p, v = vectors[:3]
        b.copy(r)
        b.copy(p)
        if mode == 'bicg':
            rt, pt = vectors[3:]
            b.copy(rt)
            b.copy(pt)
        # PETSc x.dot(y) conjugates y; COCG uses the bilinear transpose product.
        rho = r.dot(rt) if mode == 'bicg' else r.tDot(r)

        c, q = np.ones(ns, complex), np.ones(ns, complex)
        active = np.ones(ns, bool)
        bn = b.norm()
        est = np.full(ns, bn)
        for j in range(ns):
            with column(values, j) as x:
                x.set(0)
            directions.insertVec(j, b)

        aprev, bprev = 1.0 + 0j, 0.0 + 0j
        z0 = z[seed]
        iterations, matvecs, status = 0, 0, "maxiter"

        with np.errstate(all='ignore'):
            for iteration in range(1, maxiter + 1):
                rho_scale = rt.norm() * r.norm() if mode == 'bicg' else r.norm() ** 2
                if small(rho, rho_scale, breakdown_tol):
                    status = "rho_breakdown"
                    break
                H.mult(p, v)
                matvecs += 1
                v.axpby(z0, -1, p)
                den = v.dot(pt) if mode == 'bicg' else p.tDot(v)
                den_scale = (pt.norm() if mode == 'bicg' else p.norm()) * v.norm()
                if small(den, den_scale, breakdown_tol):
                    status = "alpha_breakdown"
                    break
                alpha = rho / den
                r.axpy(-alpha, v)
                rnorm = r.norm()
                if not np.isfinite(rnorm):
                    status = "nonfinite_residual"
                    break
                if mode == 'bicg':
                    H.mult(pt, v)
                    matvecs += 1
                    v.axpby(np.conj(z0), -1, pt)
                    rt.axpy(-np.conj(alpha), v)
                    rhonew = r.dot(rt)
                else:
                    rhonew = r.tDot(r)
                beta = rhonew / rho
                if not finite(alpha) or not finite(beta):
                    status = "nonfinite_coefficients"
                    break

                feedback = alpha * bprev / aprev

                k = np.flatnonzero(active)
                shift_term, feedback_term = alpha * (z[k] - z0), feedback * (1 - q[k])
                d = 1 + shift_term + feedback_term
                scale = 1 + np.abs(shift_term) + np.abs(feedback_term)
                ratio = 1 / d
                cn = c[k] * ratio
                ak, bk = alpha * ratio, beta * ratio ** 2
                bad = ~np.isfinite(d) | (np.abs(d) <= breakdown_tol * np.maximum(scale, FLOATMIN))
                bad |= ~(np.isfinite(cn) & np.isfinite(ak) & np.isfinite(bk))
                if np.any(bad):
                    active[k[bad]] = False
                    est[k[bad]] = np.inf
                    good = ~bad
                    k, ratio, cn, ak, bk = k[good], ratio[good], cn[good], ak[good], bk[good]
                for j, kk in enumerate(k):
                    with column(directions, kk) as pk, column(values, kk) as xk:
                        xk.axpy(ak[j], pk)
                        pk.scale(bk[j])
                        pk.axpy(cn[j], r)
                c[k], q[k] = cn, ratio
                new_est = np.abs(cn) * rnorm
                new_est[~np.isfinite(new_est)] = np.inf
                est[k] = new_est
                active[k[new_est <= atol]] = False
                iterations = iteration
                if not np.any(active):
                    status = "estimated_converged" if np.all(est <= atol) else "shift_breakdown"
                    break
                if rnorm <= EPS * bn:
                    status = "seed_exhausted"
                    break
                p.axpby(1, beta, r)
                if mode == 'bicg':
                    pt.axpby(1, np.conj(beta), rt)
                rho = rhonew
                aprev, bprev = alpha, beta
    return SimpleNamespace(estimated=est, iterations=iterations,
                           matvecs=matvecs, status=status)


def _seed_position(seed, nshifts):
    """Zero-based position of the seed among ``nshifts`` shifts."""
    named = {'first': 0, 'central': (nshifts - 1) // 2, 'last': nshifts - 1}
    if isinstance(seed, str) and seed in named:
        return named[seed]
    if isinstance(seed, Integral) and not isinstance(seed, bool) and 0 <= seed < nshifts:
        return int(seed)
    raise ValueError("seed must be 'first', 'central', 'last' or an integer "
                     "0 <= seed < len(shifts); got {!r}".format(seed))


def solve_distributed(H, b, shifts, *, real_h, seed='central', mode='auto', atol=1e-10,
                      maxiter=3000, max_reseeds=5, breakdown_tol=1e-14):
    """MSBiCG with reseeding for the distributed PETSc source vector ``b``.

    Every shift is accepted only on its recomputed true absolute residual
    ``||b - (z_k I - H) x_k|| <= atol``. Returns local solution rows in
    ``result.values`` (one column per shift).

    ``seed`` selects the shift that drives the first pass: ``'first'``,
    ``'central'`` or ``'last'`` in the order of ``shifts``, or a zero-based
    index into ``shifts``. Each reseeding pass uses the unresolved shift with
    the largest true residual instead.
    """
    validate_options('rixs', {
        'mode': mode, 'linsys_tol': atol, 'linsys_maxiter': maxiter,
        'max_reseeds': max_reseeds, 'breakdown_tol': breakdown_tol,
    })
    return _solve_batch(H, b, shifts, mode=_select_mode(real_h, b, mode), seed=seed,
                        atol=atol, maxiter=maxiter, max_reseeds=max_reseeds,
                        breakdown_tol=breakdown_tol)


def _solve_batch(H, b, shifts, *, mode, seed, atol, maxiter, max_reseeds, breakdown_tol):
    """Solve one shift batch with validated options and a resolved recurrence."""
    z = np.asarray(shifts, dtype=complex).reshape(-1)
    if not (len(z) > 0 and np.all(np.isfinite(z)) and np.all(np.imag(z) > 0)):
        raise ValueError("shifts must be finite, nonempty, with Im(z)>0")
    first_seed = _seed_position(seed, len(z))
    ns = len(z)
    values = np.zeros((b.getLocalSize(), ns), complex, order='F')
    estimates, residuals = np.full(ns, np.inf), np.full(ns, np.inf)
    passes, iterations, matvecs = [], 0, 0
    bn = b.norm()
    if bn <= atol:
        return SimpleNamespace(values=values, estimated=np.full(ns, bn), true_absolute=np.full(ns, bn),
                               iterations=0, matvecs=0, mode=mode, passes=passes,
                               acceptance="true_residual")
    for attempt in range(0, max_reseeds + 1):
        unresolved = np.flatnonzero(residuals > atol)
        if len(unresolved) == 0:
            break
        local_seed = first_seed if attempt == 0 else int(np.argmax(residuals[unresolved]))
        width = len(unresolved)
        with basis_block(H, width) as X, basis_block(H, width) as work:
            pass_ = _ms_pass(H, b, z[unresolved], X, work, seed=local_seed,
                             mode=mode, atol=0.1 * atol, maxiter=maxiter,
                             breakdown_tol=breakdown_tol)
            X.matMult(H, work)
            true = np.empty(width)
            for j, index in enumerate(unresolved):
                with column(work, j) as residual, column(X, j) as solution:
                    values[:, index] = solution.getArray(readonly=True)
                    residual.axpy(-z[index], solution)
                    residual.axpy(1, b)
                true[j] = work.normColumn(j)
        estimates[unresolved] = pass_.estimated
        iterations += pass_.iterations
        matvecs += pass_.matvecs
        true[~np.isfinite(true)] = np.inf
        residuals[unresolved] = true
        matvecs += len(unresolved)
        passes.append({"attempt": attempt, "seed_index": int(unresolved[local_seed]),
                       "nshifts": len(unresolved), "iterations": pass_.iterations,
                       "recurrence_matvecs": pass_.matvecs, "status": pass_.status})
    if not np.all(residuals <= atol):
        raise RuntimeError(
            "MSBiCG failed true residual acceptance: worst={}, atol={}; passes={}".format(
                np.max(residuals), atol, passes))
    return SimpleNamespace(values=values, estimated=estimates, true_absolute=residuals,
                           iterations=iterations, matvecs=matvecs, mode=mode,
                           passes=passes, acceptance="true_residual")
