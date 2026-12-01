"""Multi-shifted BiCG (MSBiCG) on row-distributed PETSc data.

Solves, for a whole family of complex energies ``z_k`` at once,

    (z_k I - H) x_k = b,        Im(z_k) > 0,

where ``H`` is a Hermitian PETSc ``Mat`` (AIJ, possibly distributed over MPI)
and ``b`` is given by the local rows of a PETSc ``Vec``.

Shift-dependent vectors are stored in SLEPc basis-vector blocks.
The seed recurrence uses local arrays and global scalar reductions.

Reference: P. Sharma, L. Xu, F. Xue and Y. Wang, Phys. Rev. B 112, 115113 (2025).
"""

from __future__ import annotations

from contextlib import contextmanager
from math import isfinite
from types import SimpleNamespace

import numpy as np
from slepc4py import SLEPc

FLOATMIN = np.finfo(np.float64).tiny    # tiny positive lower bound in denominator checks
EPS = np.finfo(np.float64).eps          # detects an exhausted seed residual


def finite(z):
    return isfinite(z.real) and isfinite(z.imag)


def small(z, scale, tol):
    return not finite(z) or abs(z) <= tol * max(scale, FLOATMIN)


__all__ = ['DistributedOps', 'solve_distributed', 'matrix_checks']


class DistributedOps:
    """Global operations for vectors held as local rows of the layout of ``H``."""

    def __init__(self, H):
        self.H = H
        self.comm = H.getComm()
        self.size = self.comm.getSize()
        self.mpi = self.comm.tompi4py() if self.size > 1 else None
        self.rank = self.mpi.Get_rank() if self.mpi is not None else 0
        self.x = H.createVecRight()
        self.y = H.createVecLeft()
        self.nlocal = self.x.getLocalSize()
        self.nglobal = self.x.getSize()

    def destroy(self):
        self.x.destroy()
        self.y.destroy()

    def allsum(self, partials):
        partials = np.ascontiguousarray(partials)
        if self.mpi is None:
            return partials
        total = np.empty_like(partials)
        self.mpi.Allreduce(partials, total)
        return total

    def allmax(self, value):
        if self.mpi is None:
            return float(value)
        from mpi4py import MPI
        total = np.empty(1)
        self.mpi.Allreduce(np.array([value], dtype=float), total, op=MPI.MAX)
        return float(total[0])

    def dot(self, x, y):                      # x^dagger y
        return complex(self.allsum(np.vdot(x, y))[0])

    def tdot(self, x, y):                     # x^T y
        return complex(self.allsum(np.sum(x * y))[0])

    def norm(self, x):
        return float(np.sqrt(self.allsum(np.vdot(x, x).real)[0]))

    def matvec(self, p):
        self.x.setArray(p)
        self.H.mult(self.x, self.y)
        return self.y.getArray(readonly=True).copy()

    @contextmanager
    def block(self, width):
        """Allocate a distributed BV with the Hamiltonian's vector layout."""
        bv = SLEPc.BV().create(comm=self.comm)
        try:
            bv.setType(SLEPc.BV.Type.MAT)
            bv.setSizesFromVec(self.x, width)
            yield bv
        finally:
            bv.destroy()


@contextmanager
def column(bv, index):
    vec = bv.getColumn(index)
    try:
        yield vec
    finally:
        bv.restoreColumn(index, vec)


# check to see if the Hamiltonian is suitable for msbicg algorithm
def matrix_checks(ops):
    """Hermiticity (random probe test) and whether ``H`` is real.

    Hermiticity is checked with two random probe pairs, ``<u, H v> == <H u, v>``,
    which needs only products with ``H`` (no transpose of a large distributed Mat).
    """
    H = ops.H
    hnorm = H.norm()
    rng = np.random.default_rng(1234 + ops.rank)
    for _ in range(2):
        u = rng.standard_normal(ops.nlocal) + 1j * rng.standard_normal(ops.nlocal)
        v = rng.standard_normal(ops.nlocal) + 1j * rng.standard_normal(ops.nlocal)
        lhs = ops.dot(u, ops.matvec(v))
        rhs = ops.dot(ops.matvec(u), v)
        if abs(lhs - rhs) > 1e-12 * max(hnorm, 1.0) * ops.norm(u) * ops.norm(v):
            raise ValueError("physical H must be Hermitian")
    _, _, values = H.getValuesCSR()            # local rows only
    if ops.allmax(0.0 if np.all(np.isfinite(values)) else 1.0) != 0.0:
        raise ValueError("nonfinite H")
    imag_max = ops.allmax(np.max(np.abs(np.imag(values)), initial=0.0))
    return imag_max <= 1e-14 * max(hnorm, 1.0)


def _select_mode(real_h, b, ops, mode):
    if mode not in ('auto', 'bicg', 'cocg'):
        raise ValueError("mode must be auto, bicg, or cocg")
    real_b = ops.norm(np.imag(b)) <= 1e-14 * max(ops.norm(b), FLOATMIN)
    if mode == 'cocg' and not (real_h and real_b):
        raise ValueError("cocg requires real symmetric H and a real source; "
                         "use bicg for complex inputs")
    return ('cocg' if real_h and real_b else 'bicg') if mode == 'auto' else mode


def _ms_pass(ops, b, z, values, directions, *, seed=1, mode='bicg', atol=1e-6, maxiter=1000, breakdown_tol=1e-14):
    """One MSBiCG pass (full-vector mode): vectors are local rows, scalars global."""
    ns = len(z)
    r, p = b.copy(), b.copy()
    empty = np.zeros(0, complex)
    rt, pt = (b.copy(), b.copy()) if mode == 'bicg' else (empty, empty)
    rho = ops.dot(rt, r) if mode == 'bicg' else ops.tdot(r, r)

    c, q = np.ones(ns, complex), np.ones(ns, complex)
    active = np.ones(ns, bool)
    est = np.full(ns, ops.norm(b))
    ops.x.setArray(b)
    for j in range(ns):
        with column(values, j) as x:
            x.set(0)
        directions.insertVec(j, ops.x)

    bn = ops.norm(b)
    aprev, bprev = 1.0 + 0j, 0.0 + 0j
    z0 = z[seed - 1]
    iterations, matvecs, status = 0, 0, "maxiter"

    with np.errstate(all='ignore'):
        for iteration in range(1, maxiter + 1):
            rho_scale = ops.norm(rt) * ops.norm(r) if mode == 'bicg' else ops.norm(r) ** 2
            if small(rho, rho_scale, breakdown_tol):
                status = "rho_breakdown"
                break
            hp = ops.matvec(p)
            matvecs += 1
            v = z0 * p - hp
            den = ops.dot(pt, v) if mode == 'bicg' else ops.tdot(p, v)
            den_scale = (ops.norm(pt) if mode == 'bicg' else ops.norm(p)) * ops.norm(v)
            if small(den, den_scale, breakdown_tol):
                status = "alpha_breakdown"
                break
            alpha = rho / den
            rn = r - alpha * v  # residual update
            if ops.allmax(0.0 if np.all(np.isfinite(rn)) else 1.0) != 0.0:
                status = "nonfinite_residual"
                break
            if mode == 'bicg':
                ht = ops.matvec(pt)
                matvecs += 1
                vt = np.conj(z0) * pt - ht
                rtn = rt - np.conj(alpha) * vt
                rhonew = ops.dot(rtn, rn)
            else:
                rhonew = ops.tdot(rn, rn)
            beta = rhonew / rho
            if not finite(alpha) or not finite(beta):
                status = "nonfinite_coefficients"
                break

            wr = rn
            rnorm = ops.norm(rn)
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
            ops.x.setArray(wr)
            for j, kk in enumerate(k):
                with column(directions, kk) as pk, column(values, kk) as xk:
                    xk.axpy(ak[j], pk)
                    pk.scale(bk[j])
                    pk.axpy(cn[j], ops.x)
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
            p = rn + beta * p
            if mode == 'bicg':
                pt = rtn + np.conj(beta) * pt
                rt = rtn
            r, rho = rn, rhonew
            aprev, bprev = alpha, beta
    return SimpleNamespace(estimated=est, iterations=iterations,
                           matvecs=matvecs, status=status)


def solve_distributed(ops, b, shifts, *, real_h, seed=0, mode='auto', atol=1e-10,
                      maxiter=3000, max_reseeds=5, breakdown_tol=1e-14):
    """MSBiCG with reseeding for the local rows ``b`` of a distributed source.

    Every shift is accepted only on its recomputed true absolute residual
    ``||b - (z_k I - H) x_k|| <= atol``. Returns local solution rows in
    ``result.values`` (one column per shift).
    """
    b = np.asarray(b, dtype=complex).reshape(-1)
    z = np.asarray(shifts, dtype=complex).reshape(-1)
    if not (len(z) > 0 and np.all(np.isfinite(z)) and np.all(np.imag(z) > 0)):
        raise ValueError("shifts must be finite, nonempty, with Im(z)>0")
    if not np.isfinite(atol) or atol <= 0:
        raise ValueError("atol must be finite and positive")
    if not (maxiter > 0 and max_reseeds >= 0):
        raise ValueError("invalid iteration/reseed limits")
    if not 0 <= seed <= len(z):
        raise ValueError("seed must be 0 (middle) or a 1-based shift index")
    selected = _select_mode(real_h, b, ops, mode)
    ns = len(z)
    values = np.zeros((len(b), ns), complex, order='F')
    estimates, residuals = np.full(ns, np.inf), np.full(ns, np.inf)
    passes, iterations, matvecs = [], 0, 0
    bn = ops.norm(b)
    if bn <= atol:
        return SimpleNamespace(values=values, estimated=np.full(ns, bn), true_absolute=np.full(ns, bn),
                               iterations=0, matvecs=0, mode=selected, passes=passes,
                               acceptance="true_residual")
    for attempt in range(0, max_reseeds + 1):
        unresolved = np.flatnonzero(residuals > atol)
        if len(unresolved) == 0:
            break
        local_seed = ((-(-len(unresolved) // 2) if seed == 0 else seed) if attempt == 0
                      else int(np.argmax(residuals[unresolved])) + 1)
        width = len(unresolved)
        with ops.block(width) as X, ops.block(width) as work:
            pass_ = _ms_pass(ops, b, z[unresolved], X, work, seed=local_seed,
                             mode=selected, atol=0.1 * atol, maxiter=maxiter,
                             breakdown_tol=breakdown_tol)
            X.matMult(ops.H, work)
            ops.x.setArray(b)
            true = np.empty(width)
            for j, index in enumerate(unresolved):
                with column(work, j) as residual, column(X, j) as solution:
                    values[:, index] = solution.getArray(readonly=True)
                    residual.axpy(-z[index], solution)
                    residual.axpy(1, ops.x)
                true[j] = work.normColumn(j)
        estimates[unresolved] = pass_.estimated
        iterations += pass_.iterations
        matvecs += pass_.matvecs
        true[~np.isfinite(true)] = np.inf
        residuals[unresolved] = true
        matvecs += len(unresolved)
        passes.append({"attempt": attempt, "seed_index": int(unresolved[local_seed - 1]) + 1,
                       "nshifts": len(unresolved), "iterations": pass_.iterations,
                       "recurrence_matvecs": pass_.matvecs, "status": pass_.status})
    if not np.all(residuals <= atol):
        raise RuntimeError(
            "MSBiCG failed true residual acceptance: worst={}, atol={}; passes={}".format(
                np.max(residuals), atol, passes))
    return SimpleNamespace(values=values, estimated=estimates, true_absolute=residuals,
                           iterations=iterations, matvecs=matvecs, mode=selected,
                           passes=passes, acceptance="true_residual")
