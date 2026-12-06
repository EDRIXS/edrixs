"""MSBiCG RIXS calculation using PETSc operators."""

from __future__ import annotations

import numpy as np

from .._solvers_helpers import _expand_broadening, _group_rixs_incoming
from .petsc_backend import _rixs_polarization_vectors
from ..utils import boltz_dist
from .batched_lanczos import batched_lanczos_distributed, continued_fraction_spectra
from .msbicg import basis_block, column, matrix_checks, solve_distributed
from .msbicg_options import OPTIONS, validate_options

__all__ = ['rixs_msbicg_petsc']

# backend_kws name -> keyword of solve_distributed
_SOLVER_KEYS = {
    'mode': 'mode',
    'linsys_tol': 'atol',
    'linsys_maxiter': 'maxiter',
    'max_reseeds': 'max_reseeds',
    'breakdown_tol': 'breakdown_tol',
}


def _defaults(operation, backend_kws):
    kws = {name: option.default for name, option in OPTIONS[operation].items()}
    kws.update(validate_options(operation, backend_kws))
    return kws


def _record(result, **fields):
    """One diagnostics dictionary per MSBiCG recurrence (format of the SciPy backend)."""
    d = {'mode': result.mode, 'iterations': result.iterations, 'matvecs': result.matvecs,
         'acceptance': result.acceptance, 'max_estimated_absolute': float(np.max(result.estimated)),
         'passes': result.passes, 'estimated_absolute': result.estimated.tolist(),
         'true_absolute': result.true_absolute.tolist(),
         'max_true_absolute': float(np.max(result.true_absolute))}
    d.update(fields)
    return d


def rixs_msbicg_petsc(eval_i, evec_i, hmat_i, hmat_n, trans_op, ominc, eloss, *,
                      gamma_c=0.1, gamma_f=0.01, thin=1.0, thout=1.0, phi=0.0,
                      pol_type=None, temperature=1.0, scatter_axis=None,
                      skip_gs=False, return_poles=False, backend_kws=None):
    """
    Calculate RIXS with PETSc matrices, MSBiCG intermediate states and a batched
    Lanczos energy-loss scan.

    Arguments and the returned values are those of
    :func:`edrixs.petsc_backend.petsc_backend.rixs_petsc` (``evec_i`` is the
    list of PETSc ``Vec`` returned by ``ed``).

    backend_kws
        MSBiCG controls ``mode``, ``linsys_tol`` (absolute true residual of
        every intermediate state), ``linsys_maxiter`` (iterations per pass),
        ``max_reseeds``, ``seed`` (``'first'``, ``'central'``, ``'last'`` or a
        zero-based position within each batch of ``batch_size`` incident
        energies), ``breakdown_tol`` and ``batch_size``;
        ``nkryl``, the maximum Krylov dimension of the batched energy-loss
        Lanczos; and ``diagnostics``, a list that receives one record per
        recurrence.
        ``gamma_c`` must be positive.
    """
    if any(getattr(op, 'backend', None) != 'petsc' for op in (hmat_i, hmat_n, *trans_op)):
        raise ValueError("msbicg requires operators built with backend='petsc'")
    kws = _defaults('rixs', backend_kws)
    batch = kws['batch_size']
    seed = kws['seed']
    if not isinstance(seed, str) and seed >= batch:
        raise ValueError("seed={} must be less than batch_size={}; an integer seed is a "
                         "zero-based position within each batch".format(seed, batch))
    nkryl = kws['nkryl']
    diagnostics = kws['diagnostics']
    solver_opts = {argument: kws[name] for name, argument in _SOLVER_KEYS.items()}

    eval_i = np.asarray(eval_i, dtype=float)
    ominc = np.asarray(ominc, dtype=float)
    eloss = np.asarray(eloss, dtype=float)
    evec_i = list(evec_i)
    num_gs = len(evec_i)
    if len(eval_i) != num_gs:
        raise ValueError("len(eval_i) must equal len(evec_i)")
    ntrans = len(trans_op)
    if ntrans not in (3, 5):
        raise ValueError("len(trans_op) must be 3 for dipole or 5 for quadrupole transitions")
    if pol_type is None:
        pol_type = [('linear', 0, 'linear', 0)]
    scatter_axis = np.eye(3) if scatter_axis is None else np.asarray(scatter_axis, dtype=float)
    if scatter_axis.shape != (3, 3):
        raise ValueError("scatter_axis must have shape (3, 3)")

    ninc, nloss = len(ominc), len(eloss)
    gamma_core = np.asarray(_expand_broadening(gamma_c, ninc, 'gamma_c'), dtype=float)
    gamma_final = _expand_broadening(gamma_f, nloss, 'gamma_f')
    if np.any(gamma_core <= 0):
        raise ValueError("gamma_c must be positive for MSBiCG (Im z > 0)")

    polarizations = [
        _rixs_polarization_vectors(ntrans, thin, thout, phi,
                                   incoming_kind, alpha, outgoing_kind, beta, scatter_axis)
        for incoming_kind, alpha, outgoing_kind, beta in pol_type
    ]
    incoming_groups = _group_rixs_incoming(polarizations)

    energy_ref = min(eval_i, default=0.0)
    omega_ref = ominc[0] if ninc else 0.0
    relative_evals = eval_i - energy_ref
    weights = boltz_dist(relative_evals, temperature) if num_gs else np.zeros(0)

    spectrum = np.zeros((ninc, nloss, len(pol_type)))
    poles_all = [[{'eigval': [], 'npoles': [], 'norm': [], 'alpha': [], 'beta': []}
                  for _ in polarizations] for _ in range(ninc)]

    matrices = [None] * ntrans
    centered_n = centered_i = None
    rhs = None
    sol = term_i = None
    real_h = None
    try:
        def transition(index):
            if matrices[index] is None:
                matrices[index] = trans_op[index]()
            return matrices[index]

        for ig in range(num_gs):
            energy = relative_evals[ig]
            for igroup, (polvec_i, channels) in enumerate(incoming_groups):
                # Absorption: b = D_in |g>, common to every incident energy.
                for index, coefficient in enumerate(polvec_i):
                    if coefficient == 0:
                        continue
                    matrix = transition(index)
                    term = matrix.createVecLeft()
                    matrix.mult(evec_i[ig], term)
                    term.scale(coefficient)
                    if rhs is None:
                        rhs = term
                    else:
                        rhs.axpy(1.0, term)
                        term.destroy()
                has_source = rhs is not None and rhs.norm() != 0
                if has_source and centered_n is None:
                    centered_n = hmat_n()
                    centered_n.shift(-(energy_ref + omega_ref))
                    real_h = matrix_checks(centered_n)
                    sol = centered_n.createVecRight()

                for lo in range(0, ninc, batch):
                    hi = min(ninc, lo + batch)
                    X = None
                    if has_source:
                        shifts = (ominc[lo:hi] - omega_ref) + energy + 1j * gamma_core[lo:hi]
                        opts = dict(solver_opts, seed=(
                            seed if isinstance(seed, str) else min(seed, len(shifts) - 1)))
                        result = solve_distributed(centered_n, rhs, shifts, real_h=real_h, **opts)
                        X = result.values
                        if diagnostics is not None:
                            diagnostics.append(_record(
                                result, kind='intermediate', state=ig,
                                incoming_group=igroup, incident_start=lo))

                    for ip, polvec_f in channels:
                        if X is not None:
                            if centered_i is None:
                                centered_i = hmat_i()
                                centered_i.shift(-energy_ref)
                                term_i = centered_i.createVecRight()
                            with basis_block(centered_i, hi - lo) as seeds:
                                for j in range(hi - lo):
                                    sol.setArray(X[:, j])
                                    with column(seeds, j) as seed_vec:
                                        seed_vec.set(0)
                                        for index, coefficient in enumerate(np.conj(polvec_f)):
                                            if coefficient != 0:
                                                transition(index).multHermitian(sol, term_i)
                                                seed_vec.axpy(coefficient, term_i)
                                        if skip_gs:
                                            for g in evec_i:
                                                seed_vec.axpy(-seed_vec.dot(g), g)
                                alphas, betas, npoles, norms = batched_lanczos_distributed(
                                    centered_i, seeds, nkryl)
                            spectra = continued_fraction_spectra(
                                alphas, betas, npoles, norms, eloss + 1j * gamma_final + energy)
                            spectrum[lo:hi, :, ip] += weights[ig] * spectra
                        if return_poles:
                            for j in range(hi - lo):
                                if X is None:
                                    _append(poles_all[lo + j][ip], energy, np.zeros(1), np.empty(0), 0.)
                                else:
                                    count = npoles[j]
                                    _append(poles_all[lo + j][ip], energy, alphas[j, :count],
                                            betas[j, :count - 1], norms[j])

                if rhs is not None:
                    rhs.destroy()
                    rhs = None

        if return_poles:
            for incident_poles in poles_all:
                for poles in incident_poles:
                    poles['eigval'] = list(eval_i)
                    poles['alpha'] = [alpha + energy_ref if norm != 0 else alpha
                                      for alpha, norm in zip(poles['alpha'], poles['norm'])]
            return spectrum, poles_all
        return spectrum
    finally:
        for obj in [rhs, sol, term_i, centered_n, centered_i] + matrices:
            if obj is not None:
                obj.destroy()


def _append(poles, energy, alpha, beta, norm):
    poles['eigval'].append(energy)
    poles['npoles'].append(len(alpha))
    poles['norm'].append(norm)
    poles['alpha'].append(alpha)
    poles['beta'].append(beta)
