"""MSBiCG RIXS checks; PETSc cases also support MPI pytest runs."""
from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose

import edrixs
from edrixs.petsc_backend.msbicg_options import validate_options
from operator_factories import operator_factory, operator_factories
from test_rixs_solve_reuse import problem


def test_options_and_operator_validation():
    assert validate_options('rixs', {'seed': 0, 'batch_size': 3}) == {'seed': 0, 'batch_size': 3}
    assert validate_options('rixs', {'linsys_tol': 2.}) == {'linsys_tol': 2.}
    for seed in ('first', 'central', 'last', 0, 5):
        assert validate_options('rixs', {'seed': seed}) == {'seed': seed}
    for bad in ({'unknown': 1}, {'batch_size': 0}, {'linsys_tol': 0},
                {'mode': 'bad'}, {'diagnostics': ()}, {'max_reseeds': -1},
                {'seed': 'middle'}, {'seed': -1}, {'seed': True}, {'seed': 1.5}):
        with pytest.raises((TypeError, ValueError)):
            validate_options('rixs', bad)
    with pytest.raises(ValueError, match='petsc'):
        edrixs.rixs([], [], None, None, [], [], [], method='msbicg')
    petsc = operator_factory(np.eye(2), 'petsc')
    for method in ('pminres', 'msbicg'):
        with pytest.raises(ValueError, match='petsc'):
            edrixs.rixs([], [], petsc, petsc, [petsc, petsc, operator_factory(np.eye(2))],
                        [], [], method=method)


def test_matrix_probes_without_csr():
    PETSc = pytest.importorskip('petsc4py.PETSc')
    from edrixs.petsc_backend.msbicg import matrix_checks, solve_distributed

    h = PETSc.Mat().createAIJ((4, 4), comm=PETSc.COMM_WORLD)
    h.setUp()
    lo, hi = h.getOwnershipRange()
    # Only the second rank owns the imaginary entries in a two-rank run.
    for row in range(lo, hi):
        h[row, row] = row + 1
        if row == 2:
            h[2, 3] = 1j
        if row == 3:
            h[3, 2] = -1j
    h.assemble()
    b = h.createVecRight()
    try:
        # Expose only the operations needed by the probes.
        probe = SimpleNamespace(norm=h.norm, getComm=h.getComm,
                                createVecRight=h.createVecRight, mult=h.mult)
        real_h = matrix_checks(probe)
        assert not real_h
        b.set(1.)
        assert solve_distributed(h, b, [1j], real_h=real_h).mode == 'bicg'
        with pytest.raises(ValueError, match='real symmetric'):
            solve_distributed(h, b, [1j], real_h=real_h, mode='cocg')
        if lo <= 3 < hi:
            h[3, 2] = 1j
        h.assemble()
        with pytest.raises(ValueError, match='Hermitian'):
            matrix_checks(probe, check_real=False)
    finally:
        b.destroy()
        h.destroy()


@pytest.mark.parametrize('skip_gs', [False, True])
@pytest.mark.parametrize('batch', [1, 2])
def test_msbicg_matches_petsc(skip_gs, batch):
    PETSc = pytest.importorskip('petsc4py.PETSc')
    energies, vectors, hi, hn, transitions, ominc, eloss = problem(3)
    ominc = [*ominc, 2.4]  # Include a partial final batch when batch_size=2.
    objects = []

    def matrix(array):
        m = PETSc.Mat().createAIJ(array.shape, comm=PETSc.COMM_WORLD)
        objects.append(m)
        m.setUp()
        lo, hi = m.getOwnershipRange()
        for row in range(lo, hi):
            m.setValues(row, np.arange(array.shape[1], dtype=PETSc.IntType), array[row])
        m.assemble()
        return m

    try:
        initial, intermediate = matrix(hi), matrix(hn)
        ops = [matrix(t) for t in transitions]
        states = []
        for col in vectors.T:
            v = initial.createVecRight()
            objects.append(v)
            lo, hi = v.getOwnershipRange()
            v.getArray()[:] = col[lo:hi]
            states.append(v)
        args = (energies, states, operator_factory(initial, 'petsc'),
                operator_factory(intermediate, 'petsc'), operator_factories(ops, 'petsc'),
                ominc, eloss)
        for method in ('pminres', 'msbicg'):
            with pytest.raises(ValueError, match='scatter_axis'):
                edrixs.rixs(*args, method=method, scatter_axis=np.eye(2))
            empty = edrixs.rixs([], [], *args[2:], method=method)
            assert_allclose(empty, np.zeros((len(ominc), len(eloss), 1)))
        opts = dict(gamma_c=[.125, .25, .2], gamma_f=np.full(len(eloss), .05),
                    pol_type=[('left', 0., 'right', 0.), ('left', 0., 'linear', .4)],
                    temperature=3000., skip_gs=skip_gs, return_poles=True)
        diagnostics = []
        actual, poles = edrixs.rixs(
            *args, **opts, method='msbicg',
            backend_kws={'nkryl': 4, 'batch_size': batch, 'linsys_tol': 1e-12,
                         'diagnostics': diagnostics})
        expected, expected_poles = edrixs.rixs(
            *args, **opts, method='pminres' if batch == 1 else 'gmres',
            backend_kws={'nkryl': 4, 'linsys_tol': 1e-12})
        assert_allclose(actual, expected, rtol=1e-8, atol=1e-9)
        assert len(poles) == len(expected_poles) == len(ominc)
        for incident, channels in enumerate(poles):
            for channel, pole in enumerate(channels):
                reconstructed = edrixs.get_spectra_from_poles(
                    pole, eloss, np.full(len(eloss), .05), 3000.)
                assert_allclose(reconstructed, actual[incident, :, channel], rtol=1e-8, atol=1e-9)
        assert diagnostics and max(d['max_true_absolute'] for d in diagnostics) < 1e-12
        # An integer seed is a position within each batch, clamped for the
        # shorter final batch; batch_size - 1 therefore always seeds the last.
        for seed in ('first', 'last', batch - 1):
            records = []
            seeded, _ = edrixs.rixs(
                *args, **opts, method='msbicg',
                backend_kws={'nkryl': 4, 'batch_size': batch, 'linsys_tol': 1e-12,
                             'seed': seed, 'diagnostics': records})
            assert_allclose(seeded, expected, rtol=1e-8, atol=1e-9)
            assert records
            for record in records:
                nshifts = min(batch, len(ominc) - record['incident_start'])
                expected_seed = 0 if seed == 'first' else nshifts - 1
                assert record['passes'][0]['seed_index'] == expected_seed
        with pytest.raises(ValueError, match='batch_size'):
            edrixs.rixs(*args, method='msbicg', backend_kws={'batch_size': batch, 'seed': batch})
        with pytest.raises(ValueError, match='gamma_c'):
            edrixs.rixs(*args, method='msbicg', gamma_c=0)
        with pytest.raises(RuntimeError, match='residual'):
            edrixs.rixs(*args, method='msbicg',
                        backend_kws={'linsys_maxiter': 1, 'max_reseeds': 0, 'linsys_tol': 1e-14})
        with pytest.raises(ValueError, match='Conflicting'):
            edrixs.rixs(*args, method='msbicg', backend_kws={'ksp_type': 'gmres'})
    finally:
        for obj in reversed(objects):
            obj.destroy()


def test_absolute_residual_and_independent_lanczos_columns():
    PETSc = pytest.importorskip('petsc4py.PETSc')
    from edrixs.petsc_backend.batched_lanczos import batched_lanczos_distributed
    from edrixs.petsc_backend.msbicg import basis_block, column, solve_distributed

    diagonal = np.array([1., 2., 4., 8.])
    h = PETSc.Mat().createAIJ((4, 4), comm=PETSc.COMM_WORLD)
    h.setUp()
    lo, hi = h.getOwnershipRange()
    for row in range(lo, hi):
        h[row, row] = diagonal[row]
    h.assemble()
    b = h.createVecRight()
    residual_vec = b.duplicate()
    try:
        shifts = np.array([1j, 2+1j])
        b.set(1j)
        with pytest.raises(ValueError, match='real source'):
            solve_distributed(h, b, shifts, real_h=True, mode='cocg')
        for invalid in ({'mode': 'bad'}, {'atol': 0.}, {'maxiter': 0}, {'max_reseeds': -1}):
            with pytest.raises(ValueError):
                solve_distributed(h, b, shifts, real_h=True, **invalid)
        for scale, atol in [(0, 1.), (.25, 1.), (.25, 1e-10), (100., 1e-8)]:
            b.set(scale)
            result = solve_distributed(h, b, shifts, real_h=True, atol=atol)
            for j, z in enumerate(shifts):
                residual_vec.getArray()[:] = scale - (z - diagonal[lo:hi]) * result.values[:, j]
                residual = residual_vec.norm()
                assert residual <= atol
                assert_allclose(result.true_absolute[j], residual, atol=1e-12)
            if 2 * scale <= atol:
                assert result.iterations == 0
        # Relative residual after one iteration is below one for this shift,
        # while the absolute residual of the scaled source still exceeds one.
        with pytest.raises(RuntimeError, match='residual'):
            solve_distributed(h, b, [10j], real_h=True, atol=1., maxiter=1, max_reseeds=1)
        seeds = np.column_stack((np.arange(lo, hi) == 0, np.ones(hi - lo), np.zeros(hi - lo)))
        with basis_block(h, 3) as block:
            for i in range(3):
                with column(block, i) as vec:
                    vec.getArray()[:] = seeds[:, i]
            _, _, lengths, weights = batched_lanczos_distributed(h, block, 4)
        assert list(lengths) == [1, 4, 1]
        assert weights[2] == 0
    finally:
        residual_vec.destroy()
        b.destroy()
        h.destroy()


@pytest.mark.parametrize(('seed', 'position'),
                         [('first', 0), ('central', 1), ('last', 2), (1, 1), (2, 2)])
@pytest.mark.parametrize('mode', ['bicg', 'cocg'])
def test_seed_recurrence_against_direct_solve(mode, seed, position):
    PETSc = pytest.importorskip('petsc4py.PETSc')
    from edrixs.petsc_backend.msbicg import matrix_checks, solve_distributed

    H = np.diag([1., 2., 3., 4.]).astype(complex)
    coupling = .25j if mode == 'bicg' else .25
    H += np.diag(np.full(3, coupling), 1) + np.diag(np.full(3, coupling.conjugate()), -1)
    source = np.array([1., -.5, 2., .75], dtype=complex)
    if mode == 'bicg':
        source[1] += 1j
    A = PETSc.Mat().createAIJ(H.shape, comm=PETSc.COMM_WORLD)
    A.setUp()
    lo, hi = A.getOwnershipRange()
    for i in range(lo, hi):
        A.setValues(i, np.arange(4, dtype=PETSc.IntType), H[i])
    A.assemble()
    b = A.createVecRight()
    try:
        b.getArray()[:] = source[lo:hi]
        shifts = [1 + .5j, 2 + .3j, 3 + .25j]
        result = solve_distributed(A, b, shifts, real_h=matrix_checks(A), atol=1e-12, seed=seed)
        assert result.mode == mode
        assert result.passes[0]['seed_index'] == position
        for j, shift in enumerate(shifts):
            expected = np.linalg.solve(shift * np.eye(4) - H, source)
            assert_allclose(result.values[:, j], expected[lo:hi], rtol=1e-11, atol=1e-12)
        assert_allclose(b.getArray(readonly=True), source[lo:hi])
        for bad in ('middle', 3, -1, True):
            with pytest.raises(ValueError, match='seed'):
                solve_distributed(A, b, shifts, real_h=matrix_checks(A), seed=bad)
    finally:
        b.destroy()
        A.destroy()
