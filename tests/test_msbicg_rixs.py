"""MSBiCG RIXS checks; PETSc cases also support MPI pytest runs."""
import numpy as np
import pytest
from numpy.testing import assert_allclose

import edrixs
from edrixs.msbicg_backend.options import validate_options
from operator_factories import operator_factory, operator_factories
from test_rixs_solve_reuse import problem


def test_options_and_operator_validation():
    assert validate_options('rixs', {'seed': 0, 'batch_size': 3}) == {'seed': 0, 'batch_size': 3}
    for bad in ({'unknown': 1}, {'batch_size': 0}, {'linsys_tol': 1},
                {'mode': 'bad'}, {'diagnostics': ()}, {'max_reseeds': -1}):
        with pytest.raises((TypeError, ValueError)):
            validate_options('rixs', bad)
    with pytest.raises(ValueError, match='petsc'):
        edrixs.rixs_msbicg([], [], None, None, [], [], [])


@pytest.mark.parametrize('skip_gs', [False, True])
@pytest.mark.parametrize('batch', [1, 2])
def test_msbicg_matches_petsc(skip_gs, batch):
    PETSc = pytest.importorskip('petsc4py.PETSc')
    energies, vectors, hi, hn, transitions, ominc, eloss = problem(3)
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
        opts = dict(gamma_c=[.125, .25], gamma_f=np.full(len(eloss), .05),
                    pol_type=[('left', 0., 'right', 0.), ('left', 0., 'linear', .4)],
                    temperature=3000., skip_gs=skip_gs, return_poles=True)
        diagnostics = []
        actual, poles = edrixs.rixs_msbicg(
            *args, **opts, backend_kws={'nkryl': 4, 'batch_size': batch,
                                        'linsys_tol': 1e-12, 'diagnostics': diagnostics})
        expected, expected_poles = edrixs.rixs(
            *args, **opts, backend_kws={'nkryl': 4, 'linsys_tol': 1e-12, 'ksp_type': 'gmres'})
        assert_allclose(actual, expected, rtol=1e-8, atol=1e-9)
        assert len(poles) == len(expected_poles) == len(ominc)
        for incident, channels in enumerate(poles):
            for channel, pole in enumerate(channels):
                reconstructed = edrixs.get_spectra_from_poles(
                    pole, eloss, np.full(len(eloss), .05), 3000.)
                assert_allclose(reconstructed, actual[incident, :, channel], rtol=1e-8, atol=1e-9)
        assert diagnostics and max(d['max_true_relative'] for d in diagnostics) < 1e-12
        with pytest.raises(ValueError, match='gamma_c'):
            edrixs.rixs_msbicg(*args, gamma_c=0)
        with pytest.raises(RuntimeError, match='residual'):
            edrixs.rixs_msbicg(*args, backend_kws={'linsys_maxiter': 1,
                               'max_reseeds': 0, 'linsys_tol': 1e-14})
    finally:
        for obj in reversed(objects):
            obj.destroy()
