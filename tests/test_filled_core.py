"""Tests for explicit filled-core models."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

import edrixs


def _integrals():
    rng = np.random.default_rng(214)
    h = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    h += h.conj().T
    u = rng.normal(size=(6,) * 4) + 1j * rng.normal(size=(6,) * 4)
    u += u.transpose(3, 2, 1, 0).conj()
    return h, u


@pytest.mark.parametrize('model,kwargs,nv,nc,nocc', [
    (edrixs.model_1v1c, dict(shell_name=('s', 'p'), v_noccu=1,
                             shell_level=(0.3, -2)), 2, 6, 1),
    (edrixs.model_2v1c, dict(shell_name=('s', 's', 'p'), v_tot_noccu=1,
                             shell_level=(0.3, 0.4, -2)), 4, 6, 1),
    (edrixs.model_siam, dict(shell_name=('s', 'p'), nbath=1, v_noccu=1,
                             c_level=-2), 4, 6, 1),
    (edrixs.model_siam_2d1p, dict(impurity_levels=np.zeros(5), bath_levels=np.zeros(5),
                                  hyb=np.zeros(5), Delta=2, nd=9), 20, 6, 19),
])
def test_model_full_shapes_core_blocks_and_sparse_agreement(model, kwargs, nv, nc, nocc):
    # Nonzero entries throughout the Slater list retain core-valence/core-core U.
    slater = ([0.3] * 30, [0.4] * 30)
    dense = model(**kwargs, slater=slater, c_soc=0.2)
    sparse = model(**kwargs, slater=slater, c_soc=0.2, sparse_U=True)
    n = nv + nc
    assert dense[0].shape == dense[3].shape == (n, n)
    assert dense[2].shapes == ((nv, nocc), (nc, nc))
    assert dense[5].shapes == ((nv, nocc + 1), (nc, nc - 1))
    assert_allclose(dense[0][nv:, nv:], dense[3][nv:, nv:])
    assert np.max(np.abs(dense[0][nv:, nv:])) > 0
    assert np.max(np.abs(dense[1][:nv, nv:, nv:, :nv])) > 0
    assert np.max(np.abs(dense[1][nv:, nv:, nv:, nv:])) > 0
    for i in (1, 4):
        assert dense[i].shape == (n,) * 4
        assert sparse[i].shape == (n*n, n*n)
        assert_allclose(sparse[i].toarray(), dense[i].reshape(n*n, n*n), atol=1e-10)
