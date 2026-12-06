"""Tests for the backend-neutral expectation-value helper."""

import importlib.util

import numpy as np
import pytest
import scipy.sparse as sp
from numpy.testing import assert_allclose
from scipy.sparse.linalg import aslinearoperator

import edrixs
from edrixs.solvers import build_op, ed, expectation


HAS_PETSC = importlib.util.find_spec("petsc4py") is not None
HAS_SLEPC = importlib.util.find_spec("slepc4py") is not None
requires_petsc_slepc = pytest.mark.skipif(
    not (HAS_PETSC and HAS_SLEPC),
    reason="petsc4py and slepc4py are required for PETSc expectation tests",
)

NORB, NELEC, NSTATES = 10, 3, 8


@pytest.fixture(scope='module')
def d3_ion():
    """A d3 ion in a cubic field, whose four lowest states form the 4A2 (S = 3/2) term."""
    umat = edrixs.get_umat_slater('d', 5.0, 6.0, 4.0)
    emat = edrixs.cb_op(edrixs.cf_cubic_d(2.0), edrixs.tmat_r2c('d', True))
    spin = edrixs.get_spin_momentum(2)
    basis = edrixs.get_fock_basis_int(NORB, NELEC)
    return emat, umat, spin, basis


def _reference(op_dense, states):
    """Expectation values from the full v^H O v matrix."""
    return np.real(np.diagonal(states.conj().T @ op_dense @ states))


def _many_body_s_squared(spin, basis):
    """Total S^2: square the many-body components, not the one-body ones."""
    components = [build_op(s, None, basis, backend='scipy')() for s in spin]
    return sum(component @ component for component in components)


@pytest.mark.parametrize('backend', ['dense', 'scipy'])
def test_expectation_of_factory_matches_full_basis_change(d3_ion, backend):
    emat, umat, spin, basis = d3_ion
    _, evecs = ed(build_op(emat, umat, basis, backend=backend), num_evals=NSTATES)
    s_z = build_op(spin[2], None, basis, backend=backend)

    values = expectation(s_z, evecs)

    assert values.shape == (NSTATES,)
    assert values.dtype == float
    dense_s_z = build_op(spin[2], None, basis, backend='dense')()
    assert_allclose(values, _reference(dense_s_z, evecs), atol=1e-10)


def test_expectation_recovers_ground_term_spin(d3_ion):
    emat, umat, spin, basis = d3_ion
    _, evecs = ed(build_op(emat, umat, basis, backend='scipy'), num_evals=NSTATES)

    values = expectation(_many_body_s_squared(spin, basis), evecs)

    # 4A2 ground term of d3: S(S+1) = 15/4 for each of its four states.
    assert_allclose(values[:4], 3.75, atol=1e-8)


def test_expectation_accepts_concrete_matrices(d3_ion):
    _, _, spin, basis = d3_ion
    sparse = _many_body_s_squared(spin, basis)
    dense = sparse.toarray()
    rng = np.random.default_rng(7)
    raw = rng.normal(size=(len(basis), 5)) + 1j * rng.normal(size=(len(basis), 5))
    states, _ = np.linalg.qr(raw)
    expected = _reference(dense, states)

    for matrix in (dense, sparse, sp.csr_array(sparse), aslinearoperator(sparse)):
        assert_allclose(expectation(matrix, states), expected, atol=1e-10)


def test_expectation_accepts_a_single_state(d3_ion):
    emat, umat, spin, basis = d3_ion
    _, evecs = ed(build_op(emat, umat, basis, backend='scipy'), num_evals=NSTATES)
    s_z = build_op(spin[2], None, basis, backend='scipy')

    values = expectation(s_z, evecs[:, 0])

    assert values.shape == (1,)
    assert_allclose(values, expectation(s_z, evecs)[:1])


@requires_petsc_slepc
def test_expectation_petsc_matches_dense_reference(d3_ion):
    from petsc4py import PETSc

    emat, umat, spin, basis = d3_ion
    _, evecs = ed(build_op(emat, umat, basis, backend='petsc'), num_evals=NSTATES)
    assert all(isinstance(psi, PETSc.Vec) for psi in evecs)
    states = np.column_stack([psi.getArray() for psi in evecs])
    dense_s_z = build_op(spin[2], None, basis, backend='dense')()

    values = expectation(build_op(spin[2], None, basis, backend='petsc'), evecs)

    assert values.shape == (NSTATES,)
    assert_allclose(values, _reference(dense_s_z, states), atol=1e-8)

    # A concrete Mat and a single Vec are accepted too; the caller keeps the Mat.
    matrix = build_op(spin[2], None, basis, backend='petsc')()
    single = expectation(matrix, evecs[0])
    assert single.shape == (1,)
    assert_allclose(single, values[:1], atol=1e-10)
    assert matrix.getSize() == (len(basis), len(basis))
    matrix.destroy()
