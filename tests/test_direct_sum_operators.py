"""Projected Hamiltonians, dipoles, spectra, and MPI assembly for ligand-hole sectors."""

import numpy as np
import pytest
import scipy.sparse as sp

from edrixs import FockBasisSpec, build_fock_basis, build_op, ed, get_ops
from edrixs import restrict_fock_basis, rixs, xas
from edrixs._operator_builder import prepare_operator_entry_kernel

pytestmark = pytest.mark.integration


@pytest.fixture(scope='module')
def cluster():
    """Six valence orbitals followed by two core orbitals; ligands are interleaved."""
    initial = FockBasisSpec.from_args(6, 3, 2, 2)
    intermediate = FockBasisSpec.from_args(6, 4, 2, 1)
    rng = np.random.default_rng(521)
    hopping = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    hopping = hopping + hopping.conj().T
    interaction = np.zeros((8, 8, 8, 8), complex)
    interaction[1, 3, 2, 0] = .5 + .25j
    interaction[0, 2, 3, 1] = .5 - .25j
    dipoles = np.zeros((3, 8, 8), complex)
    dipoles[:, :6, 6:] = rng.normal(size=(3, 6, 2)) + 1j * rng.normal(size=(3, 6, 2))
    return hopping, sp.csr_matrix(interaction.reshape(64, 64)), initial, intermediate, dipoles


def _indices(basis, parent):
    return [parent.encode(basis.decode(i)) for i in range(len(basis))]


@pytest.mark.parametrize('use_numba', [False, True])
@pytest.mark.parametrize('cut_i, cut_n', [(True, True), (True, False), (False, True)])
def test_get_ops_matches_full_projected_matrices(cluster, use_numba, cut_i, cut_n):
    hopping, interaction, spec_i, spec_n, dipoles = cluster
    full_i = build_fock_basis(spec_i, method='explicit')
    full_n = build_fock_basis(spec_n, method='explicit')
    # Use different physical group layouts on the two sides of the dipole.
    bi = restrict_fock_basis(spec_i, [0, 2, 4], 1, method='combinadic') if cut_i else spec_i
    bn = restrict_fock_basis(spec_n, [1, 2, 4], 2, method='combinadic') if cut_n else spec_n
    pi = _indices(build_fock_basis(bi), full_i)
    pn = _indices(build_fock_basis(bn), full_n)
    h_i, h_n, trans = get_ops(hopping, interaction, bi, hopping, interaction, bn,
                              dipoles, use_numba=use_numba)
    ref_i, ref_n, ref_trans = get_ops(hopping, interaction, full_i, hopping, interaction,
                                      full_n, dipoles, use_numba=False)
    comparisons = [(h_i, ref_i, pi, pi), (h_n, ref_n, pn, pn)]
    comparisons.extend((t, ref, pn, pi) for t, ref in zip(trans, ref_trans))
    for actual, full, rows, cols in comparisons:
        expected = full().toarray()[np.ix_(rows, cols)]
        assert np.max(np.abs(expected)) > 0
        np.testing.assert_allclose(actual().toarray(), expected, atol=1e-13)


@pytest.mark.parametrize('use_numba', [False, True])
def test_hopping_sign_pair_transfer_and_cutoff(use_numba):
    # |0,2> has two occupied ligands. Moving 0 to 3 crosses the occupied orbital 2.
    spec = FockBasisSpec.from_args(4, 2)
    one = np.zeros((4, 4), complex)
    one[3, 0] = 2j
    two = np.zeros((4, 4, 4, 4), complex)
    two[1, 3, 2, 0] = 3 - 1j
    for minimum in (0, 1):
        basis = restrict_fock_basis(spec, [0, 2], minimum, method='combinadic')
        column = build_op(one, two, basis, use_numba=use_numba)().getcol(basis.encode(5))
        expected = np.zeros(len(basis), complex)
        expected[basis.encode(12)] = -2j
        if minimum == 0:
            expected[basis.encode(10)] = 3 - 1j
        np.testing.assert_array_equal(column.toarray().ravel(), expected)


@pytest.mark.parametrize('use_numba', [False, True])
def test_partial_column_ranges_and_empty_spaces(cluster, use_numba):
    hopping, interaction, spec, _, _ = cluster
    basis = restrict_fock_basis(spec, [0, 2, 4], 1, method='combinadic')
    reference = build_fock_basis(spec, method='explicit')
    indices = _indices(basis, reference)
    full = build_op(hopping, interaction, reference, use_numba=False)().toarray()
    entries = prepare_operator_entry_kernel(hopping, interaction, basis, use_numba=use_numba)
    actual = np.zeros((19, 19), complex)
    for lo, hi in [(0, 0), (0, 2), (2, 8), (8, 12), (12, 19), (19, 19)]:
        rows, cols, data = entries(lo, hi)
        assert np.all((lo <= cols) & (cols < hi))
        np.add.at(actual, (rows, cols), data)
    np.testing.assert_allclose(actual, full[np.ix_(indices, indices)])

    empty = restrict_fock_basis(spec, [6, 7], 0, 0, method='combinadic')
    for lb, rb in ((basis, empty), (empty, basis), (empty, empty)):
        matrix = build_op(hopping, interaction, lb, rb, use_numba=use_numba)()
        assert matrix.shape == (len(lb), len(rb)) and matrix.nnz == 0


def test_dimer_cross_sector_hop_above_bit_63():
    spec = FockBasisSpec.from_args(80, 76, 6, 6)
    basis = restrict_fock_basis(spec, range(20, 80), 58, method='combinadic')
    state = ((1 << 86) - 1) ^ 15  # four Ni holes; every ligand and core orbital is filled
    dest = (state ^ (1 << 79)) | 1
    column = basis.encode(state)
    assert column < basis.sector_offsets[1] <= basis.encode(dest) < basis.sector_offsets[2]
    hopping = np.zeros((86, 86))
    hopping[0, 79] = 1
    entries = prepare_operator_entry_kernel(hopping, None, basis, use_numba=False)
    rows, cols, vals = entries(column, column + 1)
    np.testing.assert_array_equal(rows, [basis.encode(dest)])
    np.testing.assert_array_equal(cols, [column])
    np.testing.assert_array_equal(vals, [-1])
    with pytest.raises(ValueError, match='at most 64'):
        prepare_operator_entry_kernel(hopping, None, basis)


def test_explicit_and_direct_sum_can_be_mixed_in_python(cluster):
    hopping, _, si, _, _ = cluster
    explicit = restrict_fock_basis(si, [0, 2, 4], 1)
    compact = restrict_fock_basis(si, [0, 2, 4], 1, method='combinadic')
    reference = build_op(hopping, None, explicit, use_numba=False)().toarray()
    for left, right in ((compact, explicit), (explicit, compact)):
        with pytest.raises(TypeError, match='must use the same representation'):
            build_op(hopping, None, left, right)
        actual = build_op(hopping, None, left, right, use_numba=False)().toarray()
        np.testing.assert_allclose(actual, reference[np.ix_(_indices(left, explicit),
                                                            _indices(right, explicit))])


def test_uint64_high_bit_and_largest_occupation_key():
    spec = FockBasisSpec.from_args(64, 1)
    basis = restrict_fock_basis(spec, [0, 63], 1, method='combinadic')
    hopping = np.zeros((64, 64))
    hopping[63, 0] = 5
    actual = build_op(hopping, None, basis)().toarray()
    assert np.count_nonzero(actual) == 1
    assert actual[basis.encode(1 << 63), basis.encode(1)] == 5
    filled = restrict_fock_basis(FockBasisSpec(((1, 1),) * 64), [], method='combinadic')
    np.testing.assert_array_equal(build_op(np.eye(64), None, filled)().diagonal(), [64])


def test_compiled_large_binomial_ranks_on_individual_columns():
    # These ranks fit in signed int64, while products in the multiplicative
    # binomial recurrence can overflow. Sample columns without allocating a matrix.
    basis = restrict_fock_basis(FockBasisSpec.from_args(64, 32), [63], 0, 0, method='combinadic')
    energies = np.arange(1, 65)
    entries = prepare_operator_entry_kernel(np.diag(energies), None, basis)
    for column in (0, 1, len(basis) // 2, len(basis) - 1):
        state = basis.decode(column)
        occupied = [i for i in range(64) if state & (1 << i)]
        rows, cols, data = entries(column, column + 1)
        np.testing.assert_array_equal(rows, np.full(32, column))
        np.testing.assert_array_equal(cols, rows)
        np.testing.assert_array_equal(data, energies[occupied])


def test_restricted_ed_xas_and_rixs_match_explicit(cluster):
    hopping, interaction, si, sn, dipoles = cluster

    def spectra(method, jit):
        bi = restrict_fock_basis(si, [0, 2, 4], 1, method=method)
        bn = restrict_fock_basis(sn, [0, 2, 4], 2, method=method)
        hi, hn, trans = get_ops(hopping, interaction, bi, hopping, interaction, bn, dipoles,
                                backend='dense', use_numba=jit)
        energy, psi = ed(hi, num_evals=2)
        incident, loss = [0.3, 0.7], [0.0, 0.2, 0.5]
        absorption = xas(energy, psi, hn, trans, incident)
        scattering = rixs(energy, psi, hi, hn, trans, incident, loss)
        return energy, absorption, scattering

    ref = spectra('explicit', False)
    assert np.max(ref[1]) > 0 and np.max(ref[2]) > 0
    for actual, expected in zip(spectra('combinadic', True), ref):
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize('initial', [False, True])
def test_direct_sum_rejects_removed_fortran_backend(cluster, tmp_path, monkeypatch, initial):
    hopping, interaction, si, sn, dipoles = cluster
    monkeypatch.chdir(tmp_path)
    if initial:
        si = restrict_fock_basis(si, [0], 1, method='combinadic')
    else:
        sn = restrict_fock_basis(sn, [0], 1, method='combinadic')
    with pytest.raises(ValueError, match="Unknown backend 'fortran'"):
        get_ops(hopping, interaction, si, hopping, interaction, sn, dipoles, backend='fortran')
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('method', ['row', 'coo'])
@pytest.mark.parametrize('use_numba', [False, True])
def test_petsc_column_boundary_inside_hole_sector(cluster, method, use_numba):
    """Also run with mpiexec -n 2; the ownership cut bisects the nine-state block."""
    PETSc = pytest.importorskip('petsc4py.PETSc')
    pytest.importorskip('mpi4py.MPI')
    _, _, si, sn, dipoles = cluster
    bi = restrict_fock_basis(si, [0, 2, 4], 2, method='combinadic')
    bn = restrict_fock_basis(sn, [0, 2, 4], 2, method='combinadic')
    assert bi.sector_offsets == (0, 1, 10)
    ei = build_fock_basis(si, method='explicit')
    en = build_fock_basis(sn, method='explicit')
    full = build_op(dipoles[0], None, en, ei, use_numba=False)().toarray()
    expected = full[np.ix_(_indices(bn, en), _indices(bi, ei))]
    assert expected.shape == (24, 10)
    matrix = build_op(dipoles[0], None, bn, bi, backend='petsc', use_numba=use_numba,
                      backend_kws={'comm': PETSc.COMM_WORLD, 'assembly_method': method,
                                   'assembly_chunk_cols': 2})()
    try:
        comm = matrix.getComm().tompi4py()
        if comm.size == 2:
            boundary = comm.bcast(matrix.getOwnershipRangeColumn()[1], root=0)
            assert bi.sector_offsets[1] < boundary < bi.sector_offsets[2]
            row_boundary = comm.bcast(matrix.getOwnershipRange()[1], root=0)
            assert np.any(expected[:row_boundary, boundary:])
            assert np.any(expected[row_boundary:, :boundary])
        lo, hi = matrix.getOwnershipRange()
        rows = np.arange(lo, hi, dtype=PETSc.IntType)
        cols = np.arange(len(bi), dtype=PETSc.IntType)
        local = matrix.getValues(rows, cols) if hi > lo else np.empty((0, len(bi)), complex)
        np.testing.assert_allclose(np.concatenate(comm.allgather(local)), expected, atol=1e-13)
    finally:
        matrix.destroy()
