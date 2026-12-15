"""Public basis construction and projection of restricted determinant sets."""

import numpy as np
import pytest

import edrixs
import edrixs.fock_basis as fb


def states(basis):
    return [basis.decode(i) for i in range(len(basis))]


@pytest.mark.parametrize('args, expected', [
    ((4, 2), [3, 5, 9, 6, 10, 12]),
    ((2, 1, 2, 1), [5, 6, 9, 10]),
    ((0, 0), [0]),
])
def test_unrestricted_factory_keeps_fixed_shell_order_and_spec(args, expected):
    compact = edrixs.get_basis(*args)
    explicit = edrixs.get_basis(*args, method='explicit')
    assert isinstance(compact, edrixs.FockBinByN)
    assert isinstance(explicit, edrixs.FockBasis)
    assert compact.spec == explicit.spec == edrixs.FockBasisSpec.from_args(*args)
    assert states(compact) == states(explicit) == expected


def test_restricted_factory_has_one_indexing_for_both_methods():
    compact = edrixs.get_basis(4, 2, orbitals=iter([3, 2, 3]), min_electrons=1)
    explicit = edrixs.get_basis(4, 2, orbitals=[2, 3], min_electrons=1, method='explicit')
    assert isinstance(compact, edrixs.FockBasisDirectSum)
    assert isinstance(explicit, edrixs.FockBasis)
    assert explicit.spec is None
    assert compact.sector_offsets == (0, 1, 5)
    expected = [12, 5, 6, 9, 10]
    assert states(compact) == explicit.basis_int == expected
    for i, state in enumerate(expected):
        assert compact.encode(state) == explicit.encode(state) == i


def test_cross_shell_selection_uses_physical_orbitals_and_both_bounds():
    # Two electrons on sites 0..2 and one on sites 3..4.
    kwargs = dict(orbitals=[4, 0, 2], min_electrons=1, max_electrons=2)
    compact = edrixs.get_basis(3, 2, 2, 1, **kwargs)
    explicit = edrixs.get_basis(3, 2, 2, 1, method='explicit', **kwargs)
    expected = {s for s in range(32) if (s & 7).bit_count() == 2
                and (s >> 3).bit_count() == 1 and 1 <= (s & 0b10101).bit_count() <= 2}
    assert states(compact) == states(explicit)
    assert set(states(compact)) == expected
    # Distinct physical labels expose any use of sector-local packed orbitals.
    labels = [1, 2, 4, 8, 16]
    sectors = edrixs.get_fock_basis_by_N_abelian(5, 3, labels, basis=compact)
    assert {q: dets for q, dets in sectors.items() if dets} == {s: [s] for s in expected}


@pytest.mark.parametrize('method', ['combinadic', 'explicit'])
def test_single_retained_state_with_intractable_parent(method, monkeypatch):
    def forbidden(*args):
        pytest.fail("visited the unrestricted fixed-N space")

    monkeypatch.setattr(fb, 'get_fock_full_N', forbidden)
    monkeypatch.setattr(fb, 'get_fock_basis_int', forbidden)
    # C(100, 50) even exceeds Python's maximum sequence length.
    basis = edrixs.get_basis(100, 50, orbitals=range(50, 100), min_electrons=50, method=method)
    only = ((1 << 50) - 1) << 50
    assert states(basis) == [only]
    by_sz = edrixs.get_fock_basis_by_NSz(100, 50, [0] * 99 + [1], basis=basis)
    assert by_sz[1] == [only]
    assert sum(map(len, by_sz.values())) == 1


@pytest.mark.parametrize('method', ['combinadic', 'explicit'])
def test_empty_sector_and_vacuum_are_distinct(method):
    empty = edrixs.get_basis(4, 1, orbitals=[0, 1], min_electrons=2, method=method)
    assert len(empty) == 0
    assert edrixs.get_fock_basis_by_NSz(4, 1, [1, -1] * 2, basis=empty) == {-1: [], 0: [], 1: []}
    vacuum = edrixs.get_basis(0, 0, orbitals=[], method=method)
    assert edrixs.get_fock_basis_by_NSz(0, 0, [], basis=vacuum) == {0: [0]}


@pytest.mark.parametrize('args, options, error', [
    ((4, 2, 3), {}, 'even'),
    ((2, 3), {}, 'shell occupancy'),
    ((4, 2), {'min_electrons': 1}, 'orbital selection'),
    ((4, 2), {'orbitals': [4]}, 'orbital indices'),
    ((4, 2), {'orbitals': [0], 'max_electrons': 2}, 'electron bounds'),
    ((4, 2), {'method': 'other'}, 'method'),
    ((4, 2), {'orbitals': [], 'method': 'other'}, 'method'),
])
def test_factory_rejects_invalid_inputs(args, options, error):
    with pytest.raises(ValueError, match=error):
        edrixs.get_basis(*args, **options)


@pytest.mark.parametrize('project', [
    edrixs.get_fock_basis_by_NSz, edrixs.get_fock_basis_by_NLz,
    edrixs.get_fock_basis_by_NJz, edrixs.get_fock_basis_by_N_abelian,
])
def test_projection_preserves_each_input_order_and_legacy_empty_bins(project):
    labels = [1, -1, 1, -1]
    legacy = {-2: [10], -1: [], 0: [3, 6, 9, 12], 1: [], 2: [5]}
    assert project(4, 2, labels) == legacy
    spec = edrixs.FockBasisSpec.from_args(4, 2)
    assert project(4, 2, labels, basis=spec) == {**legacy, 0: [3, 9, 6, 12]}
    restricted = edrixs.get_basis(4, 2, orbitals=[2, 3], min_electrons=1)
    assert project(4, 2, labels, basis=restricted) == {**legacy, 0: [12, 6, 9]}
    # An explicit basis can have any order or subset, even with a parent spec.
    custom = edrixs.FockBasis([9, 12, 5], 4, spec=spec)
    assert project(4, 2, labels, basis=custom) == {-2: [], -1: [], 0: [9, 12], 1: [], 2: [5]}


def test_joint_projection_preserves_restriction_and_empty_bins():
    lz, sz = [-1, -1, 1, 1], [1, -1, 1, -1]
    compact = edrixs.get_basis(4, 2, orbitals=[2, 3], min_electrons=1)
    expected = {(orbital, spin): [] for orbital in range(-2, 3) for spin in range(-2, 3)}
    expected.update({(2, 0): [12], (0, 0): [6, 9], (0, 2): [5], (0, -2): [10]})
    assert edrixs.get_fock_basis_by_N_LzSz(4, 2, lz, sz, basis=compact) == expected
    assert edrixs.get_fock_basis_by_N_LzSz(4, 2, lz, sz) == {**expected, (-2, 0): [3]}


def test_projection_rejects_inconsistent_input():
    basis = edrixs.get_basis(4, 2)
    with pytest.raises(ValueError, match='norb'):
        edrixs.get_fock_basis_by_NSz(3, 2, [0] * 3, basis=basis)
    with pytest.raises(ValueError, match='N electrons'):
        edrixs.get_fock_basis_by_NSz(4, 1, [0] * 4, basis=basis)
    with pytest.raises(ValueError, match='one projection label'):
        edrixs.get_fock_basis_by_N_LzSz(4, 2, [0] * 3, [0] * 4, basis=basis)
    with pytest.raises(ValueError, match='physical orbitals'):
        edrixs.get_fock_basis_by_NSz(4, 1, [0] * 4, basis=edrixs.FockBasis([16], 4))


@pytest.mark.integration
@pytest.mark.parametrize('backend, use_numba', [('dense', False), ('scipy', True)])
def test_ligand_hopping_in_factory_basis_and_sz_sector(backend, use_numba):
    if use_numba:
        pytest.importorskip('numba')

    def matrix(basis):
        op = edrixs.build_op(hopping, None, basis, backend=backend, use_numba=use_numba)()
        return op.toarray() if backend == 'scipy' else op

    hopping = np.diag([1., 2., 4., 8.])
    hopping[0, 2] = hopping[2, 0] = 0.75  # Transfer a spin-up electron between ligand and impurity.
    options = dict(orbitals=[2, 3], min_electrons=1)
    compact = edrixs.get_basis(4, 2, **options)
    explicit = edrixs.get_basis(4, 2, method='explicit', **options)
    full = matrix(compact)
    np.testing.assert_array_equal(full, matrix(explicit))

    by_sz = edrixs.get_fock_basis_by_NSz(4, 2, [1, -1] * 2, basis=compact)
    subspace = edrixs.FockBasis(by_sz[0], 4)
    indices = [compact.encode(s) for s in by_sz[0]]
    block = matrix(subspace)
    np.testing.assert_array_equal(block, full[np.ix_(indices, indices)])
    # Ordered determinants 12, 6, 9. The hop connects the zero- and one-ligand-hole sectors.
    np.testing.assert_array_equal(block, [[12., 0., 0.75], [0., 6., 0.], [0.75, 0., 9.]])
