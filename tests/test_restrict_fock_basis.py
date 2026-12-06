"""Direct generation and filtering of occupancy-restricted Fock bases."""

from math import comb

import numpy as np
import pytest

from edrixs import restrict_fock_basis
from edrixs.fock_basis import FockBasis, FockBasisSpec, build_fock_basis
from edrixs.solvers import build_op, get_ops


@pytest.mark.parametrize("method", ["explicit", "combinadic"])
def test_ligand_hole_restriction(method):
    basis = build_fock_basis(FockBasisSpec.from_args(20, 13), method=method)
    original = [basis.decode(i) for i in range(len(basis))]
    restricted = restrict_fock_basis(basis, range(10, 20), 8)
    # Independently enumerate allowed impurity/ligand occupancy sectors.
    assert len(restricted) == sum(comb(10, n) * comb(10, 13 - n)
                                  for n in (8, 9, 10)) == 13560
    expected = [state for state in original
                if sum((state >> i) & 1 for i in range(10, 20)) >= 8]
    assert isinstance(restricted, FockBasis)
    assert restricted.basis_int == expected
    assert restricted.norbs == 20
    assert restricted.spec is None
    assert restricted is not basis
    assert [basis.decode(i) for i in range(len(basis))] == original
    assert len(basis) == comb(20, 13)
    for i, state in enumerate(expected):
        assert state.bit_count() == 13
        assert restricted.decode(i) == state
        assert restricted.encode(state) == i
    removed = next(state for state in original if state not in restricted.lookup)
    with pytest.raises(KeyError):
        restricted.encode(removed)


def test_noncontiguous_orbitals_and_repeated_restriction():
    basis = FockBasis([0b1010, 0b0101, 0b1100, 0b0011], 4)
    restricted = restrict_fock_basis(basis, iter([0, 2, 0]), np.int64(2))
    assert restricted.basis_int == [0b0101]
    assert restrict_fock_basis(restricted, [1, 3], 1).basis_int == []
    assert restrict_fock_basis(restricted, [0], 1).basis_int == [0b0101]


@pytest.mark.parametrize("orbitals", [[], [0, 2]])
def test_zero_threshold_preserves_all_states(orbitals):
    basis = FockBasis([0b1001, 0b0110, 0b0011], 4)
    restricted = restrict_fock_basis(basis, orbitals, 0)
    assert restricted.basis_int == basis.basis_int
    assert restricted is not basis
    assert restricted.basis_int is not basis.basis_int
    assert restricted.lookup is not basis.lookup


def test_empty_input():
    restricted = restrict_fock_basis(FockBasis([], 4), [0, 2], 1)
    assert len(restricted) == 0
    assert restricted.norbs == 4
    assert restricted.lookup == {}


@pytest.mark.parametrize("basis", [[3, 5], None])
def test_rejects_unknown_basis(basis):
    with pytest.raises(TypeError, match="basis"):
        restrict_fock_basis(basis, [0], 1)


@pytest.mark.parametrize("orbitals, minimum, maximum, error", [
    ([-1], 0, None, ValueError), ([4], 0, None, ValueError),
    ([1.0], 0, None, TypeError), (["1"], 0, None, TypeError),
    ([0], 1.5, None, TypeError), ([0], -1, None, ValueError),
    ([0], 2, None, ValueError), ([0, 0], 2, None, ValueError),
    ([], 1, None, ValueError),
    ([0], 0, 0.5, TypeError), ([0], 0, -1, ValueError),
    ([0], 0, 2, ValueError), ([0, 0], 0, 2, ValueError),
    ([0, 1], 2, 1, ValueError),
])
def test_invalid_restrictions(orbitals, minimum, maximum, error):
    with pytest.raises(error):
        restrict_fock_basis(FockBasis([3, 5], 4), orbitals, minimum, maximum)


@pytest.mark.parametrize("method", ["explicit", "combinadic"])
def test_max_electrons_matches_complementary_min(method):
    basis = build_fock_basis(FockBasisSpec.from_args(20, 13), method=method)
    by_max = restrict_fock_basis(basis, range(10), max_electrons=5)
    by_min = restrict_fock_basis(basis, range(10, 20), 8)
    assert by_max.basis_int == by_min.basis_int
    assert len(by_max) == 13560


@pytest.mark.parametrize("method", ["explicit", "combinadic"])
def test_occupation_window(method):
    basis = build_fock_basis(FockBasisSpec.from_args(8, 4), method=method)
    original = [basis.decode(i) for i in range(len(basis))]
    restricted = restrict_fock_basis(basis, [1, 3, 4, 6], 1, 2)
    mask = 0b1011010
    expected = [s for s in original if 1 <= (s & mask).bit_count() <= 2]
    assert restricted.basis_int == expected
    assert len(expected) == sum(comb(4, n) * comb(4, 4 - n) for n in (1, 2))
    exact = restrict_fock_basis(basis, [1, 3, 4, 6], 2, 2)
    assert all((s & mask).bit_count() == 2 for s in exact.basis_int)
    assert len(exact) == comb(4, 2) ** 2


def test_default_bounds_keep_everything():
    basis = FockBasis([0b1001, 0b0110, 0b0011], 4)
    assert restrict_fock_basis(basis, [0, 1]).basis_int == basis.basis_int


@pytest.mark.parametrize("args, orbitals", [
    ((), []), ((6, 3), [1, 3, 3, 5]),
    ((4, 2, 3, 1), [0, 3, 4, 6]), ((0, 0, 3, 3, 2, 0), [0, 3]),
])
def test_direct_generation_matches_filter_for_all_windows(args, orbitals):
    spec = FockBasisSpec.from_args(*args)
    parent = build_fock_basis(spec)
    for minimum in range(len(set(orbitals)) + 1):
        for maximum in range(minimum, len(set(orbitals)) + 1):
            direct = restrict_fock_basis(spec, iter(orbitals), minimum, maximum)
            filtered = restrict_fock_basis(parent, orbitals, minimum, maximum)
            assert direct.basis_int == filtered.basis_int
            assert direct.norbs == parent.norbs
            assert direct.spec is None


def test_direct_generation_prunes_large_parent_sector():
    spec = FockBasisSpec.from_args(40, 20)
    assert restrict_fock_basis(spec, range(20), 20).basis_int == [(1 << 20) - 1]


@pytest.mark.parametrize("use_numba", [False, True])
def test_restricted_operator_matches_full_submatrix(use_numba):
    spec = FockBasisSpec.from_args(4, 2)
    basis = build_fock_basis(spec)
    restricted = restrict_fock_basis(spec, [2, 3], 1)
    filtered = restrict_fock_basis(basis, [2, 3], 1)
    # Hopping connects both retained states and states across the cutoff.
    emat = np.array([[0.1, 0.2, 0.3j, 0.4],
                     [0.2, 0.5, 0.6, 0.7j],
                     [-0.3j, 0.6, 0.8, 0.9],
                     [0.4, -0.7j, 0.9, 1.0]])
    full = build_op(emat, None, basis, use_numba=use_numba)().toarray()
    actual = build_op(emat, None, restricted, use_numba=use_numba)().toarray()
    expected = build_op(emat, None, filtered, use_numba=use_numba)().toarray()
    np.testing.assert_allclose(actual, expected)
    indices = [basis.encode(state) for state in restricted.basis_int]
    np.testing.assert_allclose(actual, full[np.ix_(indices, indices)])


def test_get_ops_with_only_intermediate_basis_restricted():
    initial = FockBasisSpec.from_args(2, 0, 2, 2)
    intermediate = FockBasisSpec.from_args(2, 1, 2, 1)
    restricted = restrict_fock_basis(intermediate, [2], min_electrons=1)
    dipole = np.zeros((1, 4, 4))
    dipole[0, 0, 3] = 1
    args = (None, None, initial, None, None, restricted, dipole)

    mismatch = "input basis is combinadic and the output basis is explicit"
    with pytest.raises(TypeError, match=mismatch) as exc:
        get_ops(*args)
    assert "basis_method='explicit'" in str(exc.value)
    assert "use_numba=False" in str(exc.value)

    for options in ({"basis_method": "explicit"}, {"use_numba": False}):
        _, _, transitions = get_ops(*args, **options)
        np.testing.assert_array_equal(transitions[0]().toarray(), [[-1], [0]])
