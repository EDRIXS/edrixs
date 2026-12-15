"""Occupation sectors, physical state indexing, and compact construction."""

from math import comb

import numpy as np
import pytest

from edrixs import FockBasis, FockBasisDirectSum, FockBasisSpec, FockBinByN
from edrixs import build_fock_basis, restrict_fock_basis
import edrixs.fock_basis as fb


@pytest.mark.parametrize('shapes', [
    (), ((4, 2),), ((3, 2), (2, 1)), ((0, 0), (2, 2), (2, 0)),
])
def test_every_mask_and_window_against_physical_states(shapes):
    spec = FockBasisSpec(shapes)
    allowed = set(range(1 << spec.norbs))
    start = 0
    for width, count in shapes:
        shell = ((1 << width) - 1) << start
        allowed = {s for s in allowed if (s & shell).bit_count() == count}
        start += width

    for mask in range(1 << spec.norbs):
        selected = [i for i in range(spec.norbs) if mask & (1 << i)]
        for lo in range(len(selected) + 1):
            for hi in range(lo, len(selected) + 1):
                basis = restrict_fock_basis(spec, selected, lo, hi, method='combinadic')
                expected = {s for s in allowed if lo <= (s & mask).bit_count() <= hi}
                states = [basis.decode(i) for i in range(len(basis))]
                assert basis.norbs == spec.norbs
                assert len(states) == len(expected) and set(states) == expected
                assert [basis.encode(s) for s in states] == list(range(len(states)))
                for s in allowed - expected:
                    with pytest.raises(KeyError):
                        basis.encode(s)
                with pytest.raises(IndexError):
                    basis.decode(len(states))
                with pytest.raises(IndexError):
                    basis.decode(-len(states) - 1)
                if states:
                    assert basis.decode(-1) == states[-1]


def test_order_is_opt_in_and_fixed_parent_matches_spec():
    spec = FockBasisSpec.from_args(4, 2)
    explicit = restrict_fock_basis(spec, [2, 3], 1)
    assert explicit.basis_int == [5, 9, 6, 10, 12]
    for parent in (spec, build_fock_basis(spec)):
        basis = restrict_fock_basis(parent, iter([3, 2, 3]), np.int64(1), method='combinadic')
        assert isinstance(basis, FockBasisDirectSum)
        assert build_fock_basis(basis) is basis
        assert basis.sector_offsets == (0, 1, 5)
        assert [s.noccus for s in basis.sectors] == [(0, 2), (1, 1)]
        assert [basis.decode(i) for i in range(len(basis))] == [12, 5, 6, 9, 10]


def test_chained_overlapping_cuts_preserve_both_parent_shells():
    spec = FockBasisSpec.from_args(6, 3, 2, 1)
    first, second = [0, 2, 4, 6], [1, 2, 4, 7]
    parent = restrict_fock_basis(spec, first, 2, 3, method='combinadic')
    refined = restrict_fock_basis(parent, second, 1, 2, method='combinadic')
    reference = restrict_fock_basis(restrict_fock_basis(spec, first, 2, 3), second, 1, 2)
    assert len(refined) == len(reference) == 20
    states = [refined.decode(i) for i in range(len(refined))]
    assert set(states) == set(reference.basis_int)
    assert [refined.encode(s) for s in states] == list(range(len(refined)))
    # Returning to the explicit route uses the input direct sum's index order.
    assert restrict_fock_basis(refined, []).basis_int == states
    empty = restrict_fock_basis(parent, first, 0, 1, method='combinadic')
    assert empty.sector_offsets == (0,) and empty.norbs == 8
    assert len(restrict_fock_basis(empty, [], method='combinadic')) == 0


@pytest.mark.parametrize('valence, core, offsets', [
    (76, 6, (0, 4845, 73245, 409545)), (77, 5, (0, 6840, 75240, 287640)),
])
def test_dimer_sectors_and_physical_bits(valence, core, offsets):
    spec = FockBasisSpec.from_args(80, valence, 6, core)
    basis = restrict_fock_basis(spec, range(20, 80), 58, method='combinadic')
    assert basis.sector_offsets == offsets
    for h, (start, end) in enumerate(zip(offsets, offsets[1:])):
        assert end - start == comb(20, 80 - valence - h) * comb(60, h) * comb(6, core)
        for i in (start, (start + end) // 2, end - 1):
            state = basis.decode(i)
            assert state.bit_count() == valence + core
            assert (state >> 80).bit_count() == core
            assert ((state >> 20) & ((1 << 60) - 1)).bit_count() == 60 - h
            assert basis.encode(state) == i


def test_construction_uses_only_occupations(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("enumerated determinants or requested the unrestricted dimension")

    spec = FockBasisSpec.from_args(100, 50)  # C(100, 50) exceeds Py_ssize_t.
    with monkeypatch.context() as patch:
        patch.setattr(FockBasisSpec, '__len__', forbidden)
        patch.setattr(FockBinByN, 'decode', forbidden)
        patch.setattr(FockBasis, '__init__', forbidden)
        patch.setattr(fb, '_restricted_states', forbidden)
        huge = restrict_fock_basis(spec, [], method='combinadic')
        assert huge.sector_offsets[-1] == comb(100, 50)
        only = restrict_fock_basis(huge, range(50), 50, method='combinadic')
        # Choosing one electron from each pair has 2**28 possible count
        # assignments before imposing this window. Only one branch is feasible.
        pairs = FockBasisSpec(((2, 1),) * 28)
        odds = restrict_fock_basis(pairs, range(1, 56, 2), 28, method='combinadic')
    assert len(only) == len(odds) == 1
    assert only.decode(0) == (1 << 50) - 1
    assert odds.decode(0) == sum(1 << i for i in range(1, 56, 2))


def test_invalid_inputs_and_foreign_states():
    spec = FockBasisSpec.from_args(4, 2)
    # Even an explicit list carrying parent metadata might omit determinants.
    for parent in (FockBasis([3], 4, spec=spec), restrict_fock_basis(spec, [0], 1)):
        with pytest.raises(TypeError, match='determinant list'):
            restrict_fock_basis(parent, [0], method='combinadic')
    with pytest.raises(ValueError, match='method'):
        restrict_fock_basis(spec, [0], method='unknown')
    with pytest.raises(ValueError, match='shell occupancy'):
        restrict_fock_basis(FockBasisSpec.from_args(4, 5), [], method='combinadic')
    basis = restrict_fock_basis(spec, [2, 3], 2, method='combinadic')
    for state in (0, 3, -1, (1 << 4) | 12):
        with pytest.raises(KeyError) as err:
            basis.encode(state)
        assert err.value.args == (state,)


@pytest.mark.parametrize('groups, counts', [
    (((0, 1), (1, 2)), [(1, 1)]), (((1,),), [(0,)]), (((),), [(0,)]),
    (((0,),), [(2,)]), (((0,),), [()]), (((0,),), [(1,), (1,)]),
])
def test_direct_sum_rejects_ambiguous_or_invalid_sectors(groups, counts):
    with pytest.raises(ValueError):
        FockBasisDirectSum(groups, counts)
