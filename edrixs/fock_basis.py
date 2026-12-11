#!/usr/bin/env python
"""Fock-basis construction and integer-encoded basis objects."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field
import itertools
from math import comb, prod
from operator import index as _index
from typing import NamedTuple

import numpy as np

__all__ = [
    'FockBasisSpec', 'FockBasis', 'FockBinByN', 'FockBasisDirectSum',
    'get_basis', 'build_fock_basis', 'get_fock_basis_int', 'get_fock_basis_combinadic',
    'restrict_fock_basis',
    'fock_bin', 'get_fock_bin_by_N', 'get_fock_half_N',
    'get_fock_full_N', 'get_fock_basis_by_NLz', 'get_fock_basis_by_NSz',
    'get_fock_basis_by_NJz', 'get_fock_basis_by_N_abelian',
    'get_fock_basis_by_N_LzSz', 'write_fock_dec_by_N',
]


@dataclass(frozen=True, slots=True)
class FockBasisSpec:
    """Specify one occupation sector by the electron count of each orbital group."""

    shapes: tuple[tuple[int, int], ...]

    def __post_init__(self):
        shapes = tuple((int(norb), int(nocc)) for norb, nocc in self.shapes)
        object.__setattr__(self, 'shapes', shapes)

    @classmethod
    def from_args(cls, *args):
        """Build a specification from ``(norbs, nocc)`` pairs."""
        if len(args) % 2 != 0:
            raise ValueError("number of basis arguments must be even")
        return cls(tuple(zip(args[0::2], args[1::2])))

    @property
    def norbs(self):
        """Total number of spin-orbitals."""
        return sum(norb for norb, _ in self.shapes)

    def __len__(self):
        return prod(comb(norb, nocc) for norb, nocc in self.shapes)


class FockBasis:
    """
    Explicit Fock basis with integer determinants in the caller's order.

    Orbital zero is stored as the least significant bit, as in native Fortran.
    Orbital ``i`` has mask ``1 << i``; occupation lists remain in orbital
    order, with orbital zero first.

    Parameters
    ----------
    basis_int : sequence of int
        Integer encodings of the basis states in matrix-index order.
    norbs : int
        Number of spin-orbitals represented by each state.
    spec : FockBasisSpec or None, optional
        Structured sector description when the basis was generated from fixed
        shell occupancies. Arbitrary explicit bases may leave this as ``None``.
    """

    def __init__(self, basis_int, norbs, spec=None):
        self.basis_int = [int(value) for value in basis_int]
        self.norbs = int(norbs)
        self.spec = spec
        self.lookup = {value: index for index, value in enumerate(self.basis_int)}

    def __len__(self):
        return len(self.basis_int)

    def encode(self, value):
        """Return the basis position of an integer-encoded Fock state."""
        return self.lookup[int(value)]

    def decode(self, position):
        """Return the integer-encoded Fock state at ``position``."""
        return self.basis_int[position]


@dataclass(slots=True)
class FockBinByN:
    """Implicit combinadic basis for one joint occupation pattern across shells."""

    shapes: tuple[tuple[int, int], ...]
    spec: FockBasisSpec = field(init=False)
    shell_norbs: tuple[int, ...] = field(init=False)
    norbs: int = field(init=False)
    noccus: tuple[int, ...] = field(init=False)
    sizes: tuple[int, ...] = field(init=False)
    num_subspaces: int = field(init=False)
    num_orbitals: int = field(init=False)
    dim: int = field(init=False)
    offsets: tuple[int, ...] = field(init=False)
    strides: tuple[int, ...] = field(init=False)
    min_decode: int = field(init=False)
    max_decode: int = field(init=False)

    def __post_init__(self):
        self.spec = FockBasisSpec(tuple(self.shapes))
        self.shapes = self.spec.shapes
        self.shell_norbs = tuple(norb for norb, _ in self.shapes)
        self.norbs = self.spec.norbs
        self.noccus = tuple(nocc for _, nocc in self.shapes)
        self.sizes = tuple(comb(norb, nocc) for norb, nocc in self.shapes)
        self.num_subspaces = len(self.shapes)
        self.num_orbitals = self.norbs
        self.dim = prod(self.sizes)

        running = 0
        offsets = []
        for norb in self.shell_norbs:
            offsets.append(running)
            running += norb
        self.offsets = tuple(offsets)

        # The first shell varies fastest, matching get_fock_bin_by_N.
        stride = 1
        strides = []
        for size in self.sizes:
            strides.append(stride)
            stride *= size
        self.strides = tuple(strides)
        self.min_decode, self.max_decode = _min_max_decode(self.shapes)

    @classmethod
    def from_spec(cls, spec):
        """Build an implicit basis from a :class:`FockBasisSpec`."""
        return cls(spec.shapes)

    def __len__(self):
        return self.dim

    def encode(self, state):
        """Return the canonical EDRIXS index of ``state``."""
        index = _encode_combinadic(
            int(state), self.shell_norbs, self.noccus, self.offsets,
            self.sizes, self.strides,
        )
        if index < 0:
            raise KeyError(int(state))
        return index

    def decode(self, index):
        """Return the integer-encoded state at the canonical EDRIXS index."""
        if index < 0:
            index += self.dim
        if index < 0 or index >= self.dim:
            raise IndexError(index)
        return _decode_combinadic(
            int(index), self.shell_norbs, self.noccus, self.offsets, self.sizes
        )

    def jit_args(self):
        """Return compact numeric metadata for an explicitly requested JIT path."""
        return (
            np.asarray(self.shell_norbs, dtype=np.int64),
            np.asarray(self.noccus, dtype=np.int64),
            np.asarray(self.offsets, dtype=np.int64),
            np.asarray(self.sizes, dtype=np.int64),
            np.asarray(self.strides, dtype=np.int64),
            np.uint64(self.min_decode),
            np.uint64(self.max_decode),
        )


class _DirectSumJitArgs(NamedTuple):
    widths: np.ndarray
    shell_offsets: np.ndarray
    occupations: np.ndarray
    sizes: np.ndarray
    strides: np.ndarray
    sector_offsets: np.ndarray
    group_masks: np.ndarray
    sorted_keys: np.ndarray
    sector_indices: np.ndarray
    runs: np.ndarray


class FockBasisDirectSum:
    """Implicit sum of disjoint fixed-occupation sectors on the same orbitals.

    Constructed by :func:`get_basis` or :func:`restrict_fock_basis`. Each group
    lists its physical spin-orbital indices in local combinadic order. Together
    they partition ``0, ..., norbs - 1``. Each occupation tuple selects one sector.
    Sectors are concatenated in the supplied order. ``sector_offsets`` includes
    the end of the last sector. The individual sectors use packed group order.
    For state ``i`` of sector ``k``, ``decode(sector_offsets[k] + i)`` returns the
    determinant in physical orbital order.
    """

    def __init__(self, groups, occupations):
        self.groups = tuple(tuple(map(_index, group)) for group in groups)
        widths = tuple(map(len, self.groups))
        orbitals = tuple(itertools.chain.from_iterable(self.groups))
        self.norbs = len(orbitals)
        if 0 in widths or set(orbitals) != set(range(self.norbs)):
            raise ValueError("groups must partition the physical orbitals into nonempty groups")
        self._masks = tuple(sum(1 << i for i in group) for group in self.groups)
        # Each run moves as a bit field. The common case of consecutive
        # shells in physical order needs no packing at all.
        self._runs = ()
        if orbitals != tuple(range(self.norbs)):
            starts = [0] + [i for i in range(1, self.norbs)
                            if orbitals[i] != orbitals[i - 1] + 1]
            self._runs = tuple((orbitals[a], a, (1 << (b - a)) - 1)
                               for a, b in zip(starts, starts[1:] + [self.norbs]))

        sectors = []
        self._sector_index = {}
        for counts in occupations:
            counts = tuple(map(_index, counts))
            if len(counts) != len(widths) or any(c < 0 or c > w for c, w in zip(counts, widths)):
                raise ValueError("sector occupations must fit their orbital groups")
            if counts in self._sector_index:
                raise ValueError("duplicate sector occupations")
            self._sector_index[counts] = len(sectors)
            sectors.append(FockBinByN(tuple(zip(widths, counts))))
        self.sectors = tuple(sectors)
        self.sector_offsets = tuple(itertools.accumulate((s.dim for s in sectors), initial=0))

    def __len__(self):
        return self.sector_offsets[-1]

    def decode(self, index):
        """Return the physical state at a global matrix index."""
        index = _index(index)
        dim = self.sector_offsets[-1]
        if index < 0:
            index += dim
        if not 0 <= index < dim:
            raise IndexError(index)
        block = bisect_right(self.sector_offsets, index) - 1
        packed = self.sectors[block].decode(index - self.sector_offsets[block])
        if self._runs:
            return sum(((packed >> local) & bits) << phys for phys, local, bits in self._runs)
        return packed

    def encode(self, state):
        """Return the global matrix index, or raise KeyError for an excluded state."""
        state = _index(state)
        if state < 0 or state.bit_length() > self.norbs:
            raise KeyError(state)
        counts = tuple((state & mask).bit_count() for mask in self._masks)
        try:
            block = self._sector_index[counts]
        except KeyError:
            raise KeyError(state) from None
        packed = state
        if self._runs:
            packed = sum(((state >> phys) & bits) << local for phys, local, bits in self._runs)
        return self.sector_offsets[block] + self.sectors[block].encode(packed)

    def jit_args(self):
        """Pack only sector and orbital metadata for the shared Numba builder."""
        if self.norbs > 64:
            raise ValueError("Numba operator construction supports at most 64 orbitals")
        widths = tuple(map(len, self.groups))
        shape = (len(self.sectors), len(widths))

        def table(attribute):
            rows = [getattr(s, attribute) for s in self.sectors]
            return np.asarray(rows, np.int64).reshape(shape)

        # Mixed-radix occupation keys fit in uint64: product(w + 1) <= 2**sum(w).
        keys = []
        for sector in self.sectors:
            key = 0
            for count, width in zip(sector.noccus, widths):
                key = key * (width + 1) + count
            keys.append(key)
        keys = np.asarray(keys, dtype=np.uint64)
        order = np.argsort(keys)
        offsets = tuple(itertools.accumulate(widths, initial=0))[:-1]
        return _DirectSumJitArgs(
            np.asarray(widths, np.int64), np.asarray(offsets, np.int64),
            table('noccus'), table('sizes'), table('strides'),
            np.asarray(self.sector_offsets, np.int64), np.asarray(self._masks, np.uint64),
            keys[order], order.astype(np.int64, copy=False),
            np.asarray(self._runs, np.uint64).reshape(-1, 3),
        )


def _hash_decoder(rank, norb, nocc):
    """Decode a reflected colex rank with orbital zero in the low bit."""
    if nocc == 0:
        return 0
    state = 0
    j = nocc
    i = norb - 1
    c = comb(i, j)
    while i >= 0 and j > 0:
        if c <= rank:
            state |= 1 << (norb - 1 - i)
            rank -= c
            old_i, old_j = i, j
            i -= 1
            j -= 1
            if j == 0 or i < 0:
                break
            c = (c * old_j) // old_i
        else:
            if i == 0:
                break
            c = (c * (i - j)) // i
            i -= 1
    return state


def _hash_encoder(state, norb):
    """Encode one shell into its reflected colex combinadic rank."""
    state = int(state) & ((1 << norb) - 1)
    rank = 0
    k = 1
    # Reflect orbital positions for the historical occupation-list ordering.
    while state:
        pos = state.bit_length() - 1
        rank += comb(norb - 1 - pos, k)
        k += 1
        state ^= 1 << pos
    return rank


def _decode_combinadic(index, norbs, noccus, offsets, sizes):
    """Decode using the historical EDRIXS shell and state ordering."""
    state = 0
    for norb, nocc, offset, size in zip(norbs, noccus, offsets, sizes):
        shell_rank = index % size
        index //= size
        colex_rank = size - 1 - shell_rank
        state |= _hash_decoder(colex_rank, norb, nocc) << offset
    return state


def _encode_combinadic(state, norbs, noccus, offsets, sizes, strides):
    """Encode using the historical EDRIXS shell and state ordering."""
    index = 0
    for norb, nocc, offset, size, stride in zip(
            norbs, noccus, offsets, sizes, strides):
        mask = (1 << norb) - 1
        shell_state = (state >> offset) & mask
        if shell_state.bit_count() != nocc:
            return -1
        shell_rank = size - 1 - _hash_encoder(shell_state, norb)
        index += shell_rank * stride
    return index


def _min_max_decode(shapes):
    state_min = 0
    state_max = 0
    running = 0
    for norb, nocc in shapes:
        shell_min = (1 << nocc) - 1
        shell_max = shell_min << (norb - nocc)
        state_min |= shell_min << running
        state_max |= shell_max << running
        running += norb
    return state_min, state_max


def get_fock_basis_int(*args):
    """
    Build an explicit :class:`FockBasis` for fixed shell occupancies.

    The state ordering is the historical EDRIXS ordering produced by
    :func:`get_fock_bin_by_N`.
    """
    if len(args) % 2 != 0:
        print("Error: number of arguments is not even")
        return None
    spec = FockBasisSpec.from_args(*args)
    combinadic_basis = FockBinByN.from_spec(spec)
    basis_int = [
        combinadic_basis.decode(index) for index in range(len(combinadic_basis))
    ]
    return FockBasis(basis_int, spec.norbs, spec=spec)


def get_fock_basis_combinadic(*args):
    """Build an implicit combinadic basis for fixed shell occupancies."""
    if len(args) % 2 != 0:
        print("Error: number of arguments is not even")
        return None
    return FockBinByN.from_spec(FockBasisSpec.from_args(*args))


def build_fock_basis(basis, method='combinadic'):
    """Realize a compact basis specification with the requested representation."""
    if isinstance(basis, (FockBasis, FockBinByN, FockBasisDirectSum)):
        return basis
    if not isinstance(basis, FockBasisSpec):
        raise TypeError("basis must be a FockBasisSpec or a realized Fock basis")

    if method == 'combinadic':
        return FockBinByN.from_spec(basis)
    if method == 'explicit':
        args = tuple(value for shape in basis.shapes for value in shape)
        return get_fock_basis_int(*args)
    raise ValueError("basis method must be 'combinadic' or 'explicit'")


def get_basis(norbs, nelectrons, *shell_args, orbitals=None, min_electrons=0,
              max_electrons=None, method='combinadic'):
    """Build an ordered Fock basis, optionally restricting selected spin-orbitals.

    Parameters
    ----------
    norbs, nelectrons : int
        Number of spin-orbitals and fixed electron count in the first group.
    *shell_args : int
        Additional alternating group sizes and electron counts. Groups occupy
        consecutive physical spin-orbitals in the order supplied.
    orbitals : iterable of int or None, optional
        Physical indices to restrict. Indices may cross group boundaries and
        duplicates count once. Omit this argument for the full specified sector.
    min_electrons, max_electrons : int, optional
        Inclusive bounds on the total occupation of ``orbitals``. The defaults
        are zero and the number of distinct selected orbitals, respectively.
    method : {'combinadic', 'explicit'}, optional
        Store only occupation-sector metadata (default), or materialize the
        retained determinants in the same order. With a selection, the factory
        builds the allowed occupation sectors directly, in order of increasing
        holes and then lexicographically by group occupations.

    Returns
    -------
    FockBinByN or FockBasisDirectSum or FockBasis
        A basis supporting ``len``, ``norbs``, ``encode`` and ``decode``.

    Examples
    --------
    Keep up to two ligand holes in a 13-electron valence space with a filled core.

    >>> basis = get_basis(20, 13, 6, 6, orbitals=range(10, 20), min_electrons=8)
    >>> basis.norbs, len(basis)
    (26, 13560)
    """
    spec = FockBasisSpec.from_args(*map(_index, (norbs, nelectrons, *shell_args)))
    if any(not 0 <= count <= width for width, count in spec.shapes):
        raise ValueError("shell occupancy must be between zero and the shell size")
    if orbitals is None:
        if min_electrons != 0 or max_electrons is not None:
            raise ValueError("occupation bounds require an orbital selection")
        return build_fock_basis(spec, method=method)

    if method not in ('combinadic', 'explicit'):
        raise ValueError("basis method must be 'combinadic' or 'explicit'")
    compact = restrict_fock_basis(spec, orbitals, min_electrons, max_electrons,
                                  method='combinadic')
    if method == 'combinadic':
        return compact
    return FockBasis((compact.decode(i) for i in range(len(compact))), compact.norbs)


def _restricted_states(spec, mask, minimum, maximum):
    """Enumerate feasible branches in the same order as combinadic decode."""
    shells = []
    offset = lower = upper = 0
    for norb, nocc in spec.shapes:
        if not 0 <= nocc <= norb:
            raise ValueError("shell occupancy must be between zero and the shell size")
        selected = (mask >> offset) & ((1 << norb) - 1)
        # Lower-index shells vary fastest and are still undecided when we
        # visit this shell. Cache their joint occupancy bounds.
        shells.append((offset, norb, nocc, selected, lower, upper))
        count = selected.bit_count()
        lower += max(0, nocc - (norb - count))
        upper += min(nocc, count)
        offset += norb

    if lower > maximum or upper < minimum:
        return
    if not shells:
        yield 0
        return

    # Within a shell, visit low orbitals first, occupied before empty.
    # An explicit stack also works for specs wider than Python's recursion limit.
    stack = [(len(shells) - 1, 0, shells[-1][2], 0, 0)]
    while stack:
        shell, orbital, needed, state, occupied = stack.pop()
        offset, norb, _, selected, lower, upper = shells[shell]
        slots = norb - orbital
        selected_slots = (selected >> orbital).bit_count()
        if occupied + lower + max(0, needed - (slots - selected_slots)) > maximum:
            continue
        if occupied + upper + min(needed, selected_slots) < minimum:
            continue

        if 0 < needed < slots:
            stack.append((shell, orbital + 1, needed, state, occupied))
            stack.append((shell, orbital + 1, needed - 1, state | (1 << (offset + orbital)),
                          occupied + ((selected >> orbital) & 1)))
            continue

        # The remaining orbitals are either all occupied or all empty.
        if needed:
            state |= ((1 << slots) - 1) << (offset + orbital)
            occupied += selected_slots
        if shell:
            stack.append((shell - 1, 0, shells[shell - 1][2], state, occupied))
        else:
            yield state


def _split_occupations(splits, counts, minimum, maximum):
    """Distribute each parent occupation over its unselected and selected orbitals."""
    bounds = [(max(0, count - len(outside)), min(count, len(inside)))
              for (outside, inside), count in zip(splits, counts)]
    # Bound the total contribution of the undivided groups before expanding a branch.
    suffix_low = [0] * (len(counts) + 1)
    suffix_high = suffix_low.copy()
    for i in reversed(range(len(counts))):
        suffix_low[i] = suffix_low[i + 1] + bounds[i][0]
        suffix_high[i] = suffix_high[i + 1] + bounds[i][1]
    if suffix_low[0] > maximum or suffix_high[0] < minimum:
        return

    stack = [(0, 0, ())]
    while stack:
        i, selected, prefix = stack.pop()
        if i == len(counts):
            yield -selected, prefix  # Sort sectors by increasing selected holes.
            continue
        lo = max(bounds[i][0], minimum - selected - suffix_high[i + 1])
        hi = min(bounds[i][1], maximum - selected - suffix_low[i + 1])
        outside, inside = splits[i]
        for k in range(lo, hi + 1):
            child = prefix
            if outside:
                child += (counts[i] - k,)
            if inside:
                child += (k,)
            stack.append((i + 1, selected + k, child))


def _restricted_combinadic(basis, mask, minimum, maximum):
    if isinstance(basis, FockBasisDirectSum):
        groups = basis.groups
        occupations = (s.noccus for s in basis.sectors)
    else:
        groups, counts = [], []
        offset = 0
        for width, count in basis.shapes:
            if not 0 <= count <= width:
                raise ValueError("shell occupancy must be between zero and the shell size")
            if width:
                groups.append(range(offset, offset + width))
                counts.append(count)
            offset += width
        occupations = (counts,)

    splits = []
    for group in groups:
        outside, inside = [], []
        for orbital in group:
            if mask & (1 << orbital):
                inside.append(orbital)
            else:
                outside.append(orbital)
        splits.append((outside, inside))
    refined_groups = [group for pair in splits for group in pair if group]
    sectors = sorted(sector for counts in occupations
                     for sector in _split_occupations(splits, counts, minimum, maximum))
    return FockBasisDirectSum(refined_groups, (counts for _, counts in sectors))


def restrict_fock_basis(basis, orbitals, min_electrons=0, max_electrons=None, *,
                        method='explicit'):
    """Keep states whose occupation of selected spin-orbitals lies in a range.

    Parameters
    ----------
    basis : FockBasisSpec, FockBasis, FockBinByN or FockBasisDirectSum
        Sector specification for direct generation, or a realized basis to filter.
    orbitals : iterable of int
        Zero-based spin-orbital indices. Duplicate indices count only once.
    min_electrons : int, optional
        Minimum occupation of the selected orbitals. Default is zero.
    max_electrons : int or None, optional
        Maximum occupation of the selected orbitals. ``None`` (the default)
        means the number of distinct selected orbitals. The bounds must
        satisfy ``0 <= min_electrons <= max_electrons <= len(set(orbitals))``.
    method : {'explicit', 'combinadic'}, optional
        The default returns an explicit list-backed basis in input order.
        Use ``'combinadic'`` on a sector specification, an implicit fixed
        sector or a previous direct sum to store only fixed sector descriptions.

    Returns
    -------
    FockBasis or FockBasisDirectSum
        Both use the input physical orbital numbering. An empty selection of
        qualifying states gives a basis of dimension zero.

    Notes
    -----
    The explicit method prunes infeasible branches of a specification or filters
    the states of a realized basis. The combinadic method splits each existing
    orbital group into unselected and selected orbitals. It enumerates feasible
    group occupations. Blocks are ordered by increasing holes on the selection
    of this call, then lexicographically by their electron occupations.
    Use ``encode`` and ``decode`` to translate vector indices between this and
    other basis orderings. Applying a second restriction refines the retained
    blocks, including when the two orbital selections overlap.

    Examples
    --------
    For ten impurity spin-orbitals followed by ten ligand spin-orbitals,
    retain at most two ligand holes in a 13-electron basis:

    >>> basis = FockBasisSpec.from_args(20, 13)
    >>> restricted = restrict_fock_basis(basis, range(10, 20), 8)
    >>> len(restricted)
    13560

    Store the same states as three implicit sectors, ordered by ligand holes:

    >>> compact = restrict_fock_basis(basis, range(10, 20), 8, method='combinadic')
    >>> len(compact), len(compact.sectors)
    (13560, 3)

    Equivalently, allow at most five impurity electrons:

    >>> len(restrict_fock_basis(basis, range(10), max_electrons=5))
    13560
    """
    if not isinstance(basis, (FockBasisSpec, FockBasis, FockBinByN, FockBasisDirectSum)):
        raise TypeError("basis must be a FockBasisSpec or a realized Fock basis")
    if method not in ('explicit', 'combinadic'):
        raise ValueError("restriction method must be 'explicit' or 'combinadic'")
    if method == 'combinadic' and isinstance(basis, FockBasis):
        raise TypeError("combinadic restriction requires a sector specification or implicit "
                        "basis; use method='explicit' to filter a determinant list")

    mask = 0
    for orbital in orbitals:
        orbital = _index(orbital)
        if not 0 <= orbital < basis.norbs:
            raise ValueError("orbital indices must be between 0 and basis.norbs - 1")
        mask |= 1 << orbital
    nselected = mask.bit_count()

    min_electrons = _index(min_electrons)
    max_electrons = nselected if max_electrons is None else _index(max_electrons)
    if not 0 <= min_electrons <= max_electrons <= nselected:
        raise ValueError(
            "electron bounds must satisfy 0 <= min_electrons <= max_electrons "
            "<= number of selected orbitals"
        )

    if method == 'combinadic':
        return _restricted_combinadic(basis, mask, min_electrons, max_electrons)
    if isinstance(basis, FockBasisSpec):
        return FockBasis(_restricted_states(basis, mask, min_electrons, max_electrons),
                         basis.norbs)
    if isinstance(basis, FockBasis):
        states = basis.basis_int
    else:
        states = (basis.decode(position) for position in range(len(basis)))
    return FockBasis(
        (state for state in states
         if min_electrons <= (state & mask).bit_count() <= max_electrons),
        basis.norbs,
    )


def fock_bin(n, k):
    """
    Return all the possible :math:`n`-length binary
    where :math:`k` of :math:`n` digitals are set to 1.

    Parameters
    ----------
    n: int
        Binary length :math:`n`.
    k: int
        How many digitals are set to be 1.

    Returns
    -------
    res: list of int-lists
        A list of list containing the binary digitals.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.fock_bin(4, 2)
    [[1, 1, 0, 0],
     [1, 0, 1, 0],
     [1, 0, 0, 1],
     [0, 1, 1, 0],
     [0, 1, 0, 1],
     [0, 0, 1, 1]]
    """
    if n == 0:
        return [[0]]

    result = []
    for occupied in itertools.combinations(range(n), k):
        state = [0] * n
        for orbital in occupied:
            state[orbital] = 1
        result.append(state)
    return result


def get_fock_bin_by_N(*args):
    """
    Get binary form to represent a Fock state.

    Parameters
    ----------
    args: ints
        args[0]: number of orbitals for 1st-shell,

        args[1]: number of occupancy for 1st-shell,

        args[2]: number of orbitals for 2nd-shell,

        args[3]: number of occupancy for 2nd-shell,

        ...

        args[ :math:`2N-2`]: number of orbitals for :math:`N` th-shell,

        args[ :math:`2N-1`]: number of occupancy for :math:`N` th-shell.

    Returns
    -------
    result: list of int list
        The binary form of Fock states.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.get_fock_bin_by_N(4, 2)
    [[1, 1, 0, 0],
     [1, 0, 1, 0],
     [1, 0, 0, 1],
     [0, 1, 1, 0],
     [0, 1, 0, 1],
     [0, 0, 1, 1]]

    >>> edrixs.get_fock_bin_by_N(4, 2, 2, 1)
    [[1, 1, 0, 0, 1, 0],
     [1, 0, 1, 0, 1, 0],
     [1, 0, 0, 1, 1, 0],
     [0, 1, 1, 0, 1, 0],
     [0, 1, 0, 1, 1, 0],
     [0, 0, 1, 1, 1, 0],
     [1, 1, 0, 0, 0, 1],
     [1, 0, 1, 0, 0, 1],
     [1, 0, 0, 1, 0, 1],
     [0, 1, 1, 0, 0, 1],
     [0, 1, 0, 1, 0, 1],
     [0, 0, 1, 1, 0, 1]]
    """
    narg = len(args)
    if narg % 2 != 0:
        print("Error: number of arguments is not even")
        return None

    if narg == 2:
        return fock_bin(args[0], args[1])

    result = []
    first_shell = fock_bin(args[0], args[1])
    remaining_shells = get_fock_bin_by_N(*args[2:])
    for remaining in remaining_shells:
        for first in first_shell:
            result.append(first + remaining)
    return result


def get_fock_half_N(N):
    """Group half-space integer states by particle number."""
    result = [[] for _ in range(N + 1)]
    for state in range(2**N):
        result[bin(state).count('1')].append(state)
    return result


def get_fock_full_N(norb, N):
    """
    Get the decimal digitals to represent Fock states.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Number of occupancy.

    Returns
    -------
    res: list of int
        The decimal digitals to represent Fock states.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.fock_bin(4, 2)
    [[1, 1, 0, 0],
     [1, 0, 1, 0],
     [0, 1, 1, 0],
     [1, 0, 0, 1],
     [0, 1, 0, 1],
     [0, 0, 1, 1]]

    >>> edrixs.get_fock_full_N(4, 2)
    [3, 5, 6, 9, 10, 12]
    """
    result = []
    half_basis = get_fock_half_N(norb // 2)
    for left_occupancy in range(norb // 2 + 1):
        right_occupancy = N - left_occupancy
        if 0 <= right_occupancy <= norb // 2:
            result.extend(
                left * 2**(norb // 2) + right
                for left in half_basis[left_occupancy]
                for right in half_basis[right_occupancy]
            )
    return result


def get_fock_basis_by_NLz(norb, N, lz_list, *, basis=None):
    """
    Group fixed-particle-number determinants by total orbital projection.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Total number of electrons.
    lz_list: list of int
        Quantum number :math:`l_{z}` for each orbital.
    basis : FockBasisSpec, FockBinByN, FockBasisDirectSum or FockBasis, optional
        An ``N``-electron basis, such as one returned by :func:`get_basis`.
        Omit to enumerate states with :func:`get_fock_full_N`.

    Returns
    -------
    res: dict
        Integer determinants for each :math:`L_{z}`, in input basis order.
        Empty sectors have empty lists.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.get_fock_basis_by_NLz(6, 2, [-1, -1, 0, 0, 1, 1])
    {-2: [3], -1: [5, 6, 9, 10], 0: [12, 17, 18, 33, 34],
     1: [20, 36, 24, 40], 2: [48]}
    """
    return get_fock_basis_by_N_abelian(norb, N, lz_list, basis=basis)


def get_fock_basis_by_NSz(norb, N, sz_list, *, basis=None):
    """
    Group fixed-particle-number determinants by total spin projection.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Total number of electrons.
    sz_list: list of int
        Quantum number :math:`s_{z}` for each orbital.
    basis : FockBasisSpec, FockBinByN, FockBasisDirectSum or FockBasis, optional
        An ``N``-electron basis, such as one returned by :func:`get_basis`.
        Omit to enumerate states with :func:`get_fock_full_N`.

    Returns
    -------
    res: dict
        Integer determinants for each :math:`S_{z}`, in input basis order.
        Empty sectors have empty lists.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.get_fock_basis_by_NSz(6, 2, [1, -1, 1, -1, 1, -1])
    {-2: [10, 34, 40], -1: [],
     0: [3, 6, 9, 12, 18, 33, 36, 24, 48], 1: [], 2: [5, 17, 20]}
    """
    return get_fock_basis_by_N_abelian(norb, N, sz_list, basis=basis)


def get_fock_basis_by_NJz(norb, N, jz_list, *, basis=None):
    """
    Group fixed-particle-number determinants by total angular momentum projection.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Total number of electrons.
    jz_list: list of int
        Quantum number :math:`j_{z}` for each orbital.
    basis : FockBasisSpec, FockBinByN, FockBasisDirectSum or FockBasis, optional
        An ``N``-electron basis, such as one returned by :func:`get_basis`.
        Omit to enumerate states with :func:`get_fock_full_N`.

    Returns
    -------
    res: dict
        Integer determinants for each :math:`J_{z}`, in input basis order.
        Empty sectors have empty lists.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.get_fock_basis_by_NJz(6, 2, [-1, 1, -3, -1, 1, 3])
    {-6: [], -5: [], -4: [5, 12], -3: [], -2: [6, 9, 20], -1: [],
     0: [3, 10, 17, 36, 24], 1: [], 2: [18, 33, 40], 3: [],
     4: [34, 48], 5: [], 6: []}
    """
    return get_fock_basis_by_N_abelian(norb, N, jz_list, basis=basis)


def _projection_states(norb, N, basis):
    """Yield physical determinant integers in the requested basis order."""
    if basis is None:
        yield from get_fock_full_N(norb, N)
        return

    basis = build_fock_basis(basis)
    if basis.norbs != norb:
        raise ValueError("basis.norbs must match norb")
    for i in range(len(basis)):
        state = basis.decode(i)
        if state < 0 or state.bit_length() > norb:
            raise ValueError("basis contains a state outside the physical orbitals")
        if state.bit_count() != N:
            raise ValueError("basis states must have N electrons")
        yield state


def _projection_labels(norb, N, values):
    """Return physical orbital labels and the legacy range of projection keys."""
    labels = tuple(map(_index, values))
    if len(labels) != norb:
        raise ValueError("provide one projection label per spin-orbital")
    count = _index(N)
    return labels, range(min(labels, default=0) * count, max(labels, default=0) * count + 1)


def get_fock_basis_by_N_abelian(norb, N, a_list, *, basis=None):
    """
    Group fixed-particle-number determinants by an additive integer quantum number.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Total number of electrons.
    a_list: list of int
        Quantum number of the Abelian symmetry for each orbital.
    basis : FockBasisSpec, FockBinByN, FockBasisDirectSum or FockBasis, optional
        An ``N``-electron basis, such as one returned by :func:`get_basis`.
        Omit to enumerate states with :func:`get_fock_full_N`.

    Returns
    -------
    sectors : dict
        Maps every integer from ``N * min(a_list)`` to ``N * max(a_list)`` to
        the list of retained determinant integers with that projection, in
        input basis order. Empty sectors have empty lists.
    """
    labels, projections = _projection_labels(norb, N, a_list)
    sectors = {value: [] for value in projections}
    for state in _projection_states(norb, N, basis):
        quantum_number = sum(
            labels[index]
            for index in range(state.bit_length())
            if state >> index & 1
        )
        sectors[quantum_number].append(state)
    return sectors


def get_fock_basis_by_N_LzSz(norb, N, lz_list, sz_list, *, basis=None):
    """
    Group fixed-particle-number determinants by their orbital and spin projections.

    Parameters
    ----------
    norb: int
        Number of orbitals.
    N: int
        Total number of electrons.
    lz_list: list of int
        Quantum number :math:`l_{z}` for each orbital.
    sz_list: list of int
        Quantum number :math:`s_{z}` for each orbital.
    basis : FockBasisSpec, FockBinByN, FockBasisDirectSum or FockBasis, optional
        An ``N``-electron basis, such as one returned by :func:`get_basis`.
        Omit to enumerate states with :func:`get_fock_full_N`.

    Returns
    -------
    sectors : dict
        Integer determinants for each pair (:math:`L_{z}`, :math:`S_{z}`),
        in input basis order. Empty sectors have empty lists.

    Examples
    --------
    >>> import edrixs
    >>> lz = [-1, -1, 0, 0, 1, 1]
    >>> sz = [1, -1, 1, -1, 1, -1]
    >>> edrixs.get_fock_basis_by_N_LzSz(6, 2, lz, sz)[(0, 0)]
    [12, 18, 33]
    """
    lz_list, lz_range = _projection_labels(norb, N, lz_list)
    sz_list, sz_range = _projection_labels(norb, N, sz_list)
    sectors = {(lz, sz): [] for lz in lz_range for sz in sz_range}
    for state in _projection_states(norb, N, basis):
        occupied = [
            index for index in range(state.bit_length())
            if state >> index & 1
        ]
        lz = sum(lz_list[index] for index in occupied)
        sz = sum(sz_list[index] for index in occupied)
        sectors[(lz, sz)].append(state)
    return sectors


def write_fock_dec_by_N(N, r, fname='fock_i.in'):
    """
    Get decimal digitals to represent Fock states, sort them by
    ascending order and then write them to file.

    Parameters
    ----------
    N: int
       Number of orbitals.
    r: int
        Number of occuancy.
    fname: string
        File name.

    Returns
    -------
    ndim: int
        The dimension of the Hilbert space.

    Examples
    --------
    >>> import edrixs
    >>> edrixs.write_fock_dec_by_N(4, 2, 'fock_i.in')
    6

    The first line of ``fock_i.in`` is the total number of Fock states,
    followed by the states in decimal form: ``3, 5, 6, 9, 10, 12``.
    """
    result = get_fock_full_N(N, r)
    result.sort()
    with open(fname, 'w') as stream:
        print(len(result), file=stream)
        for item in result:
            print(item, file=stream)
    return len(result)
