"""Consistency of the Cowan atomic data in edrixs/atom_data."""
import json
import re
from importlib.resources import files

import numpy as np
import pytest

import edrixs
from edrixs.utils import slater_integrals_name

L_OF = {'s': 0, 'p': 1, 'd': 2, 'f': 3}
FULL = {'s': 2, 'p': 6, 'd': 10, 'f': 14}
VALENCE = {'3d': '4p', '4d': '5p', '5d': '6p', '4f': '5d', '5f': '6d'}

FILES = sorted(f for f in files('edrixs.atom_data').iterdir() if f.name.endswith('.json'))


def load(path):
    return json.loads(path.read_text())


def split_key(key):
    parts = [(p[:2], int(p[2:])) for p in key.split('_')]
    if len(parts) > 1 and parts[-1][0] not in VALENCE[parts[0][0]] \
            and parts[-1][1] == FULL[parts[-1][0][1]] - 1:
        return parts[:-1], parts[-1]
    return parts, None


def test_all_families_present():
    names = {f.name[:-5] for f in FILES}
    for el in ['K', 'Zn', 'Rb', 'Cd', 'Cs', 'Lu', 'Hf', 'Hg', 'Fr', 'Cf']:
        assert el in names


@pytest.mark.parametrize('path', FILES, ids=lambda p: p.name)
def test_entries_are_consistent(path):
    data = load(path)
    for key, entry in data.items():
        if 'ene' in entry:
            assert len(entry['ene']) in (1, 2)
            assert all(e > 0 for e in entry['ene'])
            continue
        assert re.fullmatch(r'(\d[spdf]\d+)(_\d[spdf]\d+)*', key), key
        valence, core = split_key(key)
        shells = [s[1] for s, _ in valence] + ([core[0][1]] if core else [])
        names = slater_integrals_name(shells)
        assert len(entry['slater']) <= len(names), key
        assert len(entry['soc']) == len(shells), key
        assert all(np.isfinite(entry['slater'])) and min(entry['slater']) >= 0, key
        assert all(np.isfinite(entry['soc'])) and min(entry['soc']) >= 0, key
        # A valence shell that can hold two electrons has its Slater integrals,
        # except in alkali metals, where v^2 would be a negative ion.
        v, n = valence[0]
        alkali = path.name[:-5] in ('K', 'Rb', 'Cs', 'Fr')
        if L_OF[v[1]] > 0 and n < FULL[v[1]] and not (alkali and n < 2):
            assert entry['slater'][1] > 0, key
            # F_k decrease with k
            nk = L_OF[v[1]]
            fk = entry['slater'][1:nk + 1]
            assert all(a > b for a, b in zip(fk, fk[1:])), key


@pytest.mark.parametrize('path', FILES, ids=lambda p: p.name)
def test_every_initial_state_has_its_l3_edge(path):
    """get_atom_data works for each single-shell initial state with an edge."""
    atom = path.name[:-5]
    data = load(path)
    for key in data:
        if re.fullmatch(r'\d[df]\d+', key):
            v, n = key[:2], int(key[2:])
            if n < FULL[v[1]]:
                res = edrixs.get_atom_data(atom, v, n, edge='L3')
                assert res['c_soc'] > 0
                assert res['edge_ene'][0] > 0


def test_ni_d9_values_issue_199():
    """Ni 2p5 3d9 matches the Hartree-Fock values used in Quanty."""
    res = edrixs.get_atom_data('Ni', '3d', 8, edge='L3')
    slat = dict(res['slater_n'])
    assert np.isclose(slat['F2_11'], 13.0058, atol=1e-3)
    assert np.isclose(slat['F4_11'], 8.0839, atol=1e-3)
    assert np.isclose(slat['F2_12'], 7.7213, atol=1e-3)
    assert np.isclose(res['c_soc'], 11.507, atol=1e-3)
    assert not np.isclose(dict(edrixs.get_atom_data('Ni', '3d', 9)['slater_i'])['F2_11'],
                          dict(edrixs.get_atom_data('Ni', '3d', 8)['slater_i'])['F2_11'])


def test_sm_values_issue_241():
    """Sm 4f6 is no longer a copy of 4f5."""
    f5 = dict(edrixs.get_atom_data('Sm', '4f', 5)['slater_i'])
    f6 = dict(edrixs.get_atom_data('Sm', '4f', 6)['slater_i'])
    assert f6['F2_11'] < f5['F2_11']
    assert np.isclose(f6['F2_11'], 12.5194, atol=1e-3)


def test_new_elements():
    res = edrixs.get_atom_data('Ce', '4f', 1, edge='M5')
    assert len(res['slater_n']) == 4 + 3 + 3 + 3  # ff, fd, G_fd, dd
    res = edrixs.get_atom_data('Ru', '4d', 5, edge='L3')
    assert res['c_soc'] > 0
    res = edrixs.get_atom_data('Ce', ('4f', '5d'), (1, 0), edge='L3', trans_to_which=2)
    assert res['v_soc_n'][1] > 0
