"""The free-energy line names the point group and sigma it stands on.

G carries -RT ln(sigma) from the rotational partition function, and xtb
chooses sigma itself.  :mod:`delfin.dashboard.point_group` reads the group
from the coordinates alone, :mod:`delfin.dashboard.gfn_thermo` reads the
group and sigma xtb printed in its thermo SETUP table, and the free-energy
sentence names both and says what a disagreement can cost.

Every ground-truth geometry is turned by a generic rotation and shifted, so
no symmetry element lies along a coordinate axis.  The xtb outputs under
tests/fixtures/xtb_thermo_symmetry are the tails of real ``xtb --hess``
runs (xtb 6.7.1, GFN2) on water, HCN and acetylene.

Red on the base (origin/agent/viewer-dynamics): the module, the parser and
the sentence's *groups* argument do not exist there.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).resolve().parent / 'fixtures' / 'xtb_thermo_symmetry'
R_KCAL = 1.987204259e-3


def _turn():
    a, b, c = 0.37, 1.13, 2.05
    rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0],
                   [0, 0, 1]])
    ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0],
                   [-math.sin(b), 0, math.cos(b)]])
    rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)],
                   [0, math.sin(c), math.cos(c)]])
    return rz @ ry @ rx


def _xyz(atoms, turn=True):
    rot = _turn() if turn else np.eye(3)
    rows = []
    for sym, pos in atoms:
        x, y, z = rot @ np.asarray(pos, dtype=float) + np.array([1.7, -0.4, 2.3])
        rows.append(f'{sym} {x:.8f} {y:.8f} {z:.8f}')
    return f'{len(rows)}\ntest\n' + '\n'.join(rows) + '\n'


def _ring(sym, r, z, angles_deg):
    return [(sym, (r * math.cos(math.radians(t)), r * math.sin(math.radians(t)), z))
            for t in angles_deg]


WATER = [('O', (0, 0, 0.117)), ('H', (0, 0.757, -0.469)), ('H', (0, -0.757, -0.469))]
AMMONIA = [('N', (0, 0, 0.11))] + _ring('H', 0.94, -0.27, (0, 120, 240))
_T = 0.629
METHANE = [('C', (0, 0, 0)), ('H', (_T, _T, _T)), ('H', (-_T, -_T, _T)),
           ('H', (-_T, _T, -_T)), ('H', (_T, -_T, -_T))]
BENZENE = (_ring('C', 1.39, 0, range(0, 360, 60))
           + _ring('H', 2.47, 0, range(0, 360, 60)))
ETHANE = ([('C', (0, 0, 0.765)), ('C', (0, 0, -0.765))]
          + _ring('H', 1.02, 1.16, (0, 120, 240))
          + _ring('H', 1.02, -1.16, (60, 180, 300)))
ETHYLENE = [('C', (0.665, 0, 0)), ('C', (-0.665, 0, 0)),
            ('H', (1.23, 0.92, 0)), ('H', (1.23, -0.92, 0)),
            ('H', (-1.23, 0.92, 0)), ('H', (-1.23, -0.92, 0))]
CO2 = [('O', (0, 0, -1.16)), ('C', (0, 0, 0)), ('O', (0, 0, 1.16))]
HCN = [('H', (0, 0, -1.6)), ('C', (0, 0, -0.535)), ('N', (0, 0, 0.62))]
SF6 = [('S', (0, 0, 0))] + [('F', v) for v in (
    (1.56, 0, 0), (-1.56, 0, 0), (0, 1.56, 0), (0, -1.56, 0),
    (0, 0, 1.56), (0, 0, -1.56))]
BF3 = [('B', (0, 0, 0))] + _ring('F', 1.31, 0, (0, 120, 240))
CHFCLBR = [('C', (0, 0, 0)), ('H', (0.63, 0.63, 0.63)),
           ('F', (-0.78, -0.78, 0.78)), ('Cl', (-1.02, 1.02, -1.02)),
           ('Br', (1.12, -1.12, -1.12))]
PEROXIDE = [('O', (0, 0.73, 0)), ('O', (0, -0.73, 0)),
            ('H', (0.85, 0.95, 0.35)), ('H', (-0.85, -0.95, 0.35))]
DIAZENE = [('N', (0.62, 0, 0)), ('N', (-0.62, 0, 0)),
           ('H', (0.95, 0.95, 0)), ('H', (-0.95, -0.95, 0))]
_HALF = [('C', (0, 0, 0.77)), ('H', (1.0, 0, 1.1)), ('F', (-0.5, 0.9, 1.2)),
         ('Cl', (-0.6, -1.0, 1.3))]
ANTI_DIHALIDE = _HALF + [(s, tuple(-v for v in p)) for s, p in _HALF]
CH2CLF = [('C', (0, 0, 0)), ('F', (0, 0.9, 1.0)), ('Cl', (0, -1.1, 0.9)),
          ('H', (0.9, 0.1, -0.6)), ('H', (-0.9, 0.1, -0.6))]
# One O-H stretched by 0.02 A along the bond.  Three atoms always lie in a
# plane, so the lowest a distorted water can be is Cs (sigma 1), not C1.
WATER_BENT_OFF = [('O', (0, 0, 0.117)), ('H', (0, 0.757, -0.469)),
                  ('H', (0, -0.757 - 0.0129, -0.469 - 0.0153))]


@pytest.mark.parametrize('atoms, group, sigma, linear', [
    (WATER, 'C2v', 2, False),
    (AMMONIA, 'C3v', 3, False),
    (METHANE, 'Td', 12, False),
    (BENZENE, 'D6h', 12, False),
    (ETHANE, 'D3d', 6, False),
    (ETHYLENE, 'D2h', 4, False),
    (CO2, 'D-inf-h', 2, True),
    (HCN, 'C-inf-v', 1, True),
    (SF6, 'Oh', 24, False),
    (BF3, 'D3h', 6, False),
    (CHFCLBR, 'C1', 1, False),
    (PEROXIDE, 'C2', 2, False),
    (DIAZENE, 'C2h', 2, False),
    (ANTI_DIHALIDE, 'Ci', 1, False),
    (CH2CLF, 'Cs', 1, False),
], ids=['water', 'ammonia', 'methane', 'benzene', 'ethane', 'ethylene',
        'co2', 'hcn', 'sf6', 'bf3', 'chfclbr', 'peroxide', 'diazene',
        'anti-dihalide', 'ch2clf'])
def test_the_group_is_read_from_a_turned_geometry(atoms, group, sigma, linear):
    from delfin.dashboard.point_group import point_group
    got = point_group(_xyz(atoms))
    assert got == {'group': group, 'sigma': sigma, 'linear': linear,
                   'uncertain': False}, got


def test_the_tolerance_decides_a_slightly_bent_water():
    from delfin.dashboard.point_group import point_group
    text = _xyz(WATER_BENT_OFF)
    assert point_group(text, tol=0.1)['group'] == 'C2v'
    tight = point_group(text, tol=0.001)
    assert (tight['group'], tight['sigma']) == ('Cs', 1)
    assert not tight['uncertain']


def test_the_answer_does_not_depend_on_the_frame():
    from delfin.dashboard.point_group import point_group
    for atoms in (BENZENE, SF6, ETHANE):
        assert point_group(_xyz(atoms))['group'] == \
            point_group(_xyz(atoms, turn=False))['group']


def test_what_cannot_be_told_is_c1_uncertain_never_a_guess():
    from delfin.dashboard.point_group import point_group
    for text in ('', 'not a structure', '1\nx\nHe 0 0 0\n'):
        assert point_group(text) == {'group': 'C1', 'sigma': 1,
                                     'linear': False, 'uncertain': True}
    # A regular pentagonal ring with a capping atom is C5v, which this
    # module can name; a heptagon (C7v) it cannot, and says so.
    seven = [('N', (0, 0, 0.5))] + [
        ('C', (1.4 * math.cos(2 * math.pi * k / 7),
               1.4 * math.sin(2 * math.pi * k / 7), 0)) for k in range(7)]
    got = point_group(_xyz(seven))
    assert got['uncertain'] and got['group'] == 'C1' and got['sigma'] == 1


def _fixture(name):
    return (FIXTURES / name).read_text(encoding='utf-8')


@pytest.mark.parametrize('name, group, sigma, linear', [
    ('h2o_hess.txt', 'C2v', 2, False),
    ('hcn_hess.txt', 'C-inf-v', 1, True),
    ('hcch_hess.txt', 'D-inf-h', 2, True),
])
def test_xtbs_own_group_and_sigma_are_read_from_its_thermo_table(
        name, group, sigma, linear):
    from delfin.dashboard.gfn_thermo import read_thermo
    _free, thermo, _modes = read_thermo(_fixture(name), 298.15)
    assert thermo['xtb_group'] == group
    assert thermo['xtb_sigma'] == sigma
    assert thermo['xtb_linear'] is linear


def test_a_run_without_the_table_reads_none_not_a_default():
    from delfin.dashboard.gfn_thermo import read_thermo, xtb_group_name
    _free, thermo, _modes = read_thermo(
        ':: total free energy  -5.0 Eh ::\nTOTAL FREE ENERGY  -5.0\n', 298.15)
    assert thermo['xtb_group'] is None and thermo['xtb_sigma'] is None
    assert thermo['xtb_linear'] is None
    assert xtb_group_name('td') == 'Td' and xtb_group_name('') is None


def test_the_last_table_is_the_one_read():
    from delfin.dashboard.gfn_thermo import xtb_symmetry
    first = _fixture('h2o_hess.txt')
    second = _fixture('hcch_hess.txt')
    assert xtb_symmetry(first + second)['xtb_sigma'] == 2
    assert xtb_symmetry(second + first)['xtb_group'] == 'C2v'


def _thermo(g, h, kelvin=298.15, **xtb):
    return dict({'kelvin': kelvin, 'free_energy': g, 'enthalpy': h}, **xtb)


def test_the_sentence_names_the_group_and_sigma_at_each_end():
    from delfin.dashboard.thermal import free_energy_sentence
    groups = [('reactant', {'group': 'C2v', 'sigma': 2, 'linear': False,
                            'uncertain': False, 'xtb_sigma': 2}),
              ('saddle', {'group': 'Cs', 'sigma': 1, 'linear': False,
                          'uncertain': False, 'xtb_sigma': 1})]
    said = free_energy_sentence(_thermo(-5.0, -4.9), _thermo(-4.97, -4.88),
                                stationary=True, groups=groups)
    assert ('point group C2v (sigma 2) at the reactant, point group Cs '
            '(sigma 1) at the saddle') in said
    assert 'may be off' not in said and 'linear' not in said
    assert 'not checked' not in said
    bare = free_energy_sentence(_thermo(-5.0, -4.9), _thermo(-4.97, -4.88),
                                stationary=True)
    assert 'point group' not in bare


def test_a_sigma_xtb_did_not_use_is_priced_at_rt_ln_ratio():
    from delfin.dashboard.thermal import free_energy_sentence
    groups = [('reactant', {'group': 'Td', 'sigma': 12, 'linear': False,
                            'uncertain': False, 'xtb_sigma': 3}),
              ('saddle', {'group': 'C1', 'sigma': 1, 'linear': False,
                          'uncertain': False, 'xtb_sigma': 1})]
    said = free_energy_sentence(_thermo(-5.0, -4.9, 350.0),
                                _thermo(-4.97, -4.88, 350.0),
                                stationary=True, groups=groups)
    shift = R_KCAL * 350.0 * math.log(4)
    assert (f'xtb used sigma 3 at the reactant, where the geometry gives 12, '
            f'so G there may be off by RT ln(12/3) = {shift:.2f} kcal/mol at '
            f'350 K') in said
    assert said.count('may be off') == 1


def test_an_uncertain_end_is_named_but_never_held_against_xtb():
    from delfin.dashboard.thermal import symmetry_clause
    said = symmetry_clause([('saddle', {'group': 'C1', 'sigma': 1,
                                        'uncertain': True, 'xtb_sigma': 2})],
                           298.15)
    assert 'no clear point group at the saddle' in said
    assert 'may be off' not in said


def test_a_sigma_xtb_did_not_print_is_said_to_be_unchecked():
    from delfin.dashboard.thermal import symmetry_clause
    said = symmetry_clause([('saddle', {'group': 'C2', 'sigma': 2,
                                        'uncertain': False})], 298.15)
    assert "xtb's own sigma was not printed" in said


def test_a_linear_end_brings_the_linear_clause():
    from delfin.dashboard.thermal import free_energy_sentence
    for mark in ({'linear': True}, {'xtb_linear': True}):
        one = dict({'group': 'C-inf-v', 'sigma': 1, 'uncertain': False,
                    'xtb_sigma': 1, 'linear': False}, **mark)
        said = free_energy_sentence(_thermo(-5.0, -4.9), _thermo(-4.97, -4.88),
                                    stationary=True,
                                    groups=[('reactant', one)])
        assert 'a linear molecule is involved' in said
        assert said.count('a linear molecule') == 1


def test_the_press_passes_both_ends_groups_and_xtbs_sigma(monkeypatch):
    from delfin.dashboard import editor_saddle_press as press
    from delfin.dashboard import gfn_optimize as gfn
    reactant = _xyz(WATER)
    saddle = _xyz(WATER_BENT_OFF)

    def hessian(xyz, method, **_ask):
        # xtb said sigma 1 on the reactant, which is C2v from its geometry.
        thermo = (_thermo(-5.0, -4.9, xtb_group='C1', xtb_sigma=1,
                          xtb_linear=False)
                  if xyz == reactant else
                  _thermo(-4.97, -4.88, xtb_group='C2v', xtb_sigma=2,
                          xtb_linear=False))
        return {'ok': True, 'thermo': thermo, 'gradient': 1e-6,
                'imaginary': {'count': 1 if xyz == saddle else 0,
                              'modes': [-500.0]}}

    monkeypatch.setattr(gfn, 'not_a_stationary_point', lambda *a, **k: False)
    found = {'ok': True, 'xyz': saddle,
             'imaginary': {'count': 1, 'modes': [-500.0, 40.0]}}
    lines = press.free_energy_lines(found, {'joins': 'both'}, reactant,
                                    'gfn2', optimize=hessian)
    assert len(lines) == 1, lines
    assert 'point group C2v (sigma 2) at the reactant' in lines[0]
    assert 'point group C2v (sigma 2) at the saddle' in lines[0]
    assert ('xtb used sigma 1 at the reactant, where the geometry gives 2'
            in lines[0])
