"""After a push that crossed, the editor offers the band from where it landed.

The editor's scan mode ``push`` is AFIR; a push that made or broke a bond
leaves its start and the point it landed on.  The press beside the scan then
offers "Band to the saddle": :func:`push_ts.band_from_push` on those two
structures -- the landing minimised, a band from the start to it, the saddle
checked against both -- without pushing again.  The status names the product
the push landed on, because a push of one bond lands on another product than
intended in about half the failures measured on Baker-Chan.

And every saddle press that ends on a first-order saddle joining both marks
adds the Eyring barrier over the reactant mark at the editor's temperature.

Nothing here runs xtb or ORCA: the band, the joins check and the Hessians
are fakes, handed in where the press module takes them.
"""

import threading
import time

import pytest

from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import editor_saddle_press as press
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import push_ts

#: The complex with both forming C-C pairs closed (C1-C11, C4-C12), as a
#: crude landing: only its bond graph matters here.
_LANDED = """16
landed
16
product
C -1.511771 -0.078247 0.455479
C -0.727044 0.952678 0.160902
C 0.726620 0.953646 0.162988
C 1.511849 -0.076871 0.457589
H -2.584826 0.006765 0.431253
H -1.117793 -1.040460 0.333672
H -1.183044 1.897378 -0.109168
H 1.182128 1.899270 -0.104743
H 2.585026 0.009342 0.435051
H 1.118708 -1.040095 0.331437
C -0.776827 -0.617760 1.839418
C 0.776445 -0.616147 1.836414
H -1.566991 0.283530 1.944726
H -1.566031 -1.520461 2.236581
H 1.562891 0.286709 1.937743
H 1.569375 -1.517452 2.230574
"""

_SADDLE = _LANDED.replace('landed', 'saddle').replace(
    '1.839418', '2.239418').replace('1.836414', '2.236414')
_FIRST = {'count': 1, 'modes': [-512.3, 40.0]}
_PUSH_LEGS = [{'kind': 'distance', 'atoms': [0, 10], 'from': 3.5, 'to': 3.0},
              {'kind': 'distance', 'atoms': [3, 11], 'from': 3.5, 'to': 3.0}]
_DG = 'dG‡'


def _thermo(g, h, kelvin=298.15):
    return {'kelvin': kelvin, 'free_energy': g, 'enthalpy': h,
            'zpe': 0.1, 'ts': h - g, 'entropy': 0.0}


def _hessians(calls, *, gradient=1e-5, kelvin_seen=None, count=1,
              foot_gradient=None):
    """A fake optimize_with_gfn for the two thermo single points."""
    def run(xyz, method, **kw):
        calls.append((xyz, kw))
        if kelvin_seen is not None:
            kelvin_seen.append(kw.get('thermo_kelvin'))
        assert kw.get('optimise') is False and kw.get('free_energy') is True
        top = 'saddle' in xyz.splitlines()[1]
        grad = gradient if top or foot_gradient is None else foot_gradient
        if 'foot' in xyz.splitlines()[1]:
            grad = gradient
        return {'ok': True, 'xyz': xyz, 'gradient': grad,
                'imaginary': {'count': count if top else 0, 'modes': []},
                'thermo': (_thermo(-10.0, -9.98, kw['thermo_kelvin']) if top
                           else _thermo(-10.03, -10.0, kw['thermo_kelvin']))}
    return run


# -- what a push left --------------------------------------------------------

def test_a_push_that_changed_no_bond_leaves_nothing_to_band():
    moved = _COMPLEX.replace('3.689418492198', '3.489418492198')
    assert press.crossed_push(_COMPLEX, moved, _PUSH_LEGS) is None
    crossed = press.crossed_push(_COMPLEX, _LANDED, _PUSH_LEGS)
    assert crossed['ends'] == (_COMPLEX, _LANDED)
    assert crossed['pairs'] == [((0, 10), 'together'), ((3, 11), 'together')]


def test_the_landing_is_named_by_formula_and_by_the_bonds_it_changed():
    pushed = press.crossed_push(_COMPLEX, _LANDED, _PUSH_LEGS)
    lines = press.landing_lines(_COMPLEX, _LANDED, pushed)
    assert lines[0].startswith('The push landed on C6H10 (it started as '
                               'C4H6 + C2H4)'), lines
    assert 'makes C1-C11, C4-C12' in lines[0]
    assert 'Every pushed pair ended the way it was pushed' in lines[1]


def test_a_landing_on_another_product_is_said_to_be_one():
    # Pushed C2-C11 together; the landing bonded C1-C11 and C4-C12 instead.
    legs = [{'kind': 'distance', 'atoms': [1, 10], 'from': 3.5, 'to': 3.0}]
    pushed = press.crossed_push(_COMPLEX, _LANDED, legs)
    lines = press.landing_lines(_COMPLEX, _LANDED, pushed)
    assert any(line.startswith('Not the product that was pushed for: C2-C11 '
                               '(formed) did not happen there') for line in lines)


def test_the_band_runs_from_the_start_to_the_minimised_landing_and_never_pushes():
    asked = {}

    def relax(xyz, method, **kw):
        asked['relaxed'] = xyz
        return {'ok': True, 'xyz': _LANDED.replace('landed', 'minimised')}

    def band(reactant, product, method, **kw):
        asked['band'] = (reactant, product, kw)
        kw['on_frame']([[0.0] * 48], [0.0])
        return {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
                'status': 'NEB-TS converged.'}

    def joins(saddle, reactant, product, method, **kw):
        asked['joins'] = (reactant, product)
        return {'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1}

    frames, stages = [], []
    found, joined, product = press.band_after_push(
        _COMPLEX, _LANDED, 'gfn2', charge=0, uhf=0, solvent=None,
        on_frame=lambda w, e: frames.append(len(w)), on_stage=stages.append,
        should_stop=lambda: False, relax=relax, to_saddle=band,
        joins_of=joins)
    assert asked['relaxed'] == _LANDED
    reactant, landed, kw = asked['band']
    assert reactant == _COMPLEX and 'minimised' in landed
    assert kw['timeout'] is None and kw['should_stop']() is False
    assert frames == [1], "the band streams through the editor's watcher"
    assert asked['joins'] == (_COMPLEX, landed)
    assert found['xyz'] == _SADDLE and joined['joins'] == 'both'
    assert 'minimised' in product
    assert stages[0].startswith('Minimising where the push landed')


def test_a_landing_that_does_not_minimise_says_so_and_runs_no_band():
    ran = []
    found, joined, product = press.band_after_push(
        _COMPLEX, _LANDED, 'gfn2',
        relax=lambda *a, **k: {'ok': False},
        to_saddle=lambda *a, **k: ran.append(1),
        joins_of=lambda *a, **k: ran.append(2))
    assert not found['ok'] and 'could not be minimised' in found['status']
    assert joined is None and product is None and not ran


# -- the free-energy line ----------------------------------------------------

def test_the_free_energy_line_is_said_only_for_a_saddle_that_joins_both():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    calls = []
    for joins in ({'joins': 'one'}, {'joins': 'neither'}, None):
        assert press.free_energy_lines(found, joins, _COMPLEX, 'gfn2',
                                       optimize=_hessians(calls)) == []
    second = dict(found, imaginary={'count': 2, 'modes': [-300.0, -50.0]})
    assert press.free_energy_lines(second, {'joins': 'both'}, _COMPLEX, 'gfn2',
                                   optimize=_hessians(calls)) == []
    assert not calls, 'no Hessian is paid for a barrier that will not be said'


def test_the_free_energy_line_is_eyring_at_the_editors_temperature():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    seen = []
    lines = press.free_energy_lines(
        found, {'joins': 'both', 'ends': []}, _COMPLEX, 'gfn2', kelvin=350.0,
        optimize=_hessians([], kelvin_seen=seen))
    assert seen == [350.0, 350.0]
    assert len(lines) == 1
    # 0.03 Hartree of G and 0.02 of H.
    assert lines[0].startswith(_DG + ' = 18.8 kcal/mol at 350 K, 1 atm '
                               '(dH'), lines
    assert '= 12.6)' in lines[0]
    assert 'tunnelling factor (Wigner)' in lines[0]
    assert 'linear' not in lines[0]


def test_a_reactant_mark_on_a_slope_is_replaced_by_the_minimum_below_the_saddle():
    foot = _COMPLEX.replace('relaxed apart', 'foot of the saddle')
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    calls = []
    lines = press.free_energy_lines(
        found, {'joins': 'both', 'ends': [_LANDED, foot]}, _COMPLEX, 'gfn2',
        optimize=_hessians(calls, foot_gradient=5e-2))
    assert [c[0] for c in calls] == [_SADDLE, _COMPLEX, foot]
    assert 'not standing still' in lines[0] and _DG in lines[0]


def test_a_saddle_xtb_does_not_see_as_one_gets_no_barrier():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    lines = press.free_energy_lines(found, {'joins': 'both'}, _COMPLEX, 'gfn2',
                                    optimize=_hessians([], count=2))
    assert lines and 'has 2 imaginary modes' in lines[0]


def test_a_linear_molecule_is_named_in_the_line():
    line = '3\nHCN\nH 0 0 -1.06\nC 0 0 0\nN 0 0 1.15\n'
    bent = '3\nwater\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n'
    assert press.is_linear(line) and not press.is_linear(bent)
    # A millionth of a radian off the line is still on it.
    assert press.is_linear('3\nx\nH 0 0 -1\nC 0 0.000001 0\nN 0 0 1\n')
    assert not press.is_linear('3\nx\nH 0 0 -1\nC 0 0.01 0\nN 0 0 1\n')
    saddle = line.replace('HCN', 'saddle')
    found = {'ok': True, 'xyz': saddle, 'imaginary': _FIRST}
    lines = press.free_energy_lines(found, {'joins': 'both'}, line, 'gfn2',
                                    optimize=_hessians([]))
    assert 'a linear molecule is involved' in lines[0]


# -- in the editor -----------------------------------------------------------

def _wait(state, key, seconds=20.0):
    began = time.time()
    time.sleep(0.05)
    while state.get(key) and time.time() - began < seconds:
        time.sleep(0.02)
    time.sleep(0.05)


def _after_a_push(tmp_path, crossed=True):
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    state['scan_ends'] = (_COMPLEX, _LANDED)
    press.note_push(state, _COMPLEX, _LANDED, _PUSH_LEGS if crossed else None)
    part._scan_left_two_ends()
    return part, state, box


def test_a_push_that_crossed_puts_band_to_the_saddle_on_the_press(tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, _box = _after_a_push(tmp_path)
    ways = [value for _label, value in part.submit_saddle_how.options]
    assert 'pushband' in ways
    assert part.submit_saddle_how.value == 'pushband'
    assert part.submit_saddle_btn.description == 'Band to the saddle'
    assert part.submit_saddle_btn.layout.display != 'none'


def test_a_scan_that_did_not_push_or_did_not_cross_offers_no_such_band(tmp_path):
    pytest.importorskip('ipywidgets')
    part, _state, _box = _after_a_push(tmp_path, crossed=False)
    ways = [value for _label, value in part.submit_saddle_how.options]
    assert 'pushband' not in ways and 'neb' in ways
    assert part.submit_saddle_btn.description != 'Band to the saddle'


def test_the_band_press_names_the_landing_and_is_one_undo_step(tmp_path,
                                                               monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path)
    before = box.value
    got = {}

    def fake(start, landing, method, **kw):
        got['ends'] = (start, landing)
        kw['on_frame']([[0.0] * 48], [0.0])
        return ({'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
                 'status': 'NEB-TS converged on a saddle.'},
                {'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.2},
                _LANDED.replace('landed', 'minimised'))

    monkeypatch.setattr(press, 'band_after_push', fake)
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _hessians([]))
    part.submit_saddle_btn.click()
    _wait(state, 'band_run')
    assert got['ends'] == (_COMPLEX, _LANDED)
    said = list(state.get('mol_status_lines') or ())
    text = ' '.join(said)
    assert said[0].startswith('The push landed on C6H10'), said
    assert 'makes C1-C11, C4-C12' in text
    assert 'NEB-TS converged on a saddle.' in text
    assert 'taken as the transition state between them' in text
    assert _DG + ' = ' in text and '298.15 K' in text
    assert 'From a band' in box.value.splitlines()[1]
    part.submit_manip_undo_btn.click()
    assert box.value.split('\n')[2:] == before.split('\n')[2:]


def test_the_same_press_stops_the_band_from_a_push(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _after_a_push(tmp_path)
    asked = threading.Event()

    def slow(start, landing, method, **kw):
        asked.set()
        began = time.time()
        while not kw['should_stop']() and time.time() - began < 10:
            time.sleep(0.01)
        return ({'ok': False, 'status': 'Stopped.'}, None, None)

    monkeypatch.setattr(press, 'band_after_push', slow)
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    assert part.submit_saddle_btn.description == 'Stop'
    part.submit_saddle_btn.click()
    _wait(state, 'band_run')
    assert not state.get('band_run')
    assert 'Stopped.' in ' '.join(state.get('mol_status_lines') or ())


def test_the_chain_adds_the_free_energy_line_too(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    from delfin.dashboard import saddle, saddle_joins
    part, state, _box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'orca'
    monkeypatch.setattr(saddle, 'path_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST, 'status': 'Reached.',
        'seconds': 1.0, 'barrier': 20.0, 'path_seconds': 0.5})
    monkeypatch.setattr(saddle_joins, 'connects', lambda *a, **k: {
        'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1})
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _hessians([]))
    part.submit_saddle_btn.click()
    _wait(state, 'chain_run')
    text = ' '.join(state.get('mol_status_lines') or ())
    assert 'taken as the transition state' in text and _DG + ' = ' in text


def test_band_from_push_is_the_one_the_press_runs():
    assert press._push_ts.band_from_push is push_ts.band_from_push
