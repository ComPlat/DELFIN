"""The presses say only what they measured.

A two-fragment reactant mark whose Hessian is one xtb run is one species --
a complex, with one translation and one rotation -- so the barrier from it
does not change with the standard state, and no 1 M clause belongs on it.
A climb's ends are matched against the minimum the drag began from, not
against a mid-climb frame that matches neither end.  A landing that fell back
runs no band, and does not say one runs.  The map press leaves with the
method that can map, and a map's cells say whether they were never computed,
a map finished after Undo writes nothing, and a map that fails gives its
press back.  An empty list of modes is not a crash, and the joins check, the
Hessians and the map run in the solvation model the editor has chosen.

Nothing here runs xtb or ORCA: every expensive call is a fake.
"""

import time

import pytest

from test_the_editor_offers_the_band_after_a_push import (
    _DG, _FIRST, _LANDED, _SADDLE, _after_a_push, _hessians, _wait)
from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import editor_map_panel as map_panel
from delfin.dashboard import editor_saddle_press as press
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import relaxed_map
from delfin.dashboard import saddle
from delfin.dashboard import saddle_joins as joins

_HCN = '3\nHCN\nH 0 0 -1.06\nC 0 0 0\nN 0 0 1.15\n'
_HNC = '3\nHNC\nH 0 0 2.17\nC 0 0 0\nN 0 0 1.17\n'
#: A frame mid-climb: the hydrogen shared by C and N, bonded to both.
_MIDWAY = '3\nmidway\nH 1.0 0 0.5\nC 0 0 0\nN 0 0 1.16\n'
_ONE = {'count': 1, 'modes': [-1400.0]}


# -- 3. a complex is one species ---------------------------------------------

def test_a_two_fragment_reactant_is_measured_as_one_complex_without_1m():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    apart = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                    _COMPLEX, 'gfn2', optimize=_hessians([]))
    assert _DG + ' = 18.8' in apart[0], apart
    assert '1 M' not in apart[0], 'a complex in one Hessian has no 1 M shift'
    assert 'from the complex' in apart[0] and 'one species' in apart[0]
    joined = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                     _LANDED, 'gfn2', optimize=_hessians([]))
    assert '1 M' not in joined[0] and 'complex' not in joined[0]


# -- 6. a climb's ends against the minimum the drag began from ---------------

def test_a_mid_climb_start_is_minimised_before_the_ends_are_matched(
        monkeypatch):
    relaxed = []

    def relax(xyz, method, **kw):
        relaxed.append(xyz)
        return {'ok': True, 'xyz': _HCN}

    monkeypatch.setattr(gfn, 'optimize_with_gfn', relax)
    read = press.named_ends({'xyz': _MIDWAY, 'imaginary': _ONE}, 'gfn2',
                            start=_MIDWAY, held=None,
                            ends_of=lambda *a, **k: {
                                'ok': True, 'ends': [_HNC, _HCN],
                                'graphs': [], 'seconds': 0.1})
    assert relaxed == [_MIDWAY]
    assert read['start_side'] == 1 and not read['elsewhere']
    lines = press.ends_lines(read, read.get('start', _MIDWAY), None)
    assert not any('saddle of another reaction' in one for one in lines), lines


def test_a_start_that_does_not_minimise_is_said_to_be_unmatched(monkeypatch):
    monkeypatch.setattr(gfn, 'optimize_with_gfn',
                        lambda *a, **k: {'ok': False})
    read = press.named_ends({'xyz': _MIDWAY, 'imaginary': _ONE}, 'gfn2',
                            start=_MIDWAY,
                            ends_of=lambda *a, **k: {
                                'ok': True, 'ends': [_HNC, _HCN],
                                'graphs': [], 'seconds': 0.1})
    assert not read['elsewhere']
    head, lines = press.ends_said('ORCA reached a first-order saddle.',
                                  {'ok': True}, read, _MIDWAY, None)
    assert head == 'ORCA reached a first-order saddle.'
    text = ' '.join(lines)
    assert 'another reaction' not in text
    assert 'could not be matched' in text


# -- lower: what a landing that fell back says -------------------------------

def test_a_landing_that_fell_back_does_not_say_a_band_runs():
    legs = [{'kind': 'distance', 'atoms': [1, 10], 'from': 3.5, 'to': 3.0}]
    pushed = press.crossed_push(_COMPLEX, _LANDED, legs)
    back = _COMPLEX.replace('relaxed apart', 'fell back')
    lines = press.landing_lines(_COMPLEX, back, pushed)
    assert 'fell back' in lines[0]
    assert not any('The band runs' in one for one in lines), lines
    went = press.landing_lines(_COMPLEX, _LANDED, pushed)
    assert any('The band runs to the product the push reached' in one
               for one in went)


# -- lower: the map press and another method ---------------------------------

def _arm(part, atoms, here):
    part.submit_pick_sync.value = atoms
    part.submit_internal_value.value = here
    part.submit_scan_way.value = 'to'
    part.submit_scan_to.value = 2.2
    part.submit_scan_steps.value = 2
    part.submit_scan_add_btn.click()


def test_the_map_press_leaves_with_a_method_that_cannot_map(tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_scan_how.value = 'hold'
    _arm(part, '0,10', 3.4)
    _arm(part, '3,11', 3.4)
    assert part.submit_map.button.layout.display == ''
    part.submit_ff_dd.value = 'uff'
    assert part.submit_map.button.layout.display == 'none'
    part.submit_ff_dd.value = 'gfn2'
    assert part.submit_map.button.layout.display == ''


# -- lower: the map's cells, Undo, and a map that fails ----------------------

_LEGS = [{'kind': 'distance', 'atoms': [0, 10], 'from': 3.4, 'to': 2.2,
          'steps': 1},
         {'kind': 'distance', 'atoms': [3, 11], 'from': 3.4, 'to': 2.2,
          'steps': 1}]


def _panel(state, said, mapper, background=None, model=None):
    panel = map_panel.MapPanel(mapper=mapper)
    hooks = dict(state=state, legs=lambda: _LEGS, xyz=lambda: _COMPLEX,
                 how=lambda: 'hold', settings=lambda: ('gfn2', 0, 0, 'water'),
                 say=lambda *lines, **_k: said.append(lines),
                 background=background or (lambda work, *_a, **_k: work()),
                 schedule=lambda call, *a, **k: call(*a, **k),
                 keep=lambda *a: None)
    if model is not None:
        hooks['model'] = model
    panel.wire(**hooks)
    return panel


def test_a_cell_never_computed_is_not_called_a_failed_one():
    pytest.importorskip('ipywidgets')

    def stopped(*_a, **_k):
        return {'ok': True, 'energies': [[0.0, None], [None, None]],
                'geometries': [[_COMPLEX, None], [None, None]],
                'failed': [{'cell': (0, 1), 'walk': 'forward',
                            'status': 'missed'}],
                'not_run': [(1, 0), (1, 1)], 'cancelled': True,
                'lowest': (0, 0), 'status': 'cancelled.'}

    panel = _panel({}, [], stopped)
    panel.press()
    assert 'no relaxed answer' in panel.cells[(0, 1)].tooltip
    for cell in ((1, 0), (1, 1)):
        assert 'no relaxed answer' not in panel.cells[cell].tooltip
        assert 'not computed' in panel.cells[cell].tooltip


def test_a_map_finished_after_undo_keeps_nothing():
    pytest.importorskip('ipywidgets')
    state, said = {'gfn_generation': 3}, []

    def undone_meanwhile(*_a, **_k):
        state['gfn_generation'] = 4          # Undo while the map ran
        return {'ok': True, 'energies': [[0.0, 1.0], [2.0, 3.0]],
                'geometries': [[_COMPLEX] * 2, [_COMPLEX] * 2],
                'lowest': (0, 0), 'status': '4 of 4 cells relaxed.'}

    panel = _panel(state, said, undone_meanwhile)
    panel.press()
    text = ' '.join(said[-1])
    assert 'Relaxed map over' not in text, said[-1]
    assert 'Undo' in text
    kept = []
    panel.hooks['keep'] = lambda *a: kept.append(a)
    panel.load(0, 0)
    assert not kept, 'a map of a structure Undo replaced is loaded'


def test_a_map_that_fails_gives_its_press_back():
    pytest.importorskip('ipywidgets')
    state, said = {}, []

    def broken(*_a, **_k):
        raise RuntimeError('xtb vanished')

    def background(work, what, guards=None):
        try:
            work()
        except Exception:                    # the editor's _start_background
            state.update(guards or {})

    panel = _panel(state, said, broken, background=background)
    panel.press()
    assert not state.get('map_run')
    assert panel.button.description == 'Map the two'
    assert 'xtb vanished' in ' '.join(said[-1])


# -- lower: an empty list of modes -------------------------------------------

def test_an_empty_list_of_modes_is_no_crash():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': {'count': 1,
                                                       'modes': []}}
    lines = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                    _LANDED, 'gfn2', optimize=_hessians([]))
    assert lines and _DG in lines[0] and 'Wigner' not in lines[0]


# -- lower: the solvation model ----------------------------------------------

def test_the_hessians_and_the_joins_check_use_the_chosen_model():
    seen = []
    inner = _hessians([])

    def optimize(xyz, method, **kw):
        seen.append(kw.get('solvation_model'))
        return inner(xyz, method, **kw)

    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    press.free_energy_lines(found, {'joins': 'both', 'ends': []}, _LANDED,
                            'gfn2', solvent='water', solvation_model='gbsa',
                            optimize=optimize)
    assert seen == ['gbsa', 'gbsa']
    relaxed = []
    shapes = {'cm': [-400.0, 50.0], 'symbols': ['H', 'C', 'N'],
              'ways': [[1, 0], [0, 1], [0, 0], [0, 0], [0, 0], [0, 0],
                       [0, 0], [0, 0], [0, 0]],
              'angstrom': [[1.0, 0, 0.5], [0, 0, 0], [0, 0, 1.16]]}
    joins.ends_of(_MIDWAY, 'gfn2', solvent='water', solvation_model='gbsa',
                  modes_of=lambda *a, **k: shapes,
                  relax=lambda xyz, m, **kw: relaxed.append(
                      kw.get('solvation_model')) or {'ok': True, 'xyz': _HCN})
    assert relaxed == ['gbsa', 'gbsa']


def test_the_band_and_the_map_run_in_the_chosen_model(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'neb'
    part.submit_gfn_solvent.value = 'water'
    part.submit_gfn_solv_model.value = 'gbsa'
    monkeypatch.setattr(saddle, 'neb_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
        'status': 'NEB-TS converged on a saddle.'})
    asked = []
    monkeypatch.setattr(joins, 'connects', lambda *a, **k: asked.append(
        k.get('solvation_model')) or {'ok': True, 'joins': 'both',
                                      'ends': [], 'seconds': 0.1})
    seen = []
    inner = _hessians([])
    monkeypatch.setattr(gfn, 'optimize_with_gfn', lambda xyz, m, **kw: (
        seen.append(kw.get('solvation_model')) or inner(xyz, m, **kw)))
    part.submit_saddle_btn.click()
    _wait(state, 'band_run')
    assert asked == ['gbsa'] and seen == ['gbsa', 'gbsa']
    mapped = []
    monkeypatch.setattr(relaxed_map, 'relaxed_map', lambda *a, **k: (
        mapped.append(k.get('solvation_model')) or {
            'ok': True, 'energies': [[0.0]], 'geometries': [[_COMPLEX]],
            'lowest': (0, 0), 'status': '1 of 1 cells relaxed.'}))
    part.submit_scan_how.value = 'hold'
    _arm(part, '0,10', 3.4)
    _arm(part, '3,11', 3.4)
    part.submit_map.button.click()
    began = time.time()
    while (state.get('map_run') or not mapped) and time.time() - began < 10:
        time.sleep(0.02)
    assert mapped == ['gbsa']
