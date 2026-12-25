"""The band after a push, the relaxed map and the free-energy line, at their
edges: with nothing to act on, with another job running, and across an Undo.

A press that starts beside another job writes two answers over one
structure; a job that finishes after Undo writes its answer over the
structure Undo put back, which from outside is an Undo that did nothing.
And the free-energy line from a reactant mark of two molecules is measured
from them as one complex (one xtb Hessian), so it says so and carries no
1 M standard-state clause: no molecule count changes on the way up.

Nothing here runs xtb or ORCA: every expensive call is a fake.
"""

import math
import threading
import time

import pytest

from test_the_editor_offers_the_band_after_a_push import (
    _DG, _FIRST, _LANDED, _PUSH_LEGS, _SADDLE, _after_a_push, _hessians,
    _thermo, _wait)
from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import editor_map_panel as map_panel
from delfin.dashboard import editor_saddle_press as press
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import thermal

_LEGS = [{'kind': 'distance', 'atoms': [0, 10], 'from': 3.0, 'to': 2.0,
          'steps': 2},
         {'kind': 'distance', 'atoms': [3, 11], 'from': 3.0, 'to': 2.0,
          'steps': 2}]


# -- (a) the standard state of a bimolecular barrier -------------------------

def test_the_1m_shift_is_rt_ln_of_the_molar_volume_at_the_temperature():
    r = 1.987204259e-3
    assert thermal.standard_state_shift(298.15) == pytest.approx(
        r * 298.15 * math.log(24.4654), abs=2e-4)
    assert thermal.standard_state_shift(298.15) == pytest.approx(1.894, abs=1e-3)
    assert thermal.standard_state_shift(400.0) == pytest.approx(
        r * 400.0 * math.log(0.0820573661 * 400.0), abs=1e-9)
    assert thermal.standard_state_shift(298.15, 1) == 0.0
    assert thermal.standard_state_shift(298.15, 3) == pytest.approx(
        2 * thermal.standard_state_shift(298.15))


def test_a_bimolecular_line_says_1_atm_and_what_1m_would_take_off():
    low, top = _thermo(-10.03, -10.0), _thermo(-10.0, -9.98)
    two = thermal.free_energy_sentence(low, top, stationary=True, molecules=2)
    assert ('the standard state is 1 atm, and for these 2 molecules coming '
            'together 1 M would lower dG‡ by 1.89 kcal/mol') in two
    hot = thermal.free_energy_sentence(_thermo(-10.03, -10.0, 350.0),
                                       _thermo(-10.0, -9.98, 350.0),
                                       stationary=True, molecules=2)
    assert 'would lower dG‡ by 2.34 kcal/mol' in hot
    one = thermal.free_energy_sentence(low, top, stationary=True)
    assert '1 M' not in one and one.startswith(_DG + ' = 18.8')


def test_a_reactant_of_two_molecules_is_measured_as_one_complex():
    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    apart = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                    _COMPLEX, 'gfn2', optimize=_hessians([]))
    assert '1 M' not in apart[0], apart
    assert ('measured from the complex of the 2 molecules as one species (one '
            'Hessian), so it does not depend on the standard state') in apart[0]
    joined = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                     _LANDED, 'gfn2', optimize=_hessians([]))
    assert '1 M' not in joined[0]


# -- (b) a band stopped midway, then Undo ------------------------------------

def _slow_band(asked, result):
    def slow(start, landing, method, **kw):
        asked.set()
        began = time.time()
        while not kw['should_stop']() and time.time() - began < 10:
            time.sleep(0.01)
        return result
    return slow


def test_a_band_stopped_midway_then_undone_is_the_state_before_it(
        tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path)
    part._remember('the push scan')     # the history holds the structure as loaded
    before = box.value
    marks = part._structure_marks()
    steps = len(state.get('history') or ())
    asked = threading.Event()
    partial = _SADDLE.replace('saddle', 'image four')
    monkeypatch.setattr(press, 'band_after_push', _slow_band(
        asked, ({'ok': False, 'status': 'Stopped.', 'xyz': partial}, None,
                None)))
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    part.submit_saddle_btn.click()
    _wait(state, 'band_run')
    assert 'Where the band got to' in box.value.splitlines()[1]
    part.submit_manip_undo_btn.click()
    assert box.value == before
    assert part._structure_marks() == marks
    assert len(state.get('history') or ()) == steps
    assert part.submit_saddle_how.value == 'pushband'
    assert part.submit_saddle_btn.description == 'Band to the saddle'


# -- (c) another job running -------------------------------------------------

@pytest.mark.parametrize('busy', ['map_run', 'scan_run'])
def test_the_band_is_refused_while_another_job_runs(tmp_path, monkeypatch,
                                                    busy):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path)
    ran = []
    monkeypatch.setattr(press, 'band_after_push',
                        lambda *a, **k: ran.append(1))
    state[busy] = True
    part.submit_saddle_btn.click()
    time.sleep(0.2)
    assert not ran and not state.get('band_run')
    assert 'already running' in ' '.join(state.get('mol_status_lines') or ())


def _panel(state, said, mapped, legs=_LEGS):
    panel = map_panel.MapPanel(mapper=lambda *a, **k: mapped.append(1) or {})
    panel.wire(state=state, legs=lambda: legs, xyz=lambda: _COMPLEX,
               say=lambda *lines, **_k: said.extend(lines),
               how=lambda: 'hold', schedule=lambda f, *a, **k: f(*a, **k),
               settings=lambda: ('gfn2', 0, 0, None),
               background=lambda work, *_a, **_k: work(),
               keep=lambda *a: None)
    return panel


@pytest.mark.parametrize('busy', [('climb_run', object()),
                                  ('optimize_run', object()),
                                  ('band_run', True), ('scan_run', True)])
def test_the_map_is_refused_while_another_job_runs(busy):
    pytest.importorskip('ipywidgets')
    said, mapped = [], []
    panel = _panel({busy[0]: busy[1]}, said, mapped)
    panel.press()
    assert not mapped
    assert said and 'already running' in said[-1]


def test_the_map_is_hidden_and_inert_with_no_two_coordinates_armed():
    pytest.importorskip('ipywidgets')
    said, mapped = [], []
    panel = _panel({}, said, mapped, legs=_LEGS[:1])
    panel.refresh()
    assert panel.button.layout.display == 'none'
    panel.press()
    assert not mapped and not said
    shown = _panel({}, [], [])
    shown.refresh()
    assert shown.button.layout.display == ''


# -- (c) Undo across a job ---------------------------------------------------

def test_undo_while_a_band_runs_keeps_what_undo_put_back(tmp_path,
                                                         monkeypatch):
    """The band ignores its stop and answers anyway: still nothing lands."""
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path)
    part._remember('a test edit')
    part._write_coords(_COMPLEX.replace('relaxed apart', 'edited'))
    asked, go = threading.Event(), threading.Event()

    def stubborn(start, landing, method, **kw):
        asked.set()
        go.wait(10)
        return ({'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
                 'status': 'NEB-TS converged on a saddle.'},
                {'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1},
                _LANDED)

    monkeypatch.setattr(press, 'band_after_push', stubborn)
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _hessians([]))
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    part.submit_manip_undo_btn.click()
    undone = box.value
    assert 'edited' not in undone
    assert state.get('band_stop'), 'Undo stops the band'
    go.set()
    _wait(state, 'band_run')
    assert box.value == undone, 'the band wrote over what Undo put back'
    text = ' '.join(state.get('mol_status_lines') or ())
    assert _DG not in text and 'It is in the box' not in text
    assert 'Undo' in text


def test_undo_while_a_map_runs_stops_it():
    pytest.importorskip('ipywidgets')
    assert press.stop_the_presses({'map_run': True, 'band_run': False}) is True
    state = {'map_run': True, 'band_run': True, 'chain_run': False}
    press.stop_the_presses(state)
    assert state['map_stop'] and state['band_stop']
    assert not state.get('chain_stop')
    assert press.stop_the_presses({}) is False


def test_undo_past_a_hold_scan_brings_back_the_band_of_the_push_before(
        tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path)
    assert part.submit_saddle_how.value == 'pushband'
    # A second scan, a hold this time, over the same structure.
    part._remember('the hold scan')
    held = _COMPLEX.replace('relaxed apart', 'held')
    state['scan_ends'] = (_COMPLEX, held)
    press.note_push(state, _COMPLEX, held, None)
    part._scan_left_two_ends()
    ways = [value for _label, value in part.submit_saddle_how.options]
    assert 'pushband' not in ways
    part.submit_manip_undo_btn.click()
    ways = [value for _label, value in part.submit_saddle_how.options]
    assert state.get('scan_ends') == (_COMPLEX, _LANDED)
    assert 'pushband' in ways, 'the push before the hold scan is offered again'


def test_undo_past_the_push_takes_its_band_away(tmp_path):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part._remember('the push scan')
    state['scan_ends'] = (_COMPLEX, _LANDED)
    press.note_push(state, _COMPLEX, _LANDED, _PUSH_LEGS)
    part._scan_left_two_ends()
    assert part.submit_saddle_btn.description == 'Band to the saddle'
    part.submit_manip_undo_btn.click()
    ways = [value for _label, value in part.submit_saddle_how.options]
    assert 'pushband' not in ways
    assert part.submit_saddle_btn.description != 'Band to the saddle'
    assert not state.get('scan_push')
