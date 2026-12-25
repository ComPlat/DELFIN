"""Undo and Stop reach every press, and what a press finds after them is
not written over the structure Undo put back or an edit made meanwhile.

To the saddle from the structure on screen is stopped by Undo, and the
geometry ORCA hands back when it stops is about the structure Undo replaced:
it used to be written into the box as "Where the saddle search got to", over
what Undo had just restored, and the step it took wiped Redo.  The joins
check, the climb's naming of its ends, the release's two minimisations and
the free-energy Hessians each ran xtb with no way to end it, so Stop and Undo
said the press had stopped while xtb kept running and the press stayed busy.
A map cell loaded while a band ran was written over by the band.

Nothing here runs xtb or ORCA: every expensive call is a fake.
"""

import threading
import time

import numpy as np
import pytest

from test_the_editor_offers_the_band_after_a_push import (
    _FIRST, _LANDED, _SADDLE, _after_a_push, _wait)
from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor

from delfin.dashboard import climb
from delfin.dashboard import editor_map_panel as map_panel
from delfin.dashboard import editor_saddle_press as press
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import saddle
from delfin.dashboard import saddle_joins as joins


def _until_stopped(asked, answer, seconds=8.0):
    """A fake that runs until it is told to stop, or for *seconds*."""
    def run(*_a, **kw):
        asked.set()
        stop = kw.get('should_stop')
        began = time.time()
        while time.time() - began < seconds:
            if stop is not None and stop():
                break
            time.sleep(0.01)
        return answer(*_a, **kw) if callable(answer) else answer
    return run


def _gone(state, key, seconds):
    end = time.time() + seconds
    while state.get(key) and time.time() < end:
        time.sleep(0.02)
    return not state.get(key)


# -- 1. Undo during To the saddle from the structure on screen ----------------

def test_undo_during_the_saddle_search_keeps_what_undo_put_back(
        tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    part._remember('a test edit')
    part._write_coords(_COMPLEX.replace('relaxed apart', 'edited'))
    asked = threading.Event()
    reached = _SADDLE.replace('saddle', 'partway')
    monkeypatch.setattr(saddle, 'optimise_to_saddle', _until_stopped(
        asked, {'ok': False, 'xyz': reached, 'status': 'Stopped.'}))
    assert str(part.submit_saddle_from.value or 'here') == 'here'
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    part.submit_manip_undo_btn.click()
    undone = box.value
    assert 'edited' not in undone
    assert state.get('saddle_stop'), 'Undo stops the saddle search'
    _wait(state, 'saddle_run')
    assert box.value == undone, 'the saddle search wrote over what Undo put back'
    assert 'Where the saddle search got to' not in box.value
    assert state.get('structure_undo'), 'the stopped search wiped Redo'
    text = ' '.join(state.get('mol_status_lines') or ())
    assert 'Undo' in text


def test_undo_during_the_chain_keeps_what_undo_put_back(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'orca'
    part._remember('a test edit')
    part._write_coords(_COMPLEX.replace('relaxed apart', 'edited'))
    asked = threading.Event()
    monkeypatch.setattr(saddle, 'path_to_saddle', _until_stopped(
        asked, {'ok': False, 'xyz': _SADDLE.replace('saddle', 'partway'),
                'status': 'Stopped.'}))
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    part.submit_manip_undo_btn.click()
    undone = box.value
    assert state.get('chain_stop')
    _wait(state, 'chain_run')
    assert box.value == undone
    assert state.get('structure_undo')


# -- 4. Stop and Undo end the xtb runs after the search -----------------------

_SHAPES = {'cm': np.array([-400.0, 50.0]), 'ways': np.eye(48)[:, :2],
           'symbols': list('CCCCHHHHHHCCHHHH'),
           'angstrom': np.array(gfn.coordinates_of(_SADDLE)).reshape(-1, 3)}


def test_the_joins_check_hands_its_stop_to_every_minimisation():
    seen = []

    def relax(xyz, method, **kw):
        seen.append(kw.get('should_stop'))
        return {'ok': True, 'xyz': _COMPLEX}

    stop = lambda: False                                      # noqa: E731
    got = joins.ends_of(_SADDLE, 'gfn2', modes_of=lambda *a, **k: _SHAPES,
                        relax=relax, should_stop=stop)
    assert got['ok'] and seen == [stop, stop]
    seen.clear()
    said = joins.connects(_SADDLE, _COMPLEX, _LANDED, 'gfn2',
                          modes_of=lambda *a, **k: _SHAPES, relax=relax,
                          should_stop=stop)
    assert seen == [stop, stop] and said['ok']


def test_a_stopped_joins_check_runs_no_second_side_and_claims_nothing():
    ran = []
    flag = [False]

    def relax(xyz, method, **kw):
        ran.append(xyz)
        flag[0] = True                      # Stop pressed during the first side
        return {'ok': True, 'xyz': _COMPLEX}

    said = joins.connects(_SADDLE, _COMPLEX, _LANDED, 'gfn2',
                          modes_of=lambda *a, **k: _SHAPES, relax=relax,
                          should_stop=lambda: flag[0])
    assert len(ran) == 1
    assert not said['ok'] and said['joins'] == 'unknown'


def test_the_release_minimisations_take_the_stop():
    seen = []
    flag = [False]

    def relax(xyz, method, **kw):
        seen.append(kw.get('should_stop'))
        flag[0] = True
        return {'ok': True, 'xyz': xyz}

    got = press.release_landing(_COMPLEX, _LANDED, 'gfn2', relax=relax,
                                should_stop=lambda: flag[0])
    assert len(seen) == 1 and seen[0] is not None, seen
    assert not got['ok']


def test_the_free_energy_hessians_take_the_stop():
    from test_the_editor_offers_the_band_after_a_push import _hessians
    seen = []
    flag = [False]
    inner = _hessians([])

    def optimize(xyz, method, **kw):
        seen.append(kw.get('should_stop'))
        flag[0] = True
        return inner(xyz, method, **kw)

    found = {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST}
    lines = press.free_energy_lines(found, {'joins': 'both', 'ends': []},
                                    _COMPLEX, 'gfn2', optimize=optimize,
                                    should_stop=lambda: flag[0])
    assert len(seen) == 1 and seen[0] is not None
    assert lines == []


def test_the_named_ends_take_the_stop():
    seen = []

    def ends_of(xyz, method, **kw):
        seen.append(kw.get('should_stop'))
        return {'ok': False, 'ends': [], 'graphs': [], 'seconds': 0.0}

    stop = lambda: False                                      # noqa: E731
    press.named_ends({'xyz': _SADDLE, 'imaginary': _FIRST}, 'gfn2',
                     should_stop=stop, ends_of=ends_of)
    assert seen == [stop]


def _blocking_xtb(asked):
    """optimize_with_gfn that runs until its should_stop says so (8 s cap)."""
    def run(xyz, method, **kw):
        asked.set()
        stop = kw.get('should_stop')
        began = time.time()
        while time.time() - began < 8.0:
            if stop is not None and stop():
                return {'ok': False, 'status': 'Stopped.'}
            time.sleep(0.01)
        return {'ok': True, 'xyz': xyz}
    return run


def test_stop_during_the_joins_check_ends_the_band(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'neb'
    monkeypatch.setattr(saddle, 'neb_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
        'status': 'NEB-TS converged on a saddle.'})
    monkeypatch.setattr(climb, 'modes_of', lambda *a, **k: _SHAPES)
    asked = threading.Event()
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _blocking_xtb(asked))
    part.submit_saddle_btn.click()
    assert asked.wait(5), 'the joins check never started'
    part.submit_saddle_btn.click()                       # Stop
    assert _gone(state, 'band_run', 3.0), 'xtb ran on after Stop'


def test_undo_during_the_free_energy_hessians_ends_the_chain(tmp_path,
                                                            monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, _box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'orca'
    part._remember('a test edit')
    monkeypatch.setattr(saddle, 'path_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST, 'status': 'Reached.',
        'seconds': 1.0, 'barrier': 20.0, 'path_seconds': 0.5})
    monkeypatch.setattr(joins, 'connects', lambda *a, **k: {
        'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.1})
    asked = threading.Event()
    monkeypatch.setattr(gfn, 'optimize_with_gfn', _blocking_xtb(asked))
    part.submit_saddle_btn.click()
    assert asked.wait(5), 'the Hessians never started'
    part.submit_manip_undo_btn.click()
    assert _gone(state, 'chain_run', 3.0), 'xtb ran on after Undo'


# -- 5. an edit made while a band runs ---------------------------------------

def test_a_map_cell_is_not_loaded_while_a_band_runs():
    pytest.importorskip('ipywidgets')
    kept, said = [], []
    panel = map_panel.MapPanel()
    state = {'band_run': True}
    panel.wire(state=state, legs=lambda: [], xyz=lambda: _COMPLEX,
               how=lambda: 'hold', settings=lambda: ('gfn2', 0, 0, None),
               say=lambda *lines, **k: said.extend(lines),
               background=lambda work, *_a, **_k: work(),
               schedule=lambda call, *a, **k: call(*a, **k),
               keep=lambda *a: kept.append(a))
    panel.result = {'legs': [], 'values': [[1.0], [2.0]], 'xyz': _COMPLEX,
                    'energies': [[0.0]], 'geometries': [[_COMPLEX]]}
    panel.load(0, 0)
    assert not kept
    assert said and 'already running' in said[-1]
    state['band_run'] = False
    panel.load(0, 0)
    assert kept


def test_an_edit_made_while_a_band_runs_is_not_written_over(tmp_path,
                                                            monkeypatch):
    pytest.importorskip('ipywidgets')
    part, state, box = _after_a_push(tmp_path, crossed=False)
    part.submit_saddle_how.value = 'neb'
    go = threading.Event()
    asked = threading.Event()

    def band(*_a, **_k):
        asked.set()
        go.wait(10)
        return {'ok': True, 'xyz': _SADDLE, 'imaginary': _FIRST,
                'status': 'NEB-TS converged on a saddle.'}

    monkeypatch.setattr(saddle, 'neb_to_saddle', band)
    monkeypatch.setattr(joins, 'connects', lambda *a, **k: {
        'ok': True, 'joins': 'one', 'ends': [], 'seconds': 0.1})
    part.submit_saddle_btn.click()
    assert asked.wait(5)
    edited = _COMPLEX.replace('relaxed apart', 'typed meanwhile')
    box.value = edited
    go.set()
    _wait(state, 'band_run')
    assert box.value == edited, 'the band wrote over an edit made meanwhile'
    text = ' '.join(state.get('mol_status_lines') or ())
    assert 'It is in the box' not in text
