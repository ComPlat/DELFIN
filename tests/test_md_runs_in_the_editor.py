"""MD in the editor: offered where it can run, runs without touching the box,
a drag while it runs does nothing, stops into one Undo step; one thread.

A fake engine (springs on the start's bonds) and fake clocks: no xtb is
needed, and the timing that decides whether MD is offered is the clock's.
"""
from __future__ import annotations

import json
import time

import numpy as np
import pytest

from test_the_viewer_remembers_what_you_did import (
    _COMPLEX, _an_editor, _command, _quiet, _where)

from delfin.dashboard import climb as _c
from delfin.dashboard import editor_journal as ej
from delfin.dashboard import editor_saddle_press as _press

NAMES = _c._elements(_COMPLEX)['symbols']


def _springs(calls):
    def make(numbers, bohr, method, charge, uhf, solvent, cores, accuracy=None):
        calls.append((cores, accuracy))
        x0 = np.array(bohr, dtype=float)
        pairs = [(i, j) for i in range(len(x0)) for j in range(i + 1, len(x0))
                 if np.linalg.norm(x0[i] - x0[j]) < 3.4]
        rest = [float(np.linalg.norm(x0[i] - x0[j])) for i, j in pairs]

        def engine(x):
            energy, grad = 0.0, np.zeros_like(x)
            for (i, j), r0 in zip(pairs, rest):
                d = x[i] - x[j]
                r = float(np.linalg.norm(d))
                energy += 0.5 * 0.3 * (r - r0) ** 2
                grad[i] += 0.3 * (r - r0) * d / r
                grad[j] -= 0.3 * (r - r0) * d / r
            return energy, grad
        return engine
    return make


class _Clock:
    """Advances by *per_call* every time it is read."""

    def __init__(self, per_call):
        self.now, self.per_call = 0.0, per_call

    def __call__(self):
        self.now += self.per_call
        return self.now


@pytest.fixture
def editor(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    monkeypatch.setattr(_c, 'have_fast_gradients',
                        lambda method='gfn2': str(method) in ('gfn2', 'gfn1'))
    part, state, box = _an_editor(tmp_path)
    ej.press(part.submit_auto_btn, False)
    ej.press(part.submit_ff_dd, 'gfn2')
    calls = []
    part.submit_md.make_engine = _springs(calls)
    part.submit_md.sleep = lambda _s: time.sleep(0.002)
    return part, state, box, calls


def _wait(test, seconds=20.0):
    end = time.time() + seconds
    while time.time() < end:
        if test():
            return True
        time.sleep(0.01)
    return False


def test_md_is_offered_only_where_it_can_run(editor):
    part, state, box, calls = editor
    md = part.submit_md
    md.refresh()
    assert md.button.layout.display == ''
    ej.press(part.submit_ff_dd, 'gfnff')
    assert md.button.layout.display == 'none'
    ej.press(part.submit_ff_dd, 'gfn2')
    assert md.button.layout.display == ''
    state['scan_run'] = True
    md.refresh()
    assert md.button.layout.display == 'none'
    state['scan_run'] = False
    # A step the clock says takes 60 ms is refused, said, and not offered.
    md.clock = _Clock(0.18)          # three timed calls read it twice: 60 ms
    md.button.value = True
    assert not md.button.value and not state.get('imd_run')
    assert md.button.layout.display == 'none'
    # Said as one headline, the rest folded under Details.
    shown = part.mol_status.value
    head = shown.split("<details")[0]
    assert 'MD not offered: 0.06 s per step (limit 0.05 s, GFN2)' in head
    assert 'Timed on 3 displaced geometries' in shown.split("<details")[1]
    assert 'Timed on' not in head
    # One thread (a 4-thread tblite step is not bit-reproducible), at the
    # session's accuracy.
    assert {one for one in calls} == {(1, 0.1)}


def test_md_runs_a_drag_does_nothing_and_one_undo_takes_it_back(editor):
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    md.button.value = True
    assert state.get('imd_run') and _press.busy(state)
    assert {one for one in calls} == {(1, 0.1)}       # one thread only
    assert part.submit_optimize_btn.layout.display == 'none'
    assert 'imd' in _press.PRESS_RUNS
    assert _wait(lambda: len(md.frames) >= 20)
    # Streamed as a followed path; the box is not written while it runs.
    payload = json.loads(part.submit_gfn_frame.value)
    assert payload.get('follow') == 1 and payload.get('frames')
    assert np.array_equal(_where(box.value), before)
    # A drag does nothing: no hand, no work, not into the box; it is said.
    said = []
    say = md.hooks['say']
    md.hooks['say'] = lambda text: (said.append(text), say(text))
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 1.0)
    part.submit_manip_sync.value = _c.xyz_document(
        NAMES, moved, 'DELFIN drag-follow held=10')
    _command(part, 'gfngrab', '10')
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 20)
    assert md.session.hand is None and md.session.work == 0.0
    assert not md.session.protocol
    assert np.array_equal(_where(box.value), before)
    assert any('dragging does nothing' in one for one in said)
    _command(part, 'gfnfree', '')
    # An edit is refused while it runs.
    _command(part, 'delatoms', '3')
    assert len(_where(box.value)) == 16
    # Stop: the last frame goes into the box, and the row comes back.
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    assert md.session.step - md.stop_asked <= 1
    after = _where(box.value)
    assert not np.array_equal(after, before)
    assert 'MD snapshot' in box.value.splitlines()[1]
    assert part.submit_optimize_btn.layout.display != 'none'
    # One Undo: the start.
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6


def test_t_is_on_screen_with_md_and_redo_brings_the_snapshot_back(editor):
    part, state, box, calls = editor
    md, kelvin = part.submit_md, part.submit_temperature
    before = _where(box.value)
    md.refresh()
    assert md.offered() and kelvin.layout.display == ''       # set T first
    assert 'MD' in (kelvin.tooltip or '')
    ej.press(part.submit_ff_dd, 'gfnff')            # not offered
    assert not md.offered()
    ej.press(part.submit_ff_dd, 'gfn2')
    kelvin.value = 350.0
    auto = part.submit_auto_btn.value
    md.button.value = True
    assert state.get('imd_run') and md.session.kelvin == 350.0
    assert kelvin.layout.display == ''              # read while it runs
    assert 'running' in (kelvin.tooltip or '')
    assert _wait(lambda: len(md.frames) >= 10)
    ej.press(kelvin, 300.0)                         # a change reaches the run
    assert _wait(lambda: md.session.kelvin == 300.0)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    assert kelvin.layout.display == ''              # offered again
    assert part.submit_auto_btn.value == auto       # Auto untouched
    snapshot = _where(box.value)
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - snapshot).max() < 1e-6


def test_undo_while_md_runs_stops_it_and_keeps_the_start(editor):
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    part.submit_manip_undo_btn.click()
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    assert not md.button.value


def test_a_mark_loads_as_its_own_undo_step(editor):
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    md.keep_frame()
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    snapshot = _where(box.value)
    md.load_mark(0)
    assert 'MD mark' in box.value.splitlines()[1]
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - snapshot).max() < 1e-6
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
