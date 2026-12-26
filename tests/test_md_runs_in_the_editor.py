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


def _drag(part, moved, note='DELFIN drag-follow held=10'):
    part.submit_manip_sync.value = _c.xyz_document(NAMES, moved, note)


def test_md_runs_a_drag_pulls_and_one_undo_takes_it_back(editor):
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
    # Grip is on the panel while MD is, and it is the editor's Grip.
    assert md.grip.layout.display != 'none' and md.panel.layout.display == ''
    ej.press(part.submit_pull_slider, 0.5)
    assert md.grip.value == 0.5
    # A drag grabs atom 10 with the thermal hand and pulls: work is booked,
    # nothing reaches the box.
    _command(part, 'gfngrab', '10')
    moved = np.array(json.loads(part.submit_gfn_frame.value)['frames'][-1]
                     ).reshape(-1, 3)
    moved[10] += (0.0, 0.0, 0.8)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    assert md.session.hand['held'] == [10]
    assert md.session.hand['F'] == pytest.approx(
        0.5 * 110.0 / 627.509474 * 0.52917721067)
    for _ in range(5):
        moved[10] += (0.0, 0.0, 0.1)
        _drag(part, moved)
        count = len(md.frames)
        assert _wait(lambda: len(md.frames) >= count + 2)
    assert md.session.ledger['W'] > 0.0
    assert np.array_equal(_where(box.value), before)
    # The readout is the log's newest record, and says it is not a barrier.
    assert _wait(lambda: 'T_kin' in md.line.value and 'hand' in md.line.value)
    assert 'Not a barrier' in md.ledger.value
    # Let go: the hand coasts, then comes off by itself.
    _drag(part, moved, 'DELFIN drag-end')
    _command(part, 'gfnfree', '')
    assert _wait(lambda: md.session.hand is None
                 or md.session.hand['phase'] == 'coast')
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
    # One Undo: the start, drags and all.
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6


def test_stop_during_a_drag_takes_the_hand_off_at_once_and_redo_returns(editor):
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.5)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)
    md.button.value = False                         # mouse still down
    assert _wait(lambda: not state.get('imd_run'))
    run = md.session
    assert run.step - md.stop_asked <= 1
    assert run.hand is None and run.closing
    assert run.closing[-1]['events'][0]['kind'] == 'stop'
    assert run.last['U_t'] == 0.0 and run.last['W'] == run.ledger['W']
    # A drag after Stop is the editor's again, not the hand's.
    snapshot = _where(box.value)
    assert 'MD snapshot' in box.value.splitlines()[1]
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - snapshot).max() < 1e-6


def test_a_grip_of_nothing_holds_nothing_and_says_so(editor):
    part, state, box, calls = editor
    md = part.submit_md
    ej.press(part.submit_pull_slider, 0.0)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    said = []
    say = md.hooks['say']
    md.hooks['say'] = lambda *text: (said.append(text[0]), say(*text))
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.5)
    _drag(part, moved)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 5)
    assert md.session.hand is None and md.session.ledger['W'] == 0.0
    assert any('Grip is 0' in one for one in said)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))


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


def test_the_check_step_is_offered_only_when_it_can_run(editor):
    part, state, box, calls = editor
    md = part.submit_md
    assert md.check.box.layout.display == 'none'      # no session yet
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    md.check.refresh()
    assert md.check.box.layout.display == ''          # it stops the MD first
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    assert md.check.box.layout.display == ''
    ej.press(part.submit_ff_dd, 'gfnff')
    assert md.check.box.layout.display == 'none'      # bonds fixed: no Check


def test_check_step_stops_md_quenches_and_says_one_verdict(editor, monkeypatch):
    from delfin.dashboard import imd_check
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    md.keep_frame()
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 5)
    md.check.refresh()
    steps = [step for _label, step in md.check.before.options]
    assert steps[0] == 0 and steps[1] == md.marks[0]['step']
    md.check.before.value, md.check.after.value = 0, steps[1]
    seen = []

    def band(grabbed, released, method, **ask):
        seen.append((grabbed, released, method))
        return {'route': 'climb', 'landed': {'ok': True, 'differs': None},
                'found': None, 'joins': None}
    flips = iter([False, True])

    def quench(engine, bohr):
        out = np.array(bohr)
        if next(flips):
            out[0] += (6.0, 0.0, 0.0)                  # atom 1 leaves
        return {'bohr': out, 'energy': 0.0, 'converged': True, 'steps': 1}
    monkeypatch.setattr(imd_check, 'quench', quench)
    md.check.band = band
    calls.clear()
    md.check.button.click()
    assert _wait(lambda: md.check.records)
    assert not state.get('imd_run') and not state.get('imdcheck_run')
    record = md.check.records[-1]
    assert record['result'] == 'not confirmed'
    assert seen and seen[0][0] == record['quenched_before']
    assert seen[0][2] == 'gfn2'
    assert calls == [(1, 0.1), (1, 0.1)]               # two new engines
    head = part.mol_status.value.split('<details')[0]
    assert 'not confirmed' in head
    # Nothing went into the box but the MD's snapshot; Undo is the MD's.
    assert 'MD snapshot' in box.value.splitlines()[1]
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6


def test_check_step_needs_two_different_frames(editor):
    part, state, box, calls = editor
    md = part.submit_md
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 5)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    md.check.refresh()
    md.check.before.value = md.check.after.value
    md.check.button.click()
    assert not md.check.records and not state.get('imdcheck_run')
    assert 'two different frames' in part.mol_status.value.split('<details')[0]


def test_the_held_atom_is_drawn_where_the_log_has_it_and_escape_lets_go(editor):
    """During a drag the frame the page draws carries the held atom at the
    session's logged position (in the hand's frame); the page is told the
    drag is MD's hand (atom drawn from the frames, cursor a ghost) and told
    again at Stop that it is not; Escape takes the hand off."""
    from delfin.dashboard import imd, imd_hand
    part, state, box, calls = editor
    md = part.submit_md
    told, drawn = [], []
    md.hooks['page_js'] = told.append
    stream = md.hooks['stream']

    def watch(run_id, path, follow=False):
        run = md.session
        if run.hand is not None and run.view is not None:
            R, origin, w = run.view
            drawn.append((run.step, np.array(path[-1]).reshape(-1, 3),
                          R.copy(), origin.copy(), w.copy(),
                          run.hand['ref'].copy(), list(run.hand['held'])))
        return stream(run_id, path, follow=follow)
    md.hooks['stream'] = watch
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    assert any('setMdHand(' in one and ',true,' in one for one in told)
    _command(part, 'gfngrab', '10')
    moved = np.array(json.loads(part.submit_gfn_frame.value)['frames'][-1]
                     ).reshape(-1, 3)
    for _ in range(6):
        moved[10] += (0.0, 0.0, 0.15)
        _drag(part, moved)
        count = len(md.frames)
        assert _wait(lambda: len(md.frames) >= count + 2)
    assert _wait(lambda: len(drawn) >= 5)
    run = md.session
    for step, frame, R, origin, w, ref, held in list(drawn):
        x = run.records[step - 1]['x']
        R2, centroid, _kappa = imd_hand.fit(x, w, ref)
        assert np.abs(R - R2).max() < 1e-12
        logged = ((x - centroid) @ R2 + origin) * imd.BOHR
        for i in held:
            assert np.abs(frame[i] - logged[i]).max() <= 5.1e-5
        # And it is not the cursor: the held atom lags behind the drag.
    cursor = moved[10]
    assert np.linalg.norm(drawn[-1][1][10] - cursor) > 1e-3
    # Escape: the hand is off at once and says why.
    _command(part, 'mdescape', 'hand')
    assert _wait(lambda: md.session.hand is None)
    gone = [e for one in md.session.records for e in one['events']
            if e['kind'] == 'stop']
    assert gone and gone[-1]['reason'] == 'escape'
    told.clear()
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    assert any('setMdHand(' in one and ',false,' in one for one in told)


@pytest.mark.parametrize('how', ['raises', 'nan'])
def test_an_engine_failure_mid_drag_keeps_the_last_converged_frame(editor, how):
    """The engine fails 1-2 s into a drag: MD stops, the box and the picture
    hold the last geometry the engine answered for, the status says so in
    one line, nothing non-finite is drawn or kept, and Undo is the start."""
    part, state, box, calls = editor
    md = part.submit_md
    before = _where(box.value)
    make = md.make_engine
    answered, broken = [], {'on': False}

    def failing(*args, **kw):
        engine = make(*args, **kw)

        def run(x):
            if broken['on']:
                if how == 'raises':
                    raise RuntimeError('SCC did not converge in 250 cycles')
                return float('nan'), np.full_like(x, np.nan)
            got = engine(x)
            answered.append(np.array(x, dtype=float))
            return got
        return run
    md.make_engine = failing
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.6)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 5)
    broken['on'] = True
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    run = md.session
    # 1) The box is the last geometry the engine answered for (the logged
    #    step), in the frame the picture was drawn in.
    kept = _where(box.value)
    assert np.all(np.isfinite(kept))
    last = run.records[-1]['x']
    assert np.array_equal(last, answered[-1])

    def distances(a):
        return np.linalg.norm(a[:, None] - a[None], axis=-1)
    assert np.abs(distances(kept) - distances(last * 0.52917721067)).max() < 1e-9
    assert np.array_equal(run.x, last)
    # 2) One line: failed, stopped, the converged frame kept.
    head = part.mol_status.value.split('<details')[0]
    assert 'MD stopped:' in head and 'last converged frame is kept' in head
    if how == 'raises':
        assert 'SCF did not converge' in head
    else:
        assert 'non-finite' in head
    assert 'Stopped after' not in head
    # 3) Nothing non-finite was drawn or logged.
    for one in run.records:
        assert np.all(np.isfinite(one['x'])) and np.isfinite(one['U'])
    frames = json.loads(part.submit_gfn_frame.value).get('frames') or []
    assert all(np.all(np.isfinite(np.array(f, dtype=float))) for f in frames)
    assert 'nan' not in box.value.lower()
    # 4) Undo: the start; Redo: the converged frame again.
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - kept).max() < 1e-6


def test_stop_ends_md_within_two_seconds_while_the_engine_hangs(editor):
    """An engine call hangs mid-drag: Stop ends MD within 2 s, the box holds
    the last converged frame, the status is one line, nothing else computes
    until the hung call ends, and its answer never lands."""
    import threading
    part, state, box, calls = editor
    md = part.submit_md
    make = md.make_engine
    answered, hang = [], {'on': False}
    entered, release = threading.Event(), threading.Event()

    def hanging(*args, **kw):
        engine = make(*args, **kw)

        def run(x):
            if hang['on']:
                entered.set()
                release.wait(30)
                return engine(x + 0.3)          # a late answer, never used
            got = engine(x)
            answered.append(np.array(x, dtype=float))
            return got
        return run
    md.make_engine = hanging
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.6)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)
    hang['on'] = True
    assert entered.wait(10)
    began = time.time()
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'), 5)
    assert time.time() - began < 2.0
    _quiet(part, state, 30)
    run = md.session
    kept = _where(box.value)

    def distances(a):
        return np.linalg.norm(a[:, None] - a[None], axis=-1)
    last = run.records[-1]['x']
    assert np.array_equal(last, answered[-1])
    assert np.abs(distances(kept) - distances(last * 0.52917721067)).max() < 1e-9
    head = part.mol_status.value.split('<details')[0]
    assert 'MD stopped: the calculation did not finish' in head
    assert 'last converged frame is kept' in head
    # Nothing else computes while the call hangs: MD is not offered and a
    # start is refused in words.
    assert state.get('imdhung_run') and _press.busy(state)
    assert not md.offered()
    assert md.start() is False
    assert 'MD waits' in part.mol_status.value.split('<details')[0]
    steps, text = len(run.records), box.value
    payload = part.submit_gfn_frame.value
    # The hung call ends: its answer is dropped, the editor is free again.
    hang['on'] = False
    release.set()
    assert _wait(lambda: not state.get('imdhung_run'), 10)
    _quiet(part, state, 30)
    assert len(run.records) == steps and box.value == text
    assert part.submit_gfn_frame.value == payload
    assert md.offered()
    # Undo is the structure before MD, as always.
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    # And MD starts again, on its own engine.
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 3)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
