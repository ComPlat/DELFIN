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

#: One molecule (pentan-2-one, an ETKDG/MMFF geometry): the MD hand needs one
#: connected piece; atom 10 is a hydrogen on C3.
_ONE_PIECE = """16
pentan-2-one
C      2.598792    -0.390660    -0.243966
C      1.302955     0.333789    -0.501407
O      1.265439     1.327359    -1.225526
C      0.071843    -0.235971     0.180996
C     -1.192171     0.558271    -0.134661
C     -2.408924    -0.031544     0.559456
H      3.411777     0.104501    -0.782220
H      2.821641    -0.373637     0.825679
H      2.518270    -1.421756    -0.596741
H      0.254387    -0.233274     1.261368
H     -0.046722    -1.273577    -0.150440
H     -1.364748     0.572151    -1.217481
H     -1.066833     1.601420     0.179356
H     -2.281344    -0.026143     1.646669
H     -3.302688     0.552836     0.319471
H     -2.581676    -1.063765     0.238497
"""
NAMES = _c._elements(_ONE_PIECE)['symbols']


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
    box.value = _ONE_PIECE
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


def _shown_last(part):
    frames = json.loads(part.submit_gfn_frame.value).get('frames') or []
    return np.array(frames[-1], dtype=float).reshape(-1, 3)


def _due(md, offset):
    """True on an engine call that evaluates a step at *offset* in its frame."""
    run = md.session
    return run is not None and md.running() and run.step % 4 == offset


@pytest.mark.parametrize('offset', [0, 1, 2, 3])
@pytest.mark.parametrize('how', ['raises', 'nan'])
def test_an_engine_failure_mid_drag_keeps_the_last_converged_frame(editor, how,
                                                                    offset):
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
            if broken['on'] and _due(md, offset):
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
    assert np.array_equal(run.v, run.records[-1]['v'])
    assert run.u == run.records[-1]['U']
    # The box is the last frame the picture was given, at any offset.
    assert np.abs(kept - _shown_last(part)).max() < 6e-5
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


@pytest.mark.parametrize('offset', [0, 1, 2, 3])
def test_stop_ends_md_within_two_seconds_while_the_engine_hangs(editor,
                                                                offset):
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
            if hang['on'] and _due(md, offset):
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
    assert np.array_equal(run.x, last)
    assert np.array_equal(run.v, run.records[-1]['v'])
    assert np.abs(kept - _shown_last(part)).max() < 6e-5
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


def _two_pieces():
    """The complex with ethene moved 6 A off butadiene's plane: two molecules."""
    rows = _COMPLEX.strip().splitlines()
    out = rows[:2]
    for n, row in enumerate(rows[2:]):
        name, x, y, z = row.split()
        out.append(f'{name} {x} {y} {float(z) + (2.8 if n >= 10 else 0.0):.6f}')
    return '\n'.join(out) + '\n'


def test_the_md_hand_holds_one_molecule_of_two_and_fits_only_it(editor):
    """Two molecules: a grab on ethene is offered, its frame is ethene's
    atoms only (butadiene weighs nothing), the piece is in the protocol and
    the grab event; the hand pulls; Stop and Undo as always."""
    part, state, box, calls = editor
    md = part.submit_md
    box.value = _two_pieces()
    two = _where(box.value)
    assert _c.pieces_in(box.value) == 2
    names = _c._elements(box.value)['symbols']
    md.refresh()
    assert md.offered()
    md.button.value = True
    assert state.get('imd_run')
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    for _ in range(4):
        moved[10] += (0.0, 0.0, 0.2)
        part.submit_manip_sync.value = _c.xyz_document(
            names, moved, 'DELFIN drag-follow held=10')
        count = len(md.frames)
        assert _wait(lambda: len(md.frames) >= count + 2)
    run = md.session
    hand = run.hand
    assert hand is not None and hand['held'] == [10]
    assert np.all(hand['w'][:10] == 0.0) and np.all(hand['w'][11:] > 0.0)
    grab = [one for one in run.protocol if one['kind'] == 'grab'][0]
    assert grab['payload'][3] == list(range(10, 16))
    event = [e for one in run.records for e in one['events']
             if e['kind'] == 'grab'][0]
    assert event['piece'] == list(range(10, 16))
    assert run.ledger['W'] > 0.0
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - two).max() < 1e-6


def test_the_hand_lets_go_within_one_frame_when_the_molecule_splits(editor):
    """A scripted split under a held hand: the held hydrogen loses its bond
    and is pushed off.  The hand is released at the first step boundary after
    the frame that shows two pieces, said in one line, MD runs on, the log
    replays the release to the bit; Undo and Redo as always."""
    from delfin.dashboard import editor_md, imd, imd_hand
    part, state, box, calls = editor
    md = part.submit_md
    make = md.make_engine
    split, seen = {'at': None}, []

    def splitting(numbers, bohr, *args, start=0, record=True, **kw):
        """From call split['at'] of this engine on, atom 10 is cut loose."""
        engine = make(numbers, bohr, *args, **kw)
        x0 = np.array(bohr, dtype=float)
        kept = _springs([])                       # the same springs ...
        others = [i for i in range(len(x0)) if i != 10]
        n = [start]

        def run(x):
            n[0] += 1
            if record:
                seen.append(np.array(x, dtype=float))
            if split['at'] is None or n[0] < split['at']:
                return engine(x)
            # ... without atom 10's, which is pushed away from C3.
            sub = kept(numbers, x0[others], *args, **kw)
            energy, grad = sub(x[others])
            full = np.zeros_like(x)
            full[others] = grad
            d = x[10] - x[3]
            full[10] = -0.5 * d / np.linalg.norm(d)
            full[3] += 0.5 * d / np.linalg.norm(d)
            return energy - 0.5 * float(np.linalg.norm(d)), full
        return run
    md.make_engine = splitting
    before = _where(box.value)
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.1)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)
    split['at'] = len(seen) + 1
    assert _wait(lambda: md.session.hand is None, 10)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)      # MD goes on
    assert state.get('imd_run')
    run = md.session
    assert _wait(lambda: editor_md.HAND_SPLIT
                 in part.mol_status.value.split('<details')[0])
    pieces = [_c.pieces_in(_c.xyz_document(NAMES, one['x'] * imd.BOHR))
              for one in run.records]
    first = pieces.index(2)                    # record k: after step k + 1
    gone = [e for one in run.records for e in one['events']
            if e['kind'] == 'stop']
    assert len(gone) == 1 and gone[0]['reason'] == 'escape'
    assert 0 <= gone[0]['step'] - (first + 1) <= editor_md.STEPS_PER_FRAME
    # Replayed from its log, the release lands on the same step, to the bit.
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    snapshot = _where(box.value)
    log = json.loads(run.log_json())
    x0 = np.array(log['header']['x0'])
    began = max(i for i, x in enumerate(seen) if np.array_equal(x, x0))
    again = imd_hand.replay_log(log, splitting(
        [1] * 16, x0, 'gfn2', 0, 0, None, 1, start=began, record=False))
    assert len(again.records) == len(run.records)
    assert all(np.array_equal(a['x'], b['x'])
               for a, b in zip(again.records, run.records))
    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6
    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - snapshot).max() < 1e-6


def test_a_normal_drag_on_one_molecule_is_not_touched_by_the_guard(editor):
    """One molecule, a drag and let-go: no release, no refusal, nothing in
    the protocol beyond the drag, and the log replays to the bit."""
    from delfin.dashboard import editor_md, imd_hand
    part, state, box, calls = editor
    md = part.submit_md
    said = []
    say = md.hooks['say']
    md.hooks['say'] = lambda *a: (said.append(a[0]), say(*a))[1]
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    for _ in range(4):
        moved[10] += (0.0, 0.0, 0.1)
        _drag(part, moved)
        count = len(md.frames)
        assert _wait(lambda: len(md.frames) >= count + 2)
    assert md.session.hand is not None
    _drag(part, moved, 'DELFIN drag-end')
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    run = md.session
    assert {one['kind'] for one in run.protocol} <= {'grab', 'move', 'let_go'}
    assert not any(editor_md.HAND_SPLIT in one for one in said)
    log = json.loads(run.log_json())
    engine = _springs([])([1] * 16, np.array(log['header']['x0']), 'gfn2', 0,
                          0, None, 1)
    again = imd_hand.replay_log(log, engine)
    assert all(np.array_equal(a['x'], b['x'])
               for a, b in zip(again.records, run.records))


def test_an_scf_failure_mid_drag_is_retried_and_md_goes_on(editor):
    """One SCF failure on the hand path: the ladder's fresh calculator
    answers, MD runs on, nothing is said about a failure."""
    part, state, box, calls = editor
    md = part.submit_md
    make = md.make_engine
    once = {'armed': False}

    def flaky(*args, **kw):
        engine = make(*args, **kw)

        def run(x):
            if once['armed']:
                once['armed'] = False
                raise RuntimeError('SCF not converged in 250 cycles')
            return engine(x)
        return run
    md.make_engine = flaky
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _command(part, 'gfngrab', '10')
    moved = _where(box.value).copy()
    moved[10] += (0.0, 0.0, 0.3)
    _drag(part, moved)
    assert _wait(lambda: md.session.hand is not None)
    once['armed'] = True
    assert _wait(lambda: md.ladder.rescues == [1])
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 5)
    assert state.get('imd_run') and md.failure is None
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))
    _quiet(part, state, 30)
    assert 'MD stopped:' not in part.mol_status.value.split('<details')[0]


def test_a_held_molecule_too_small_for_a_frame_is_refused_in_one_line(editor):
    """Pentanone and an H2 8 A off: a grab on the H2 is refused in one line
    and nothing is pulled; plain MD runs on."""
    from delfin.dashboard import editor_md
    part, state, box, calls = editor
    md = part.submit_md
    box.value = (_ONE_PIECE.replace('16\n', '18\n', 1)
                 + 'H 0.0 0.0 8.0\nH 0.0 0.0 8.74\n')
    names = _c._elements(box.value)['symbols']
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    moved = _where(box.value).copy()
    moved[16] += (0.0, 0.0, 0.3)
    part.submit_manip_sync.value = _c.xyz_document(
        names, moved, 'DELFIN drag-follow held=16')
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)
    run = md.session
    assert run.hand is None
    assert not any(one['kind'] == 'grab' for one in run.protocol)
    head = part.mol_status.value.split('<details')[0]
    assert editor_md.HAND_NEEDS_THREE in head
    assert state.get('imd_run')
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))


def _hold_on_two(part, md, box, held, steps=6):
    names = _c._elements(box.value)['symbols']
    moved = _where(box.value).copy()
    note = 'DELFIN drag-follow held=' + ','.join(str(i) for i in held)
    for _ in range(steps):
        moved[held] += (0.0, 0.0, -0.15)
        part.submit_manip_sync.value = _c.xyz_document(names, moved, note)
        count = len(md.frames)
        assert _wait(lambda: len(md.frames) >= count + 2)


def test_one_atom_held_in_each_of_two_molecules_keeps_the_hand(editor):
    """Held atoms in two molecules: two pieces from the grab on, which is
    not a split; the hand stays for the whole drag."""
    from delfin.dashboard import editor_md
    part, state, box, calls = editor
    md = part.submit_md
    box.value = _two_pieces()
    said = []
    say = md.hooks['say']
    md.hooks['say'] = lambda *a: (said.append(a[0]), say(*a))[1]
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _hold_on_two(part, md, box, [10, 0])
    run = md.session
    assert run.hand is not None and run.hand['held'] == [10, 0]
    assert md.held_count == 2
    assert not any(e['kind'] in ('stop', 'auto_release') for one in run.records
                   for e in one['events'])
    assert not any(editor_md.HAND_SPLIT in one for one in said)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))


def test_held_molecules_that_join_keep_the_hand(editor, monkeypatch):
    """The count of pieces held falls when a bond joins the two held
    molecules: the hand stays."""
    from delfin.dashboard import editor_md
    part, state, box, calls = editor
    md = part.submit_md
    box.value = _two_pieces()
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _hold_on_two(part, md, box, [10, 0], steps=2)
    assert md.held_count == 2
    monkeypatch.setattr(editor_md._climb, 'pieces_in', lambda _xyz: 1)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 5)
    assert md.session.hand is not None
    monkeypatch.undo()
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))


def test_a_held_molecule_that_breaks_still_lets_go(editor, monkeypatch):
    """One atom in each of two molecules, and then one of them breaks
    (three pieces held where there were two): released, said once."""
    from delfin.dashboard import editor_md
    part, state, box, calls = editor
    md = part.submit_md
    box.value = _two_pieces()
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    _hold_on_two(part, md, box, [10, 0], steps=2)
    assert md.session.hand is not None and md.held_count == 2
    monkeypatch.setattr(editor_md._climb, 'pieces_in', lambda _xyz: 3)
    assert _wait(lambda: md.session.hand is None, 10)
    monkeypatch.undo()
    assert _wait(lambda: editor_md.HAND_SPLIT
                 in part.mol_status.value.split('<details')[0])
    assert state.get('imd_run')
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'))


def test_md_reads_as_running_until_its_end_is_done(editor):
    """Another thread polling imd_run sees MD running through _finish up to
    the row's refresh: a slow write of the last frame and a slow settle are
    still inside the run, and the flag is down when _finish has returned."""
    import threading
    part, state, box, calls = editor
    md = part.submit_md
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    marks = {}
    write, settle, finish = md.hooks['write'], md.hooks['settle'], md._finish

    def slow_write(*args):
        time.sleep(0.2)
        return write(*args)

    def slow_settle(*args):
        time.sleep(0.2)
        marks['settled'] = time.monotonic()
        return settle(*args)

    def timed():
        marks['began'] = time.monotonic()
        finish()
        marks['ended'] = time.monotonic()
        marks['after'] = bool(state.get('imd_run'))

    md.hooks['write'], md.hooks['settle'], md._finish = (slow_write,
                                                         slow_settle, timed)
    seen, done = [], threading.Event()

    def watch():
        while not done.is_set():
            seen.append((time.monotonic(), bool(state.get('imd_run'))))
            time.sleep(0.001)

    watcher = threading.Thread(target=watch, daemon=True)
    watcher.start()
    md.button.value = False
    assert _wait(lambda: 'ended' in marks)
    done.set()
    watcher.join(2.0)
    inside = [on for at, on in seen if marks['began'] <= at <= marks['settled']]
    assert len(inside) > 50 and all(inside)
    assert marks['after'] is False and not state.get('imd_run')
