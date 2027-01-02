"""The wheel-drive settle runs on the page's loop, not on its timer's thread.

Each wheel notch arms a threading.Timer of _DRIVE_SETTLE_AFTER; when it
fires, the settle begins a follow -- a new generation and a run of state
writes.  Made on the timer's own thread, those writes race the page's
handlers: a notch less than 0.4 s before an MD start, a Stop or an Undo
could move the generation under them.  The timer only hands the settle to
schedule_ui_update; this loop is a thread of its own that runs what it is
handed in order, as the kernel's io loop does, so a write made anywhere
else shows up under another thread's name.
"""
from __future__ import annotations

import pathlib
import queue
import tempfile
import threading
import time
import types

import pytest

from test_a_live_drag_runs_in_the_editor import _ETHANE8, _needs_xtb, _wait

LOOP = 'fake-io-loop'
TIMER = 'drive-settle-timer'


class _Loop:
    """One thread that runs what it is handed, in order."""

    def __init__(self):
        self.jobs: queue.Queue = queue.Queue()
        self.thread = threading.Thread(target=self._run, name=LOOP, daemon=True)
        self.thread.start()

    def _run(self):
        while True:
            func, args, kwargs = self.jobs.get()
            try:
                func(*args, **kwargs)
            finally:
                self.jobs.task_done()

    def schedule(self, func, *args, **kwargs):
        self.jobs.put((func, args, kwargs))

    def run(self, func, *args, **kwargs):
        """Run *func* on the loop and wait for everything queued so far."""
        self.schedule(func, *args, **kwargs)
        self.jobs.join()


class _Watched(dict):
    """A state dict that writes down which thread wrote which key."""

    def __init__(self):
        super().__init__()
        self.writes = []

    def _note(self, key):
        self.writes.append((key, threading.current_thread().name))

    def __setitem__(self, key, value):
        self._note(key)
        super().__setitem__(key, value)

    def __delitem__(self, key):
        self._note(key)
        super().__delitem__(key)

    def pop(self, key, *default):
        self._note(key)
        return super().pop(key, *default)

    def setdefault(self, key, default=None):
        self._note(key)
        return super().setdefault(key, default)

    def update(self, *args, **kwargs):
        for key in dict(*args, **kwargs):
            self._note(key)
        super().update(*args, **kwargs)


@pytest.fixture
def named_timer(monkeypatch):
    """The settle's timer, running as itself under a name it can be told by."""
    import threading as _threading

    from delfin.dashboard import structure_editor

    class _Named(_threading.Timer):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.name = TIMER

    shim = types.SimpleNamespace(
        **{name: getattr(_threading, name) for name in dir(_threading)
           if not name.startswith('__')})
    shim.Timer = _Named
    monkeypatch.setattr(structure_editor, 'threading', shim)


def _an_editor(loop):
    pytest.importorskip('ipywidgets')
    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = pathlib.Path(tempfile.mkdtemp())
    for name in ('calc', 'archive', 'office'):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / 'calc', archive_dir=room / 'archive',
                           office_dir=room / 'office')
    ctx.run_js = lambda _script: None
    state = _Watched()
    made = {}

    def build():
        made['part'] = structure_editor.build(
            ctx, state=state, coords_widget=widgets.Textarea(value=_ETHANE8),
            viewer_height=560, schedule_ui_update=loop.schedule,
            update_view=lambda *a, **k: None,
            get_smiles_charge=lambda *a, **k: None)
        part = made['part']
        part.submit_ff_dd.value = 'gfn2'
        part.submit_relax_btn.value = True
        part.submit_hand_dd.options = [('pull with a force', 'pull'),
                                       ('drive coordinate', 'drive')]
        part.submit_hand_dd.value = 'drive'
        state['picked'] = [0, 1]                 # the C-C bond
    loop.run(build)
    return made['part'], state


def _notch(loop, part, state, k):
    state['gfn_follow_steps'] = 0
    loop.run(setattr, part.submit_cmd_sync, 'value', f'drivewheel:{k}:1')
    assert _wait(state), state.get('gfn_last_status')
    loop.jobs.join()


@_needs_xtb
def test_the_settle_writes_nothing_on_the_timer_thread(named_timer):
    loop = _Loop()
    part, state = _an_editor(loop)
    _notch(loop, part, state, 0)
    before = len(state.writes)
    end = time.time() + 40.0
    while time.time() < end and not any(
            key == 'drive_settling' for key, _who in state.writes[before:]):
        time.sleep(0.02)
    while time.time() < end and state.get('gfn_follow_busy'):
        time.sleep(0.02)
    loop.jobs.join()
    settle = state.writes[before:]
    on_timer = sorted({key for key, who in settle if who == TIMER})
    assert on_timer == [], f'written on the timer thread: {on_timer}'
    assert ('drive_settling', LOOP) in settle
    assert ('gfn_follow_busy', LOOP) in settle      # the follow it began


@_needs_xtb
def test_a_settle_armed_before_a_newer_notch_does_nothing(named_timer):
    loop = _Loop()
    part, state = _an_editor(loop)
    _notch(loop, part, state, 0)
    _notch(loop, part, state, 1)
    timer = state.get('drive_settle_timer')
    if timer is not None:
        timer.cancel()                              # the settle is fired by hand
    loop.jobs.join()
    stale = int(state['drive_settle_serial']) - 1
    before, generation = len(state.writes), state.get('gfn_generation')
    loop.run(part._drive_settle, stale)
    assert state.writes[before:] == []
    assert state.get('gfn_generation') == generation
    assert not state.get('drive_settling')
