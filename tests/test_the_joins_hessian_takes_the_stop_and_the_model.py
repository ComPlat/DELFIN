"""The Hessian inside the saddle joins check is ended by Stop and is run in
the solvation model the press was given.

:func:`saddle_joins.ends_of` handed *should_stop* and *solvation_model* to
its two minimisations but not to the Hessian before them
(:func:`climb.modes_of`): that xtb run was a blocking call with ALPB
written into it, so Stop during it was waited out (11.8 s at fifty atoms)
and a press run under GBSA or ddCOSMO took its mode from an ALPB Hessian.

Input: fakes for the Hessian, then an xtb stand-in on PATH that records its
command line and runs until it is ended.
Output: the stop and the model reach the Hessian; a Stop before it starts no
xtb; a Stop during it ends the program within seconds of the press.
"""
from __future__ import annotations

import os
import stat
import sys
import threading
import time

import numpy as np
import pytest

from delfin.dashboard import climb, stoppable_run
from delfin.dashboard import gfn_optimize as gfn
from delfin.dashboard import saddle_joins as joins

_XYZ = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
_SHAPES = {'cm': np.array([-400.0, 50.0, 60.0]), 'ways': np.eye(9)[:, :3],
           'symbols': ['O', 'H', 'H'],
           'angstrom': np.array(gfn.coordinates_of(_XYZ)).reshape(-1, 3)}


def test_the_stop_and_the_model_reach_the_joins_hessian():
    asked = []

    def modes_of(xyz, method, **kw):
        asked.append(kw)
        return _SHAPES

    def relax(xyz, method, **kw):
        return {'ok': True, 'xyz': xyz}

    stop = lambda: False                                      # noqa: E731
    said = joins.connects(_XYZ, _XYZ, _XYZ, 'gfn2', solvent='water',
                          modes_of=modes_of, relax=relax, should_stop=stop,
                          solvation_model='gbsa')
    assert said['ok']
    assert len(asked) == 1
    assert asked[0]['should_stop'] is stop
    assert asked[0]['solvation_model'] == 'gbsa'
    assert asked[0]['solvent'] == 'water'


def test_a_stop_before_the_hessian_runs_no_hessian():
    asked = []
    said = joins.connects(_XYZ, _XYZ, _XYZ, 'gfn2',
                          modes_of=lambda *a, **k: asked.append(k) or _SHAPES,
                          relax=lambda *a, **k: {'ok': True, 'xyz': _XYZ},
                          should_stop=lambda: True)
    assert asked == []
    assert not said['ok'] and said['joins'] == 'unknown'


def test_a_stoppable_run_ends_a_program_when_told():
    flag = [False]
    threading.Timer(0.3, lambda: flag.__setitem__(0, True)).start()
    began = time.time()
    done = stoppable_run.run(
        [sys.executable, '-c', 'import time; time.sleep(60)'],
        cwd=os.getcwd(), env=dict(os.environ), should_stop=lambda: flag[0])
    assert done is False
    assert time.time() - began < 10
    assert stoppable_run.run([sys.executable, '-c', 'pass'], cwd=os.getcwd(),
                             env=dict(os.environ)) is True


@pytest.fixture
def slow_xtb(tmp_path, monkeypatch):
    """An xtb on PATH that records its arguments and runs for a minute."""
    if os.name == 'nt':
        pytest.skip('the stand-in is a POSIX shell script')
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    marks = tmp_path / 'argv.txt'
    script = bin_dir / 'xtb'
    script.write_text(
        '#!/bin/sh\n'
        'case "$*" in *--version*) echo "xtb version 6.7.1 (stand-in)"; '
        'exit 0;; esac\n'
        f'echo "$*" >> "{marks}"\n'
        'exec sleep 60\n', encoding='utf-8')
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    # Handed over directly: the host's own xtb (a tool directory, the
    # interpreter's bin) would otherwise be found before PATH.
    monkeypatch.setattr(gfn, 'find_xtb', lambda: str(script))
    yield marks


#: How long a stand-in may take to reach its line before the run is stopped
#: anyway. Only a stand-in that never starts reaches it; the test then fails
#: on the missing line, it does not hang.
_START_DEADLINE_S = 30.0


def _stop_once_running(marks):
    """A Stop that is pressed once the stand-in xtb is inside its run.

    A Stop on a fixed timer raced the child: on a loaded host the shell had
    not yet written its command line when the timer fired, Stop (correctly)
    ended it first, and the test read a file that was never written. Asking
    for the stand-in's own line instead puts the Stop DURING the run on any
    host. ``pressed`` records when Stop first answered True, so the time the
    run took to end is measured from the press, not from the start.
    """
    began = time.monotonic()
    pressed = []

    def should_stop():
        written = (marks.exists()
                   and marks.read_text(encoding='utf-8').endswith('\n'))
        if written or time.monotonic() - began > _START_DEADLINE_S:
            if not pressed:
                pressed.append(time.monotonic())
            return True
        return False

    should_stop.pressed = pressed
    return should_stop


def test_stop_ends_the_xtb_hessian_and_the_model_is_on_its_line(slow_xtb):
    stop = _stop_once_running(slow_xtb)
    got = climb.modes_of(_XYZ, 'gfn2', solvent='water',
                         solvation_model='gbsa', should_stop=stop)
    assert got is None
    assert stop.pressed, 'the Hessian returned without Stop being asked'
    assert time.monotonic() - stop.pressed[0] < 10
    line = slow_xtb.read_text(encoding='utf-8').split()
    assert '--hess' in line
    assert line[line.index('--gbsa') + 1] == 'water'
    assert '--alpb' not in line


def test_the_hessian_stays_alpb_when_no_model_is_named(slow_xtb):
    climb.modes_of(_XYZ, 'gfn2', solvent='water',
                   should_stop=_stop_once_running(slow_xtb))
    line = slow_xtb.read_text(encoding='utf-8').split()
    assert line[line.index('--alpb') + 1] == 'water'


def test_the_joins_check_stops_inside_its_hessian(slow_xtb):
    """connects with the real climb.modes_of: Stop during xtb's Hessian ends
    the check, not ok, with no minimisation started."""
    relaxed = []
    stop = _stop_once_running(slow_xtb)
    said = joins.connects(_XYZ, _XYZ, _XYZ, 'gfn2', solvent='water',
                          solvation_model='ddcosmo',
                          relax=lambda *a, **k: relaxed.append(a) or {},
                          should_stop=stop)
    assert stop.pressed, 'the joins check returned without Stop being asked'
    assert time.monotonic() - stop.pressed[0] < 10
    assert not said['ok'] and said['joins'] == 'unknown'
    assert relaxed == []
    line = slow_xtb.read_text(encoding='utf-8').split()
    assert line[line.index('--cosmo') + 1] == 'water'
