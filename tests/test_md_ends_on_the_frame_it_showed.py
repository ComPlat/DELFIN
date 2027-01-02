"""After a failure or a hang in MD the box is the last frame the page was
given -- on the plain path and on the hand path, whatever step of a frame
the engine stopped on, and whether its late answer comes before or after
the call is abandoned -- and with Auto on, which relaxes the box after an
ordinary Stop and must not after one that waited on a hung call."""
from __future__ import annotations

import json
import threading
import time

import numpy as np
import pytest

import test_md_runs_in_the_editor as _md
from test_md_runs_in_the_editor import _command, _drag, _quiet, _wait, _where

#: The editor over one molecule with the fake spring engine, as there.
editor = _md.editor


def _shown_last(part):
    frames = json.loads(part.submit_gfn_frame.value).get('frames') or []
    return np.array(frames[-1], dtype=float).reshape(-1, 3)


@pytest.mark.parametrize('auto', [False, True])
@pytest.mark.parametrize('late', [0.3, 1.6])
@pytest.mark.parametrize('offset', [0, 1, 2, 3])
@pytest.mark.parametrize('hand', [False, True])
def test_a_hang_ends_on_the_last_frame_shown(editor, hand, offset, late, auto):
    from delfin.dashboard import editor_journal as ej
    part, state, box, calls = editor
    ej.press(part.submit_auto_btn, auto)
    md = part.submit_md
    make = md.make_engine
    hang = {'on': False}
    entered = threading.Event()

    def hanging(*args, **kw):
        engine = make(*args, **kw)

        def run(x):
            if hang['on'] and md.session is not None and md.session.step % 4 == offset:
                hang['on'] = False
                entered.set()
                time.sleep(late + 0.2)
            return engine(x)
        return run
    md.make_engine = hanging
    md.button.value = True
    assert _wait(lambda: len(md.frames) >= 10)
    if hand:
        _command(part, 'gfngrab', '10')
        moved = _where(box.value).copy()
        moved[10] += (0.0, 0.0, 0.4)
        _drag(part, moved)
        assert _wait(lambda: md.session.hand is not None)
    count = len(md.frames)
    assert _wait(lambda: len(md.frames) >= count + 3)
    hang['on'] = True
    assert entered.wait(10)
    time.sleep(0.1)
    md.button.value = False
    assert _wait(lambda: not state.get('imd_run'), 5)
    _quiet(part, state, 30)
    assert _wait(lambda: not state.get('imdhung_run'), 10)
    _quiet(part, state, 30)
    run = md.session
    kept = _where(box.value)
    assert np.abs(kept - _shown_last(part)).max() < 6e-5
    assert np.abs(kept - run.angstrom()).max() < 1e-9
    assert np.array_equal(run.x, run.records[-1]['x'])
    head = part.mol_status.value.split('<details')[0]
    if late < 1.0:      # answered after the Stop, before it was abandoned
        assert 'MD stopped: the calculation was slow to finish' in head
    else:
        assert 'MD stopped: the calculation did not finish' in head
