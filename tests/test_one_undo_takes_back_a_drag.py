"""A drag is one step: one Undo puts back the picture before the hand.

With Settle or Auto on, letting go of an atom starts a minimisation.  That
minimisation used to take a history step of its own, so the first Undo after a
drag stopped on the strained geometry the hand had left -- a structure nobody
chose -- and a second press was needed to get back to where the drag began.

The step is now taken once, at the grab, from the picture before the hand; the
release's minimisation belongs to it.  Redo puts the settled result back.

And a step that two actions share is named after both: a drag made straight
after switching Settle on shares the switch's picture, and Undo used to report
only "switching the continuous relaxation on" while what it took back was the
drag.

Real xtb (GFN-FF, a few seconds) on the sixteen-atom Diels-Alder complex the
replay test uses, driven by the messages the page sends.
"""

import time

import numpy as np
import pytest

from test_the_viewer_remembers_what_you_did import (
    _COMPLEX, _an_editor, _command, _quiet, _where)

from delfin.dashboard import climb as _c
from delfin.dashboard import editor_journal as ej
from delfin.dashboard import gfn_optimize as gfn


def _need_xtb():
    if gfn.find_xtb() is None:
        pytest.skip('needs a real xtb: the release minimisation is the point')


def _drag(part, state, box):
    ej.press(part.submit_ff_dd, 'gfnff')
    ej.press(part.submit_relax_btn, True)
    time.sleep(0.5)
    _quiet(part, state, 60)
    before = _where(box.value)
    names = _c._elements(_COMPLEX)['symbols']
    _command(part, 'grabbed', '')
    _command(part, 'gfngrab', '0,0')
    for turn in range(1, 7):
        moved = before.copy()
        moved[10:16] += np.array([0.0, 0.0, -0.95 * turn / 6])
        part.submit_manip_sync.value = _c.xyz_document(
            names, moved, f'DELFIN drag-follow held=10,11 n={turn}')
        time.sleep(0.2)
    part.submit_manip_sync.value = _c.xyz_document(
        names, _where(box.value), 'DELFIN drag-end')
    _command(part, 'gfnfree', '')
    _quiet(part, state, 120)
    return before, _where(box.value)


def test_one_undo_goes_back_to_before_the_drag_and_redo_forward(tmp_path):
    pytest.importorskip('ipywidgets')
    _need_xtb()
    part, state, box = _an_editor(tmp_path)
    before, after = _drag(part, state, box)
    assert np.abs(after - before).max() > 0.2, 'the drag must move something'

    part.submit_manip_undo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - before).max() < 1e-6

    part.submit_manip_redo_btn.click()
    _quiet(part, state, 30)
    assert np.abs(_where(box.value) - after).max() < 1e-6


def test_a_shared_step_is_named_after_the_drag_too(tmp_path):
    pytest.importorskip('ipywidgets')
    _need_xtb()
    part, state, box = _an_editor(tmp_path)
    # What the Submit tab records first when a structure arrives.
    state['history'] = [{'coords': box.value,
                         'what': 'the structure as it was loaded'}]
    _drag(part, state, box)
    names = [entry.get('what') for entry in state['history']]
    assert names[0] == 'the structure as it was loaded'
    assert any('a drag' in str(name) for name in names), names
