"""A live drag that is let go leaves the last answer in the box.

The live hand pulls the atom with a capped spring, so where the chemistry
lets the held atom go is short of the cursor -- measured on a butane at the
default hand, 0.74 A short.  The page's release message carries its own
model, with the held atom at the cursor, and when no answer was still out to
overwrite it, that model stayed in the box: a C-C of 2.17 A where the last
answer had 1.56, and the next grab started from the stretched bond (the
viewer bench, drag2/).  The box now keeps what the engine last answered, and
only a drag that has answered nothing leaves the page's geometry.

And what follows a release is bounded: the follow stops asking for gradients
the moment the hand is gone.

A fake engine (an elastic network over butane), so these say what the editor
does with the answers rather than how fast a machine is.
"""
from __future__ import annotations

import pathlib
import tempfile
import time

import numpy as np
import pytest

from delfin.dashboard import climb as C

B = C.BOHR


class Field:
    """An elastic network over the start geometry plus an optional double
    well on one pair: smooth, with soft and stiff modes, and cheap."""

    def __init__(self, angstrom, well=None, pause=0.0):
        x = np.asarray(angstrom, dtype=float) / B
        self.ref = {(i, j): float(np.linalg.norm(x[i] - x[j]))
                    for i in range(len(x)) for j in range(i + 1, len(x))}
        self.well = well
        self.pause = pause
        self.calls = 0
        self.log = []

    def energy_gradient(self, bohr):
        x = np.asarray(bohr, dtype=float)
        e = 0.0
        g = np.zeros_like(x)
        for (i, j), d0 in self.ref.items():
            if self.well is not None and (i, j) == self.well[0]:
                continue
            v = x[i] - x[j]
            r = float(np.linalg.norm(v))
            k = 0.4 / (1.0 + (d0 / 3.0) ** 4)
            e += 0.5 * k * (r - d0) ** 2
            g[i] += k * (r - d0) * v / r
            g[j] -= k * (r - d0) * v / r
        if self.well is not None:
            (i, j), r0, w, a = self.well
            v = x[i] - x[j]
            r = float(np.linalg.norm(v))
            u = (r - r0) ** 2 - w * w
            e += a * u * u
            de = 4 * a * u * (r - r0)
            g[i] += de * v / r
            g[j] -= de * v / r
        return e, g

    def __call__(self, bohr):
        self.calls += 1
        self.log.append(time.monotonic())
        if self.pause:
            time.sleep(self.pause)
        return self.energy_gradient(bohr)

_BUTANE = np.array([
    [-1.54258393, -0.35536195, 0.40104530], [-0.70744036, 0.40824399, -0.61910669],
    [0.72604655, -0.11291589, -0.68783670], [1.56472464, 0.65918240, -1.69865454],
    [-1.11190925, -0.25935801, 1.39569002], [-1.58190998, -1.41271644, 0.14722368],
    [-2.55983132, 0.02872430, 0.42912843], [-0.69261017, 1.46842827, -0.35515790],
    [-1.16943788, 0.31997548, -1.60535233], [0.71098686, -1.17069122, -0.96132958],
    [1.18541349, -0.03392440, 0.30040534], [1.61247655, 1.71252240, -1.42993563],
    [1.13116952, 0.58052009, -2.69354809], [2.57900527, 0.26797097, -1.73457132]])
_SYMBOLS = list('CCCCHHHHHHHHHH')


@pytest.fixture
def field(monkeypatch):
    """Every gradient the live hand asks for comes from one Field."""
    one = Field(_BUTANE)

    def make(numbers, bohr, method, charge, uhf, solvent, cores, etemp=None,
             tblite=True):
        return one

    monkeypatch.setattr(C, '_make_gradients', make)
    return one


def _xyz(x, note='x'):
    return C.xyz_document(_SYMBOLS[:len(x)], x, note)


def _at(text):
    return np.asarray(C._elements(text)['angstrom'], dtype=float)


def _editor():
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
    state = {}
    box = widgets.Textarea(value=_xyz(_BUTANE, 'butane'))

    def update_view(*_a, **_k):
        rows = [one for one in (box.value or '').split('\n') if one.strip()]
        body = rows[2:] if rows and rows[0].strip().isdigit() else rows
        state['current_xyz_for_copy'] = {
            'content': f'{len(body)}\nEdited in DELFIN viewer\n' + '\n'.join(body)}
        state['manip_inflight'] = False

    part = structure_editor.build(
        ctx, state=state, coords_widget=box, viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=update_view, get_smiles_charge=lambda *a, **k: None)
    box.observe(lambda _c: update_view(), names='value')
    update_view()
    part.submit_ff_dd.value = 'gfn2'
    part.submit_auto_btn.value = False
    part.submit_relax_btn.value = True
    part.submit_hand_dd.options = [('pull with a force', 'pull'),
                                   ('move the atom', 'move'),
                                   ('live dynamics', 'live')]
    part.submit_hand_dd.value = 'live'
    return part, state, box


_SERIAL = [0]


def _command(part, verb, payload=''):
    _SERIAL[0] += 1
    part.submit_cmd_sync.value = f'{verb}:{_SERIAL[0]}:{payload}'


def _quiet(state, seconds=30.0):
    end = time.time() + seconds
    while time.time() < end:
        if not state.get('gfn_follow_busy'):
            return True
        time.sleep(0.02)
    return False


def _answered(state, at_least=1, seconds=10.0):
    end = time.time() + seconds
    while time.time() < end and int(state.get('gfn_follow_steps') or 0) < at_least:
        time.sleep(0.005)
    return _quiet(state)


def _let_go(part, wish):
    part.submit_manip_sync.value = _xyz(wish, 'DELFIN drag-end held=0 grabbed=0')
    _command(part, 'gfnfree', '')


def _pull_far(part, state, box, answers=3):
    """Grab atom 0 and ask for it 1.5 A out, past where the spring can take
    it; *answers* answers come back (the page asks again as the hand moves)."""
    _command(part, 'gfngrab', '0')
    start = _at(box.value)
    wish = start.copy()
    for k in range(answers):
        wish[0] = start[0] + (0.0, 0.0, 1.5 * (k + 1) / answers)
        part.submit_manip_sync.value = _xyz(wish, 'DELFIN drag-follow held=0 grabbed=0')
        assert _answered(state, k + 1), state.get('gfn_last_status')
    return start, wish


def test_the_box_keeps_the_last_answer_not_the_cursor(field):
    part, state, box = _editor()
    start, wish = _pull_far(part, state, box)
    _let_go(part, wish)
    assert _quiet(state)
    here = _at(box.value)
    frames = state.get('gfn_follow_frames') or []
    last = np.asarray(frames[-1], dtype=float).reshape(-1, 3)
    assert np.abs(last - here).max() < 1e-4, 'the box is not the last answer'
    assert np.linalg.norm(here[0] - wish[0]) > 0.3, 'the box holds the cursor'
    # The bond the hand pulls on is as the engine left it, not torn open.
    bond = np.linalg.norm(here[0] - here[1])
    assert bond < 1.2 * np.linalg.norm(start[0] - start[1]), bond


def test_the_next_grab_starts_from_the_last_answer(field):
    part, state, box = _editor()
    start, wish = _pull_far(part, state, box)
    frames = state.get('gfn_follow_frames') or []
    last = np.asarray(frames[-1], dtype=float).reshape(-1, 3)
    _let_go(part, wish)
    assert _quiet(state)
    _command(part, 'gfngrab', '0')
    assert np.abs(_at(box.value) - last).max() < 1e-4


def test_a_drag_that_answered_nothing_leaves_the_page_geometry(field):
    """Nothing came back, so the page's model is all there is."""
    part, state, box = _editor()
    _command(part, 'gfngrab', '0')
    wish = _at(box.value)
    wish[0] += (0.0, 0.0, 0.2)
    _let_go(part, wish)
    assert _quiet(state)
    assert np.abs(_at(box.value) - wish).max() < 1e-4


def test_nothing_is_computed_once_the_hand_has_gone(field):
    """What follows a release is bounded: at most the gradient that was
    already running when the hand let go, then nothing (Auto off)."""
    field.pause = 0.05
    part, state, box = _editor()
    _command(part, 'gfngrab', '0')
    wish = _at(box.value)
    wish[0] += (0.0, 0.8, 0.9)
    calls = field.calls
    part.submit_manip_sync.value = _xyz(wish, 'DELFIN drag-follow held=0 grabbed=0')
    end = time.time() + 5
    while time.time() < end and field.calls == calls:
        time.sleep(0.005)
    _let_go(part, wish)
    at = time.monotonic()
    assert _quiet(state)
    time.sleep(0.5)
    later = [t for t in field.log if t > at]
    assert len(later) <= 1, f'{len(later)} gradients after the release'


@pytest.mark.parametrize('wall', ['keep bonds', 'budget'])
def test_a_lit_wall_does_not_hand_the_box_to_the_cursor(field, wall):
    """Keep bonds or the thermal budget switched on: the release still keeps
    the last answer.  The live hand is no pull, so neither the walled branch
    nor the pull's lit branch caught it, and the page's cursor model -- never
    priced -- was written into the box under a lit wall."""
    part, state, box = _editor()
    if wall == 'keep bonds':
        part.submit_topology_btn.value = True
    else:
        part.submit_thermal_btn.value = True
    start, wish = _pull_far(part, state, box)
    _let_go(part, wish)
    assert _quiet(state)
    here = _at(box.value)
    assert np.linalg.norm(here[0] - wish[0]) > 0.3, 'the box holds the cursor'
    frames = state.get('gfn_follow_frames') or []
    last = np.asarray(frames[-1], dtype=float).reshape(-1, 3)
    assert np.abs(last - here).max() < 1e-4, 'the box is not the last answer'
