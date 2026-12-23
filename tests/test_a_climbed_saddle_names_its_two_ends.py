"""A saddle reached from one structure says which two structures it joins.

A climb after a drag and the saddle press from what is on screen end on a
point with one mode going the wrong way, and nothing on the screen said what
that mode connects.  Measured on the climb bench (154 drags and presses on
the Baker-Chan set under GFN2), the climb's own "transition state found"
disagreed with an independent IRC-style judge 13 times, seven of them false
successes.

So both sides of the imaginary mode are stepped down and minimised -- the
steps :func:`saddle_joins.connects` already takes, factored out as
:func:`saddle_joins.ends_of` -- and the status names the two minima by
formula and by the bonds that differ, says which one is the structure the
drag began from, whether the dragged contact changes, and refuses to call a
saddle between one minimum and itself a transition state.

Nothing here runs xtb or ORCA: the stepping-down is a fake handed in.
"""

import time

import numpy as np
import pytest

from delfin.dashboard import editor_saddle_press as press
from delfin.dashboard import saddle_joins as joins

_HCN = '3\nHCN\nH 0 0 -1.06\nC 0 0 0\nN 0 0 1.15\n'
_HNC = '3\nHNC\nH 0 0 2.17\nC 0 0 0\nN 0 0 1.17\n'
_APART = '3\nCN and H\nH 0 0 -5.0\nC 0 0 0\nN 0 0 1.15\n'
_TS = '3\nsaddle\nH 1.0 0 0.5\nC 0 0 0\nN 0 0 1.16\n'
_ONE = {'count': 1, 'modes': [-1400.0]}


def _chain(dihedral):
    """Four carbons, no hydrogens: one bond graph, two shapes."""
    phi = np.radians(dihedral)
    rows = [(1.54 * np.cos(np.radians(70.5)) - 1.54, 1.54 * np.sin(np.radians(70.5)), 0.0),
            (0.0, 0.0, 0.0), (1.54, 0.0, 0.0),
            (1.54 + 1.54 * np.cos(np.radians(70.5)),
             1.54 * np.sin(np.radians(70.5)) * np.cos(phi),
             1.54 * np.sin(np.radians(70.5)) * np.sin(phi))]
    return '4\nchain\n' + ''.join(f'C {x:.5f} {y:.5f} {z:.5f}\n'
                                   for x, y, z in rows)


def _centre(mirror):
    """CHFClBr and its mirror image: one bond graph, opposite handedness."""
    s = -1.0 if mirror else 1.0
    return ('5\nCHFClBr\nC 0 0 0\n'
            f'H {s * 0.63:.3f} 0.63 0.63\nF {s * -0.80:.3f} -0.80 0.80\n'
            f'Cl {s * -1.02:.3f} 1.02 -1.02\nBr {s * 1.11:.3f} -1.11 -1.11\n')


def _got(*ends, ok=True):
    return {'ok': ok, 'ends': list(ends), 'graphs': [], 'seconds': 0.1}


# -- the reading -------------------------------------------------------------

def test_a_reaction_is_named_from_the_structure_the_drag_began_at():
    read = press.ends_reading(_got(_HNC, _HCN), start=_HCN, held=(0, 2))
    assert read['kind'] == 'reaction'
    assert read['start_side'] == 1, 'the second end is the start'
    assert read['held_changes'] is True and read['elsewhere'] is False
    lines = press.ends_lines(read, _HCN, (0, 2))
    assert lines[0] == ('Stepping down both sides of its imaginary mode joins '
                        'the structure you started from, CHN, and CHN: from '
                        'the first to the second it breaks H1-C2 and makes '
                        'H1-N3.'), lines
    assert lines[1] == 'The contact you dragged, H1-N3, forms on the way.'


def test_a_contact_that_changes_on_neither_side_is_another_reaction():
    read = press.ends_reading(_got(_HCN, _HNC), start=_HCN, held=(1, 2))
    assert read['held_changes'] is False and read['elsewhere'] is True
    lines = press.ends_lines(read, _HCN, (1, 2))
    assert ('The contact you dragged, C2-N3, is bonded on both sides: this is '
            'not the reaction you pointed at.') in lines


def test_no_side_being_the_start_is_another_reaction():
    read = press.ends_reading(_got(_HCN, _HNC), start=_APART, held=(0, 2))
    assert read['start_side'] is None and read['elsewhere'] is True
    lines = press.ends_lines(read, _APART, (0, 2))
    assert lines[0].startswith('Stepping down both sides of its imaginary mode '
                               'joins CHN and CHN')
    assert ('Neither side is the structure you started from (CN + H), so it is '
            'the saddle of another reaction.') in lines


def test_one_minimum_twice_is_no_transition_state_and_is_not_called_found():
    read = press.ends_reading(_got(_HCN, _HCN), start=_HCN)
    assert read['kind'] == 'same' and read['elsewhere'] is True
    found = {'ok': True, 'status': 'The climb reached the reaction you '
                                   'pointed at in 5 steps.'}
    head, lines = press.ends_said(found['status'], found, read, _HCN)
    assert 'reached the reaction' not in head
    assert 'no transition state' in head
    assert lines == ['Both sides of its imaginary mode relax to the same '
                     'minimum, CHN: it is no transition state of a reaction.']


def test_a_press_with_no_drag_is_only_overruled_for_one_minimum_twice():
    found = {'ok': True, 'status': 'ORCA converged.'}
    read = press.ends_reading(_got(_HCN, _HNC))
    assert read['elsewhere'] is False and read['start_side'] is None
    head, lines = press.ends_said('ORCA converged.', found, read)
    assert head == 'ORCA converged.'
    assert lines == ['Stepping down both sides of its imaginary mode joins CHN '
                     'and CHN: from the first to the second it breaks H1-C2 '
                     'and makes H1-N3.']


def test_a_failure_that_the_ends_contradict_keeps_its_own_headline():
    read = press.ends_reading(_got(_HCN, _HCN), start=_HCN)
    said = 'The climb reached a saddle, but it is a different reaction.'
    head, _lines = press.ends_said(said, {'ok': False}, read, _HCN)
    assert head == said


def test_conformers_are_a_conformational_saddle():
    anti, gauche = _chain(180.0), _chain(60.0)
    read = press.ends_reading(_got(gauche, anti), start=anti)
    assert read['kind'] == 'conformers' and read['start_side'] == 1
    assert read['held_changes'] is None and not read['elsewhere']
    line = press.ends_lines(read, anti)[0]
    assert line.startswith('It is a conformational saddle: both sides relax '
                           'to C4 with the same bonds and the same '
                           'stereochemistry')
    assert line.endswith('one of them the structure you started from.')
    # The same pair from a start that is neither conformer.
    read = press.ends_reading(_got(gauche, anti), start=_chain(120.0))
    assert read['start_side'] is None and read['elsewhere'] is True


def test_mirror_images_share_bonds_but_not_stereochemistry():
    read = press.ends_reading(_got(_centre(False), _centre(True)))
    assert read['kind'] == 'stereo'
    assert 'opposite stereochemistry' in press.ends_lines(read)[0]


def test_ends_that_did_not_minimise_are_said_to_be_unchecked():
    read = press.ends_reading(_got(_HCN, ok=False), start=_HCN, held=(0, 2))
    assert read['kind'] == 'unknown' and read['elsewhere'] is False
    head, lines = press.ends_said('Found.', {'ok': True}, read, _HCN, (0, 2))
    assert head == 'Found.'
    assert lines[0].startswith('Which two minima it joins could not be checked')


def test_only_a_first_order_saddle_is_stepped_down():
    asked = []

    def fake(xyz, method, **kw):
        asked.append((xyz, method, kw))
        return _got(_HCN, _HNC)

    stages = []
    for found in ({'xyz': _TS, 'imaginary': {'count': 2, 'modes': [-9, -8]}},
                  {'xyz': _TS, 'imaginary': {'count': 0, 'modes': []}},
                  {'xyz': '', 'imaginary': _ONE}):
        assert press.named_ends(found, 'gfn2', ends_of=fake) is None
    assert not asked
    read = press.named_ends({'xyz': _TS, 'imaginary': _ONE}, 'gfn1',
                            start=_HCN, held=[2, 0], charge=1, uhf=0,
                            solvent='water', on_stage=stages.append,
                            ends_of=fake,
                            relax=lambda xyz, *a, **k: {'ok': True, 'xyz': xyz})
    assert asked == [(_TS, 'gfn1', {'charge': 1, 'uhf': 0,
                                    'solvent': 'water'})]
    assert read['kind'] == 'reaction' and read['held_changes'] is True
    assert stages and stages[0].startswith('Stepping down both sides')


# -- the stepping-down is the one connects takes ------------------------------

def test_connects_and_ends_of_step_down_the_same_way():
    shapes = {'cm': np.array([-1400.0, 500.0]),
              'ways': np.eye(9)[:, :2], 'symbols': ['H', 'C', 'N'],
              'angstrom': np.array([[1.0, 0, 0.5], [0, 0, 0], [0, 0, 1.16]])}
    relaxed = []

    def relax(xyz, method, **kw):
        relaxed.append(xyz)
        return {'ok': True, 'xyz': _HCN if len(relaxed) % 2 else _HNC}

    got = joins.ends_of(_TS, 'gfn2', modes_of=lambda *a, **k: shapes,
                        relax=relax)
    assert got['ok'] and got['ends'] == [_HCN, _HNC]
    assert got['graphs'] == [{(0, 1), (1, 2)}, {(0, 2), (1, 2)}]
    first = list(relaxed)
    said = joins.connects(_TS, _HNC, _HCN, 'gfn2',
                          modes_of=lambda *a, **k: shapes, relax=relax)
    assert said['joins'] == 'both' and said['ends'] == [_HCN, _HNC]
    assert relaxed[2:] == first, 'connects steps down exactly as ends_of does'
    assert not joins.ends_of(_TS, modes_of=lambda *a, **k: None)['ok']


# -- in the editor -----------------------------------------------------------

def _wait(state, key, seconds=20.0):
    began = time.time()
    time.sleep(0.05)
    while state.get(key) and time.time() - began < seconds:
        time.sleep(0.02)
    time.sleep(0.05)


def test_the_saddle_press_from_here_names_what_it_joins(tmp_path, monkeypatch):
    pytest.importorskip('ipywidgets')
    from test_the_viewer_remembers_what_you_did import _COMPLEX, _an_editor
    from test_the_editor_offers_the_band_after_a_push import _LANDED, _SADDLE
    from delfin.dashboard import saddle

    part, state, box = _an_editor(tmp_path)
    part.submit_ff_dd.value = 'gfn2'
    monkeypatch.setattr(saddle, 'optimise_to_saddle', lambda *a, **k: {
        'ok': True, 'xyz': _SADDLE, 'imaginary': {'count': 1, 'modes': [-400.0]},
        'status': 'ORCA reached a first-order saddle.'})
    monkeypatch.setattr(joins, 'ends_of',
                        lambda *a, **k: _got(_COMPLEX, _LANDED))
    assert str(part.submit_saddle_from.value or 'here') == 'here'
    part.submit_saddle_btn.click()
    _wait(state, 'saddle_run')
    said = list(state.get('mol_status_lines') or ())
    assert said[0] == 'ORCA reached a first-order saddle.'
    text = ' '.join(said)
    assert ('joins C4H6 + C2H4 and C6H10: from the first to the second it '
            'makes C1-C11, C4-C12.') in text, said

    monkeypatch.setattr(joins, 'ends_of',
                        lambda *a, **k: _got(_LANDED, _LANDED))
    part.submit_saddle_btn.click()
    _wait(state, 'saddle_run')
    said = list(state.get('mol_status_lines') or ())
    assert 'no transition state' in said[0], said
    assert any('same minimum, C6H10' in line for line in said)


def test_the_climb_names_its_ends_against_the_drag_and_its_contact():
    """Read off the source, as the climb's other wiring is: driving the
    release needs a real xtb."""
    from pathlib import Path

    from delfin.dashboard import structure_editor

    source = Path(structure_editor.__file__).read_text(encoding='utf-8')
    climbing = source.split('def _climb_now():', 1)[1].split(
        '\n    def on_submit_', 1)[0]
    asked = climbing.split('_press.named_ends(', 1)[1].split(')', 1)[0]
    assert 'start=aimed_from' in asked and 'held=held' in asked
    assert 'on_stage=_route' in asked
    # Before the box is written and off the page's thread: in _work.
    work = climbing.split('def _work():', 1)[1].split('def _done():', 1)[0]
    assert '_press.named_ends(' in work
    done = climbing.split('def _done():', 1)[1]
    assert ('said, named = _press.ends_said(said, got, ends, aimed_from,'
            in done)
    assert done.index('said, named = _press.ends_said(') < done.index(
        "state['gfn_last_status'] = said\n                _set_mol_status(*lines)")
    here = source.split('def _saddle_from_here():', 1)[1].split(
        '\n    def _', 1)[0]
    assert '_press.named_ends(found, method' in here.split('def _done', 1)[0]
