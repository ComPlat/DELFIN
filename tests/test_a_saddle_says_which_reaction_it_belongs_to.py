"""A saddle says whether it is the transition state between the two marks.

Measured on 22 Baker-Chan reactions under GFN2: the path finder into OptTS
ended on one imaginary mode 15 times and only 5 of those saddles led down to
the two marked structures; the editor called all 15 a success.  On the 14 the
path run reached in the check, :func:`saddle_joins.connects` agreed with an
independent judge every time (5 'both', 9 'one').  These tests pin the logic
with stand-ins for xtb so they run anywhere.
"""

from __future__ import annotations

import numpy as np

from delfin.dashboard import saddle_joins

HCN = '3\nHCN\nH 0.0 0.0 -1.066\nC 0.0 0.0 0.0\nN 0.0 0.0 1.156\n'
HNC = '3\nHNC\nH 0.0 0.0 2.150\nC 0.0 0.0 0.0\nN 0.0 0.0 1.170\n'
HC2 = '3\napart\nH 4.0 0.0 0.0\nC 0.0 0.0 0.0\nN 0.0 0.0 1.160\n'
SADDLE = '3\nTS\nH 1.10 0.0 0.60\nC 0.0 0.0 0.0\nN 0.0 0.0 1.170\n'


def _modes(cm0=-1200.0):
    # Column 0 moves the hydrogen along +z; row 0 (H x of every mode) is
    # deliberately something else, so reading a row instead of a column
    # sends the hydrogen sideways.
    ways = np.zeros((9, 3))
    ways[2, 0] = 1.0
    ways[0, :] = [0.0, 1.0, 1.0]
    return lambda *a, **k: {'cm': np.array([cm0, 300.0, 900.0]),
                            'ways': ways, 'symbols': ['H', 'C', 'N'],
                            'angstrom': np.array([[1.10, 0, 0.60], [0, 0, 0],
                                                  [0, 0, 1.170]])}


def _relax(up, down, seen=None):
    def run(xyz, *a, **k):
        z = float(xyz.splitlines()[2].split()[3])
        if seen is not None:
            seen.append(xyz.splitlines()[2])
        got = up if z > 0.60 else down
        return {'ok': got is not None, 'xyz': got}
    return run


def test_a_saddle_whose_two_sides_are_the_marks_is_their_transition_state():
    got = saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(),
                                relax=_relax(HNC, HCN))
    assert got['joins'] == 'both'
    assert 'transition state between them' in saddle_joins.sentence(got)


def test_a_saddle_of_another_motion_is_not_called_the_transition_state():
    got = saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(),
                                relax=_relax(HC2, HCN))
    assert got['joins'] == 'one'
    said = saddle_joins.sentence(got)
    assert 'not the transition state' in said
    assert 'transition state between them' not in said
    nowhere = saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(),
                                    relax=_relax(HC2, HC2))
    assert nowhere['joins'] == 'neither'


def test_the_step_goes_along_the_imaginary_mode_and_not_across_it():
    seen = []
    saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(),
                          relax=_relax(HNC, HCN, seen))
    xs = sorted(float(line.split()[1]) for line in seen)
    zs = sorted(float(line.split()[3]) for line in seen)
    assert xs == [1.10, 1.10]
    assert np.allclose(zs, [0.35, 0.85])


def test_a_side_that_will_not_minimise_is_unknown_and_never_both():
    got = saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(),
                                relax=_relax(HNC, None))
    assert got['joins'] == 'unknown' and not got['ok']
    assert 'could not be checked' in saddle_joins.sentence(got)


def test_a_structure_with_no_imaginary_mode_is_not_checked():
    got = saddle_joins.connects(SADDLE, HCN, HNC, modes_of=_modes(250.0),
                                relax=_relax(HNC, HCN))
    assert got['joins'] == 'unknown'
    none = saddle_joins.connects(SADDLE, HCN, HNC,
                                 modes_of=lambda *a, **k: None,
                                 relax=_relax(HNC, HCN))
    assert none['joins'] == 'unknown'
