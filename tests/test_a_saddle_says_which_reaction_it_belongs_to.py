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


def _doc(rows, symbols):
    return f'{len(rows)}\nx\n' + ''.join(
        f'{s} {x:.5f} {y:.5f} {z:.5f}\n' for s, (x, y, z) in zip(symbols, rows))


_CHIRAL = ['C', 'H', 'F', 'Cl', 'Br']
_TETRA = np.array([[0, 0, 0], [0.63, 0.63, 0.63], [-0.78, -0.78, 0.78],
                   [-1.03, 1.03, -1.03], [1.11, -1.11, -1.11]])


def test_the_wrong_mirror_image_is_not_the_marked_product():
    """Same bonds, other hand: an inverted centre is a different product.

    The bond graph of CHFClBr and of its mirror image are the same set, so a
    graph-only check called a saddle leading to the wrong enantiomer (or an
    exo adduct instead of the endo one) 'the transition state between them'.
    """
    apart = _TETRA.copy()
    apart[1] = [3.5, 3.5, 3.5]                       # H not yet bonded
    reactant = _doc(apart, _CHIRAL)
    product = _doc(_TETRA, _CHIRAL)
    mirror = _doc(_TETRA * np.array([-1, 1, 1]), _CHIRAL)
    assert saddle_joins.judged([reactant, product], reactant, product) == 'both'
    assert saddle_joins.judged([reactant, mirror], reactant, product) == 'one'


def test_a_methyl_turned_a_third_of_a_circle_is_the_same_minimum():
    """Indexed over the hydrogens, a methyl turned by 120 degrees moves
    every hydrogen by about 1.7 A; it is the same structure, and the shape
    check for reactions that change no bond goes by the heavy atoms."""
    def ethane(turn):
        rows = [[0, 0, 0.765], [0, 0, -0.765]]
        for k in range(3):
            a = np.radians(120 * k + turn)
            rows.append([1.02 * np.cos(a), 1.02 * np.sin(a), 1.16])
        for k in range(3):
            a = np.radians(120 * k + 60)
            rows.append([1.02 * np.cos(a), 1.02 * np.sin(a), -1.16])
        return _doc(np.array(rows), ['C', 'C'] + ['H'] * 6)
    staggered, turned = ethane(0), ethane(120)
    assert saddle_joins.judged([turned, staggered], staggered,
                               staggered) == 'both'
