"""The MD hand on a structure of several molecules: its frame is the held
molecule's (stage 2c).  The frame and its weights are the atoms of the
connected piece holding the held atoms, taken at the grab; other molecules
feel only the engine and the bath.  On one molecule nothing changes."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from delfin.dashboard import climb, editor_md, imd, imd_hand

sys.path.insert(0, str(Path(__file__).parent))
from test_the_viewer_remembers_what_you_did import _COMPLEX  # noqa: E402

PARSED = climb._elements(_COMPLEX)
ETHENE = list(range(10, 16))


def _apart(by):
    """The complex with ethene *by* A further off butadiene's plane."""
    angstrom = PARSED['angstrom'].copy()
    angstrom[10:, 2] += by
    return angstrom


def _springs(bohr):
    """Springs on the start's bonds and nothing between molecules."""
    x0 = np.array(bohr, dtype=float)
    pairs = [(i, j) for i in range(len(x0)) for j in range(i + 1, len(x0))
             if np.linalg.norm(x0[i] - x0[j]) < 3.4]
    rest = [float(np.linalg.norm(x0[i] - x0[j])) for i, j in pairs]

    def engine(x):
        energy, grad = 0.0, np.zeros_like(x)
        for (i, j), r0 in zip(pairs, rest):
            d = x[i] - x[j]
            r = float(np.linalg.norm(d))
            energy += 0.15 * (r - r0) ** 2
            grad[i] += 0.3 * (r - r0) * d / r
            grad[j] -= 0.3 * (r - r0) * d / r
        return energy, grad
    return engine


def _drive(bohr, payload, steps=400, seed=4):
    run = imd_hand.HandSession(PARSED['masses'], bohr, _springs(bohr),
                               kelvin=298.15, friction=1.0, seed=seed)
    run.ask('grab', payload, at=20)
    held = payload[0]
    for n in range(10):
        run.ask('move', bohr[held] + np.array([0.0, 0.0, -0.1 * (n + 1)]),
                at=30 + 20 * n)
    run.ask('let_go', None, at=300)
    run.run(steps)
    return run


def test_the_frame_weighs_nothing_outside_the_held_piece():
    x = _apart(6.0) / imd.BOHR
    masses = np.asarray(PARSED['masses'])
    # Ethene's one other carbon is too few: its five other atoms carry it.
    w, which = imd_hand.choose_frame(masses, x, [10], ETHENE)
    assert which == 'atoms not held'
    assert np.all(w[:11] == 0.0)
    assert np.array_equal(w[11:], masses[11:])
    # Butadiene held: its three other carbons, and nothing of ethene.
    w, which = imd_hand.choose_frame(masses, x, [0], list(range(10)))
    assert which == 'heavy atoms not held'
    assert np.array_equal(w[1:4], masses[1:4])
    assert np.all(w[0] == 0.0) and np.all(w[4:] == 0.0)


def test_a_whole_piece_is_the_frame_of_v3_to_the_bit():
    x = _apart(0.0) / imd.BOHR
    every = list(range(len(x)))
    for held in ([10], [3], [0, 5]):
        a = imd_hand.choose_frame(PARSED['masses'], x, held)
        b = imd_hand.choose_frame(PARSED['masses'], x, held, every)
        assert a[1] == b[1] and np.array_equal(a[0], b[0])
    bohr = _apart(0.0) / imd.BOHR
    plain = _drive(bohr, ([10], 0.4, imd_hand.MA, None))     # every atom
    whole = _drive(bohr, ([10], 0.4, imd_hand.MA, every))
    for one, two in zip(plain.records, whole.records):
        assert np.array_equal(one['x'], two['x'])
        assert np.array_equal(one['v'], two['v'])
    assert plain.ledger == whole.ledger


def test_other_molecules_feel_no_hand_and_the_books_close_on_the_piece():
    bohr = _apart(10.0) / imd.BOHR
    run = _drive(bohr, ([10], 0.4, imd_hand.MA, ETHENE))
    held = [one for one in run.records if one['f_hand1'] is not None]
    assert len(held) > 100
    for one in held:
        f = one['f_hand1']
        assert np.all(f[:10] == 0.0)              # butadiene: engine + bath
        assert np.abs(f.sum(0)).max() < 1e-12     # no net force ...
        arm = one['x'] - one['x'][ETHENE].mean(0)
        assert np.abs(np.cross(arm, f).sum(0)).max() < 1e-12   # ... or torque
    assert run.ledger['W'] > 0.0
    grab = [e for one in run.records for e in one['events']
            if e['kind'] == 'grab'][0]
    assert grab['piece'] == ETHENE


def test_a_run_on_two_molecules_replays_from_its_log_to_the_bit():
    import json
    bohr = _apart(10.0) / imd.BOHR
    run = _drive(bohr, ([10], 0.4, imd_hand.MA, ETHENE))
    log = json.loads(run.log_json())
    again = imd_hand.replay_log(log, _springs(np.array(log['header']['x0'])))
    assert len(again.records) == len(run.records)
    assert all(np.array_equal(a['x'], b['x'])
               for a, b in zip(again.records, run.records))


def test_a_held_piece_too_small_for_a_frame_is_refused():
    angstrom = np.vstack([PARSED['angstrom'][:10],
                          [[0.0, 0.0, 9.0], [0.0, 0.0, 9.74]]])
    names = list(PARSED['symbols'][:10]) + ['H', 'H']
    piece = imd_hand.held_piece(names, angstrom, [10])
    assert piece == [10, 11]
    masses = list(PARSED['masses'][:10]) + [1.008, 1.008]
    assert imd_hand.choose_frame(masses, angstrom / imd.BOHR, [10],
                                 piece)[0] is None


def test_the_held_piece_is_the_union_of_the_pieces_held():
    names, where = PARSED['symbols'], _apart(6.0)
    assert imd_hand.held_piece(names, where, [10]) == ETHENE
    assert imd_hand.held_piece(names, where, [12, 15]) == ETHENE
    assert imd_hand.held_piece(names, where, [3]) == list(range(10))
    assert imd_hand.held_piece(names, where, [3, 10]) is None   # every atom
    assert imd_hand.held_piece(names, _apart(0.0) * 0.4, [3]) is None


# Methane and ammonia 5 A apart: a pair of molecules of its own.
_PAIR = """9
methane and ammonia
C  0.000  0.000  0.000
H  0.629  0.629  0.629
H -0.629 -0.629  0.629
H -0.629  0.629 -0.629
H  0.629 -0.629 -0.629
N  5.000  0.000  0.000
H  5.380  0.940  0.000
H  5.380 -0.470  0.814
H  5.380 -0.470 -0.814
"""
METHANE = list(range(5))


def _pair_run(payload, atoms=9, steps=300, grab_at=20):
    parsed = climb._elements(_PAIR)
    bohr = parsed['angstrom'][:atoms] / imd.BOHR
    run = imd_hand.HandSession(parsed['masses'][:atoms], bohr, _springs(bohr),
                               kelvin=298.15, friction=1.0, seed=7)
    run.ask('grab', payload, at=grab_at)
    for n in range(8):
        run.ask('move', bohr[[1]] + np.array([0.0, 0.0, 0.12 * (n + 1)]),
                at=30 + 15 * n)
    run.ask('let_go', None, at=200)
    run.run(steps)
    return run


def test_a_library_grab_without_a_piece_fits_only_the_held_molecule():
    """A grab that names no piece takes the held atoms' own molecule, by
    the editor's bond rule: the same run as the piece given, and not the
    run of a frame over both molecules."""
    run = _pair_run(([1], 0.4, imd_hand.MA), steps=21)
    w = run.hand['w']
    assert np.all(w[5:] == 0.0) and np.all(w[[0, 2, 3, 4]] > 0.0)
    assert imd_hand.symbols_of(run.amu) == climb._elements(_PAIR)['symbols']
    derived = _pair_run(([1], 0.4, imd_hand.MA))
    given = _pair_run(([1], 0.4, imd_hand.MA, METHANE))
    whole = _pair_run(([1], 0.4, imd_hand.MA, None))
    grab = [e for one in derived.records for e in one['events']
            if e['kind'] == 'grab'][0]
    assert grab['piece'] == METHANE
    assert np.array_equal(derived.x, given.x)
    assert np.array_equal(derived.v, given.v)
    assert derived.ledger == given.ledger
    assert not np.array_equal(derived.x, whole.x)


def test_on_one_molecule_a_grab_without_a_piece_is_bitwise_unchanged():
    """One molecule: the derived piece is every atom, so the frame, the
    events and the run are those of the whole-structure frame to the bit."""
    import json
    derived = _pair_run(([1], 0.4, imd_hand.MA), atoms=5)
    whole = _pair_run(([1], 0.4, imd_hand.MA, None), atoms=5)
    assert np.array_equal(derived.x, whole.x)
    assert np.array_equal(derived.v, whole.v)
    assert derived.ledger == whole.ledger
    assert (json.dumps(derived.records, default=repr)
            == json.dumps(whole.records, default=repr))
    first = _pair_run(([1], 0.4, imd_hand.MA), atoms=5, steps=21)
    w, _which = imd_hand.choose_frame(first.amu, first.hand['ref']
                                      + first.hand['origin'], [1])
    assert np.array_equal(first.hand['w'], w)


def test_the_elements_given_decide_the_piece_and_not_the_masses(monkeypatch):
    """Masses read as elements only when no symbols are given: a tritium
    (3.016) reads as He, so the editor passes the elements it has."""
    import json
    parsed = climb._elements(_PAIR)
    masses = list(parsed['masses'])
    masses[1] = 3.016
    assert imd_hand.symbols_of(masses)[1] == 'He'
    bohr = parsed['angstrom'] / imd.BOHR
    read = []
    real = imd_hand.symbols_of
    monkeypatch.setattr(imd_hand, 'symbols_of',
                        lambda amu: read.append(1) or real(amu))
    run = imd_hand.HandSession(masses, bohr, _springs(bohr), kelvin=298.15,
                               friction=1.0, seed=7,
                               symbols=parsed['symbols'])
    run.ask('grab', ([2], 0.4, imd_hand.MA), at=0)
    run.run(3)
    grab = [e for one in run.records for e in one['events']
            if e['kind'] == 'grab'][0]
    assert grab['piece'] == METHANE and not read
    again = imd_hand.replay_log(json.loads(run.log_json()), _springs(bohr),
                                steps=3)
    assert again.symbols == parsed['symbols']
    assert np.array_equal(again.x, run.x)
