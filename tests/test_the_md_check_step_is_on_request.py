"""Interactive MD, stage 2b: the Check step runs on request only.

It stops the MD, quenches the two frames the user names without the hand on a
second engine (the MD's engine and its replay untouched), compares their bond
graphs and, when they differ, hands the two quenched structures -- exactly
the record's text -- with the MD's method settings to the band, the joins
check and the free-energy line at the run's temperature.  "checked" only for
a first-order saddle that joins both ends; otherwise "not confirmed" with the
tools' reason; "no change" for equal graphs.  The labels hand and hot are read
off the MD log.  Not under GFN-FF.  In the editor it is shown only when it can
run, stops a running MD first, writes nothing into the box, and Undo stops it.
"""
from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import imd_check, imd_hand

SYMBOLS = ['C', 'O', 'H', 'H']
NUMBERS = [6, 8, 1, 1]
FORMALDEHYDE = np.array([[0.0, 0.0, 0.0], [2.28, 0.0, 0.0],
                         [-1.1, 1.75, 0.0], [-1.1, -1.75, 0.0]])
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def _make_engine(calls, rest=None):
    """Springs on the start's distances; *rest* overrides some pair lengths,
    so a quench can land on a structure with other bonds."""
    def make(numbers, bohr, method, charge, uhf, solvent, cores, accuracy=None):
        calls.append((method, charge, uhf, solvent, cores, accuracy))
        x0 = np.array(FORMALDEHYDE)
        lengths = {p: float(np.linalg.norm(x0[p[0]] - x0[p[1]])) for p in PAIRS}
        lengths.update(rest or {})

        def engine(x):
            energy, grad = 0.0, np.zeros_like(x)
            for (i, j), r0 in lengths.items():
                d = x[i] - x[j]
                r = float(np.linalg.norm(d))
                energy += 0.1 * (r - r0) ** 2
                grad[i] += 0.2 * (r - r0) * d / r
                grad[j] -= 0.2 * (r - r0) * d / r
            return energy, grad
        return engine
    return make


def _session(steps=60):
    run = imd_hand.HandSession([12.0, 16.0, 1.0, 1.0], FORMALDEHYDE,
                               _make_engine([])(None, FORMALDEHYDE, 'gfn2', 0,
                                                0, None, 1), kelvin=300.0,
                               seed=5)
    run.ask('grab', ([2], 0.4, 1.0), at=5)
    run.ask('move', FORMALDEHYDE[[2]] + np.array([[0.0, 1.0, 0.0]]), at=8)
    run.run(steps)
    return run


def _band(seen, route='band', order=1, joins='both'):
    def band(grabbed, released, method, **ask):
        seen.append({'grabbed': grabbed, 'released': released,
                     'method': method, **ask})
        return {'route': route, 'landed': {'ok': True, 'differs': 'bonds'},
                'found': {'ok': True, 'xyz': released,
                          'imaginary': {'count': order, 'modes': [-700.0] * order}},
                'joins': {'joins': joins}}
    return band


def _barrier(seen):
    def barrier(found, marks, method, **ask):
        seen.append({'marks': marks, 'method': method, **ask})
        return found, [f'G barrier 21.3 kcal/mol at {ask["kelvin"]:g} K']
    return barrier


def test_equal_graphs_read_no_change_and_hand_nothing_on():
    run = _session()
    band_seen = []
    got = imd_check.check_session(run, SYMBOLS, NUMBERS, 0, 60, method='gfn2',
                                  make_engine=_make_engine([]),
                                  band=_band(band_seen))
    assert got['result'] == 'no change' and not band_seen
    assert got['barrier'] == []
    assert imd_check.headline(got)[0].startswith('no change')


def test_a_changed_graph_goes_to_the_band_with_the_md_settings_and_its_t():
    run = _session()
    calls, band_seen, barrier_seen = [], [], []
    # The after frame's quench lands with the C-O bond broken.
    def quench(engine, bohr):
        out = {'bohr': np.array(bohr), 'energy': 0.0, 'converged': True,
               'steps': 1}
        if quench.n == 1:
            out['bohr'] = np.array(bohr)
            out['bohr'][1] += (4.0, 0.0, 0.0)
        quench.n += 1
        return out
    quench.n = 0
    orig = imd_check.quench
    imd_check.quench = quench
    try:
        got = imd_check.check_session(
            run, SYMBOLS, NUMBERS, 0, 60, method='gfn2', charge=1, uhf=1,
            solvent='water', make_engine=_make_engine(calls),
            band=_band(band_seen), barrier=_barrier(barrier_seen))
    finally:
        imd_check.quench = orig
    assert got['result'] == 'checked'
    assert got['broken'] == [(0, 1)] and got['formed'] == []
    # A second engine instance per frame, on one thread, at the MD's settings.
    assert calls == [('gfn2', 1, 1, 'water', 1, imd_check.ACCURACY)] * 2
    handed = band_seen[0]
    assert handed['grabbed'] == got['quenched_before']          # bit for bit
    assert handed['released'] == got['quenched_after']
    assert (handed['method'], handed['charge'], handed['uhf'],
            handed['solvent']) == ('gfn2', 1, 1, 'water')
    assert barrier_seen[0]['kelvin'] == run.kelvin == 300.0
    assert list(barrier_seen[0]['marks']) == [got['quenched_before'],
                                              got['quenched_after']]
    assert got['barrier'] == ['G barrier 21.3 kcal/mol at 300 K']
    assert imd_check.headline(got)[0].startswith('checked: G barrier 21.3')
    # Labels and the ledger snapshot are the log's at the after frame.
    at = run.records[59]
    assert got['hand'] == at['hand'] and got['hot'] == at['hot']
    assert got['ledger'] == {'W': at['W'], 'W_mol': at['W_mol'],
                             'T_kin': at['T_kin']}
    assert got['time_fs'] == 60 * run.dt_fs


@pytest.mark.parametrize('route, order, joins', [
    ('climb', 1, 'both'), ('band', 2, 'both')])
def test_anything_short_of_a_joined_first_order_saddle_is_not_confirmed(
        route, order, joins, monkeypatch):
    run = _session()
    flips = iter([False, True])

    def quench(engine, bohr):
        out = np.array(bohr)
        if next(flips):
            out[1] += (4.0, 0.0, 0.0)
        return {'bohr': out, 'energy': 0.0, 'converged': True, 'steps': 1}
    monkeypatch.setattr(imd_check, 'quench', quench)
    barrier_seen = []
    got = imd_check.check_session(run, SYMBOLS, NUMBERS, 0, 60, method='gfn2',
                                  make_engine=_make_engine([]),
                                  band=_band([], route, order, joins),
                                  barrier=_barrier(barrier_seen))
    assert got['result'] == 'not confirmed' and got['barrier'] == []
    assert not barrier_seen and got['reason']
    assert imd_check.headline(got)[0].startswith('not confirmed: ')


def test_the_quench_leaves_the_md_and_its_replay_untouched():
    run = _session()
    x, v, ledger = run.x.copy(), run.v.copy(), dict(run.ledger)
    imd_check.check_session(run, SYMBOLS, NUMBERS, 0, 60, method='gfn2',
                            make_engine=_make_engine([]), band=_band([]))
    assert np.array_equal(run.x, x) and np.array_equal(run.v, v)
    assert run.ledger == ledger
    again = imd_hand.replay_log(run.log(), run.engine)
    assert np.array_equal(again.x, run.x)


def test_a_real_quench_finds_the_nearest_minimum():
    engine = _make_engine([])(None, FORMALDEHYDE, 'gfn2', 0, 0, None, 1)
    shaken = FORMALDEHYDE + np.random.default_rng(3).normal(scale=0.1,
                                                          size=(4, 3))
    got = imd_check.quench(engine, shaken)
    assert got['converged']
    d = lambda x: np.linalg.norm(x[0] - x[1])           # noqa: E731
    assert d(got['bohr']) == pytest.approx(d(FORMALDEHYDE), abs=5e-3)


def test_gfn_ff_has_no_check_step():
    assert not imd_check.offered('gfnff') and imd_check.offered('gfn2')
    got = imd_check.check_frames(SYMBOLS, NUMBERS, FORMALDEHYDE, FORMALDEHYDE,
                                 method='gfnff', make_engine=_make_engine([]))
    assert got['result'] == 'not offered' and got['barrier'] == []
