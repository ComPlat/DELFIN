"""Interactive MD, stage 2: the hand is a thermal carrier, and its ledger closes.

Between the cursor and the held atom sits a carrier, an overdamped Langevin
particle at the bath's temperature on its own random stream, joined by a
capped drive spring to the cursor and a capped trap spring to the atom in a
Kabsch frame of the atoms not held (imd_hand).  Checked here on toy engines:
the trap force is the exact gradient through the frame with no net force or
torque; the run is the same to the bit in batches of 1, 4 and 37 steps and
replayed from its own log (also through JSON); a Grip of 0 is no hand; the
grab starts at zero force; the two ledger identities hold at every step; the
carrier draws are its own stream; the hand moves at v_a (1 - f/F) under a
load; the springs never pull harder than F and 2F; the cursor is clamped at
1 A; the coast ends when the trap has gone slack, at the latest after 500 fs;
Stop takes everything off and books it; a re-anchor changes no energy; a
frame on a line lets go and says so; what is shown is what is logged.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

from delfin.dashboard import imd, imd_hand as H

X0 = np.array([[0.0, 0.0, 0.0], [2.9, 0.0, 0.0], [4.3, 2.4, 0.0],
               [-0.7, 1.9, 0.2], [-0.6, -1.0, 1.6], [3.5, -1.2, -1.5],
               [6.2, 2.0, 0.3], [3.6, 4.0, 1.0]])
MASSES = [12.0, 16.0, 12.0, 1.0, 1.0, 1.0, 1.0, 1.0]
PAIRS = [(i, j) for i in range(8) for j in range(i + 1, 8)
         if np.linalg.norm(X0[i] - X0[j]) < 5.5]
REST = {p: float(np.linalg.norm(X0[p[0]] - X0[p[1]])) for p in PAIRS}


def springs(x):
    energy, grad = 0.0, np.zeros_like(x)
    for (i, j) in PAIRS:
        d = x[i] - x[j]
        r = float(np.linalg.norm(d))
        energy += 0.1 * (r - REST[(i, j)]) ** 2
        grad[i] += 0.2 * (r - REST[(i, j)]) * d / r
        grad[j] -= 0.2 * (r - REST[(i, j)]) * d / r
    return energy, grad


CURSOR = {s: X0[[2]] + np.array([[0.5 * (s - 10) / 60.0, 0.3, 0.0]])
          for s in range(10, 260, 4)}


def _run(batch=1, steps=420, **more):
    ask = dict(steps=steps, seed=7, held=[2], grab_step=10, share=0.4,
               ma=1.0, cursor=CURSOR, let_go_step=250, batch=batch)
    ask.update(more)
    return H.drive(MASSES, X0, springs, **ask)


def _events(run, kind=None):
    out = [e for one in run.records for e in one['events']]
    return [e for e in out if kind is None or e['kind'] == kind]


def test_the_trap_force_is_the_exact_gradient_through_the_frame():
    rng = np.random.default_rng(4)
    held = [2]
    w, which = H.choose_frame(MASSES, X0, held)
    assert which == 'atoms not held' and w[2] == 0.0
    origin = (w[:, None] * X0).sum(0) / w.sum()
    ref = X0 - origin
    x = X0 + rng.normal(scale=0.15, size=X0.shape)
    b = X0[2] + np.array([0.4, -0.2, 0.3])
    k, cap = H.SPRING, 2.0 * H.force_cap(0.4)

    def energy(x):
        R, c, _kappa = H.fit(x, w, ref)
        y = (x - c) @ R + origin
        return H.huber(float(np.linalg.norm(b - y[2])), k, cap)[0], R, c, y

    e0, R, c, y = energy(x)
    d = b - y[2]
    r = float(np.linalg.norm(d))
    phi = np.zeros_like(x)
    phi[2] = H.huber(r, k, cap)[1] * d / r
    f = H.frame_force((x - c) @ R, w, ref, R, phi)
    numeric = np.zeros_like(x)
    for i in range(len(x)):
        for a in range(3):
            up, down = x.copy(), x.copy()
            up[i, a] += 1e-6
            down[i, a] -= 1e-6
            numeric[i, a] = -(energy(up)[0] - energy(down)[0]) / 2e-6
    assert np.abs(f - numeric).max() < 1e-8
    assert np.abs(f.sum(0)).max() < 1e-14
    assert np.abs(np.cross(x, f).sum(0)).max() < 1e-13


def test_batches_and_replay_are_the_same_run_to_the_bit():
    one, four, odd = _run(1), _run(4), _run(37)
    for other in (four, odd):
        assert np.array_equal(one.x, other.x) and np.array_equal(one.v, other.v)
        assert one.ledger == other.ledger
    again = H.replay_log(one.log(), springs, batch=37)
    assert np.array_equal(one.x, again.x) and np.array_equal(one.v, again.v)
    read = H.replay_log(json.loads(one.log_json()), springs)
    assert np.array_equal(one.x, read.x) and one.ledger == read.ledger
    for a, b in zip(one.records, read.records):
        assert np.array_equal(a['x'], b['x'])
        if a['draws'] is not None:
            assert np.array_equal(a['draws'][0], b['draws'][0])


def test_a_grip_of_nothing_is_no_hand_to_the_bit():
    held = _run(share=0.0)
    free = imd.Session(MASSES, X0, springs, kelvin=300.0, friction=1.0, seed=7)
    free.run(420)
    assert np.array_equal(held.x, free.x) and np.array_equal(held.v, free.v)
    grab = _events(held, 'grab')
    assert grab and grab[0]['carrier'] is False
    assert all(one['b'] is None for one in held.records)
    assert held.ledger['W'] == 0.0 and held.ledger['W_mol'] == 0.0


def test_the_grab_starts_at_zero_force_and_the_hand_carries_no_net_push():
    run = _run()
    grab = _events(run, 'grab')[0]
    assert grab['U_t'] == 0.0 and grab['U_d'] == 0.0
    assert np.abs(np.array(grab['f_hand'])).max() == 0.0
    scale = float(np.abs(run.m * run.v).max())
    where = [run.positions_at(0)] + [one['x'] for one in run.records]
    for n, one in enumerate(run.records):
        assert np.abs((run.m * one['v']).sum(0)).max() < 1e-9 * max(scale, 1)
        for key, x in (('f_hand0', where[n]), ('f_hand1', one['x'])):
            if one[key] is not None:
                f = one[key]
                assert np.abs(f.sum(0)).max() < 1e-12
                assert np.abs(np.cross(x, f).sum(0)).max() < 1e-12


def test_the_ledger_closes_at_every_step():
    run = _run(friction=5.0)
    springs_before = 0.0
    for one in run.records:
        stored = one['U_t'] + one['U_d']
        assert abs(stored - (one['W'] + one['Q_grip'] - one['W_mol'])) < 1e-12
        moved = one['K'] + one['U'] - run.start_energy
        assert abs(moved - (one['W_mol'] + one['Q'] + one['shadow'])) < 1e-12
        springs_before = stored
    assert springs_before == 0.0                  # the trap came off
    assert run.ledger['W'] > 0.0 and abs(run.ledger['shadow']) < 1e-3


def test_the_carrier_draws_from_its_own_stream_not_the_atoms():
    run = _run()
    stream = np.random.Generator(np.random.PCG64([7, 2]))
    drawn = [one['draws'][0] for one in run.records if one['draws']]
    assert drawn and all(d.shape == (H.N_SUB, 3) for d in drawn)
    assert np.array_equal(np.concatenate(drawn),
                          stream.standard_normal((len(drawn) * H.N_SUB, 3)))
    free = imd.Session(MASSES, X0, springs, kelvin=300.0, friction=1.0, seed=7)
    free.run(420)
    assert run.rng.bit_generator.state == free.rng.bit_generator.state


def test_the_hand_moves_at_its_speed_less_the_load_and_never_pulls_past_its_caps():
    F = H.force_cap(0.4)
    va = np.sqrt(imd.KB * 300.0 / (12.0 * imd.AMU))
    for share_of_load, expect in ((0.0, 1.0), (0.5, 0.5)):
        load = share_of_load * F

        def engine(x, load=load):
            return load * float(x[0, 0]), np.array([[load, 0.0, 0.0]])
        speeds = []
        for seed in range(6):
            run = H.HandSession([12.0], np.zeros((1, 3)), engine, kelvin=300.0,
                                friction=1.0, seed=seed, rigid=False)
            run.ask('grab', ([0], 0.4, 1.0), at=0)
            for s in range(0, 1200, 4):
                run.ask('move', np.array([[1e3, 0.0, 0.0]]), at=s)
            run.run(300)
            start = run.x[0, 0]
            run.run(900)
            speeds.append((run.x[0, 0] - start) / (900 * run.dt))
            for one in run.records:
                # Drive at most F, trap at most 2F, at every step.
                b, y, c = one['b'][0], one['x'][0], one['cursor'][0]
                assert H.huber(float(np.linalg.norm(c - b)), H.SPRING, F)[1] <= F
                assert H.huber(float(np.linalg.norm(b - y)), H.SPRING,
                               2 * F)[1] <= 2 * F
        assert abs(np.mean(speeds) / va - expect) < 0.12


def test_the_springs_saturate_at_f_and_2f():
    assert H.huber(10.0, 0.3, 0.02)[1] == 0.02
    e, slope = H.huber(0.01, 0.3, 0.02)
    assert slope == pytest.approx(0.003) and e == pytest.approx(1.5e-5)
    # Continuous at the cap.
    r = 0.02 / 0.3
    assert H.huber(r * (1 + 1e-12), 0.3, 0.02)[0] == pytest.approx(
        H.huber(r, 0.3, 0.02)[0])


def test_a_cursor_too_far_ahead_is_clamped_at_one_angstrom():
    far = {12: X0[[2]] + np.array([[3.0 / imd.BOHR, 0.0, 0.0]])}
    run = _run(cursor=far, let_go_step=None, steps=40)
    record = run.records[12]
    assert record['input']['clamped'] == [True]
    # One angstrom from where the held atom stood in the frame at that
    # boundary (the frame is the lab one at the grab, to within the fit).
    y = run.records[11]['x'][2]
    assert np.linalg.norm(record['cursor'][0] - y) == pytest.approx(
        1.0 / imd.BOHR, abs=0.05)


def test_the_coast_ends_when_the_trap_goes_slack_or_after_500_fs(monkeypatch):
    run = _run()
    let_go = _events(run, 'let_go')[0]
    off = _events(run, 'trap_off')[0]
    assert let_go['step'] == 250 and len(let_go['direction'][0]) == 3
    assert 250 + 99 <= off['step'] <= 250 + 1000 and off['reason'] == 'settled'
    assert run.records[off['step']]['b'] is None

    monkeypatch.setattr(H, 'COAST_SHARE', -1.0)        # never slack enough
    taut = _run(steps=1300)
    off = _events(taut, 'trap_off')[0]
    assert off['step'] == 250 + 1000 and '500 fs' in off['reason']


def test_stop_takes_everything_off_and_books_it():
    run = _run(stop_step=200, let_go_step=None)
    stop = _events(run, 'stop')[0]
    before = run.records[199]
    after = run.records[200]
    assert stop['step'] == 200 and after['b'] is None
    assert after['W'] == pytest.approx(before['W'] - before['U_t']
                                       - before['U_d'], abs=1e-14)


def test_a_re_anchor_changes_no_energy_and_is_logged(monkeypatch):
    monkeypatch.setattr(H, 'KAPPA_MIN', 2.0)            # every boundary
    run = _run(steps=120)
    anchors = [a for one in run.records for a in one['reanchors']]
    assert len(anchors) > 50
    assert all(abs(a['dU']) <= 1e-10 for a in anchors)
    assert run.records[-1]['ref_version'] == len(anchors)
    plain = _run(steps=120)
    monkeypatch.setattr(H, 'KAPPA_MIN', 0.5)
    assert np.abs(run.x - plain.x).max() < 1e-8


def test_a_frame_on_a_line_lets_go_and_says_so(monkeypatch):
    run = H.HandSession(MASSES, X0, springs, kelvin=300.0, seed=1)
    run.ask('grab', ([2], 0.4, 1.0), at=0)
    run.run(5)
    monkeypatch.setattr(H, 'spread_ok', lambda x, w: False)
    run.run(1)
    gone = _events(run, 'auto_release')
    assert gone and 'line' in gone[0]['reason'] and run.hand is None


def test_what_is_shown_is_what_is_logged():
    run = _run()
    for one in (run.records[150], run.records[-1]):
        shown = H.shown_values(one, run.start_energy)
        assert shown['T_set'] == one['kelvin'] and shown['T_kin'] == one['T_kin']
        assert shown['cursor_work'] == one['W'] * imd.KCAL
        assert shown['into_molecule'] == one['W_mol'] * imd.KCAL
        line = H.status_line(shown)
        assert f'T_kin {one["T_kin"]:.0f} K' in line
        assert f'{one["W"] * imd.KCAL:.1f} kcal/mol' in line
        lines = H.ledger_lines(shown)
        assert lines[-1] == 'Work along this drag. Not a barrier.'
        assert len(lines) == 8
        sums = (shown['into_molecule'] + shown['in_springs']
                + shown['lost_in_grip'])
        assert sums == pytest.approx(shown['cursor_work'], abs=1e-9)
        assert shown['into_molecule'] == pytest.approx(
            shown['molecule_change'] + shown['heat_to_bath']
            - shown['integrator'], abs=1e-9)
    window = [one['T_inst'] for one in run.records[-200:]]
    assert run.records[-1]['T_kin'] == float(np.mean(window))


def test_a_new_temperature_reaches_the_carrier_at_no_work():
    run = H.HandSession(MASSES, X0, springs, kelvin=300.0, seed=2)
    run.ask('grab', ([2], 0.4, 1.0), at=0)
    run.run(20)
    w = run.ledger['W']
    run.ask('kelvin', 400.0)
    run.run(5)
    assert run.kelvin == 400.0 and run.ledger['W'] == w
    assert {'kind': 'kelvin'}.items() <= run.protocol[-1].items()


def test_the_editor_hand_runs_at_the_frozen_rung_ma_1():
    """Ma is the hand's one free number; the benchmark froze the rung at 1."""
    assert H.MA == 1.0 and H.MA in H.MA_LADDER
