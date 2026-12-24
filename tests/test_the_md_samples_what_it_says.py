"""Interactive MD, stage 1 (watch): the integrator samples what it says.

Fakes only, no engine: a set of independent harmonic oscillators, where BAOAB
samples the positions exactly at any stable step and reads the kinetic energy
low by (omega dt)^2 / 4 per mode; a double well, the anharmonic case; and a
Morse triangle for the rigid-motion bookkeeping.  Verlet is the friction-0
limit, and a session replays bit-identically from its seed and its log
whatever the batching.
"""
from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import imd

KT = imd.KB * 300.0


def _harmonic(k, centre):
    def engine(x):
        d = x - centre
        return 0.5 * float((k * d * d).sum()), k * d
    return engine


def _oscillators(count=300, omega_dt=1.0, friction=2000.0, seed=1):
    """*count* atoms of 1 amu, each coordinate an oscillator with omega dt
    as given (dt 0.5 fs)."""
    m = imd.AMU
    omega = omega_dt / (imd.DT_FS * imd.FS)
    k = m * omega ** 2
    centre = np.zeros((count, 3))
    return imd.Session([1.0] * count, centre, _harmonic(k, centre),
                       kelvin=300.0, friction=friction, seed=seed,
                       rigid=False), k, omega


def test_baoab_samples_harmonic_positions_exactly_and_reads_kinetic_low():
    run, k, omega = _oscillators()
    run.run(200)                                     # off the start
    q2, p2 = [], []
    for _ in range(1500):
        run.run(1)
        q2.append(float((run.x ** 2).mean()))
        p2.append(float((run.v ** 2).mean()))
    ratio_q = np.mean(q2) * k / KT
    ratio_p = np.mean(p2) * imd.AMU / KT
    # Exact at omega dt = 1, where a first-order scheme is off by tens of %.
    assert abs(ratio_q - 1.0) < 0.02, ratio_q
    # BAOAB's own prediction, not kT: 1 - (omega dt)^2 / 4 = 0.75.
    assert abs(ratio_p - 0.75) < 0.02, ratio_p


def test_the_temperature_readout_counts_the_rigid_motions_out():
    x = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.2, 0.3]])
    run = imd.Session([12.0, 1.0, 16.0], x, _morse_triangle(x),
                      kelvin=300.0, seed=4)
    assert run.dof == 3
    assert run.temperature() == pytest.approx(
        2 * run.kinetic() / (3 * imd.KB))
    loose = imd.Session([1.0] * 4, np.zeros((4, 3)),
                        _harmonic(1.0, np.zeros((4, 3))), kelvin=300.0,
                        rigid=False)
    assert loose.dof == 12


def test_a_double_well_is_sampled_with_its_boltzmann_weights():
    count, b = 200, 1.0
    height = KT                                       # barrier of one kT

    def engine(x):
        s = (x / b) ** 2 - 1.0
        return float((height * s * s).sum()), height * 4 * s * x / b ** 2

    start = np.full((count, 3), b)
    run = imd.Session([1.0] * count, start, engine, kelvin=300.0,
                      friction=50.0, seed=7, rigid=False)
    run.run(400)
    seen = []
    for _ in range(80):
        run.run(50)
        seen.append(run.x.ravel().copy())
    seen = np.concatenate(seen)
    edges = np.linspace(-2.0, 2.0, 41)
    got, _ = np.histogram(seen, bins=edges)
    got = got / got.sum()
    mid = 0.5 * (edges[1:] + edges[:-1])
    fine = np.linspace(-2.0, 2.0, 4001)
    weight = np.exp(-height * ((fine / b) ** 2 - 1.0) ** 2 / KT)
    want = np.array([weight[(fine >= lo) & (fine < hi)].sum()
                     for lo, hi in zip(edges[:-1], edges[1:])])
    want = want / want.sum()
    assert 0.5 * np.abs(got - want).sum() < 0.03
    # Both wells visited, about equally.
    assert abs(float((seen > 0).mean()) - 0.5) < 0.05


def _morse_triangle(x0):
    pairs = [(0, 1), (0, 2), (1, 2)]
    rest = {p: float(np.linalg.norm(x0[p[0]] - x0[p[1]])) for p in pairs}

    def engine(x):
        energy, grad = 0.0, np.zeros_like(x)
        for i, j in pairs:
            d = x[i] - x[j]
            r = float(np.linalg.norm(d))
            e = np.exp(-1.2 * (r - rest[(i, j)]))
            energy += 0.15 * (1 - e) ** 2
            dr = 0.15 * 2 * (1 - e) * 1.2 * e
            grad[i] += dr * d / r
            grad[j] -= dr * d / r
        return energy, grad
    return engine


def test_friction_zero_is_velocity_verlet():
    x0 = np.array([[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 2.1, 0.3]])
    engine = _morse_triangle(x0)
    run = imd.Session([12.0, 1.0, 16.0], x0 * 1.05, engine, kelvin=300.0,
                      friction=0.0, seed=2)
    x, v = run.x.copy(), run.v.copy()
    m = run.m
    _, g = engine(x)
    a = -g / m
    for _ in range(300):
        x = x + run.dt * v + 0.5 * run.dt ** 2 * a
        _, g = engine(x)
        new = -g / m
        v = v + 0.5 * run.dt * (a + new)
        a = new
    run.run(300)
    np.testing.assert_allclose(run.x, x, rtol=0, atol=1e-11)
    np.testing.assert_allclose(run.v, v, rtol=0, atol=1e-13)
    assert run.heat == 0.0                      # no bath, no draws


def test_a_session_replays_bit_identically_whatever_the_batching():
    x0 = np.array([[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 2.1, 0.3]])
    engine = _morse_triangle(x0)

    def session():
        return imd.Session([12.0, 1.0, 16.0], x0, engine, kelvin=300.0,
                           friction=5.0, seed=11, ramp_fs=20.0)

    one, other = session(), session()
    plan = {40: ('grab', ([1], x0[[1]] + 0.4, 0.02, None)),
            90: ('move', x0[[1]] + 0.8), 150: ('kelvin', 350.0),
            200: ('release', None), 230: ('friction', 20.0)}
    for step in range(300):
        if step in plan:
            one.ask(*plan[step])
        one.run(1)
    sizes = [1, 4, 37]
    done = 0
    while done < 300:
        if done in plan:
            other.ask(*plan[done])
        nxt = min([s for s in plan if s > done] + [300])
        chunk = min(sizes[done % 3], nxt - done)
        done += other.run(chunk)
    assert np.array_equal(one.x, other.x) and np.array_equal(one.v, other.v)
    again = imd.replay([12.0, 1.0, 16.0], x0, engine, kelvin=300.0,
                       friction=5.0, protocol=one.protocol, steps=300,
                       **one.settings())
    assert np.array_equal(one.x, again.x) and np.array_equal(one.v, again.v)
    assert one.work == again.work and one.heat == again.heat
    assert [p['kind'] for p in one.protocol] == [
        'grab', 'move', 'kelvin', 'release', 'friction']


def test_stop_ends_the_run_before_the_next_step():
    x0 = np.array([[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 2.1, 0.3]])
    run = imd.Session([12.0, 1.0, 16.0], x0, _morse_triangle(x0),
                      kelvin=300.0, seed=1)
    asked = {'n': 0}

    def should_stop():
        asked['n'] += 1
        return asked['n'] > 5

    assert run.run(100, should_stop=should_stop) == 5
    assert run.step == 5
