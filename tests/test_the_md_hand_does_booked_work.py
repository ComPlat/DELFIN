"""Interactive MD, stage 2 (hand): the hand is a capped spring, and its work is
booked.

The hand acts on the structure aligned onto the frame shown at the grab (a
Kabsch fit of the heavy atoms): its force is the exact gradient of that
energy, carries no net force or torque, so linear and angular momentum stay
zero, and the molecule gives way around the held atom instead of turning to
it.  The picture follows the fit while the hand is down and keeps it at
release; the dynamics' coordinates are never turned.
The cap holds however far the cursor runs ahead.  On a dragged oscillator the
work is the analytic one and the ledger closes (dE - W - Q is the shadow
work, near zero).  A hand of no strength leaves the run bit-identical to one
that never had a hand.
"""
from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import imd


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


X0 = np.array([[0.0, 0.0, 0.0], [2.0, 0.1, 0.0], [0.2, 2.1, 0.3]])
MASSES = [12.0, 1.0, 16.0]


def _momenta(run):
    p = (run.m * run.v).sum(0)
    centre = (run.m * run.x).sum(0) / run.m.sum()
    ell = np.cross(run.x - centre, run.m * run.v).sum(0)
    return p, ell


def test_a_pulling_hand_keeps_momentum_and_angular_momentum_zero():
    run = imd.Session(MASSES, X0, _morse_triangle(X0), kelvin=300.0,
                      friction=5.0, seed=3)
    # Off to one side of the molecule, so an unprojected hand would turn it.
    run.ask('grab', ([1], X0[[1]] + np.array([0.0, 0.0, 3.0]), 0.03, None))
    scale = float(np.abs(run.m * run.v).max())
    run.run(400)
    p, ell = _momenta(run)
    assert np.abs(p).max() < 1e-9 * scale
    assert np.abs(ell).max() < 1e-8 * scale
    assert run.work > 0.0                       # and it did pull


def test_what_the_projection_removes_does_no_work():
    """Mass-weighted: the rigid part taken off a force is orthogonal to every
    velocity of zero momentum and angular momentum."""
    rng = np.random.default_rng(5)
    x = X0 + rng.normal(scale=0.1, size=X0.shape)
    m = (np.array(MASSES) * imd.AMU)[:, None]
    root = np.sqrt(m)
    basis = imd.rigid_basis(x, np.array(MASSES))
    v = imd.without_rigid(rng.normal(size=x.shape), basis, root)
    force = rng.normal(size=x.shape)
    removed = force - imd.without_rigid(force, basis, 1.0 / root)
    assert abs(float((removed * v).sum())) < 1e-12 * float(np.abs(force).sum()
                                                          * np.abs(v).sum())
    # And the projected velocity really has no momentum.
    assert np.abs((m * v).sum(0)).max() < 1e-10 * float(np.abs(m * v).max())


def test_the_cap_holds_however_far_the_cursor_runs():
    x = np.zeros((2, 3))
    for far in (0.05, 1.0, 50.0):
        energy, force = imd.spring(x, [0], np.array([[far, 0.0, 0.0]]),
                                   0.3, 0.02)
        assert np.linalg.norm(force[0]) <= 0.02 + 1e-15
        assert force[1].tolist() == [0.0, 0.0, 0.0]
    # Continuous at the cap, linear beyond it (a potential: F = -dU/dx).
    h = 1e-6
    for far in (0.03, 0.0666, 0.5):
        e1, f = imd.spring(x, [0], np.array([[far, 0.0, 0.0]]), 0.3, 0.02)
        e2, _ = imd.spring(x, [0], np.array([[far + h, 0.0, 0.0]]), 0.3, 0.02)
        # Moving the target by +h is moving the atom by -h.
        assert (e2 - e1) / h == pytest.approx(f[0][0], rel=1e-4)


def test_a_ramped_grab_grows_its_cap_and_books_the_growth_as_work():
    run = imd.Session(MASSES, X0, _morse_triangle(X0), kelvin=300.0,
                      friction=0.0, seed=1, ramp_fs=10.0)        # 20 steps
    run.ask('grab', ([0], X0[[0]] + 2.0, 0.02, None))
    run.run(1)
    assert run.cap_now() == pytest.approx(0.02 * 1 / 20)
    run.run(9)
    assert run.cap_now() == pytest.approx(0.02 * 10 / 20)
    run.run(30)
    assert run.cap_now() == pytest.approx(0.02)
    # No bath: the ledger is work only, and it closes to the shadow work.
    assert run.heat == 0.0
    assert abs(run.shadow()) < 1e-3 * abs(run.work)


def test_the_work_on_a_dragged_oscillator_is_the_analytic_one():
    k0, k = 0.2, 0.3
    centre = np.zeros((1, 3))

    def engine(x):
        return 0.5 * k0 * float((x * x).sum()), k0 * x

    run = imd.Session([12.0], centre, engine, kelvin=1e-9, friction=200.0,
                      seed=0, rigid=False, velocities=np.zeros((1, 3)))
    run.ask('grab', ([0], np.zeros((1, 3)), None, k))
    run.run(1)
    assert run.work == 0.0
    jump = np.array([[0.4, 0.0, 0.0]])
    run.ask('move', jump)
    run.run(1)
    # An instantaneous switch at rest: W = k d^2 / 2 at the old position
    # (moved by one step's half-kick only, which is far below the tolerance).
    assert run.work == pytest.approx(0.5 * k * 0.16, rel=1e-6)
    run.run(4000)
    # Relaxed: the energy is the minimum of U + U_h, k_eff lambda^2 / 2, and
    # the bath took the rest as heat; dE - W - Q is the shadow work.
    k_eff = k * k0 / (k + k0)
    assert run.total() - run.start_total == pytest.approx(
        0.5 * k_eff * 0.16, rel=1e-4)
    assert run.heat == pytest.approx(run.total() - run.start_total
                                     - run.work, abs=1e-6 * run.work)
    assert abs(run.shadow()) < 1e-3 * run.work


def test_a_slow_drag_costs_the_free_energy_and_a_fast_one_more():
    k0, k = 0.2, 0.3
    k_eff = k * k0 / (k + k0)

    def engine(x):
        return 0.5 * k0 * float((x * x).sum()), k0 * x

    def drag(steps, seed):
        run = imd.Session([12.0] * 50, np.zeros((50, 3)), engine, kelvin=300.0,
                          friction=20.0, seed=seed, rigid=False)
        run.run(2000)
        start = run.x.copy()
        run.ask('grab', (list(range(50)), start, None, k))
        run.run(1)
        for n in range(1, steps + 1):
            run.ask('move', start + np.array([0.5 * n / steps, 0.0, 0.0]))
            run.run(1)
        return run.work / 50

    # Each of 50 atoms is its own oscillator; for an oscillator the free
    # energy of the dragged well is k_eff lambda^2 / 2 at any temperature
    # (here from where the atom stood, so on average the same).
    fast, slow = drag(20, 1), drag(4000, 2)
    floor = 0.5 * k_eff * 0.25
    assert slow == pytest.approx(floor, rel=0.1)
    assert fast > slow > 0.0


def test_a_hand_of_no_strength_is_no_hand_to_the_bit():
    def session():
        return imd.Session(MASSES, X0, _morse_triangle(X0), kelvin=300.0,
                           friction=5.0, seed=3)

    plain, held = session(), session()
    for step in range(600):
        if step == 100:
            held.ask('grab', ([1], X0[[1]] + 1.0, 0.0, None))
        if step == 400:
            held.ask('release')
        plain.run(1)
        held.run(1)
        assert np.array_equal(plain.x, held.x)
        assert np.array_equal(plain.v, held.v)
    assert held.work == 0.0


def _fd_force(x, w, ref, origin, held, target, cap, h=1e-6):
    out = np.zeros_like(x)
    for i in range(len(x)):
        for a in range(3):
            up, down = x.copy(), x.copy()
            up[i, a] += h
            down[i, a] -= h
            out[i, a] = -(imd.aligned_hand(up, w, ref, origin, held, target, 0.3, cap)[0]
                          - imd.aligned_hand(down, w, ref, origin, held, target, 0.3, cap)[0]) / (2 * h)
    return out


ETHANOL_MASSES = [12.011, 12.011, 15.999] + [1.008] * 6


@pytest.mark.parametrize('cap', [None, 0.01])
def test_the_aligned_hand_is_the_exact_gradient_with_no_net_force_or_torque(cap):
    rng = np.random.default_rng(2)
    x0 = rng.normal(scale=2.0, size=(9, 3))
    x = x0 + rng.normal(scale=0.2, size=x0.shape)
    w = imd.frame_weights(ETHANOL_MASSES, x0)
    origin = (w[:, None] * x0).sum(0) / w.sum()
    held = [2, 8]
    target = x0[held] + rng.normal(scale=0.5, size=(2, 3))
    energy, force, R, _ = imd.aligned_hand(x, w, x0 - origin, origin, held,
                                           target, 0.3, cap)
    assert energy > 0.0
    assert np.abs(force - _fd_force(x, w, x0 - origin, origin, held, target,
                                    cap)).max() < 1e-7 * np.abs(force).max()
    assert np.allclose(R @ R.T, np.eye(3)) and np.linalg.det(R) > 0
    m = np.array(ETHANOL_MASSES)[:, None]
    centre = (m * x).sum(0) / m.sum()
    assert np.abs(force.sum(0)).max() < 1e-12 * np.abs(force).max()
    assert np.abs(np.cross(x - centre, force).sum(0)).max() < 1e-12 * np.abs(force).max()
    # The energy does not see a rigid motion of the molecule.
    turn = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    turn *= np.sign(np.linalg.det(turn))
    moved = x @ turn + 3.0
    assert imd.aligned_hand(moved, w, x0 - origin, origin, held, target, 0.3,
                            cap)[0] == pytest.approx(energy, rel=1e-10)


def test_the_frame_is_the_heavy_atoms_unless_too_few_or_on_a_line():
    x = np.random.default_rng(3).normal(size=(9, 3))
    w = imd.frame_weights(ETHANOL_MASSES, x)
    assert w[3:].tolist() == [0.0] * 6 and (w[:3] > 0).all()
    # Two heavy atoms: all atoms.
    assert (imd.frame_weights([12.0, 1.0, 16.0], x[:3]) > 0).all()
    # Three heavy atoms on a line: all atoms.
    line = x.copy()
    line[:3] = [[0, 0, 0], [1.5, 0, 0], [3.1, 0, 0]]
    assert (imd.frame_weights(ETHANOL_MASSES, line) > 0).all()


def test_a_still_hand_holds_the_molecule_in_the_shown_frame():
    """Held still on its own start, the picture stays where it was grabbed
    while the dynamics' coordinates are never turned; at release the picture
    keeps the rotation it had."""
    x0 = X0 * 1.0
    run = imd.Session(MASSES, x0, _morse_triangle(x0), kelvin=300.0,
                      friction=5.0, seed=4)
    assert np.array_equal(run.shown(), run.x)          # no hand yet: as it is
    run.ask('grab', ([1], x0[[1]], 0.03, None))
    plain = imd.Session(MASSES, x0, _morse_triangle(x0), kelvin=300.0,
                        friction=5.0, seed=4)
    for _ in range(300):
        run.run(1)
        plain.run(1)
    # The dynamics ran in its own frame: the hand's force is all that differs.
    w = run.frame_w
    R, centroid = imd.kabsch(run.x, w, run.hand['ref'])
    assert np.allclose(run.shown(), (run.x - centroid) @ R + run.hand['origin'])
    assert np.linalg.norm(run.shown()[1] - x0[1]) < 0.5
    run.ask('release')
    run.run(1)
    kept = run.view[0].copy()
    run.run(50)
    assert np.array_equal(run.view[0], kept)
