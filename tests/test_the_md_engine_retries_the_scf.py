"""The MD engine's SCF retry ladder: a fresh calculator, then 1000 SCF
iterations, then 2000 with a damped mixer; only then the honest failure.
A run that converges on the first try is the same to the bit."""
from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import editor_md
from delfin.dashboard import editor_md_ladder as ladder

SCF = 'SCF not converged in 250 cycles'


class _Calc:
    def __init__(self):
        self.said = {}

    def set(self, key, value):
        self.said[key] = value


class _Engines:
    """Engines that share one count of SCF failures still to come."""

    def __init__(self, fail):
        self.left, self.made, self.calls = fail, [], 0

    def make(self, bohr=None):
        engine = _Engine(self)
        self.made.append(engine)
        return engine


class _Engine:
    def __init__(self, pool):
        self.pool, self.calc = pool, _Calc()

    def __call__(self, bohr):
        self.pool.calls += 1
        if self.pool.left > 0:
            self.pool.left -= 1
            raise RuntimeError(SCF)
        return float(np.sum(bohr)), np.ones_like(bohr)


def _ladder(fail):
    pool = _Engines(fail)
    first = pool.make()
    pool.made.clear()
    return pool, first, ladder.Ladder(first, pool.make,
                                      failed=editor_md.EngineFailed)


def test_no_failure_goes_through_untouched():
    pool, first, run = _ladder(0)
    x = np.arange(6.0).reshape(2, 3)
    (e1, g1), (e2, g2) = run(x), first(x)
    assert e1 == e2 and np.array_equal(g1, g2)
    assert pool.made == [] and run.rescues == []


@pytest.mark.parametrize('fail, said', [
    (1, {}),
    (2, {'max-iter': 1000}),
    (3, {'max-iter': 2000, 'mixer-damping': 0.2}),
])
def test_one_two_three_failures_are_rescued_by_the_next_rung(fail, said):
    pool, first, run = _ladder(fail)
    x = np.arange(6.0).reshape(2, 3)
    energy, gradient = run(x)
    assert energy == 15.0 and np.array_equal(gradient, np.ones((2, 3)))
    assert run.rescues == [fail]
    assert len(pool.made) == fail                  # one fresh engine a rung
    assert pool.made[-1].calc.said == said
    assert pool.calls == fail + 1
    # The run's own engine carries on with the next step.
    pool.made.clear()
    assert run(x)[0] == 15.0 and pool.made == []


def test_four_failures_are_the_honest_failure():
    pool, first, run = _ladder(4)
    with pytest.raises(editor_md.EngineFailed) as caught:
        run(np.zeros((2, 3)))
    assert 'after 3 retries' in str(caught.value)
    assert editor_md.failure_reason(caught.value) == 'SCF did not converge'
    assert len(pool.made) == 3 and run.rescues == []


def test_an_error_that_is_not_the_scf_is_not_retried():
    def broken(_x):
        raise RuntimeError('no such element')
    made = []
    run = ladder.Ladder(broken, lambda x: made.append(x))
    with pytest.raises(RuntimeError, match='no such element'):
        run(np.zeros((2, 3)))
    assert made == []


_METHANOL = """6
methanol
C   -0.046520   0.662578   0.000000
O   -0.046520  -0.755345   0.000000
H   -1.086157   0.976294   0.000000
H    0.437309   1.077710   0.888019
H    0.437309   1.077710  -0.888019
H    0.873530  -1.042345   0.000000
"""


def test_a_run_that_converges_is_the_same_to_the_bit_with_the_ladder():
    pytest.importorskip('tblite.interface')
    from delfin.dashboard import climb, imd, imd_hand
    parsed = climb._elements(_METHANOL)
    bohr = parsed['angstrom'] / imd.BOHR

    def make(where=bohr):
        return climb._make_gradients(parsed['numbers'], where, 'gfn2', 0, 0,
                                     None, 1, accuracy=editor_md.ACCURACY)

    def drive(engine):
        run = imd_hand.HandSession(parsed['masses'], bohr, engine,
                                   kelvin=298.15, friction=1.0, seed=4)
        run.ask('grab', ([5], 0.4, imd_hand.MA), at=20)
        for n in range(8):
            run.ask('move', bohr[[5]] + 0.05 * (n + 1), at=30 + 20 * n)
        run.ask('let_go', None, at=200)
        run.run(300)
        return run
    plain = drive(editor_md.guarded(make()))
    wrapped = ladder.Ladder(make(), make, failed=editor_md.EngineFailed)
    laddered = drive(editor_md.guarded(wrapped))
    assert wrapped.rescues == []
    assert plain.log_json() == laddered.log_json()


def test_the_rungs_set_on_a_real_calculator():
    pytest.importorskip('tblite.interface')
    from delfin.dashboard import climb, imd
    parsed = climb._elements(_METHANOL)
    bohr = parsed['angstrom'] / imd.BOHR
    engine = climb._make_gradients(parsed['numbers'], bohr, 'gfn2', 0, 0,
                                   None, 1, accuracy=editor_md.ACCURACY)
    first = engine(bohr)
    for max_iter, damping in ladder.LADDER:
        one = climb._make_gradients(parsed['numbers'], bohr, 'gfn2', 0, 0,
                                    None, 1, accuracy=editor_md.ACCURACY)
        ladder.tune(one, max_iter, damping)
        energy, _gradient = one(bohr)
        assert abs(energy - first[0]) < 1e-6
