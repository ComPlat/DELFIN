"""The GA arm selects among candidates it has paid for, not among placeholders.

Measured defect (2026-12-21): :class:`GaStrategy` filled its population up to
``population`` with copies of the parent that carried no fitness, and
``score`` ranked an unknown fitness as ``-inf``.  A tournament drawn from a
pool of unknowns is a tournament of ties, and ``max`` returns the FIRST
maximal element -- so selection followed draw order rather than fitness for as
long as the unpriced copies outnumbered the measured candidates, which on the
recorded benchmark is most of the run.  The strategy's own docstring claimed
the opposite ("a GA whose population drifted away from the driver's best would
be competing under a handicap no published GA has").

The fix is one change, not two: the population holds only measured candidates,
which is what :meth:`GaStrategy._trim` already assumed when it sorted by
fitness.
"""

from __future__ import annotations

import random

from delfin.agent.chemdarwin.benchmark import GaStrategy, Onemax


def _strategy(**kw):
    strategy = GaStrategy(**kw)
    strategy.begin_arm()
    return strategy


def test_the_population_holds_only_candidates_whose_fitness_was_paid_for():
    """Every pool member has a measured fitness; a proposal is not a parent."""
    problem = Onemax(length=12)
    strategy = _strategy(population=8)
    rng = random.Random(7)
    parent = tuple([0] * 12)
    strategy.observe(parent, problem.evaluate(parent))

    for _ in range(5):
        child = strategy.mutate(parent, rng=rng, problem=problem)
        # The driver prices the child it was handed, and only that one.
        strategy.observe(child, problem.evaluate(child))

    unpriced = [c for c in strategy._pool if c not in strategy._fitness]
    assert not unpriced, (
        f"{len(unpriced)} of {len(strategy._pool)} population members carry no "
        f"measured fitness and would rank -inf in a tournament")


def test_the_tournament_returns_the_measured_best_not_the_first_draw():
    """With crossover and mutation off, selection alone decides the child.

    Two measured candidates, one clearly better.  Every draw must return the
    better one: a tournament over measured candidates has no ties to break by
    draw order.
    """
    problem = Onemax(length=12)
    strategy = _strategy(population=8, crossover_rate=0.0, mutation_rate=0.0)
    worse = tuple([0] * 12)
    better = tuple([1] * 12)
    strategy.observe(worse, problem.evaluate(worse))
    strategy.observe(better, problem.evaluate(better))

    rng = random.Random(3)
    children = [strategy.mutate(worse, rng=rng, problem=problem)
                for _ in range(20)]

    assert set(children) == {better}, (
        "selection returned something other than the measured best: "
        f"{sorted(set(children))}")


def test_with_nothing_measured_the_parent_is_the_only_possible_parent():
    """Before the driver has priced anything there is nothing to select from.

    Red on origin/main for the same root cause as the two tests above: the
    pool was filled with unpriced copies, so even here the strategy crossed
    over with a candidate whose fitness nobody knew.
    """
    problem = Onemax(length=6)
    strategy = _strategy(population=4, crossover_rate=0.0, mutation_rate=0.0)
    parent = tuple([1, 0, 1, 0, 1, 0])

    child = strategy.mutate(parent, rng=random.Random(1), problem=problem)

    assert child == parent


def test_control_begin_arm_clears_the_population():
    """Control, passing before and after the fix: per-arm state is per-arm.

    This test asserts behaviour the fix does not touch.  It is here so that a
    reader can tell a genuinely red test above from a harness that reports
    everything in this file as broken.
    """
    problem = Onemax(length=8)
    strategy = _strategy(population=4)
    candidate = tuple([1] * 8)
    strategy.observe(candidate, problem.evaluate(candidate))
    assert strategy._pool and strategy._fitness

    strategy.begin_arm()

    assert strategy._pool == []
    assert strategy._fitness == {}
