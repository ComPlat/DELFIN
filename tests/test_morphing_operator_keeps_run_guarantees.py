"""Determinism and budget through the NEW operator, conformance pattern.

Follows tests/test_chemdarwin_conformance.py's determinism shape, with
morphing:ruleset in the operator list -- the engine operator keeps the
run's guarantees: same seed, same record; budget never exceeded.

Red on origin/main for the reason the assertions name: 'morphing:ruleset'
is not a registered operator there, so the operator list is rejected and
no such run can be built at all.
"""
import delfin.chemdarwin.operators  # registers
from delfin.chemdarwin.run import Run, RunConfig

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]
OPS = ["crossover:biaryl", "mutation:oh_to_nh2", "morphing:ruleset"]


def test_same_seed_same_record_through_morphing_operator():
    """Same seed, same record -- the engine operator keeps determinism."""
    a = Run(RunConfig(seed=7, budget=9, oracle="qed", seeds=SEEDS,
                      population=4, operators=OPS)).execute()
    b = Run(RunConfig(seed=7, budget=9, oracle="qed", seeds=SEEDS,
                      population=4, operators=OPS)).execute()
    assert a["generations"] == b["generations"]
    assert a["budget_used"] == b["budget_used"]
    assert a["best"] == b["best"]


def test_budget_never_exceeded_through_morphing_operator():
    """Budget is respected with the engine operator registered."""
    rec = Run(RunConfig(seed=7, budget=9, oracle="qed", seeds=SEEDS,
                        population=4, operators=OPS)).execute()
    assert rec["budget_used"] <= 9


def test_engine_operator_children_are_real():
    """The engine operator produces scored children through the run route.

    Red on origin/main: without the lift, no morphing operator exists, so
    no child can carry 'morphing:ruleset' provenance.
    """
    rec = Run(RunConfig(seed=1, budget=9, oracle="qed", seeds=SEEDS,
                        population=4, operators=OPS)).execute()
    morphing_children = [
        s for g in rec["generations"] for s in g["scored"]
        if "morphing:ruleset" in s.get("provenance", ())
    ]
    assert morphing_children, "the engine operator produced no scored child"
    for s in morphing_children:
        assert s["score"] >= 0.0
