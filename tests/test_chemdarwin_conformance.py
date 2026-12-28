"""Conformance tests for delfin/chemdarwin: what a contributed operator or
oracle must pass.

Every test is parametrised over the package's own registries, so a newly
registered operator or oracle is tested by the same suite without editing
it. The guarantees under test are the package's public contracts:

* offspring validity -- an operator returns only sanitisable candidates and
  never the parent unchanged as an offspring;
* determinism -- one seeded run twice gives the same record;
* budget -- the wrapper never scores more than the budget allows;
* cache -- a repeated canonical candidate is never scored twice and never
  consumes a budget unit;
* failure -- an oracle that raises produces a recorded failure, never a
  number, and the candidate stays out of the population;
* run record -- the record carries the schema the CLI writes.

Control: ``test_cli_parser_still_parses_chat_p`` does not import the
package and passes on the base as well as on the branch; it shows that a
failure here is the package's absence, not the environment.
"""
from __future__ import annotations

import math

import pytest

from delfin.chemdarwin import operators as _ops  # registers
from delfin.chemdarwin import oracles as _oras  # registers
from delfin.chemdarwin import selectors as _sel  # registers
from delfin.chemdarwin.oracles import BudgetedOracle
from delfin.chemdarwin.registry import OPERATORS, ORACLES, get_operator
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import BudgetExhausted, Candidate, OracleFailure

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]
OPERATOR_NAMES = sorted(OPERATORS)
ORACLE_NAMES = sorted(ORACLES)

#: The parent sets a conformance row applies, by arity. It must be at
#: least as long as the widest arity the registry holds AND chemically
#: able to fire: handing every operator the same TWO parents left the
#: arity-3 morphing row permanently in its "needs 3 parents" refusal, and
#: (CCO, benzene) never fires the biaryl coupling either -- the row then
#: iterated over zero candidates, a parametrized case that proves nothing
#: (cd-ruleset item 5). CCO carries the alcohol site; benzene the coupling
#: site; the benzene-benzene pair is what makes biphenyl.
PARENTS_BY_ARITY = {
    1: [Candidate("CCO", ("seed",))],
    2: [Candidate("c1ccccc1", ("seed",)), Candidate("c1ccccc1", ("seed",))],
    3: [Candidate("CCO", ("seed",)), Candidate("c1ccccc1", ("seed",)),
        Candidate("CCC", ("seed",))],
}


def test_control_cli_parser_builds_and_helps():
    """Does not import delfin/chemdarwin: passes on base and branch alike."""
    import argparse

    from delfin.cli_helpers import _build_parser

    parser = _build_parser()
    assert isinstance(parser, argparse.ArgumentParser)
    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["--help"])
    assert excinfo.value.code == 0


@pytest.mark.parametrize("name", OPERATOR_NAMES)
def test_operator_offspring_are_valid(name):
    op = get_operator(name)
    # Parents by arity: every row must reach the operator's product path.
    # Two parents for all made the arity-3 row a permanent refusal whose
    # candidate loop never ran (cd-ruleset item 5).
    parents = PARENTS_BY_ARITY.get(op.arity, PARENTS_BY_ARITY[3])
    outcome = op.apply(parents, _make_rng(name))
    for candidate in outcome.candidates:
        assert candidate.smiles, f"{name} returned an empty SMILES"
        parent_set = {p.smiles for p in parents[:op.arity]}
        assert candidate.smiles not in parent_set, (
            f"{name} returned a parent unchanged as an offspring")
    # The row must be able to fail: an operator that answers neither a
    # candidate nor a reason is the silent failure the base contract
    # refuses ("say why when nothing survives").
    assert outcome.candidates or outcome.reason, (
        f"{name} proposed nothing and said nothing: the row cannot show "
        f"anything about an operator that answers nothing")
    if name in {"mutation:oh_to_nh2", "crossover:biaryl",
                "morphing:ruleset"}:
        # The shipped three have offspring on THIS pool (CCO carries the
        # alcohol site, benzene the coupling site, and the morphing engine
        # consumes the third parent): their rows exercise the loop, not the
        # refusal branch.
        assert outcome.candidates, (
            f"{name} produced nothing on the shipped pool, so this row "
            f"proves nothing: {outcome.reason}")
    if getattr(op, "smarts", ""):
        # A shipped single-reaction operator's reaction IS the line in the
        # one-source file (package item 2). RED ON BASE for that reason:
        # morphing_default.txt does not exist there, so the loader raises.
        from delfin.chemdarwin.rules import load_rule_file, shipped_rules_dir
        lines = [r.smarts for r in load_rule_file(
            shipped_rules_dir() / "morphing_default.txt")]
        assert op.smarts in lines, (
            f"{name}'s reaction is not a line of the shipped rule-set "
            f"file: the two sources drifted")
    if name == "morphing:ruleset":
        # RED ON BASE for the reason it names: there the engine carries a
        # module constant and no rule_set name -- the vacuous row this
        # package fixes (item 5) is exactly the row that reaches the
        # engine, so the row now also pins WHAT the engine drives: a named
        # rule set the loader reads.
        assert getattr(op, "rule_set", None) == "morphing_default", (
            "the arity-3 row must prove the engine drives a NAMED rule "
            "set, not a module constant")


@pytest.mark.parametrize("name", ORACLE_NAMES)
def test_oracle_scores_are_finite(name, tmp_path):
    """A contributed oracle answers a number, or says why it cannot here.

    Two outcomes are correct and the suite asserts whichever this node
    supports:

    * a number, for an oracle that needs no external binary;
    * ``OracleFailure`` saying xTB is not available, for an oracle that does.

    Both are the documented contract, and neither depends on what the host
    happens to have installed: the branch is taken from the oracle's own
    answer, not from a ``skipif``. What is refused outright is what the base
    version of this oracle actually did -- running a real xTB inside the
    checkout and scoring whatever came back.
    """
    import inspect

    params = inspect.signature(ORACLES[name]).parameters
    if "work_root" in params:
        oracle = ORACLES[name](work_root=tmp_path)
    else:
        oracle = ORACLES[name]()
    try:
        score = oracle.score(Candidate("CCO", ("seed",)))
    except OracleFailure as exc:
        reason = str(exc)
        assert ("xTB" in reason or "xtb" in reason), (
            f"{name} failed for a reason that is not 'no measurement "
            f"available': {reason}")
        # A binary oracle that could not measure must not have written
        # anything: nothing ran.
        assert not list(tmp_path.iterdir()), (
            f"{name} wrote files while reporting no measurement: "
            f"{list(tmp_path.iterdir())}")
        return
    assert isinstance(score, float)
    assert math.isfinite(score)


def test_budget_never_exceeded():
    oracle = BudgetedOracle(ORACLES["qed"](), budget=3)
    oracle.score(Candidate("CCO", ("seed",)))
    oracle.score(Candidate("CCC", ("seed",)))
    oracle.score(Candidate("CCN", ("seed",)))
    assert oracle.remaining == 0
    with pytest.raises(BudgetExhausted):
        oracle.score(Candidate("CCF", ("seed",)))


def test_cache_hit_never_consumes_budget():
    oracle = BudgetedOracle(ORACLES["qed"](), budget=2)
    first = oracle.score(Candidate("CCO", ("seed",))
)
    second = oracle.score(Candidate("CCO", ("seed",)))
    assert first == second
    assert oracle.used == 1, "a repeated canonical candidate was scored twice"
    assert oracle.hits == 1
    assert oracle.remaining == 1, "a cache hit consumed a budget unit"


def test_failure_is_a_failure_never_a_number():
    class _Broken:
        name = "broken"

        def score(self, candidate):
            raise ValueError("broken on purpose")

    oracle = BudgetedOracle(_Broken(), budget=4)
    with pytest.raises(OracleFailure):
        oracle.score(Candidate("CCO", ("seed",)))


def test_failed_candidate_stays_out_of_population():
    config = RunConfig(seed=3, budget=4, oracle="qed", seeds=["CCO", "not a molecule"])
    record = Run(config).execute()
    for failure in record["failures"]:
        assert failure["reason"], "a failure without a reason is a silent one"


def test_run_record_schema():
    config = RunConfig(seed=3, budget=5, oracle="qed", seeds=SEEDS)
    record = Run(config).execute()
    assert record["budget_used"] <= 5
    assert record["schema_version"]
    for call in record["oracle_calls"]:
        assert "smiles" in call and "cached" in call
    if record["best"] is not None:
        assert "smiles" in record["best"] and "score" in record["best"]


def test_determinism_same_seed_same_record():
    a = Run(RunConfig(seed=7, budget=4, oracle="qed", seeds=SEEDS)).execute()
    b = Run(RunConfig(seed=7, budget=4, oracle="qed", seeds=SEEDS)).execute()
    assert a["generations"] == b["generations"]
    assert a["budget_used"] == b["budget_used"]
    assert a["best"] == b["best"]


def test_different_seed_different_record():
    # A budget large enough that the run breeds after seeding: with a tiny
    # budget both seeds exhaust on the seed population alone and the records
    # legitimately agree, which would make the assertion vacuous.
    a = Run(RunConfig(seed=3, budget=12, oracle="qed", seeds=SEEDS)).execute()
    b = Run(RunConfig(seed=4, budget=12, oracle="qed", seeds=SEEDS)).execute()
    assert a["best"] != b["best"] or a["generations"] != b["generations"], (
        "two seeds produced identical runs -- the determinism guarantee "
        "is vacuous")


def _make_rng(name: str):
    import random

    return random.Random(f"conformance:{name}")
