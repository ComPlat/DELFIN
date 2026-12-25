"""The comparison counts the work it claims to count.

Three findings of an independent review of this branch, each reproduced
before the fix:

* the failure table iterated the DECLARED space but looked attempts up by
  candidate, so a space naming one molecule twice reported two launches,
  two successes and twice the seconds for one measurement -- and the
  bookkeeping identity still held, so nothing caught it;
* physical_evaluations, the number that compares the arms by real work,
  excluded the work the validity filter and the archive insertions did:
  measured at budget 3, the archive arm reported three physical
  evaluations while computing RDKit QED eleven times;
* the "frozen" random baseline appended every candidate it ever saw to its
  sampling population, including its own discoveries, so the control drifted
  with the search it was the control FOR, and its pool argument had no
  reader at all.
"""
from __future__ import annotations

import random

import pytest

from delfin.agent.campaign_failures import (
    SUCCESS,
    FailureLedger,
    build_failure_table,
    table_from_dict,
)


def test_a_space_that_names_one_candidate_twice_counts_it_once():
    """One measurement is one launch, however often the space names it."""
    ledger = FailureLedger(arm="ga", run_id="r1")
    ledger.record(candidate="CCO", stratum="", outcome=SUCCESS, value=1.0,
                  elapsed_s=1.0)
    table = build_failure_table(ledger, candidates=["CCO", "CCO"], strata={})

    assert table.requested == 1
    assert table.overall.launched == 1
    assert table.overall.success == 1
    assert table.consumed_s == pytest.approx(1.0)
    assert table.duplicate_candidates == 1, (
        "the folded-in duplicate is reported, not silently dropped")


def test_control_a_space_without_duplicates_is_unchanged():
    """Control: the ordinary table is what it always was."""
    ledger = FailureLedger(arm="ga", run_id="r1")
    ledger.record(candidate="CCO", stratum="", outcome=SUCCESS, value=1.0,
                  elapsed_s=1.0)
    table = build_failure_table(ledger, candidates=["CCO", "CCN"], strata={})
    assert table.requested == 2
    assert table.overall.launched == 1
    assert table.overall.unlaunched == 1
    assert table.duplicate_candidates == 0
    # And it still reads back: the new field survives the round trip.
    assert table_from_dict(table.as_dict()).requested == 2


def test_the_physical_count_is_not_smaller_than_the_chemistry_done():
    """Every descriptor computation is inside the number that reports it.

    Measured on the base at budget 3, seed 1: physical_evaluations 3 while
    RDKit QED ran 11 times (the validity filter and two archive insertions
    recomputed it). The invariant is one computation per molecule at most,
    so the count can be lower than the evaluations (a cache hit, an
    unparseable SMILES) but never higher.
    """
    pytest.importorskip("rdkit", reason="the descriptors are RDKit's")
    from rdkit.Chem import QED

    from delfin.agent.chemdarwin import arms
    from delfin.agent.chemdarwin.benchmark import run_arm

    arms.reset_descriptor_memo()
    calls = {"n": 0}
    real = QED.qed

    def counted(mol, *args, **kwargs):
        calls["n"] += 1
        return real(mol, *args, **kwargs)

    QED.qed = counted
    try:
        domain = arms.MoleculeDomain()
        record = run_arm(domain, arms.ArchiveDrivenStrategy(domain),
                         budget=3, seed=1)
    finally:
        QED.qed = real

    assert record.physical_evaluations == 3
    assert calls["n"] <= record.physical_evaluations, (
        f"{calls['n']} descriptor computations for "
        f"{record.physical_evaluations} reported physical evaluations")


def test_the_frozen_sampler_does_not_learn_from_the_search():
    """The control's distribution is fixed once it starts drawing from it."""
    pytest.importorskip("rdkit", reason="the proposals need RDKit")
    from delfin.agent.chemdarwin import arms

    domain = arms.MoleculeDomain()
    strategy = arms.RandomNeighbourhoodStrategy(domain, pool=2)
    strategy.begin_arm()
    strategy.observe("CCO", 0.4)
    strategy.observe("CCN", 0.4)
    strategy.observe("CCC", 0.4)
    assert strategy._seen == ["CCO", "CCN"], (
        "pool is the size of the sampling population, and it is honoured")

    strategy.mutate("CCO", rng=random.Random(1), problem=domain)
    strategy.observe("c1ccccc1", 0.5)
    assert "c1ccccc1" not in strategy._seen, (
        "a molecule discovered after sampling began must not enter the "
        "frozen prior")


def test_control_the_frozen_sampler_still_reports_what_it_sees():
    """Control: the reporting archive keeps every candidate, frozen or not."""
    pytest.importorskip("rdkit", reason="the archive needs RDKit")
    from delfin.agent.chemdarwin import arms

    domain = arms.MoleculeDomain()
    strategy = arms.RandomNeighbourhoodStrategy(domain, pool=1)
    strategy.begin_arm()
    strategy.observe("CCO", 0.4)
    strategy.mutate("CCO", rng=random.Random(1), problem=domain)
    strategy.observe("CCN", 0.9)
    assert strategy.reporting.coverage > 0
    assert len(strategy._seen) == 1


def test_a_strategy_that_measures_while_proposing_is_charged_once():
    """A failed proposal that already paid is not charged a second time.

    The arm charges a failed proposal so that a strategy which can never
    propose cannot spin the loop for free. A strategy that measures THROUGH
    the meter while proposing has already paid for the attempt, and charging
    it again spent one call past the budget: measured on the base,
    over_budget_calls=1 for a strategy that never exceeded it.
    """
    pytest.importorskip("rdkit", reason="the domain is RDKit's")
    from delfin.agent.chemdarwin import arms
    from delfin.agent.chemdarwin.benchmark import EvaluationFailed, run_arm

    class MeasuresWhileProposing:
        name = "test:metered-proposal"

        def begin_arm(self):
            return None

        def observe(self, candidate, fitness_value):
            return None

        def mutate(self, parent, *, rng, problem):
            problem.evaluate("not-a-molecule")
            raise EvaluationFailed("unreachable: the meter raises first")

    domain = arms.MoleculeDomain()
    record = run_arm(domain, MeasuresWhileProposing(), budget=4, seed=1)
    assert record.over_budget_calls == 0, (
        "the arm charged the attempt a second time and reported the "
        "strategy as over budget")


def test_control_a_proposal_that_spends_nothing_still_costs_the_arm():
    """Control: an unpaid failed proposal is still charged, and the loop ends."""
    pytest.importorskip("rdkit", reason="the domain is RDKit's")
    from delfin.agent.chemdarwin import arms
    from delfin.agent.chemdarwin.benchmark import EvaluationFailed, run_arm

    class NeverProposes:
        name = "test:never-proposes"

        def begin_arm(self):
            return None

        def observe(self, candidate, fitness_value):
            return None

        def mutate(self, parent, *, rng, problem):
            raise EvaluationFailed("no neighbour at all")

    domain = arms.MoleculeDomain()
    record = run_arm(domain, NeverProposes(), budget=4, seed=1)
    assert record.over_budget_calls == 0
    assert record.n_failed_evaluations >= 1, (
        "a proposal that measured nothing must still cost the arm a call")


def test_the_demo_asks_the_halt_gate_about_the_run_it_just_did(
        tmp_path, monkeypatch):
    """The stop-and-investigate gate had no caller outside the tests.

    A two-arm demo whose arms lost most of their candidates to
    infrastructure would have printed a verdict about the acquisition
    function. The gate now runs on the finished comparison, and a finding
    is in the report and in the exit code.
    """
    import json
    import sys

    from examples.campaign_demo import run_demo

    def fake_arm(work_root, strategy):
        return {"strategy": strategy, "n_evaluations": 2,
                "stopped_by": "budget",
                "best": {"score": 5.2 if strategy == "ei" else 6.0},
                "observations": {"A": {"value": 5.2}, "B": {"value": 9.0}},
                "failure_table": {}}

    asked = {}

    def fake_gate(ei, rnd, ei_spec, rnd_spec):
        asked["specs"] = (ei_spec, rnd_spec)
        asked["arms"] = (ei["strategy"], rnd["strategy"])
        return [{"finding": "unscorable_fraction", "arm": "ei"}]

    monkeypatch.setattr(run_demo, "_run_strategy", fake_arm)
    monkeypatch.setattr(run_demo, "comparison_halt_findings", fake_gate)
    monkeypatch.setattr(sys, "argv", ["run_demo.py", str(tmp_path)])

    code = run_demo.main()

    assert asked["arms"] == ("ei", "random"), "both arms reach the gate"
    # Each arm's OWN declaration reaches the gate: the demo handed it only
    # the random folder, so an arm declaring a stricter limit was judged by
    # the other arm's thresholds and could exceed its own and still pass.
    assert asked["specs"] == (tmp_path / "campaign_ei",
                              tmp_path / "campaign_random"), asked["specs"]
    assert code == 3, "a halt finding must not exit as a clean comparison"
    report = json.loads((tmp_path / "demo_result.json").read_text())
    assert report["halt_findings"], "the finding belongs in the report"
    assert "halted" in report["verdict"]


def test_control_a_clean_comparison_still_reports_its_verdict(
        tmp_path, monkeypatch):
    """Control: with no finding the demo reports as before, exit 0."""
    import json
    import sys

    from examples.campaign_demo import run_demo

    monkeypatch.setattr(
        run_demo, "_run_strategy",
        lambda work_root, strategy: {
            "strategy": strategy, "n_evaluations": 2,
            "stopped_by": "budget",
            "best": {"score": 5.2 if strategy == "ei" else 6.0},
            "observations": {"A": {"value": 5.2}},
            "failure_table": {}})
    monkeypatch.setattr(run_demo, "comparison_halt_findings",
                        lambda ei, rnd, ei_spec, rnd_spec: [])
    monkeypatch.setattr(sys, "argv", ["run_demo.py", str(tmp_path)])

    assert run_demo.main() == 0
    report = json.loads((tmp_path / "demo_result.json").read_text())
    assert report["halt_findings"] == []
    assert "halted" not in report["verdict"]
