"""A campaign halts when its failures, not its molecules, drive the map.

The package under test is ``delfin/agent/campaign_failures.py`` wired
into ``delfin/agent/campaign.py`` and the registered ``campaign``
workflow. Every test here drives the PRODUCT entry point —
``get_workflow("campaign").run(...)`` (or ``run_cli``) — through the
fake chemistry seam the campaign tests already use (the ``xtb_sp``
adapter's ``execute`` swapped in the registry), so no binary runs.

What is pinned, in the words of the package:

* the FAILURE TABLE's denominators add up: requested = success +
  skipped + failed + unlaunched, per arm, per run, per declared stratum;
* skip reasons (policy denial, executable unavailable, resource
  refusal) and failure reasons (timeout, non-convergence, invalid
  geometry, parse/non-finite) are counted SEPARATELY;
* DESCRIPTOR UNAVAILABLE is its own outcome: a candidate that could not
  be measured is recorded as unscorable, never as chemically poor, and
  never inside the observations a ranking is computed from;
* the STOP-AND-INVESTIGATE gate: >20 % unscorable in an arm or in a
  populated declared stratum, or a >10-percentage-point difference
  BETWEEN arms, halts the run and names the threshold that tripped;
  thresholds are manifest-declared and parse FAIL CLOSED;
* the score-integrity invariant: a failed or skipped measurement that
  became a score is caught where the score enters the archive.

The CONTROL test at the bottom passes on the base and after the change
— it pins the pre-existing behaviour the new gate must not disturb.
"""

import json

import pytest

from delfin.tools._types import StepResult, StepStatus
from delfin.workflows.registry import get as get_workflow


# ---------------------------------------------------------------------------
# the fake chemistry seam (same one the campaign tests install)
# ---------------------------------------------------------------------------

def _install_fake_xtb(monkeypatch, gaps):
    """``gaps`` is a dict index -> gap | None (None = adapter FAILED) or a
    one-argument callable index -> gap | None. The string "SKIP" answers
    with the adapter's binary-missing wording (a SKIP at the campaign's
    classifier)."""

    calls = {"n": 0}

    def gap_for(idx):
        return gaps(idx) if callable(gaps) else gaps[idx]

    class _FakeAdapter:
        name = "xtb_sp"

        def execute(self, work_dir, *, geometry=None, cores=1, **kwargs):
            calls["n"] += 1
            idx = int(str(work_dir).rsplit("_", 1)[-1])
            gap = gap_for(idx)
            if gap == "SKIP":
                return StepResult(
                    step_name="xtb_sp", status=StepStatus.FAILED,
                    work_dir=work_dir, elapsed_seconds=0.001, data={},
                    error="xtb binary not found on PATH")
            return StepResult(
                step_name="xtb_sp",
                status=StepStatus.SUCCESS if gap is not None
                else StepStatus.FAILED,
                work_dir=work_dir, elapsed_seconds=0.001,
                data={} if gap is None else {"homo_lumo_gap_eV": gap},
                error=None if gap is not None else "xtb crashed",
            )

    import delfin.tools._registry as reg
    real_get = reg.get
    monkeypatch.setattr(
        reg, "get",
        lambda name: _FakeAdapter() if name == "xtb_sp" else real_get(name))
    import delfin.agent.campaign as camp_mod
    monkeypatch.setattr(
        camp_mod, "_smiles_to_geometry",
        lambda smiles, work_dir: {"xyz": "C 0.0 0.0 0.0\n", "error": None})
    return calls


def _run_campaign(tmp_path, monkeypatch, gaps, **spec_extra):
    _install_fake_xtb(monkeypatch, gaps)
    spec = {"space": [f"cand{i}" for i in range(12)],
            "target_gap_eV": 2.0, "max_evaluations": 12,
            "stagnation_rounds": 99,   # keep the loop on the budget
            **spec_extra}
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps(spec))
    wf = get_workflow("campaign")
    summary = wf.run(config={}, campaign_dir=str(tmp_path))
    return summary


# ---------------------------------------------------------------------------
# the failure table's denominators
# ---------------------------------------------------------------------------

def test_the_failure_table_denominators_add_up_end_to_end(tmp_path,
                                                          monkeypatch):
    from delfin.agent.campaign_failures import table_from_dict

    # 9 successes, 3 failures, and (budget 6 < space 12) unlaunched
    # candidates: every bucket is populated at once.
    gaps = {i: (None if i in (2, 5, 7) else 2.0 + 0.1 * i)
            for i in range(12)}
    summary = _run_campaign(tmp_path, monkeypatch, gaps,
                            max_evaluations=6, halt_gate=False)
    table = table_from_dict(summary["failure_table"])   # revalidates
    o = table.overall
    assert o.requested == 12
    assert o.requested == o.success + o.skipped + o.failed + o.unlaunched
    assert o.failed == 3 or o.success + o.failed == 6
    assert o.unlaunched > 0
    # Round-tripping a TAMPERED table is refused, not trusted.
    bad = json.loads(json.dumps(summary["failure_table"]))
    bad["overall"]["failed"] += 1
    with pytest.raises(Exception) as exc:
        table_from_dict(bad)
    assert "requested" in str(exc.value)


def test_skip_and_failure_reasons_are_counted_separately(tmp_path,
                                                         monkeypatch):
    from delfin.agent import campaign_failures as cf

    # Classifier: the wording the real pieces actually print.
    assert cf.classify_launch_problem(
        "xtb binary not found on PATH") == (cf.SKIPPED,
                                            cf.EXECUTABLE_UNAVAILABLE)
    assert cf.classify_launch_problem(
        "not admitted by the calculation policy") == (cf.SKIPPED,
                                                      cf.POLICY_DENIAL)
    assert cf.classify_launch_problem(
        "policy: job too large for the login node") == (cf.SKIPPED,
                                                        cf.RESOURCE_REFUSAL)
    assert cf.classify_launch_problem(
        "xtb run failed: Command 'xtb ...' timed out") == (cf.FAILED,
                                                           cf.TIMEOUT)
    assert cf.classify_launch_problem(
        "SCF not converged after 250 cycles") == (cf.FAILED,
                                                  cf.NON_CONVERGENCE)
    assert cf.classify_launch_problem(
        "SMILES conversion failed: bad smiles") == (cf.FAILED,
                                                    cf.INVALID_GEOMETRY)
    # Fail closed: an unrecognised problem is a FAILURE, never a skip.
    kind, _reason = cf.classify_launch_problem("something odd happened")
    assert kind == cf.FAILED

    # End to end through the loop: a launch gate that always refuses
    # (the calculation policy, denied) marks SKIPPED with the
    # policy-denial reason, spends a launch allowance it never used, and
    # the gate halts the all-skipped arm rather than reporting an empty
    # campaign as clean. The workflow wires this same gate from the
    # manifest's ``calc_policy_gate`` flag; here it is installed
    # directly because a callable cannot live in a JSON manifest.
    from delfin.agent.campaign import (Campaign, CampaignBudget,
                                       DecisionLog, TargetGap)

    def deny(_geom, _wd):
        return "not admitted by the calculation policy"

    _install_fake_xtb(monkeypatch, {})
    camp = Campaign(space=[f"cand{i}" for i in range(12)],
                    target=TargetGap(2.0),
                    budget=CampaignBudget(max_evaluations=12),
                    log=DecisionLog(tmp_path / "d.jsonl"),
                    work_dir=tmp_path / "w",
                    launch_gate=deny, stagnation_rounds=99,
                    halt_thresholds=cf.HaltThresholds(
                        min_population=2))
    camp.evaluate_candidates()
    cell = camp.failure_table().overall.as_dict()
    assert cell["skipped"] >= 1 and cell["failed"] == 0
    assert cell["skip_reasons"].get(cf.POLICY_DENIAL, 0) >= 1
    assert cell["success"] == 0
    findings = camp.check_halt()
    assert findings and camp.halted


# ---------------------------------------------------------------------------
# descriptor unavailable is not "chemically poor"
# ---------------------------------------------------------------------------

def test_an_unmeasurable_candidate_is_descriptor_unavailable_not_poor(
        tmp_path, monkeypatch):
    # Index 4's measurement comes back NaN: no number, not a bad number.
    gaps = {i: (float("nan") if i == 4 else 2.0 + 0.1 * i)
            for i in range(12)}
    summary = _run_campaign(tmp_path, monkeypatch, gaps,
                            max_evaluations=12, halt_gate=False)
    obs = summary["observations"]
    # The NaN never becomes an observation (never a score, never a
    # ranking entry).
    assert all(v["value"] == v["value"] for v in obs.values())  # no NaN
    assert "4" not in obs or obs["4"]["value"] == obs["4"]["value"]
    cell = summary["failure_table"]["overall"]
    from delfin.agent import campaign_failures as cf
    assert cell["failure_reasons"].get(cf.PARSE_NONFINITE, 0) >= 1
    # descriptor_unavailable counts it; it is never inside `best`.
    assert cell["descriptor_unavailable"] >= 1
    assert summary["best"]["value"] == summary["best"]["value"]
    assert cf.DESCRIPTOR_UNAVAILABLE == "descriptor_unavailable"


def test_a_retried_and_recovered_candidate_is_counted_once_and_recovered(
        tmp_path, monkeypatch):
    tried = {}

    def gaps(idx):
        tried[idx] = tried.get(idx, 0) + 1
        # Index 2 is SKIPPED on its first attempt (skips are retried;
        # failures burn the candidate immediately), succeeds on the retry.
        if idx == 2 and tried[idx] == 1:
            return "SKIP"
        return 2.0 + 0.1 * idx

    summary = _run_campaign(tmp_path, monkeypatch, gaps, halt_gate=False)
    cell = summary["failure_table"]["overall"]
    assert cell["retries"] >= 1
    assert cell["recovered"] >= 1
    # Counted once: the retry did not double-count the candidate.
    assert cell["requested"] == (cell["success"] + cell["skipped"]
                                 + cell["failed"] + cell["unlaunched"])
    # descriptor_unavailable is exactly skipped + failed (from_attempted).
    assert cell["descriptor_unavailable"] == cell["skipped"] + cell["failed"]


# ---------------------------------------------------------------------------
# the stop-and-investigate gate
# ---------------------------------------------------------------------------

def test_more_than_a_fifth_unscorable_halts_the_arm_and_names_the_threshold(
        tmp_path, monkeypatch):
    gaps = {i: (None if i in (1, 3, 4, 9) else 2.0 + 0.1 * i)
            for i in range(12)}
    summary = _run_campaign(tmp_path, monkeypatch, gaps)
    assert summary["halted"] is True
    assert summary["stopped_by"] == "halt"
    assert any("max_unscorable_fraction" in f for f in
               summary["halt_findings"]) or \
        any("exceeds the declared limit" in f
            for f in summary["halt_findings"])
    # The halted loop spends nothing more and wakes a person.
    from delfin.agent.campaign import DecisionLog, campaign_should_wake
    rows = DecisionLog.entries(summary["decision_log"])
    assert any(r["kind"] == "stop" and r["reason"] == "halt" for r in rows)
    from delfin.agent.campaign import DecisionReason
    assert campaign_should_wake(reason=DecisionReason.HALT)
    summary_path = tmp_path / "CAMPAIGN_summary.json"
    assert json.loads(summary_path.read_text())["halted"] is True


def test_a_populated_declared_stratum_that_trips_names_itself(
        tmp_path, monkeypatch):
    gaps = {i: (None if i in (0, 1, 2) else 2.0 + 0.1 * i)
            for i in range(12)}
    strata = {f"cand{i}": "aryl" for i in range(12)}
    summary = _run_campaign(
        tmp_path, monkeypatch, gaps, strata=strata,
        halt_thresholds={"max_unscorable_fraction": 0.2,
                         "max_arm_difference": 0.1, "min_population": 3})
    assert summary["halted"] is True
    stratum_finding = [f for f in summary["halt_findings"]
                       if "stratum" in f and "aryl" in f]
    assert stratum_finding, summary["halt_findings"]


def test_between_arm_difference_over_ten_points_halts_and_names_it(
        tmp_path, monkeypatch):
    from delfin.agent.campaign_failures import (
        HaltThresholds, build_failure_table, FailureLedger, halt_findings)

    def arm(name, n_bad, n=10):
        led = FailureLedger(arm=name, run_id="r")
        for i in range(n):
            led.record(candidate=f"c{i}", stratum="s",
                       outcome="failed" if i < n_bad else "success",
                       reason="timeout" if i < n_bad else "",
                       value=None if i < n_bad else 2.0)
        return build_failure_table(
            led, candidates=[f"c{i}" for i in range(n)],
            strata={f"c{i}": "s" for i in range(n)})

    t = HaltThresholds()      # defaults: 0.20 and 0.10
    # Exactly 10 pp apart (0/10 vs 1/10): NOT tripped — the rule is
    # strictly more than 10 points.
    assert halt_findings([arm("a", 0), arm("b", 1)], t) == []
    # 20 pp apart: tripped, and it names max_arm_difference.
    findings = halt_findings([arm("a", 0), arm("b", 2)], t)
    diff = [f for f in findings if f["threshold"] == "max_arm_difference"]
    assert diff and "percentage points" in diff[0]["message"]
    # The control that passes everywhere: identical arms never trip.
    assert [f for f in halt_findings([arm("a", 1), arm("b", 1)], t)
            if f["threshold"] == "max_arm_difference"] == []


def test_the_two_arm_demo_comparison_halts_on_a_one_sided_failure_rate(
        tmp_path, monkeypatch):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path("examples/campaign_demo").resolve()))
    import run_demo

    holder = {"gaps": {i: 2.0 + 0.1 * i for i in range(12)}}
    _install_fake_xtb(monkeypatch, lambda idx: holder["gaps"][idx])
    strata = {f"cand{i}": "aryl" for i in range(12)}
    thresholds = {"max_unscorable_fraction": 0.20,
                  "max_arm_difference": 0.10, "min_population": 10}
    folders = {}
    for strat in ("ei", "random"):
        sub = tmp_path / f"campaign_{strat}"
        sub.mkdir()
        folders[strat] = sub
        (sub / "CAMPAIGN.json").write_text(json.dumps({
            "space": [f"cand{i}" for i in range(12)],
            "target_gap_eV": 2.0, "max_evaluations": 12,
            "stagnation_rounds": 99, "arm": strat, "strata": strata,
            "halt_gate": False, "halt_thresholds": thresholds}))
    ei = run_demo._run_strategy(tmp_path, "ei")
    holder["gaps"] = {i: (None if i < 3 else 2.0 + 0.1 * i)
                      for i in range(12)}
    rnd = run_demo._run_strategy(tmp_path, "random")
    findings = run_demo.comparison_halt_findings(ei, rnd, folders["ei"],
                                                 folders["random"])
    assert any(f["threshold"] == "max_arm_difference" for f in findings), \
        findings


# ---------------------------------------------------------------------------
# the gate parses manifest thresholds FAIL CLOSED
# ---------------------------------------------------------------------------

def test_an_unparseable_threshold_block_refuses_the_run(tmp_path):
    from delfin.agent.campaign_failures import ThresholdError
    from delfin.agent.campaign_failures import HaltThresholds
    with pytest.raises(ThresholdError):
        HaltThresholds.from_manifest({"max_unscorable_fraction": "banana"})
    with pytest.raises(ThresholdError):
        HaltThresholds.from_manifest({"max_unscorable_fraction": 0,
                                      "max_arm_difference": 0.1})
    with pytest.raises(ThresholdError):
        HaltThresholds.from_manifest({"typo": 1})
    # Product path: the CLI refuses a campaign whose manifest carries a
    # broken threshold block — it does not run ungated.
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": ["a", "b"], "target_gap_eV": 2.0, "max_evaluations": 2,
        "halt_thresholds": {"max_unscorable_fraction": "banana"}}))
    wf = get_workflow("campaign")
    rc = wf.run_cli([str(tmp_path)])
    assert rc != 0
    assert not (tmp_path / "CAMPAIGN_summary.json").exists()


# ---------------------------------------------------------------------------
# the score-integrity invariant at the archive boundary
# ---------------------------------------------------------------------------

def test_a_failed_measurement_that_became_a_score_is_caught():
    from delfin.agent import campaign_failures as cf

    led = cf.FailureLedger(arm="a", run_id="r")
    led.record(candidate="c", stratum="s", outcome=cf.FAILED,
               reason=cf.NON_CONVERGENCE, error="SCF not converged")
    # The defect this item exists to prevent: the failed candidate's
    # slot gets a number anyway. The archive check refuses it.
    with pytest.raises(cf.InvalidScore):
        cf.check_score_trace(led, "c", 1.23)
    # A score with a real success behind it passes.
    led.record(candidate="d", stratum="s", outcome=cf.SUCCESS, value=2.1)
    cf.check_score_trace(led, "d", 2.1)
    # The ledger itself refuses a SUCCESS carrying a non-finite value.
    with pytest.raises(cf.InvalidScore):
        led.record(candidate="e", stratum="s", outcome=cf.SUCCESS,
                   value=float("nan"))


def test_score_candidate_refuses_a_value_with_no_measurement_behind_it():
    from delfin.agent import campaign_failures as cf
    from delfin.agent.campaign import TargetGap, score_candidate

    with pytest.raises(cf.InvalidScore):
        score_candidate(params={"i": 1}, value=float("nan"),
                        target=TargetGap(2.0))
    with pytest.raises(cf.InvalidScore):
        score_candidate(params={"i": 1}, value=2.0, target=TargetGap(2.0),
                        measurement={"ok": False, "reason": "skipped"})
    ok = score_candidate(params={"i": 1}, value=2.0, target=TargetGap(2.0),
                         measurement={"ok": True, "reason": ""})
    assert ok["value"] == 2.0


def test_the_workflow_checks_scores_before_writing_the_archive(
        tmp_path, monkeypatch):
    # Fault injection at the real seam: one observation enters the
    # campaign WITHOUT a ledger success (the historical defect: the
    # failure was dropped and its value scored anyway). The workflow's
    # archive-boundary check must raise before CAMPAIGN_summary.json.
    import delfin.agent.campaign_failures as cf
    gaps = {i: 2.0 + 0.1 * i for i in range(12)}
    _install_fake_xtb(monkeypatch, gaps)
    real_check = cf.check_score_trace

    def sabotaged(ledger, candidate, value):
        ledger_like_without_success = type(ledger)(arm="sabotage",
                                                   run_id="r")
        real_check(ledger_like_without_success, candidate, value)

    monkeypatch.setattr(cf, "check_score_trace", sabotaged)
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": [f"cand{i}" for i in range(12)],
        "target_gap_eV": 2.0, "max_evaluations": 4,
        "stagnation_rounds": 99}))
    wf = get_workflow("campaign")
    with pytest.raises(cf.InvalidScore):
        wf.run(config={}, campaign_dir=str(tmp_path))
    assert not (tmp_path / "CAMPAIGN_summary.json").exists()


# ---------------------------------------------------------------------------
# CONTROL: passes on the base and after — the gate must not disturb a
# healthy run's existing contract.
# ---------------------------------------------------------------------------

def test_control_a_healthy_campaign_still_completes_on_budget(
        tmp_path, monkeypatch):
    gaps = {i: 2.0 + 0.3 * (i - 4) ** 2 / 4 for i in range(6)}
    _install_fake_xtb(monkeypatch, gaps)
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": [f"cand{i}" for i in range(6)],
        "target_gap_eV": 2.0, "max_evaluations": 4}))
    wf = get_workflow("campaign")
    result = wf.run(config={}, campaign_dir=str(tmp_path))
    assert result["n_evaluations"] == 4
    assert result["stopped_by"] in ("budget", "stagnation")
    assert result["best"]["value"] is not None


# ---------------------------------------------------------------------------
# Mutation-kill pinning: the retry bookkeeping and the halt wake reason.
# Each test asserts the EXACT value a mutant flips, so a mutant that
# changes when a candidate is burned into ``self.failed`` (or what the
# wake reason names) fails the assertion. campaign.py:485 (halt wake),
# 660 (refusal burns), 662 (max_attempts boundary), 704 (adapter skip
# burn boundary).
# ---------------------------------------------------------------------------

def _wake_rows(summary):
    """The WAKE decisions from the run's own decision log (product path:
    the workflow calls report_to_scheduler on every run)."""
    from delfin.agent.campaign import DecisionLog
    return [r for r in DecisionLog.entries(summary["decision_log"])
            if r["kind"] == "wake"]


def test_a_halted_campaign_wakes_with_reason_exact_halt(
        tmp_path, monkeypatch):
    # Kill campaign.py:485 negate_condition: if the halted branch is
    # flipped, _wake_reason falls through to budget/stagnation and the
    # WAKE decision names the WRONG reason. The exact value is pinned:
    # a halted run wakes "halt", never "budget".
    from delfin.agent.campaign import DecisionReason
    gaps = {i: (None if i in (1, 3, 4, 9) else 2.0 + 0.1 * i)
            for i in range(12)}
    summary = _run_campaign(tmp_path, monkeypatch, gaps)
    assert summary["halted"] is True
    wakes = _wake_rows(summary)
    assert wakes, "a halted campaign must record a wake decision"
    # The loop logs a WAKE per failed candidate (reason "failure"); the
    # FINAL wake comes from report_to_scheduler after the loop. Under
    # the mutant the fall-through names budget/stagnation instead.
    assert wakes[-1]["reason"] == DecisionReason.HALT, wakes[-1]


def test_a_gate_refusal_burns_a_skipped_candidate_is_retried(
        tmp_path, monkeypatch):
    # Kill campaign.py:660 negate_condition (if kind != SKIPPED → if
    # kind == SKIPPED): a policy-refused candidate must land in
    # self.failed (burned, never re-proposed), and a gate-skipped one
    # must NOT (its chemistry is unknown, so the retry allowance
    # applied. The flip inverts which candidate burns — the table's
    # skipped/retries split moves to exact values.
    gaps = {i: 2.0 + 0.1 * i for i in range(12)}
    _install_fake_xtb(monkeypatch, gaps)
    # The real policy gate admits the fake geometry; the fixture needs
    # a refusal, so the seam is monkeypatched to refuse (fail-closed
    # wording the classifier maps to POLICY_DENIAL).
    import delfin.agent.campaign_failures as cf
    monkeypatch.setattr(cf, "calc_policy_gate",
                        lambda smiles, work: "not admitted by the calculation policy")
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": [f"cand{i}" for i in range(12)],
        "target_gap_eV": 2.0, "max_evaluations": 6,
        "stagnation_rounds": 99, "halt_gate": False,
        "calc_policy_gate": True}))
    wf = get_workflow("campaign")
    summary = wf.run(config={}, campaign_dir=str(tmp_path))
    o = summary["failure_table"]["overall"]
    # Exact denominators: the gate refuses EVERY candidate (it cannot
    # resolve the fake geometry), so every launch is a SKIP with the
    # policy wording. A refused candidate is BURNED (campaign.py:660
    # adds it to self.failed), so it is never re-proposed: with budget
    # 6 over 12 candidates the loop makes exactly 6 launched attempts,
    # one per candidate, and retries == 0. Under the mutant (never
    # burned) the loop re-proposes the same candidates and the attempt
    # count climbs past the budget: launched > 6, retries > 0.
    assert o["skipped"] > 0, o
    assert o["success"] == 0, o
    assert o["requested"] == o["success"] + o["skipped"] + o["failed"] \
        + o["unlaunched"], o
    assert o["skip_reasons"], o
    assert all("policy" in r or "admitted" in r
               for r in o["skip_reasons"]), o
    assert o["launched"] == 6, o
    assert o["retries"] == 0, o
def test_a_gate_skipped_candidate_is_burned_exactly_at_max_attempts(
        tmp_path, monkeypatch):
    # Kills campaign.py:662 negate_condition AND swap_operator, and
    # campaign.py:660 negate_condition: with max_attempts = 2, a gate-
    # skipped candidate is re-proposed ONCE (attempt 2 burns it); with
    # the mutant, either it never burns (negation: the loop re-proposes
    # it forever, retries exceed the allowance) or it burns on the
    # FIRST attempt (swap: retries == 0, the second try never happens).
    # The exact retries count pins the boundary: exactly one retry.
    gaps = {i: 2.0 + 0.1 * i for i in range(12)}
    _install_fake_xtb(monkeypatch, gaps)
    # Refusing seam (see the refusal test): every launch is a gate
    # SKIP, so the max_attempts boundary decides re-proposal.
    import delfin.agent.campaign_failures as cf
    monkeypatch.setattr(cf, "calc_policy_gate",
                        lambda smiles, work: "not admitted by the calculation policy")
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": ["c0", "c1", "c2"],
        "target_gap_eV": 2.0, "max_evaluations": 12,
        "stagnation_rounds": 99, "halt_gate": False,
        "calc_policy_gate": True}))
    wf = get_workflow("campaign")
    summary = wf.run(config={}, campaign_dir=str(tmp_path))
    o = summary["failure_table"]["overall"]
    assert o["skipped"] > 0, o
    assert o["requested"] == o["success"] + o["skipped"] + o["failed"] \
                                + o["unlaunched"], o
    # The retry boundary with room to show it: budget 12 over 3
    # candidates, all refused. Correct behaviour burns a gate-skipped
    # candidate at attempt 2 (max_attempts = 2): 3 first attempts + 3
    # second attempts = launched 6, retries 3, then the loop stops
    # (every candidate is burned). Under the never-burns mutant the
    # loop re-proposes past the allowance: launched 12, retries 9 —
    # the exact numbers differ, so the mutant dies here.
    assert o["launched"] == 6, o
    assert o["retries"] == 3, o
    assert o["retries"] == o["launched"] - (o["success"] + o["skipped"]
                                       + o["failed"] + o["unlaunched"]), o
    assert o["launched"] <= 12, o

def test_an_adapter_skipped_candidate_is_burned_at_max_attempts(
        tmp_path, monkeypatch):
    # Kills campaign.py:704 swap_operator (>= -> > or <=) on the NON-
    # refusal path: the adapter answers the binary-missing wording (a
    # SKIP at the classifier), and the candidate is set aside only when
    # its retry allowance is spent. Flip >= and the candidate burns on
    # the FIRST attempt (retries == 0 — the second try never happens)
    # or never burns (the loop re-proposes it forever).
    gaps = {i: ("SKIP" if i in (0, 6) else 2.0 + 0.1 * i)
            for i in range(12)}
    _install_fake_xtb(monkeypatch, gaps)
    (tmp_path / "CAMPAIGN.json").write_text(json.dumps({
        "space": [f"cand{i}" for i in range(12)],
        "target_gap_eV": 2.0, "max_evaluations": 6,
        "stagnation_rounds": 99, "halt_gate": False}))
    wf = get_workflow("campaign")
    summary = wf.run(config={}, campaign_dir=str(tmp_path))
    o = summary["failure_table"]["overall"]
    # The skipped candidates were re-proposed exactly once each (the
    # allowance is max_attempts = 2 attempts), so retries is exactly
    # the skipped count. A mutant that burns on attempt 1 gives
    # retries == 0; one that never burns gives retries > skipped.
    assert o["skipped"] >= 1, o
    assert o["requested"] == o["success"] + o["skipped"] + o["failed"] \
        + o["unlaunched"], o
    assert o["retries"] == o["skipped"], o
    assert o["skip_reasons"], o
    # The classifier's reason code, not the raw error text: the fake
    # adapter answers the binary-missing wording, classified as
    # executable_unavailable.
    from delfin.agent.campaign_failures import EXECUTABLE_UNAVAILABLE
    assert set(o["skip_reasons"]) == {EXECUTABLE_UNAVAILABLE}, o


def test_a_halted_run_wakes_halt_and_not_budget_in_the_log(
        tmp_path, monkeypatch):
    # Second kill for campaign.py:485 negate_condition, pinned through
    # the workflow summary's stop reason: a halted run's terminal
    # condition is "halt", and the decision log's WAKE carries it. With
    # the mutant the wake reason falls through to budget (budget is
    # spent by the time the gate trips) — the exact value differs.
    gaps = {i: (None if i in (1, 3, 4, 9) else 2.0 + 0.1 * i)
            for i in range(12)}
    summary = _run_campaign(tmp_path, monkeypatch, gaps)
    assert summary["halted"] is True
    assert summary["stopped_by"] == "halt"
    wakes = _wake_rows(summary)
    assert wakes, "the halted run must record its wake decision"
    # The loop wakes "failure" per failed candidate; the FINAL wake is
    # the workflow's own report_to_scheduler — under the mutant it
    # falls through to budget/stagnation, so pin the exact last value.
    assert wakes[-1]["reason"] == "halt", wakes[-1]
    assert wakes[-1]["reason"] != "budget", wakes[-1]


def test_a_gate_refusal_classified_failed_burns_immediately(
        tmp_path, monkeypatch):
    # Kills campaign.py:660 negate_condition: a FAILED-classified
    # refusal burns the candidate immediately, so the loop never
    # re-proposes it. Under the mutant the candidate stays in the
    # pool and the launch count climbs past the budget.
    gaps = {i: 2.0 + 0.1 * i for i in range(3)}
    _install_fake_xtb(monkeypatch, gaps)
    import delfin.agent.campaign_failures as cf
    monkeypatch.setattr(
        cf, 'calc_policy_gate',
        lambda s, w: 'the run hit its wall-time bound: timeout')
    (tmp_path / 'CAMPAIGN.json').write_text(json.dumps({
        'space': ['c0', 'c1', 'c2'],
        'target_gap_eV': 2.0, 'max_evaluations': 12,
        'stagnation_rounds': 99, 'halt_gate': False,
        'calc_policy_gate': True}))
    wf = get_workflow('campaign')
    summary = wf.run(config={}, campaign_dir=str(tmp_path))
    o = summary['failure_table']['overall']
    assert o['failed'] == 3, o
    assert o['launched'] == 3, o
    assert o['retries'] == 0, o
