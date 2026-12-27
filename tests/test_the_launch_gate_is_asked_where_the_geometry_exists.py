"""The launch gate is asked where the geometry exists.

An independent review found the campaign's pre-launch gate asking about
the candidate SMILES only. A SMILES is no file, and the one launch gate
(delfin.agent.xtb_launch_gate.judge_xtb_launch) admits what is not a file
by design, so a policy that denies every calculation still let the
campaign write a geometry and run the adapter: calc_policy_gate was a flag
that changed nothing.

The fake chemistry seam is the one the campaign tests already install, so
no binary runs and there is no second copy of it here.
"""
from pathlib import Path

from test_a_failed_measurement_never_becomes_a_score import _install_fake_xtb

from delfin.agent import campaign_failures as cf
from delfin.agent.campaign import Campaign, CampaignBudget, DecisionLog, TargetGap

SPACE = ("CCO", "CCN", "CCC")


def _campaign(tmp_path, gate):
    """One campaign over three candidates, driven by *gate*."""
    return Campaign(space=list(SPACE), target=TargetGap(2.0),
                    budget=CampaignBudget(max_evaluations=3),
                    log=DecisionLog(tmp_path / "decisions.jsonl"),
                    work_dir=tmp_path / "work",
                    launch_gate=gate, stagnation_rounds=99)


def test_a_policy_that_refuses_the_launch_stops_the_adapter(tmp_path,
                                                            monkeypatch):
    """A refusal at the geometry is a skip, and the adapter never runs.

    The gate here answers like the real one: it admits anything that is not
    a file (the SMILES) and refuses the geometry. On the base the adapter
    ran for every candidate and the campaign recorded successes.
    """
    asked = []

    def gate(target, _work_dir):
        path = Path(str(target))
        asked.append(path)
        if path.is_file():
            return "not admitted by the calculation policy"
        return ""

    calls = _install_fake_xtb(monkeypatch, {i: 2.0 for i in range(len(SPACE))})
    camp = _campaign(tmp_path, gate)
    camp.evaluate_candidates()

    assert calls["n"] == 0, "the adapter ran after the policy refused"
    assert any(path.name == "geometry.xyz" for path in asked), (
        "the gate was never asked about the geometry the adapter would run")
    cell = camp.failure_table().overall.as_dict()
    assert cell["success"] == 0
    assert cell["failed"] == 0
    assert cell["skip_reasons"].get(cf.POLICY_DENIAL, 0) >= 1
    assert camp.observations == {}


def test_control_an_admitting_policy_still_measures(tmp_path, monkeypatch):
    """Control: the second question does not block an admitted launch.

    Same campaign, same seam, a gate that admits everything -- the adapter
    runs and the values become observations. Passes before and after.
    """
    seen = []

    def gate(target, _work_dir):
        seen.append(Path(str(target)))
        return ""

    calls = _install_fake_xtb(monkeypatch, {i: 2.0 for i in range(len(SPACE))})
    camp = _campaign(tmp_path, gate)
    camp.evaluate_candidates()

    assert calls["n"] >= 1
    assert camp.observations
    cell = camp.failure_table().overall.as_dict()
    assert cell["success"] >= 1
    assert seen, "the gate was not consulted at all"


def test_control_no_gate_at_all_leaves_the_loop_as_it_was(tmp_path,
                                                          monkeypatch):
    """Control: without a launch gate nothing new is asked or refused."""
    calls = _install_fake_xtb(monkeypatch, {i: 2.0 for i in range(len(SPACE))})
    camp = Campaign(space=list(SPACE), target=TargetGap(2.0),
                    budget=CampaignBudget(max_evaluations=3),
                    log=DecisionLog(tmp_path / "decisions.jsonl"),
                    work_dir=tmp_path / "work", stagnation_rounds=99)
    camp.evaluate_candidates()
    assert calls["n"] >= 1
    assert camp.failure_table().overall.as_dict()["success"] >= 1
