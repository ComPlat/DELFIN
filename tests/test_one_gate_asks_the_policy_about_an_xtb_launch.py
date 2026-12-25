"""One gate asks the calculation policy about an xTB launch.

The question "may this xTB run start without a dialog?" had two bodies:
``delfin/chemdarwin/cli.py::_policy_gate`` for the oracle and
``delfin/agent/campaign_failures.py::calc_policy_gate`` for the campaign
loop. The duplication census measured them as one clone cluster of 75
units, and the two copies did not agree:

* the campaign copy judged a line WITHOUT the ``timeout`` wrapper the
  launch actually carries, so it asked about a command that is not the
  one that runs;
* its refusal text did not name the policy, and
  :func:`classify_launch_problem` reads an unrecognised text as a FAILED
  candidate -- a resource refusal ("too many cores for a login node")
  burned the candidate as if its measurement had been attempted;
* it resolved the candidate SMILES as a path, so the policy answered
  "input c1ccccc1 does not exist" for every candidate.

These tests hold the one function, its two callers, and the three
differences above.
"""
from __future__ import annotations

import importlib
from pathlib import Path
from types import SimpleNamespace

import pytest


def _module(name: str):
    """The module, or a failure that names it (a collection error is no verdict)."""
    try:
        return importlib.import_module(name)
    except ImportError as exc:  # pragma: no cover - names the reason
        pytest.fail(f"{name} could not be imported: {exc}")


def _policy():
    """The policy module and the one gate that asks it about an xTB launch.

    The gate is its own module because the policy module sits at its size
    ceiling; the policy module is returned beside it because that is where
    ``judge_command`` lives, which these tests stand in for.
    """
    policy = _module("delfin.agent.calc_policy")
    gate = getattr(_module("delfin.agent.xtb_launch_gate"),
                   "judge_xtb_launch", None)
    if gate is None:
        raise AssertionError(
            "delfin.agent.xtb_launch_gate.judge_xtb_launch does not exist: the "
            "xTB launch question is still asked by a copy inside each caller")
    return policy, gate


def _callers():
    """The two wrappers that ask the question."""
    cli = _module("delfin.chemdarwin.cli")
    failures = _module("delfin.agent.campaign_failures")
    return cli._policy_gate, failures.calc_policy_gate


def _geometry(tmp_path):
    """A real file, because a line with no input file is not judged."""
    path = tmp_path / "candidate.xyz"
    path.write_text("3\n\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.93 0.0 -0.24\n")
    return path


def test_both_callers_ask_the_one_shared_function(tmp_path, monkeypatch):
    """Neither caller carries a second body of the question."""
    _policy()                      # the gate exists, or this fails by name
    gate_module = _module("delfin.agent.xtb_launch_gate")
    asked = []
    monkeypatch.setattr(gate_module, "judge_xtb_launch",
                        lambda geometry, work_dir, **kw: asked.append(
                            (str(geometry), kw)) or "")
    chemdarwin_gate, campaign_gate = _callers()
    geometry = _geometry(tmp_path)
    assert chemdarwin_gate(geometry, tmp_path) == ""
    assert campaign_gate("c1ccccc1", tmp_path) == ""
    assert [row[0] for row in asked] == [str(geometry), "c1ccccc1"]


def test_the_judged_line_is_the_line_that_runs(tmp_path, monkeypatch):
    """The oracle launches under a wall limit, so the judged line carries it.

    The campaign's pre-check has no wrapper of its own to declare, and
    says so by passing none -- the difference the two copies had by
    accident is now a parameter.
    """
    policy, _gate = _policy()
    from delfin.agent.chemdarwin.oracle import XTB_WALL_LIMIT_S
    segments = []

    def fake_judge(segs, cwd, allowed, **kw):
        segments.extend(segs)
        return SimpleNamespace(calculation=True, admit=True, reason="")

    monkeypatch.setattr(policy, "judge_command", fake_judge)
    chemdarwin_gate, campaign_gate = _callers()
    geometry = _geometry(tmp_path)
    assert chemdarwin_gate(geometry, tmp_path) == ""
    assert campaign_gate(geometry, tmp_path) == ""
    assert len(segments) == 2
    assert segments[0].startswith(f"timeout {XTB_WALL_LIMIT_S} xtb ")
    assert segments[1].startswith("xtb ")
    for segment in segments:
        assert str(geometry.resolve()) in segment
        assert "--chrg 0 --uhf 0" in segment


def test_a_candidate_with_no_geometry_file_is_not_judged_at_all(tmp_path,
                                                                monkeypatch):
    """The campaign hands the gate a SMILES: there is nothing to judge yet.

    With no input file no calculation starts, and the measurement's own
    answer is the one the caller needs. Asking anyway resolved the SMILES
    as a path and answered "input does not exist" for every candidate.
    """
    policy, gate = _policy()

    def never(*args, **kwargs):
        raise AssertionError("the policy was asked about a line with no input")

    monkeypatch.setattr(policy, "judge_command", never)
    assert gate("c1ccccc1", tmp_path) == ""
    assert gate(tmp_path / "not-written-yet.xyz", tmp_path) == ""


def test_a_refusal_names_the_policy_so_a_resource_limit_is_not_a_failure(
        tmp_path, monkeypatch):
    """A refused launch is a SKIP with its reason, not a burned candidate."""
    policy, gate = _policy()
    failures = _module("delfin.agent.campaign_failures")
    monkeypatch.setattr(policy, "judge_command",
                        lambda *a, **k: SimpleNamespace(
                            calculation=True, admit=False,
                            reason="too many cores for a login node"))
    refusal = gate(_geometry(tmp_path), tmp_path)
    assert refusal == ("the calculation policy refused: too many cores "
                       "for a login node")
    assert failures.classify_launch_problem(refusal) == (
        failures.SKIPPED, failures.RESOURCE_REFUSAL)
    # Why the text says who refused: the bare reason is read as a measurement
    # that was attempted and came back unreadable, which burns the candidate.
    assert failures.classify_launch_problem("too many cores for a login node") \
        == (failures.FAILED, failures.PARSE_NONFINITE)


def test_an_unanswerable_question_is_a_refusal(tmp_path, monkeypatch):
    """Fail closed: an error while asking admits nothing."""
    policy, gate = _policy()

    def boom(*args, **kwargs):
        raise RuntimeError("the policy module fell over")

    monkeypatch.setattr(policy, "judge_command", boom)
    refusal = gate(_geometry(tmp_path), tmp_path)
    assert refusal.startswith("the calculation policy could not be asked:")
    assert "fell over" in refusal


def test_an_unrecognised_line_is_refused_even_when_nothing_objects(
        tmp_path, monkeypatch):
    """``calculation=False`` is not an admission: it is a line the policy
    did not recognise AS a calculation, and the gate exists because that
    is what the bare ``delfin chemdarwin run`` command line looks like."""
    policy, gate = _policy()
    monkeypatch.setattr(policy, "judge_command",
                        lambda *a, **k: SimpleNamespace(
                            calculation=False, admit=True, reason=""))
    assert gate(_geometry(tmp_path), tmp_path) == (
        "not admitted by the calculation policy")


def test_an_admitted_launch_returns_the_empty_string(tmp_path, monkeypatch):
    """The admitting answer is "", because the callers treat text as refusal."""
    policy, gate = _policy()
    monkeypatch.setattr(policy, "judge_command",
                        lambda *a, **k: SimpleNamespace(
                            calculation=True, admit=True, reason=""))
    assert gate(_geometry(tmp_path), tmp_path) == ""


def test_control_the_policy_module_still_answers_about_a_command():
    """The control: this holds on main too, so a red run above is the gate.

    It names nothing this change adds: ``judge_command`` is the policy's own
    entry point, and ``delfin/agent/campaign_failures.py`` does not exist on
    main at all, which is why the classifier cannot be the control here.
    """
    policy = _module("delfin.agent.calc_policy")
    assert callable(policy.judge_command)
    verdict = policy.judge_command(["xtb --version"], Path.cwd(),
                                   lambda _seg: True)
    assert verdict.calculation is False
