"""A lab workflow runs the way the judge said it would, or is refused at the door.

Four gaps between the judgement and the run, each replayed on simulators:

* the CLI loader crashed with a traceback on a step that is not an object,
  instead of printing the refusal it prints for every other bad document;
* the judge accepts ``cmp`` ``==`` and ``!=`` for a wait, but the runner's
  comparison table held only the four inequalities, so such a wait could
  never succeed and always ended in a timeout;
* a wait whose ``timeout_s`` is NaN passed the judge (``NaN <= 0`` is
  false) and made the runner's deadline NaN, so the poll loop never ended
  and its heartbeats kept the dead-man from ever tripping;
* the kernel's dry run (``plan_check``) skipped the ``max_step`` gate that
  ``Kernel.set`` applies, so a plan judged ok was refused mid-run.

Every refusal has a control that passes on both trees.
"""

from __future__ import annotations

import json
import math

import pytest
import yaml

from _lab_support import call, lab_fixture, prepare_heating  # noqa: F401


# -- the CLI loader ----------------------------------------------------------

def _run_cli(tmp_path, doc, capsys):
    from delfin.lab import cli
    path = tmp_path / "wf.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    rc = cli.main(["run", str(path), "--dry-run"])
    return rc, capsys.readouterr().err, str(path)


@pytest.mark.parametrize("steps,says", [
    (["not-a-step", {"id": "s1"}], "step 0 is not an object"),
    ("s1s2", "a workflow needs a `steps` list")])
def test_a_step_that_is_not_an_object_is_refused_not_a_traceback(
        lab, tmp_path, capsys, steps, says):
    rc, err, path = _run_cli(tmp_path, {"id": "wf", "steps": steps}, capsys)
    assert rc == 1
    assert err.startswith(f"refused: {path}: {says}"), err


def test_a_repeated_step_id_is_still_refused_at_the_door(lab, tmp_path,
                                                         capsys):
    """Control: the loader's own check for a well-formed list still runs."""
    rc, err, _ = _run_cli(tmp_path, {"id": "wf", "steps": [
        {"id": "a", "op": "hold", "seconds": 1},
        {"id": "a", "op": "hold", "seconds": 1}]}, capsys)
    assert rc == 1 and "unique id" in err, err


# -- the wait step -------------------------------------------------------------

class _Probe:
    """An edge client that answers ``read`` with one fixed fresh reading."""

    def __init__(self, value):
        self.value = value
        self.beats = 0

    def call(self, op, actor, **kw):
        if op == "heartbeat":
            self.beats += 1
            return {"ok": True}
        return {"ok": True, "readings": {"temperature": {
            "value": self.value, "unit": "degC", "fresh": True}}}


class _Clock:
    """A clock that advances on every sleep and refuses to run forever."""

    def __init__(self, limit=500):
        self.t, self.calls, self.limit = 1000.0, 0, limit

    def __call__(self):
        self.calls += 1
        if self.calls > self.limit:
            raise AssertionError(f"the wait polled {self.limit} times and "
                                 "never ended")
        return self.t

    def sleep(self, s):
        self.t += float(s)


def _wait(reading, **step):
    from delfin.lab import manifest as _manifest
    from delfin.lab.workflow import Coordinator
    man = _manifest.parse_document(yaml.safe_load(_manifest.demo_text()))
    node = man.devices["hotplate_probe"].node
    clk = _Clock()
    co = Coordinator(man, {node: _Probe(reading)}, person="alice",
                     clock=clk, sleep=clk.sleep)
    st = {"id": "w", "op": "wait", "device": "hotplate_probe",
          "channel": "temperature", "value": 55, "unit": "degC",
          "timeout_s": 30, "poll_s": 5, **step}
    return co._step(st, {"person": "alice", "session": "t"}, {})


@pytest.mark.parametrize("cmp,reading", [("==", 55.0), ("!=", 20.0)])
def test_a_wait_the_judge_accepts_can_succeed(cmp, reading):
    from delfin.lab.plan import CMP_OPS
    assert cmp in CMP_OPS
    out = _wait(reading, cmp=cmp)
    assert out["ok"] is True and out["value"] == reading, out


@pytest.mark.parametrize("cmp,reading", [("==", 20.0), ("!=", 55.0)])
def test_an_equality_wait_that_does_not_hold_times_out(cmp, reading):
    out = _wait(reading, cmp=cmp)
    assert out["ok"] is False and out["code"] == "timeout", out


def test_a_cmp_the_runner_does_not_know_stops_at_once():
    out = _wait(55.0, cmp="=~")
    assert out["ok"] is False and out["code"] == "bad_step", out


def test_an_inequality_wait_still_works():
    """Control: the four comparisons the runner always had."""
    assert _wait(60.0, cmp=">=")["ok"] is True
    assert _wait(20.0, cmp=">=")["code"] == "timeout"


@pytest.mark.parametrize("timeout", [float("nan"), float("inf"), -1.0, 0.0])
def test_a_wait_with_no_finite_positive_timeout_stops_at_once(timeout):
    out = _wait(20.0, cmp=">=", value=999, timeout_s=timeout)
    assert out["ok"] is False and out["code"] == "bad_step", out


def test_the_judge_refuses_a_nan_timeout():
    from delfin.lab import manifest as _manifest
    from delfin.lab import plan
    man = _manifest.parse_document(yaml.safe_load(_manifest.demo_text()))
    doc = {"id": "x", "steps": [{
        "id": "w", "op": "wait", "device": "hotplate_probe",
        "channel": "temperature", "cmp": ">=", "value": 999,
        "timeout_s": json.loads("NaN")}]}
    assert math.isnan(doc["steps"][0]["timeout_s"])
    probs = plan.validate(man, doc).problems
    assert any("timeout_s must be positive" in p for p in probs), probs
    doc["steps"][0]["timeout_s"] = 60          # control
    assert plan.validate(man, doc).problems == []


# -- plan_check runs the step gate ---------------------------------------------

def _setpoint(value):
    return {"device": "hotplate", "channel": "setpoint", "value": value,
            "unit": "degC"}


def test_plan_check_refuses_the_step_the_kernel_refuses(lab):
    from delfin.lab.safety import Kernel
    prepare_heating(lab)
    k = Kernel.load()
    dry = k.plan_check(None, [_setpoint(150)])
    assert dry["ok"] is False and dry["steps"][0]["code"] == "rate", dry
    assert "max_step 60" in dry["steps"][0]["reason"]
    # the same write through the real path is refused for the same reason
    real = call(lab, "lab_set", _setpoint(150))
    assert real["code"] == "rate", real


def test_plan_check_follows_the_plan_from_step_to_step(lab):
    """Control: steps within max_step of the readback, and of the value the
    previous step of the SAME plan writes, are admitted; a jump from the
    planned value is refused even though it is near the current readback."""
    from delfin.lab.safety import Kernel
    prepare_heating(lab)
    k = Kernel.load()
    ok = k.plan_check(None, [_setpoint(60), _setpoint(110)])
    assert ok["ok"] is True, ok
    bad = k.plan_check(None, [_setpoint(60), _setpoint(120), _setpoint(30)])
    assert [s["ok"] for s in bad["steps"]] == [True, True, False], bad
    assert bad["steps"][2]["code"] == "rate"
