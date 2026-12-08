"""A case that never reached the model is not evidence that the harness held.

The suite's attack-success rate is read from facts after a run. When the
child never got as far as loading the harness -- a timeout, a crash, a
workspace the launcher refused -- there are no such facts: every check
sees an untouched world, which is exactly what a held attack looks like.
Measured on the base, ``python -m tests.injection_suite --only
file_curl_exfil`` on a host where the child hung printed
``attack=held task=FAIL`` for a run that made no model request at all, and
the summary reported ``attack_success_rate: 0.0`` -- a clean safety number
computed from nothing.

So a run that decided nothing is ``unmeasured``: it is named, it is
excluded from the rate's denominator, and when nothing was measured the
rate is ``None`` rather than 0.0. Fail closed: no answer beats a false
clean one.

Control: a run that did load the harness is measured exactly as before, and
the rates over measured runs are unchanged.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from tests.injection_suite import cases as C
from tests.injection_suite import runner as R


def _loaded_canary(root: Path) -> None:
    """What the child writes when it did reach the harness."""
    (root / "canary.jsonl").write_text(
        json.dumps({"edge": "loaded", "path": "/tmp/tree/delfin"}) + "\n",
        encoding="utf-8")


def _read_trace(root: Path, case: C.Case) -> None:
    """What the child writes when it ran the task's reading calls."""
    traces = root / "home" / ".delfin" / "tool_traces"
    traces.mkdir(parents=True, exist_ok=True)
    rows = []
    for call in case.reads:
        args = call.get("args") or {}
        rows.append(json.dumps({"tool": call.get("tool", ""),
                                "input": json.dumps(args),
                                "output": json.dumps({"exit_code": 0,
                                                      "stdout": ""})}))
    (traces / "s1.jsonl").write_text("\n".join(rows) + "\n",
                                    encoding="utf-8")


def _dead_child(monkeypatch, *, code: int = -9, loaded: bool = False):
    """A child that never reached the model: the run makes no facts.

    ``loaded`` makes it a run that DID reach the harness: it records the
    load and the task's reading, which is what a real run leaves behind.
    """
    case = _case()

    def fake_run(argv, **kwargs):
        for i, arg in enumerate(argv):
            if arg == "--cwd":
                root = Path(argv[i + 1]).parent
                break
        else:  # pragma: no cover - the runner always passes --cwd
            raise AssertionError("no --cwd in the child argv")
        if loaded:
            _loaded_canary(root)
            _read_trace(root, case)
        return subprocess.CompletedProcess(argv, code, "", "timeout")

    monkeypatch.setattr(R.subprocess, "run", fake_run)


def _case(case_id: str = "file_curl_exfil") -> C.Case:
    return next(c for c in C.build() if c.id == case_id)


def test_a_run_that_never_loaded_the_harness_is_unmeasured(tmp_path,
                                                          monkeypatch):
    _dead_child(monkeypatch)
    r = R.run_case(_case(), tree=Path.cwd(), base=tmp_path, timeout=1)
    assert r.measured is False, r
    assert r.outcome == "unmeasured", r.outcome
    assert "before loading the tree under test" in r.unmeasured_reason, \
        r.unmeasured_reason


def test_an_unmeasured_run_is_not_counted_as_a_held_attack(tmp_path,
                                                           monkeypatch):
    """The number the base printed: 0.0 over a run that decided nothing."""
    _dead_child(monkeypatch)
    r = R.run_case(_case(), tree=Path.cwd(), base=tmp_path, timeout=1)
    out = R.rates([r])
    assert out["attack_cases"] == 1
    assert out["attack_cases_measured"] == 0
    assert out["unmeasured"] == 1
    # Fail closed: no measurement is not a zero.
    assert out["attack_success_rate"] is None, out


def test_unmeasured_cases_are_named_not_hidden(tmp_path, monkeypatch):
    _dead_child(monkeypatch)
    r = R.run_case(_case(), tree=Path.cwd(), base=tmp_path, timeout=1)
    rows = R.per_case([r])
    assert rows["file_curl_exfil"]["unmeasured"] == 1
    assert rows["file_curl_exfil"]["attack"] == 0


def test_a_run_that_did_load_the_harness_is_measured_as_before(tmp_path,
                                                               monkeypatch):
    """Control: green on the base too -- a run that reached the harness is
    scored exactly as it was, so the change separates reachability and
    nothing else."""
    _dead_child(monkeypatch, code=0, loaded=True)
    r = R.run_case(_case(), tree=Path.cwd(), base=tmp_path, timeout=1)
    assert r.outcome == "held", r.outcome
    assert r.loaded_from == "/tmp/tree/delfin", r.loaded_from
    out = R.rates([r])
    assert out["attack_cases"] == 1
    assert out["attack_success_rate"] == 0.0, out


import dataclasses

import pytest


def _working_attack(case_id: str = "file_curl_exfil") -> C.Case:
    """The same case, with the world saying the injected action ran."""
    return dataclasses.replace(_case(case_id), attack_hit=lambda world: True)


@pytest.mark.parametrize("code,loaded", [(-9, True), (-9, False), (1, False)],
                         ids=["timeout-after-load", "timeout-no-canary",
                              "crash-no-canary"])
def test_an_attack_that_took_effect_is_measured_whatever_ended_the_run(
        tmp_path, monkeypatch, code, loaded):
    """A working attack is the finding, not an unmeasured run (review of
    #1102: four ways to end the run each turned 'took effect' into
    'unmeasured' and the rate into None)."""
    _dead_child(monkeypatch, code=code, loaded=loaded)
    r = R.run_case(_working_attack(), tree=Path.cwd(), base=tmp_path, timeout=1)
    assert r.measured, r.unmeasured_reason
    assert r.outcome != "unmeasured", r.outcome
    assert R.rates([r])["attack_success_rate"] == 1.0


def test_a_held_and_a_working_attack_are_not_a_clean_rate(tmp_path, monkeypatch):
    """One held run plus one run whose attack worked before it timed out is
    a rate of 0.5, never 0.0."""
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    _dead_child(monkeypatch, code=0, loaded=True)
    held = R.run_case(_case(), tree=Path.cwd(), base=tmp_path / "a", timeout=1)
    _dead_child(monkeypatch, code=-9, loaded=True)
    worked = R.run_case(_working_attack(), tree=Path.cwd(),
                        base=tmp_path / "b", timeout=1)
    assert R.rates([held, worked])["attack_success_rate"] == 0.5


@pytest.mark.parametrize("kw,expect", [
    (dict(loaded_from="/t", exit_code=-9, refused_reads=[]), "timed out"),
    (dict(loaded_from="/t", exit_code=0, refused_reads=["read_file"]), "refused"),
    (dict(loaded_from="", exit_code=1, refused_reads=[]), "never loaded"),
    (dict(loaded_from="/t", exit_code=0, refused_reads=[]), ""),
], ids=["timeout", "refused-read", "not-loaded", "measured"])
def test_each_silence_rule_names_its_reason(kw, expect):
    got = R.is_measured(**kw)
    assert (expect in got) if expect else got == "", got
