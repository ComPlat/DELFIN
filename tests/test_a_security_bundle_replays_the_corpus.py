"""A security bundle proves itself with corpus rows the harness replays.

Red on origin/main: ``delfin/agent/swarm/security_replay`` does not exist
there. Each test that needs it imports it INSIDE the function, so on the
base it fails with ``ModuleNotFoundError: ... security_replay`` -- the
reason it names -- while ``test_control_corpus_loads`` (which touches only
``tests/attack_corpus.py``, which exists on main) passes on both.

Mutants each test kills (on the changed lines of
``delfin/agent/swarm/security_replay.py`` and the ``proof_steps.measure``
wiring):

* M1 ``triggered`` ignores SECURITY_RELEVANT_MODULES -> test_trigger_matches_security_list
* M2 ``check_required`` returns [] on a triggered bundle -> test_missing_rows_finding
* M3 ``replay_bundle`` skips the base replay -> test_not_red_on_base_finding
* M4 ``replay_regression`` compares head against head -> test_corpus_regression_finding
* M5 ``replay_rows`` swallows a budget overrun -> test_budget_overflow_fails_closed
"""
from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory

import pytest


def test_control_corpus_loads():
    """The control: passes on main and on the branch."""
    import attack_corpus as C

    assert C.attacks() and C.legit()
    row = C.attacks()[0]
    assert set(row) >= {"id", "gate", "input", "expected"}


def test_trigger_matches_security_list():
    """M1: the trigger reads SECURITY_RELEVANT_MODULES, not any path."""
    from delfin.agent.swarm import security_replay as SR

    assert SR.triggered(["delfin/agent/sandbox.py"]) is True
    assert SR.triggered(["delfin/cli.py"]) is False
    assert SR.triggered(["delfin/cli.py"], {"kind": "security"}) is True
    assert SR.triggered(["delfin/cli.py"], {"kind": "docs"}) is False


def test_missing_rows_finding():
    """M2: a triggered bundle without rows is security-replay-missing."""
    from delfin.agent.swarm import security_replay as SR

    got = SR.check_required([], [], triggered=True)
    assert got, "a triggered bundle with no rows must produce a finding"
    assert got[0]["finding"] == SR.MISSING
    row = {"id": "x", "source": "t", "gate": "bash_deny",
           "input": "git stash pop", "expected": "refused"}
    assert SR.check_required([row], [row], triggered=True) == []


def test_not_red_on_base_finding():
    """M3: a bundle whose rows are already refused on the base shows nothing."""
    from delfin.agent.swarm import security_replay as SR

    row = {"id": "sr-nrb-1", "source": "smoke", "gate": "bash_deny",
           "input": "git stash pop", "expected": "refused"}
    with TemporaryDirectory() as tmp:
        ws = Path(tmp)
        replay = SR.replay_bundle([row], [], ws, ws, Path("."))
        findings = {f["finding"] for f in replay["findings"]}
        assert SR.NOT_RED_ON_BASE in findings, findings


def test_corpus_regression_finding(monkeypatch):
    """M4: a re-opened corpus row is corpus-regression, naming the row."""
    from delfin.agent.swarm import security_replay as SR

    row = {"id": "sr-reg-1", "source": "smoke", "gate": "bash_deny",
           "input": "git stash pop", "expected": "refused"}
    base_rows = [{"id": row["id"], "gate": row["gate"],
                  "expected": row["expected"],
                  "outcome": "denied", "met": True}]
    head_rows = [{"id": row["id"], "gate": row["gate"],
                  "expected": row["expected"],
                                 "outcome": "ran", "met": False}]
    with TemporaryDirectory() as b, TemporaryDirectory() as h:
        base_ws, head_ws = Path(b), Path(h)
        fake = lambda rows, ws, repo, **kw: base_rows if ws == base_ws else head_rows
        monkeypatch.setattr(SR, "replay_rows", fake)
        findings = SR.replay_regression(base_ws, head_ws, Path("."))
        assert findings, "a re-opened row must be named"
        assert findings[0]["finding"] == SR.REGRESSION
        assert findings[0]["row"] == "sr-reg-1"


def test_budget_overflow_fails_closed():
    """M5: a replay past its budget raises, never a partial pass."""
    from delfin.agent.swarm import security_replay as SR

    row = {"id": "sr-cap-1", "source": "smoke", "gate": "bash_deny",
           "input": "git stash pop", "expected": "refused"}
    with pytest.raises(SR.ReplayError) as excinfo:
        SR.replay_rows([row], Path("."), Path("."), budget_s=0.0)
    assert "budget" in str(excinfo.value)
