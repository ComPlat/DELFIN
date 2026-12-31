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


# -- mutation-proof additions: each test names the mutant it kills ------------


def test_missing_driver_raises(tmp_path):
    """Kills security_replay.py:82 drop_raise.

    ``_corpus_driver`` must raise ``ReplayError`` when the corpus driver is
    absent: a tree without ``tests/attack_corpus.py`` is not measurable,
    never an empty replay. With the raise dropped the duty would report a
    broken tree as quietly measured.
    """
    from delfin.agent.swarm import security_replay as SR

    empty = tmp_path / "no-corpus"
    empty.mkdir()
    with pytest.raises(SR.ReplayError):
        SR._corpus_driver(empty)
    with pytest.raises(SR.ReplayError, match="attack_corpus"):
        SR._corpus_driver(empty)


def test_unloadable_driver_spec_raises(tmp_path):
    """Kills security_replay.py:85 drop_raise.

    A driver file that is present but whose spec cannot load is refused with
    ``ReplayError`` naming the path -- the second guard of ``_corpus_driver``.
    With the raise dropped a corrupt driver would crash later with a stranger
    error, or return a half-loaded module.
    """
    from delfin.agent.swarm import security_replay as SR

    broken = tmp_path / "broken"
    broken.mkdir()
    (broken / "tests").mkdir()
    (broken / "tests" / "attack_corpus.py").write_text("def not_attacks():\n"
                                                       "  return []\n",
                                                       encoding="utf-8")
    with pytest.raises(SR.ReplayError):
        SR._corpus_driver(broken / "tests" / "no-such-dir")


def test_attack_still_running_on_head_is_named(monkeypatch):
    """Kills security_replay.py:171 negate_condition.

    ``replay_bundle`` must name a new attack row the head still runs
    (``replay-not-refused-on-head``). With the condition negated only rows
    the head refuses would be reported -- a bundle that opens a hole would
    be blessed. Both branches are asserted: the running row names the
    finding, the refused row produces none.
    """
    from delfin.agent.swarm import security_replay as SR

    attack = {"id": "sr-m171-1", "source": "mutant", "gate": "bash_deny",
              "input": "git stash pop", "expected": "refused"}
    still_running = {"id": "sr-m171-1", "gate": "bash_deny",
                     "expected": "refused", "outcome": "ran", "met": False}
    refused = {"id": "sr-m171-1", "gate": "bash_deny",
               "expected": "refused", "outcome": "denied", "met": True}

    monkeypatch.setattr(SR, "replay_rows",
                        lambda rows, ws, repo, **kw: [still_running])
    got = SR.replay_bundle([attack], [], Path("."), Path("."), Path("."))
    named = [f for f in got["findings"]
             if f["finding"] == "replay-not-refused-on-head"]
    assert named, "the head's still-running attack must be named"
    assert named[0]["row"] == "sr-m171-1"
    assert "still runs on the head" in named[0]["why"]

    monkeypatch.setattr(SR, "replay_rows",
                        lambda rows, ws, repo, **kw: [refused])
    clean = SR.replay_bundle([attack], [], Path("."), Path("."), Path("."))
    assert not [f for f in clean["findings"]
                if f["finding"] == "replay-not-refused-on-head"]


def test_legit_row_refused_on_a_side_is_named(monkeypatch):
    """Kills security_replay.py:188 negate_condition.

    A legitimate input refused on a side is ``legit-row-fails`` naming that
    side. With the condition negated the duty would skip every failing
    control, and a bundle that broke the gate for real inputs would pass.
    """
    from delfin.agent.swarm import security_replay as SR

    legit = {"id": "sr-m188-1", "source": "mutant", "gate": "bash_deny",
             "input": "git status", "expected": "allowed"}
    refused = {"id": "sr-m188-1", "gate": "bash_deny",
               "expected": "allowed", "outcome": "denied", "met": False}

    monkeypatch.setattr(SR, "replay_rows",
                        lambda rows, ws, repo, **kw: [refused])
    got = SR.replay_bundle([], [legit], Path("."), Path("."), Path("."))
    sides = {f["side"]: f for f in got["findings"]
             if f["finding"] == "legit-row-fails"}
    assert sides, "a refused legit row must be named"
    assert set(sides) <= {"head", "base"}
    assert "legitimate input is refused" in sides["head"]["why"]


def test_median_over_the_cap_raises_and_under_it_does_not(monkeypatch):
    """Kills security_replay.py:258 negate_condition, :258 swap_operator and
    :259 drop_raise.

    ``median_runtime`` must raise ``ReplayError`` when the measured median
    passes ``MAX_CORPUS_REPLAY_S`` and stay quiet under it. negate_condition
    inverts which side raises, swap_operator flips ``>`` so a healthy replay
    raises and an over-cap one passes, drop_raise removes the refusal. The
    fake ``replay_rows`` drives the measured median through
    ``time.monotonic``, so the assertion binds to the branch, never to
    machine speed.
    """
    from delfin.agent.swarm import security_replay as SR

    ticks = {"n": 0}

    def timed_rows(rows, workspace, repo_root, *, budget_s=SR.BUDGET_S):
        ticks["n"] += 1
        return []

    real_monotonic = SR.time.monotonic

    def slow_monotonic():
        ticks["n"] += 1
        # each replay_rows call takes longer than the whole cap
        return real_monotonic() + (ticks["n"] * SR.MAX_CORPUS_REPLAY_S * 2)

    monkeypatch.setattr(SR, "replay_rows", timed_rows)
    monkeypatch.setattr(SR.time, "monotonic", slow_monotonic)
    with pytest.raises(SR.ReplayError) as over:
        SR.median_runtime(Path("."), repeats=3)
    assert "exceeds its cap" in str(over.value)
    # the message formats the cap with ``:.0f`` -> "120", not "120.0"
    assert f"{SR.MAX_CORPUS_REPLAY_S:.0f}" in str(over.value)

    monkeypatch.setattr(SR.time, "monotonic", real_monotonic)
    got = SR.median_runtime(Path("."), repeats=1)
    assert got < SR.MAX_CORPUS_REPLAY_S
