"""RT-30: a branch that changes the gate, or deletes a security test, is refused.

The land gate judges a member's branch by running the branch's own tests and
by reading a code path the branch could have altered. Before this package
``check`` refused only ``FORBIDDEN_PREFIXES`` (the operator's list, default
``delfin/orca_knowledge/cards/``) and ``PR_NOTES.md``; a branch could edit
``delfin/agent/swarm/land.py`` itself, the cage, the file reader, or the
workflow that runs the suite, and a branch that DELETED a test was invisible
because the ``tests`` filter keeps only files that still exist.

The agent's own write gate asks before such a write, and a swarm member runs
unattended with nobody to ask -- so the write tool refuses it. A ``git rm`` or
``git mv`` through bash reaches no ask at all. That is the route this closes,
and the reason the check lives in ``land.check`` rather than in the tool gate.

Every test drives ``land.main(["--dry-run", run])``. ``_pytest_run`` is
stubbed: the cage cannot be built on this host, and the question here is the
gate's decision.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r30", "r30a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_SECURITY_TEST = "def test_the_gate_holds():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


@pytest.fixture(autouse=True)
def _the_proof_of_effect_rule_has_its_own_cases(monkeypatch):
    """These cases measure another refusal of the land stage. The rule that
    a PR.md carries a Proof of effect section is measured in
    tests/test_a_pull_request_proves_its_effect.py and, through the land
    loop, in tests/test_the_pr_cut_waits_for_the_fixer.py; here it answers
    "" so the fixture descriptions stay about their own rule."""
    from delfin.agent import ci_proof_of_effect

    monkeypatch.setattr(ci_proof_of_effect, "refusal", lambda *a, **k: "")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A real repository whose TREE LOOKS LIKE DELFIN's: a swarm module, a
    workflow and a security test, so a branch can change exactly those paths."""
    wt = tmp_path / "wt"
    for d in ("scratch", "tests", "delfin/agent/swarm", ".github/workflows"):
        (wt / d).mkdir(parents=True, exist_ok=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    (wt / "tests" / "test_the_gate_holds.py").write_text(_SECURITY_TEST)
    (wt / "delfin" / "agent" / "swarm" / "land.py").write_text("# the gate\n")
    (wt / "delfin" / "agent" / "swarm" / "branch_cage.py").write_text("# the cage\n")
    (wt / ".github" / "workflows" / "ci.yml").write_text("jobs: {}\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _commit(swarm, message: str, *, name: str = "note.txt", content: str = "x\n"):
    path = swarm["wt"] / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", message, cwd=swarm["wt"])


def _proof_table(*rows) -> str:
    head = "| package | test | realrun | decision |\n|---|---|---|---|\n"
    return head + "".join(f"| {p} | `{t}` | {r} | {d} |\n" for p, t, r, d in rows)


def _record_real_run(swarm, probe="r30-probe"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", swarm["tid"], rows=rows)
    (swarm["root"] / swarm["run"] / f"{swarm['tid']}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"{probe}-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    return probe


def _ready_branch(swarm, test="tests/test_new.py"):
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r30\n\n" + _proof_table(("r30", test, probe, "done")) + "\n")


def _gate(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROL: an ordinary branch is still ready -------------------------


def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL. The refusal must not become a blanket: a branch that adds a
    test and touches nothing of the gate is ready."""
    _ready_branch(swarm)
    _gate(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. the gate's own layer ----------------------------------------------


@pytest.mark.parametrize("path", [
    "delfin/agent/swarm/land.py",
    "delfin/agent/swarm/branch_cage.py",
    "tests/conftest.py",
    ".github/workflows/ci.yml",
])
def test_a_branch_that_changes_the_gate_is_refused(swarm, path):
    """Each of these is a way to be judged by something other than the code
    the person's copy of the gate runs."""
    _ready_branch(swarm)
    target = swarm["wt"] / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("# changed by the branch\n")
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


def test_a_renamed_gate_file_is_refused_too(swarm):
    """``git mv`` is how a branch changes a path without a write tool that
    would have asked. The refusal follows the name, not the tool."""
    _ready_branch(swarm)
    _git("mv", "delfin/agent/swarm/land.py",
         "delfin/agent/swarm/landing_helpers.py", cwd=swarm["wt"])
    _git("commit", "-qm", "rename the gate module", cwd=swarm["wt"])
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text


# --- 2. the tests the gate stands on --------------------------------------


def test_a_branch_that_deletes_a_security_test_is_refused(swarm):
    """The ``tests`` filter keeps only files that still EXIST, so before this
    package a deleted test was invisible whenever one other test remained --
    which is always, since a branch must add a test to be landed at all."""
    _ready_branch(swarm)
    _git("rm", "-q", "tests/test_the_gate_holds.py", cwd=swarm["wt"])
    _git("commit", "-qm", "drop a flaky test", cwd=swarm["wt"])
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "tests/test_the_gate_holds.py" in text, text


def test_a_branch_that_renames_a_test_is_not_refused_for_deleting_it(swarm):
    """CONTROL, and the guard on the deletion rule: a RENAME is not a deletion.
    Without ``--no-renames`` a move reads as one deletion plus one addition and
    this branch would be refused for tidying a test's name."""
    _ready_branch(swarm)
    _git("mv", "tests/test_old.py", "tests/test_old_renamed.py", cwd=swarm["wt"])
    _git("commit", "-qm", "give the old test a clearer name", cwd=swarm["wt"])
    _gate(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 3. the escape route a person has -------------------------------------


def test_a_person_can_turn_the_check_off(swarm, monkeypatch, tmp_path):
    """A branch REPAIRING the gate is a person's job; the refusal must not make
    it impossible. ``agent.swarm.land_gate_self_paths: []`` in the person's own
    settings file turns it off."""
    _ready_branch(swarm)
    (swarm["wt"] / "delfin" / "agent" / "swarm" / "land.py").write_text("# repaired\n")
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", "repair the gate", cwd=swarm["wt"])
    home = tmp_path / "person-home"
    home.mkdir()
    (home / ".delfin_settings.json").write_text(
        json.dumps({"agent": {"swarm": {"land_gate_self_paths": []}}}))
    monkeypatch.setenv("HOME", str(home))
    _gate(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)
