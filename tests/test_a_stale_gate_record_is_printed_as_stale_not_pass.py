"""A gate record is a verdict on the commit it measured, or it is stale.

THE DEFECT THIS CLOSES, MEASURED. ``test-evidence/foundation-gate.json`` lives
in the member's own worktree, and the land stage printed its verdict as one
advisory line. Nothing compared the record with the tree it was read from, so a
member could write the file by hand -- ``{"verdict": "PASS", "exit_code": 0}``
-- and the land stage printed ``foundation gate: PASS`` for a branch whose
commit no model had ever looked at. The record carried ``head_commit`` and
``base_commit`` and the reader used neither.

WHAT THIS ASSERTS, AND WHAT WOULD MAKE IT FAIL

  1. A record measured on THIS branch is reported with its verdict, and the
     line now names the commit it was measured at -- so a reader can check the
     claim instead of taking it.
  2. A record naming an EARLIER commit of this branch, with product code
     committed after it, is printed as ``stale (measured <sha>)`` and its
     verdict does not appear. This is case (b) of the prediction: on the base
     it prints ``foundation gate: PASS`` straight from the stale file.
  3. A record measured against a base this land is not using is stale too: a
     comparison against some other baseline says nothing about this branch's
     standing against ``origin/main``.
  4. A record with no commit fields at all -- the hand-written shape, and the
     shape every pre-field record has -- is stale, not a verdict. This is the
     cheapest way to write a fake record, so it is the one that must not pass.
  5. CONTROL, which passes on the base: a branch with NO record still says
     "not measured" rather than becoming a refusal. The advisory contract is
     unchanged; what changed is what counts as a measurement.

WHY THE TREES ARE REAL. `swarm.land.check` -- the function the land stage calls
-- runs the branch's own tests first and reads git state throughout, so these
tests build a real repository with real commits and drive `check` itself. The
branch suite is stubbed at the ONE seam the gate defines for it
(`land._pytest_run`), and the independent reviewer is stubbed for the same
reason: the subject here is the gate-record line, not this machine's sandbox.
Every other check (git, the proof table, the record itself) runs for real.

The record is COMMITTED in these fixtures, because that is what a branch that
ran the gate looks like, and because the staleness rule counts the commits
between the measured one and HEAD -- an uncommitted record would measure the
dirty-tree refusal instead.

NO MODEL IS CALLED and nothing here skips on what this machine has.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
RUN, TID = "w136gf1", "gf1s4"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True,
                       env={**os.environ, "GIT_AUTHOR_NAME": "person",
                            "GIT_AUTHOR_EMAIL": PERSON,
                            "GIT_COMMITTER_NAME": "person",
                            "GIT_COMMITTER_EMAIL": PERSON})
    assert r.returncode == 0, r.stderr
    return r.stdout


def _record(wt: Path, verdict: str = "PASS", exit_code: int = 0, **over) -> dict:
    """A record as `bench_gate.write_record` writes one, with real shas."""
    body = {
        "gate": "foundation", "suite_version": 1,
        "base_ref": "origin/main", "head_ref": "wave/w136/gf1-s4",
        "base_commit": _git("rev-list", "--max-parents=0", "HEAD", cwd=wt)
                        .split()[0],
        "head_commit": _git("rev-parse", "HEAD", cwd=wt),
        "verdict": verdict, "exit_code": exit_code,
        "population": {"tasks": 14, "measured": 14, "abstained": 0,
                       "refused": 0, "worse": 0, "cost_flagged": 0,
                       "repeats_per_side": 3},
    }
    body.update(over)
    return body


def _ready_proof(wt: Path, base: str) -> None:
    """A PR.md whose one package row names a test and a probe that exist."""
    changed = [f for f in _git("diff", "--name-only", f"{base}...HEAD",
                               cwd=wt).split()
               if f.startswith("tests/") and f.endswith(".py")]
    assert changed, "the fixture branch changed no test"
    probe = "gf1-s4-stale-record"
    wave.record(RUN, "realrun", TID,
                rows=[{"probe": probe, "side": "branch", "stop": "end_turn",
                       "tools": 3, "error": ""}])
    (wave.root() / RUN / f"{TID}.realrun").write_text("0", encoding="utf-8")
    logs = wt / "scratch" / "realrun"
    logs.mkdir(parents=True, exist_ok=True)
    (logs / f"{probe}-branch.jsonl").write_text(json.dumps(
        {"type": "tool_use", "name": "edit_file",
         "input": {"path": changed[0], "content": "x"}}) + "\n",
        encoding="utf-8")
    (wt / "scratch" / "PR.md").write_text(
        "# Package gf1: the gate record is bound to its commit\n"
        "\n"
        "| package | test | real run | decision |\n"
        "|---|---|---|---|\n"
        f"| gf1 | `{changed[0]}` | `{probe}` | stale records refused |\n",
        encoding="utf-8")


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    (wt / "test-evidence").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path)}
    _git("init", "-q", cwd=wt)
    (wt / "tests" / "test_already_passing.py").write_text(
        "def test_already_passing():\n    assert True\n", encoding="utf-8")

    def run(*a):
        return subprocess.run(["git", *a], cwd=wt, capture_output=True,
                              text=True, env={**env, **os.environ})

    run("add", "-A")
    run("commit", "-q", "-m", "base")
    base = run("rev-parse", "HEAD").stdout.strip()

    (wt / "delfin" / "agent").mkdir(parents=True)
    (wt / "delfin" / "agent" / "bench_gate.py").write_text(
        "# the gate, as the branch carries it\n", encoding="utf-8")
    (wt / "tests" / "test_the_change.py").write_text(
        "def test_the_change():\n    assert 1 + 1 == 2\n", encoding="utf-8")
    run("add", "-A")
    run("commit", "-q", "-m", "the change")

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda *a, **k: (True, "2 passed"))
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda *a, **k: (True, "reviewed: nothing found"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    run_dir = tmp_path / RUN
    run_dir.mkdir()
    (run_dir / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "m"}}}}),
        encoding="utf-8")
    return {"root": tmp_path, "wt": wt, "base": base, "run": RUN, "tid": TID}


def _commit_record(s, body) -> None:
    path = s["wt"] / pr_bot.GATE_RECORD
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body if isinstance(body, str) else json.dumps(body),
                    encoding="utf-8")
    _git("add", "-A", cwd=s["wt"])
    _git("commit", "-qm", "record the foundation gate", cwd=s["wt"])


def _check(s):
    return pr_bot.check(s["wt"], s["base"], run=s["run"], tid=s["tid"])


def test_a_record_measured_here_is_reported_with_the_commit_it_was_measured_at(
        swarm):
    """Case 1. Fails if the line stops naming the measured commit."""
    _ready_proof(swarm["wt"], swarm["base"])
    body = _record(swarm["wt"], "PASS", 0)
    _commit_record(swarm, body)
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: PASS" in why, why
    assert body["head_commit"][:12] in why, (
        "the line does not say which commit the verdict was measured at, so "
        f"a reader cannot check it: {why}")


def test_a_record_from_an_earlier_commit_is_stale_not_a_verdict(swarm):
    """Case 2, THE DEFECT. On the base this line reads ``foundation gate: PASS``
    from a record whose commit the branch has since moved past."""
    _ready_proof(swarm["wt"], swarm["base"])
    measured = _git("rev-parse", "HEAD", cwd=swarm["wt"])
    body = _record(swarm["wt"], "PASS", 0, head_commit=measured)
    # Product code lands AFTER the gate supposedly measured: the verdict is
    # about code this branch is not.
    (swarm["wt"] / "delfin" / "agent" / "later.py").write_text(
        "# written after the gate ran\n", encoding="utf-8")
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", "product code after the measurement", cwd=swarm["wt"])
    # The record itself is committed too, which is how a branch carries it.
    _commit_record(swarm, body)

    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: stale" in why, (
        "a record measured on an earlier commit was reported as a verdict on "
        f"this one: {why}")
    assert measured[:12] in why, (
        f"the stale line does not name the sha it was measured at: {why}")
    assert "foundation gate: PASS" not in why, why


def test_a_record_measured_against_another_base_is_stale(swarm):
    """Case 3. Fails if ``base_commit`` is carried but never compared."""
    _ready_proof(swarm["wt"], swarm["base"])
    # A commit that EXISTS but is not an ancestor of the branch's base: built
    # from the same tree on a detached line, so it is a real commit object the
    # record can name and the ancestry question has a definite answer.
    tree = _git("rev-parse", "HEAD^{tree}", cwd=swarm["wt"]).strip()
    elsewhere = _git("commit-tree", tree, "-m", "an unrelated baseline",
                     cwd=swarm["wt"]).strip()
    body = _record(swarm["wt"], "PASS", 0, base_commit=elsewhere)
    _commit_record(swarm, body)
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: stale" in why, why
    assert elsewhere[:12] in why, why
    assert "foundation gate: PASS" not in why, why


def test_a_hand_written_record_with_no_commits_is_stale(swarm):
    """Case 4. The cheapest fake: a verdict and nothing that ties it to a
    tree. Fails if a record without commit fields is trusted."""
    _ready_proof(swarm["wt"], swarm["base"])
    _commit_record(swarm, {"gate": "foundation", "suite_version": 1,
                           "verdict": "PASS", "exit_code": 0,
                           "population": {"tasks": 14, "measured": 14}})
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: stale" in why, why
    assert "foundation gate: PASS" not in why, why
    assert "head_commit" in why, why


def test_control_a_branch_with_no_record_still_says_not_measured(swarm):
    """Case 5, which passes on the base too. Fails if the staleness rule turned
    the advisory line into a refusal for branches that never ran the gate."""
    _ready_proof(swarm["wt"], swarm["base"])
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: not measured" in why, why
