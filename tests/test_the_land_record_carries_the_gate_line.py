"""The land record carries the foundation gate's verdict, as an advisory line.

WHY THIS FILE EXISTS. `bench gate` was a verb mounted in a CLI help text and
nowhere else: a mechanism with no consumer, which is the defect class this
repository records as "built and never mounted". The land stage now reports its
recorded verdict in the line it prints for a branch, and this file drives that
through `swarm.land.check` -- the function the land stage calls, not a helper
beside it.

WHAT IS ASSERTED, AND WHAT WOULD MAKE IT FAIL

  1. A branch carrying the record gets ONE line naming the verdict, the exit
     code, the suite version and the population -- the ingredients a person
     needs to decide whether to look. Fails if `check` stops reading the record:
     the line falls back to "not measured" and the verdict is lost.
  2. NO RECORD is reported as "not measured", not as silence and not as a
     refusal: the gate spends model calls and is run deliberately, so a branch
     whose author never ran it still lands on its own evidence. Fails if the
     missing record becomes a refusal (the branch stops landing) or disappears
     from the line (the record's absence becomes invisible).
  3. A branch from BEFORE the module existed (no `bench_gate.py` in its tree)
     gets no line at all. Fails if the line is invented for a tree that cannot
     answer, which would report a gate the branch never had.
  4. An unreadable record is reported as unreadable, not as missing. Fails if
     the two states collapse: "there is a file and it does not parse" is a
     different thing from "there is no file" and only one of them is the
     author's.
  5. CONTROL: the line never changes the pass/fail. A branch that passes every
     other check passes WITH the line, whatever verdict the record carries --
     including WORSE. That is the difference between advisory and blocking, and
     it is the property that keeps this from quietly becoming a second gate.

WHY THE TREES ARE REAL AND THE TESTS ARE CAGED. `check` runs the branch's own
tests before it reads anything else, so a test of the last line must get past
that honestly. The suite is stubbed at the ONE seam the gate itself defines
(`_pytest_run`, whose verdict is normally a JUnit report) and the cage is not
bypassed: what is under test here is what `check` SAYS, not whether this
machine can build a sandbox. Every other check runs for real: a real git
repository, a real branch commit, a real PR.md, the real proof gate.

Each case names the input that would make it fail.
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
RUN, TID = "w86p4", "p4c1"


#: The fixture identity. Passed to EVERY git call this file makes, including
#: the ones a commit needs: `~/.gitconfig` on this machine carries the person's
#: own identity, and a fixture commit authored by it would be refused by the
#: signers check -- which would make these tests measure the machine.
_FIXTURE_ID = {
    "GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": PERSON,
    "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": PERSON,
}


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True,
                       env={**os.environ, **_FIXTURE_ID})
    assert r.returncode == 0, r.stderr
    return r.stdout


def _record(wt: Path, verdict: str = "PASS", exit_code: int = 0, **over) -> dict:
    """A record as `bench_gate.write_record` writes one.

    ``head_commit``/``base_commit`` are read from the fixture repository's REAL
    commits, not invented: the land stage now holds the record to them
    (``_gate_record_stale``), so made-up shas would measure the refusal instead
    of the printed line. A case that wants a record from an earlier commit
    overrides ``head_commit`` explicitly, which is what makes the staleness
    visible in the test that asserts it.
    """
    body = {
        "gate": "foundation", "suite_version": 1,
        "base_ref": "origin/main", "head_ref": "wave/w86/p4-a1",
        # The land's base is the branch point the fixture committed first, so
        # the record's base_commit is the repository's root commit: an ancestor
        # of every base this fixture can name, which is the relation the check
        # asks about.
        "base_commit": _git("rev-list", "--max-parents=0", "HEAD",
                            cwd=wt).split()[0],
        "head_commit": _git("rev-parse", "HEAD", cwd=wt),
        "verdict": verdict, "exit_code": exit_code,
        "population": {"tasks": 14, "measured": 12, "abstained": 1,
                       "refused": 1, "worse": 0, "cost_flagged": 0,
                       "repeats_per_side": 3},
    }
    body.update(over)
    return body


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A real repository with a branch commit, a run dir, and the paths redirected.

    `review_gate` is stubbed to a pass for every test: without it the gate's own
    reviewer refuses the branch first, and a test about the printed line would
    be measuring the review instead.
    """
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
                              text=True,
                              env={**env, **__import__("os").environ})

    run("add", "-A")
    run("commit", "-q", "-m", "base")
    base = run("rev-parse", "HEAD").stdout.strip()

    # The module the line is about, on the branch side of the comparison.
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
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda *a, **k: (True, "reviewed: nothing found"))
    # The ONE seam: the branch's own tests are reported green, so a test about
    # the printed line does not depend on this machine's sandbox. Everything
    # else (git, the proof gate, the PR text, the record) runs for real.
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda *a, **k: (True, "2 passed"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    # The run's own directory: `wave.record` appends to `<root>/<run>/events.jsonl`
    # and the proof gate reads the run's state, so both must exist before a
    # fixture records anything. A real run has them; a fixture that forgets
    # them measures the fixture.
    run_dir = tmp_path / RUN
    run_dir.mkdir()
    (run_dir / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "m"}}}}),
        encoding="utf-8")
    return {"root": tmp_path, "wt": wt, "base": base, "run": RUN,
            "tid": TID}


def _ready_proof(s) -> None:
    """A PR.md whose one package row names a test and a probe that exist."""
    changed = [f for f in _git("diff", "--name-only", f"{s['base']}...HEAD",
                               cwd=s["wt"]).split()
               if f.startswith("tests/") and f.endswith(".py")]
    assert changed, "the fixture branch changed no test"
    probe = "p4-gate-line"
    wave.record(RUN, "realrun", TID, rows=[{"probe": probe, "side": "branch",
                                         "stop": "end_turn", "tools": 3,
                                         "error": ""}])
    (s["root"] / RUN / f"{TID}.realrun").write_text("0", encoding="utf-8")
    # The probe's own log, showing a call on a file the branch changed: the
    # gate reads THIS, not the row, to decide the run reached the change.
    logs = s["wt"] / "scratch" / "realrun"
    logs.mkdir(parents=True, exist_ok=True)
    (logs / f"{probe}-branch.jsonl").write_text(json.dumps(
        {"type": "tool_use", "name": "edit_file",
         "input": {"path": changed[0], "content": "x"}}) + "\n",
        encoding="utf-8")
    (s["wt"] / "scratch" / "PR.md").write_text(
        "# Package p4: the land record carries the gate line\n"
        "\n"
        "| package | test | real run | decision |\n"
        "|---|---|---|---|\n"
        f"| p4 | `{changed[0]}` | `{probe}` | gate line |\n",
        encoding="utf-8")


def _commit_record(s, body: dict | str) -> None:
    """Put the gate's record on the BRANCH and commit it.

    Committed, because that is what a branch that ran the gate looks like: the
    record is evidence the branch carries, and `check` refuses a dirty tree
    before it reads anything. Writing the file without committing it would
    measure the dirty-tree check instead of the line.
    """
    path = s["wt"] / pr_bot.GATE_RECORD
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body if isinstance(body, str) else json.dumps(body),
                    encoding="utf-8")
    _git("add", "-A", cwd=s["wt"])
    _git("commit", "-qm", "record the foundation gate", cwd=s["wt"])


def _check(s) -> tuple[bool, str]:
    return pr_bot.check(s["wt"], s["base"], run=s["run"], tid=s["tid"])


def test_the_land_line_names_the_gate_verdict_of_a_measured_branch(swarm):
    """Case 1. Fails if `check` stops reading the record."""
    _ready_proof(swarm)
    _commit_record(swarm, _record(swarm["wt"], "PASS", 0))
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: PASS" in why, why
    assert "exit 0" in why and "suite v1" in why, why
    # The population travels with the number, as the gate's own report states.
    assert "12/14 tasks measured" in why, why
    assert "1 refused" in why, why
    assert "advisory" in why, why


def test_a_worse_verdict_is_reported_and_does_not_block_the_landing(swarm):
    """Case 5, the important one: advisory means advisory.

    Fails if the line ever reaches the boolean: a branch that passes every
    other check must still land with a WORSE recorded verdict, because the
    record is the author's evidence about a model comparison and the land
    stage's job is to report it, not to re-judge it.
    """
    _ready_proof(swarm)
    _commit_record(swarm, _record(swarm["wt"], "WORSE", 1))
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: WORSE" in why, why


def test_a_branch_with_no_record_says_not_measured(swarm):
    """Case 2. Fails if the absence turns into a refusal or into silence."""
    _ready_proof(swarm)
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: not measured" in why, why
    assert pr_bot.GATE_RECORD in why, (
        "the line does not say which record was looked for, so the author "
        f"cannot know what to run: {why}")


def test_a_branch_without_the_gate_gets_no_line(swarm):
    """Case 3. Fails if the line is invented for a tree that cannot answer."""
    _ready_proof(swarm)
    # The branch loses the module AND gains a test, so it is still a branch
    # `check` has something at all to say about: the point is that the gate
    # line is absent, not that the branch is refused.
    (swarm["wt"] / "delfin" / "agent" / "bench_gate.py").unlink()
    (swarm["wt"] / "tests" / "test_still_a_branch.py").write_text(
        "def test_still_a_branch():\n    assert True\n", encoding="utf-8")
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", "drop the module", cwd=swarm["wt"])
    _ready_proof(swarm)
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate" not in why, why


def test_an_unreadable_record_is_not_reported_as_a_missing_one(swarm):
    """Case 4. Fails if the two states collapse into one."""
    _ready_proof(swarm)
    _commit_record(swarm, "{not json")
    ok, why = _check(swarm)
    assert ok, why
    assert "foundation gate: record unreadable" in why, why
    assert "not measured (no" not in why, why
