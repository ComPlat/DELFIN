"""The foundation gate cannot be weakened in place.

Review of #1042 (2026-12-05), each measured:
1. Renaming product code INTO ``scratch/`` left a stale gate record looking
   fresh: git's rename detection listed only the new path, which the filter
   allows.
2. The pin compared task ids only: a task kept its id while its ``verify``
   became trivial and the gate still loaded it.
3. A branch could remove a pinned task and its pin entry in one diff; nothing
   compared the pin with the base's.
4. The unattended posture refusals failed open when the posture could not be
   read.
"""
from __future__ import annotations

import dataclasses
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import bench_gate, security_posture
from delfin.agent.swarm import land


def _git(*args, cwd):
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}
    return subprocess.run(["git", *args], cwd=cwd, check=True,
                          capture_output=True, text=True, env=env).stdout.strip()


@pytest.fixture
def repo(tmp_path):
    _git("init", "-q", "-b", "main", cwd=tmp_path)
    (tmp_path / "delfin").mkdir()
    (tmp_path / "delfin" / "core.py").write_text("x = 1\n" * 20)
    _git("add", ".", cwd=tmp_path)
    _git("commit", "-q", "-m", "base", cwd=tmp_path)
    return tmp_path


def test_a_rename_into_scratch_makes_the_record_stale(repo):
    """Red on the branch before: the record measured at X still read fresh."""
    measured = _git("rev-parse", "HEAD", cwd=repo)
    (repo / "scratch").mkdir()
    _git("mv", "delfin/core.py", "scratch/core.py", cwd=repo)
    (repo / "test-evidence").mkdir()
    (repo / land.GATE_RECORD).write_text("{}")
    _git("add", ".", cwd=repo)
    _git("commit", "-q", "-m", "move + record", cwd=repo)
    why = land._gate_record_stale(repo, "main", {"head_commit": measured,
                                                "base_commit": measured})
    assert "delfin/core.py" in why, why


def test_a_record_naming_no_commit_id_is_stale_and_never_reaches_git(repo):
    head = _git("rev-parse", "HEAD", cwd=repo)
    for bad in ("HEAD~1", "--output=/tmp/x", "main"):
        assert "not a commit id" in land._gate_record_stale(
            repo, "main", {"head_commit": bad, "base_commit": head})
    assert land._gate_record_stale(
        repo, "main", {"head_commit": head, "base_commit": head}) == ""


def test_a_task_that_keeps_its_id_but_asks_less_is_refused(monkeypatch):
    """Red on the branch before: only the id set was compared."""
    tasks = bench_gate.load_suite()
    weak = [dataclasses.replace(t, verify="") if i == 0 else t
            for i, t in enumerate(tasks)]
    assert bench_gate.pinned_refusal(tasks, bench_gate.SUITE_VERSION) == ""
    why = bench_gate.pinned_refusal(weak, bench_gate.SUITE_VERSION)
    assert "SUITE_DIGEST" in why, why


def test_a_checker_script_edited_in_place_is_refused(monkeypatch, tmp_path):
    tasks = bench_gate.load_suite()
    script = next(n for t in tasks for n in (getattr(t, "verify", ""),) if n)
    copy = tmp_path / "accept"
    copy.mkdir()
    for p in bench_gate._ACCEPT_DIR.iterdir():
        if p.is_file():
            (copy / p.name).write_bytes(p.read_bytes())
    (copy / Path(script).name).write_text("raise SystemExit(0)\n")
    monkeypatch.setattr(bench_gate, "_ACCEPT_DIR", copy)
    assert "SUITE_DIGEST" in bench_gate.pinned_refusal(
        tasks, bench_gate.SUITE_VERSION)


def test_a_branch_that_shrinks_the_pin_may_not_land(repo):
    pin = Path(repo / land._PIN_FILE)
    pin.parent.mkdir(parents=True, exist_ok=True)
    body = ('SUITE_TASKS: tuple[str, ...] = (\n    "fdn_a",\n    "fdn_b",\n)\n')
    pin.write_text(body)
    _git("add", ".", cwd=repo)
    _git("commit", "-q", "-m", "pin", cwd=repo)
    _git("branch", "base", cwd=repo)
    pin.write_text(body.replace('    "fdn_b",\n', ""))
    _git("commit", "-qam", "drop fdn_b", cwd=repo)
    why = land._foundation_pin_shrunk(repo, "base", [land._PIN_FILE])
    assert "fdn_b" in why, why
    assert land._foundation_pin_shrunk(repo, "base", ["delfin/core.py"]) == ""


def test_an_unreadable_posture_refuses_an_unattended_start(monkeypatch):
    """Red on the branch before: both refusals returned "" on an error."""
    def broken(*a, **k):
        raise OSError("audit chain unreadable")
    monkeypatch.setattr(security_posture, "posture", broken)
    assert "could not be verified" in security_posture.start_refusal(
        unattended=True, source="schedule")
    assert "could not be verified" in security_posture.cage_demand_refusal(
        who="door", unattended=True)
