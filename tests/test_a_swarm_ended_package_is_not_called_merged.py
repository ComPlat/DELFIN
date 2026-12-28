"""A package whose members all ended is 'ended' unless the branch merged.

PACKAGE v5-swarm-triage, finding F3 (``delfin/agent/swarm/status.py``).

On origin/main ``_phase_of`` maps any package with a member health of
``ended`` to the phase ``merged`` -- but ``ended`` only says the member's
session is gone (it crashed, hit its time limit, or finished). Nothing
checks that the member's branch was merged, so the dashboard reports a
package as landed when it is not.

The contract after the fix: a package whose members all ended reads
``ended``; it reads ``merged`` only when git verifies every member branch
carries work that is contained in the base. Driven through the product
entry point ``delfin-agent swarm status`` and through ``collect_status``.
"""
from __future__ import annotations

import subprocess
import time

import pytest
import yaml

from delfin.agent import cli_swarm
from delfin.agent.swarm import job
from delfin.agent.swarm import status as swarm_status


def _git(repo, *args: str) -> str:
    return subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
         "-c", "commit.gpgsign=false", *args],
        cwd=repo, check=True, capture_output=True, text=True).stdout


@pytest.fixture()
def repo(tmp_path):
    r = tmp_path / "repo"
    r.mkdir()
    _git(r, "init", "-q", "-b", "main")
    _git(r, "config", "user.name", "t")
    _git(r, "config", "user.email", "t@example.org")
    (r / "README").write_text("x\n")
    _git(r, "add", "README")
    _git(r, "commit", "-qm", "init")
    return r


def _spec() -> dict:
    return {"goal": "Live test", "packages": [
        {"name": "notes", "owned": ["notes/**"], "task": "Write one line"}]}


def _text(spec: dict) -> str:
    return yaml.safe_dump(spec, sort_keys=False)


def _job_row(repo, *, phase="running") -> dict:
    now = time.time()
    return {"job": "4242", "goal": "Live test", "repo": str(repo),
            "members": ["notes-builder"], "state": "RUNNING", "node": "n7",
            "progress": {"job": "4242", "node": "n7", "phase": phase,
                         "run": "swarm-4242", "started": ["notes-builder"],
                         "started_at": {"notes-builder": now}, "at": now}}


@pytest.fixture()
def sessions(monkeypatch):
    monkeypatch.setattr("delfin.agent.session_health.collect",
                        lambda settings=None, with_git=True: [])
    return []


def _phase(repo) -> str:
    report = swarm_status.collect_status(
        _spec(), jobs=[_job_row(repo, phase="ended")])
    assert swarm_status.validate_report(report) == [], report
    return report["packages"][0]["phase"]


def test_an_ended_member_on_an_unmerged_branch_is_ended_not_merged(
        repo, sessions):
    """The builder's session is gone, its branch never merged: the package
    is not 'merged'."""
    _git(repo, "branch", "swarm/notes-builder")
    _git(repo, "checkout", "-q", "swarm/notes-builder")
    (repo / "notes.txt").write_text("one line\n")
    _git(repo, "add", "notes.txt")
    _git(repo, "commit", "-qm", "work")
    _git(repo, "checkout", "-q", "main")
    assert _phase(repo) == "ended"


def test_a_branch_with_no_work_is_not_merged(repo, sessions):
    """A member that ended before committing has nothing landed."""
    _git(repo, "branch", "swarm/notes-builder")
    assert _phase(repo) == "ended"


def test_a_branch_verified_merged_reads_merged(repo, sessions):
    """The control that passes on both sides: a branch whose commit IS in
    the base reads 'merged'; the branch carries work, so the verify path
    is exercised."""
    _git(repo, "checkout", "-q", "-b", "swarm/notes-builder")
    (repo / "notes.txt").write_text("one line\n")
    _git(repo, "add", "notes.txt")
    _git(repo, "commit", "-qm", "work")
    _git(repo, "checkout", "-q", "main")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge", "swarm/notes-builder")
    # The exact merge evidence the fix reads: _package_merged verifies the
    # branch through git, not the member's health, and the phase follows it.
    assert swarm_status._package_merged(
        str(repo), [{"health": "ended", "name": "notes-builder"}]) is True
    assert _phase(repo) == "merged"


def test_a_fast_forward_merged_branch_reads_merged(repo, sessions):
    """The swarm's own `git merge swarm/<pkg>-builder` fast-forwards when
    main has not moved: the branch tip then equals the base tip, and the
    branch still carries work that landed."""
    _git(repo, "checkout", "-q", "-b", "swarm/notes-builder")
    (repo / "notes.txt").write_text("one line\n")
    _git(repo, "add", "notes.txt")
    _git(repo, "commit", "-qm", "work")
    _git(repo, "checkout", "-q", "main")
    _git(repo, "merge", "-q", "--ff-only", "swarm/notes-builder")
    assert _phase(repo) == "merged"


def test_the_cli_reports_ended_for_an_unmerged_ended_member(
        repo, sessions, monkeypatch, capsys):
    """Through the CLI verb a person runs."""
    _git(repo, "branch", "swarm/notes-builder")
    (repo / "swarm.yaml").write_text(_text(_spec()))
    monkeypatch.chdir(repo)
    monkeypatch.setattr(job, "jobs", lambda runner=None: [_job_row(repo, phase="ended")])
    monkeypatch.setattr(job, "host_kind", lambda env=None: "login_node")
    rc = cli_swarm.main(["status"])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "notes: ended --" in out, out
    assert "notes: merged" not in out, out


def test_a_package_with_a_live_member_is_not_merged(repo, sessions):
    """A package with a member still active reads 'building', never
    'merged' because a sibling's session ended."""
    assert swarm_status._phase_of(
        [{"health": "active"}, {"health": "ended"}]) == "building"


def test_package_merged_is_false_without_a_repo_or_an_ended_member():
    """Kills the mutant at ``status.py:310``: the empty/no-ended-member
    guard of ``_package_merged`` must return ``False`` -- a package with
    no repository, or whose members are not all ended, has NO merge
    evidence, and flipping the guard's ``False`` to ``True`` would let a
    bare ended-member package read ``merged`` through the primary caller
    ``_phase_of`` (status.py:296)."""
    assert swarm_status._package_merged("", []) is False
    assert swarm_status._package_merged("", [{"health": "ended"}]) is False
    assert swarm_status._package_merged(
        "/tmp/unused", [{"health": "active"}, {"health": "ended"}]) is False


def test_package_merged_fails_closed_when_git_cannot_answer(
        repo, sessions, monkeypatch):
    """Kills the mutant at ``status.py:327``: ``_branch_merged``'s
    ``except`` arm must return ``False`` -- a git that cannot answer is
    NOT merged (fail closed). Flipping that ``False`` to ``True`` would
    let a broken git read ``merged`` through ``_phase_of``. Forced from
    the product path ``collect_status`` by breaking ``base_ref``'s
    lookup, so the ``except`` arm itself fires."""
    from delfin.agent.swarm import base_ref
    _git(repo, "branch", "swarm/notes-builder")
    _git(repo, "checkout", "-q", "swarm/notes-builder")
    (repo / "notes.txt").write_text("one line\n")
    _git(repo, "add", "notes.txt")
    _git(repo, "commit", "-qm", "work")
    _git(repo, "checkout", "-q", "main")

    def broken(repo_arg, base, *, timeout: int = 120) -> str:
        raise OSError("git cannot answer")
    monkeypatch.setattr(base_ref, "local_branch_tip", broken)
    monkeypatch.setattr(base_ref, "remote_tracking_tip", broken)
    assert swarm_status._package_merged(
        str(repo), [{"health": "ended", "name": "notes-builder"}]) is False
    assert _phase(repo) == "ended"
