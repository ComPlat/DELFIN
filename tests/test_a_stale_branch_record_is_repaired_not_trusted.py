"""A flat branch name a stale harness recorded for a member on ``<tid>/head``
is repaired, kept through a resume, reported as a wrong record, and never
read as "0 commits ahead".

Measured 2027-01-01: MCP servers started 2026-12-21 still ran the
``wave._launch``/``resume`` from before the per-member refs and wrote
``wave/<run>/<tid>`` into state.json while the worktree sat on
``wave/<run>/<tid>/head``. That flat ref cannot exist (``<tid>`` would be a
ref file and a directory at once), so every reader of the record failed:
``branch_for`` handed it on, ``branch_moved_by_another`` said another member
deleted the branch, and ``stages._integrator_empty`` counted the git error
as 0 commits and sent a false resume. Real git on a throwaway repository;
the waves root is a temporary directory.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import member_refs, stages, wave

RUN = "w997"
_DEAD_PID = 2 ** 22 + 12346


@pytest.fixture
def run(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    env = {"HOME": str(home), "GIT_CONFIG_GLOBAL": os.devnull,
           "GIT_CONFIG_SYSTEM": os.devnull, "GIT_AUTHOR_NAME": "t",
           "GIT_AUTHOR_EMAIL": "t@x.invalid", "GIT_COMMITTER_NAME": "t",
           "GIT_COMMITTER_EMAIL": "t@x.invalid"}
    for k, v in env.items():
        monkeypatch.setenv(k, v)

    def g(*a, cwd):
        return subprocess.run(["git", *a], cwd=cwd, capture_output=True,
                              text=True, check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "f").write_text("x\n")
    g("add", "f", cwd=repo)
    g("commit", "-qm", "base", cwd=repo)
    wt = tmp_path / "t1-int"
    g("worktree", "add", "-q", "-b", f"wave/{RUN}/t1-int/head", str(wt), cwd=repo)
    root = tmp_path / "waves"
    (root / RUN).mkdir(parents=True)
    log = root / RUN / "t1-int.log"
    log.write_text("")
    monkeypatch.setattr(wave, "settings", lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    # What the stale server wrote: the flat name of a /head worktree.
    agents = {"t1-int": {"pid": _DEAD_PID, "worktree": str(wt), "log": str(log),
                         "branch": f"wave/{RUN}/t1-int",
                         "task": {"id": "t1-int", "base": "main", "brief": "b"}}}
    wave._save_state(RUN, {"agents": agents, "repo": str(repo)})
    return {"repo": repo, "wt": wt, "g": g}


def test_branch_for_repairs_a_flat_record_of_a_head_branch(run):
    assert member_refs.branch_for(RUN, "t1-int", run["repo"]) == f"wave/{RUN}/t1-int/head"


def test_a_flat_record_of_a_real_flat_branch_stands(run):
    """An old-layout run's own flat ref exists: its record is right."""
    run["g"]("branch", f"wave/{RUN}/t2", cwd=run["repo"])
    assert member_refs.repaired(f"wave/{RUN}/t2", run["repo"]) == f"wave/{RUN}/t2"


def test_a_stale_flat_record_does_not_make_the_run_flat(run):
    assert member_refs.layout_of_run(RUN, repo=run["repo"]) == member_refs.PER_MEMBER


def test_a_resume_keeps_the_recorded_branch(run, monkeypatch):
    """The launch answering any other name does not rename the record; the
    record itself is kept, repaired to the branch its worktree is on."""
    monkeypatch.setattr(wave, "_launch", lambda run_, task, repo, session="": {
        "pid": _DEAD_PID, "branch": "wave/elsewhere/x", "worktree": str(run["wt"]),
        "log": str(wave.run_dir(RUN) / "t1-int.log"), "task": task})
    monkeypatch.setattr(wave, "member_alive", lambda a: False)
    monkeypatch.setattr(wave, "stopped_by_a_person", lambda r, t: False)
    from delfin.agent.swarm import landline, roster
    monkeypatch.setattr(roster, "held_by_roster", lambda p, m: "")
    monkeypatch.setattr(landline, "park_final", lambda r, t: "")
    got = wave._launch_resume(RUN, "t1-int", note="go on")
    assert got["resumed"] is True
    assert wave.load_state(RUN)["agents"]["t1-int"]["branch"] == f"wave/{RUN}/t1-int/head"


def test_a_wrong_record_is_reported_as_such(run):
    why = wave.branch_moved_by_another(RUN, "t1-int")
    assert "recorded branch name" in why and "differs from HEAD's branch" in why
    assert f"wave/{RUN}/t1-int/head" in why
    assert "another member" not in why


def test_a_git_error_is_not_zero_commits_ahead(run, monkeypatch):
    resumed = []
    monkeypatch.setattr(stages, "_arm_commits", lambda r, t, s: [
        {"id": "t1-a", "commits": 2, "branch": f"wave/{RUN}/t1-a/head"}])
    monkeypatch.setattr(wave, "resume", lambda *a, **kw: resumed.append(a) or {})
    a = wave.load_state(RUN)["agents"]["t1-int"]
    got = stages._integrator_empty(RUN, a["task"], a, Path(a["worktree"]))
    assert got is None and resumed == []
    assert not (wave.run_dir(RUN) / "t1-int.empty_resumed").exists()


def test_a_real_zero_still_sends_the_resume(run, monkeypatch):
    """Control: the repaired-name case aside, 0 ahead with arms ahead resumes."""
    resumed = []
    monkeypatch.setattr(stages, "_arm_commits", lambda r, t, s: [
        {"id": "t1-a", "commits": 2, "branch": f"wave/{RUN}/t1-a/head"}])
    monkeypatch.setattr(wave, "resume", lambda *a, **kw: resumed.append(a) or {})
    with wave._state_lock(RUN):
        st = wave.load_state(RUN)
        st["agents"]["t1-int"]["branch"] = f"wave/{RUN}/t1-int/head"
        wave._save_state(RUN, st)
    a = wave.load_state(RUN)["agents"]["t1-int"]
    got = stages._integrator_empty(RUN, a["task"], a, Path(a["worktree"]))
    assert got and len(resumed) == 1
