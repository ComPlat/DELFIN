"""A branch that another member of the same run moved is seen and recorded.

The member cage leaves ``refs/heads/wave/<run>/`` writable, because git
writes a ref through a lock file beside it, and that directory holds every
member of the run: a member could move or delete a sibling's branch
(measured 2026-12-05 through the real cage). Since RT-36 the cage holds
each sibling ref that exists when a command starts; a ref it cannot hold
(created later, or moved outside any cage) is still detected: a member's
``logs/HEAD`` is in its own worktree directory, which
no other member can write, so a branch tip its own HEAD never held was put
there by someone else. It is recorded once as a ``branch_moved`` event;
holding the wave on it waits for the measurement of which moves are
legitimate stage work (wave.moved_dependencies).

Real git on a throwaway repository; the waves root is a temporary directory.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from delfin.agent.swarm import wave

RUN = "w998"
_DEAD_PID = 2 ** 22 + 12345


def _env(home: Path) -> dict:
    return {**os.environ, "HOME": str(home), "GIT_CONFIG_GLOBAL": os.devnull,
            "GIT_CONFIG_SYSTEM": os.devnull, "GIT_AUTHOR_NAME": "t",
            "GIT_AUTHOR_EMAIL": "t@x.invalid", "GIT_COMMITTER_NAME": "t",
            "GIT_COMMITTER_EMAIL": "t@x.invalid"}


@pytest.fixture
def run(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    env = _env(home)
    for k in ("GIT_CONFIG_GLOBAL", "GIT_CONFIG_SYSTEM", "GIT_AUTHOR_NAME",
              "GIT_AUTHOR_EMAIL", "GIT_COMMITTER_NAME", "GIT_COMMITTER_EMAIL"):
        monkeypatch.setenv(k, env[k])

    def g(*a, cwd):
        return subprocess.run(["git", *a], cwd=cwd, env=env, capture_output=True,
                              text=True, check=True).stdout.strip()

    repo = tmp_path / "repo"
    repo.mkdir()
    g("init", "-q", "-b", "main", cwd=repo)
    (repo / "f").write_text("x\n")
    g("add", "f", cwd=repo)
    g("commit", "-qm", "base", cwd=repo)
    agents = {}
    for tid in ("a", "b"):
        wt = tmp_path / tid
        branch = f"wave/{RUN}/{tid}"
        g("worktree", "add", "-q", "-b", branch, str(wt), cwd=repo)
        (wt / tid).write_text(tid + "\n")
        g("add", tid, cwd=wt)
        g("commit", "-qm", f"{tid}'s work", cwd=wt)
        agents[tid] = {"pid": _DEAD_PID, "worktree": str(wt), "branch": branch,
                       "task": {"id": tid, "base": "main"}}
    root = tmp_path / "waves"
    (root / RUN).mkdir(parents=True)
    monkeypatch.setattr(wave, "settings", lambda: dict(
        wave._DEFAULTS, waves_root=str(root)))
    wave._save_state(RUN, {"agents": agents, "repo": str(repo)})
    return {"repo": repo, "g": g, "root": root,
            "wt": {t: Path(agents[t]["worktree"]) for t in agents}}


def _events() -> list[dict]:
    p = wave.run_dir(RUN) / "events.jsonl"
    return [json.loads(l) for l in p.read_text().splitlines()] if p.exists() else []


def test_a_members_own_commits_are_its_own(run):
    """Control: commits, an amend and a reset of its own branch are all in the
    member's own HEAD log."""
    g, wt = run["g"], run["wt"]["b"]
    (wt / "more").write_text("y\n")
    g("add", "more", cwd=wt)
    g("commit", "-qm", "more", cwd=wt)
    g("commit", "-q", "--amend", "-m", "more, amended", cwd=wt)
    g("reset", "-q", "--hard", "HEAD~1", cwd=wt)
    assert wave.branch_moved_by_another(RUN, "b") == ""
    assert wave.moved_dependencies({"after": [f"{RUN}/a", f"{RUN}/b"]}) == []


@pytest.mark.parametrize("how", [
    ["update-ref", f"refs/heads/wave/{RUN}/b", "main"],
    ["update-ref", f"refs/heads/wave/{RUN}/b", "HEAD"],     # to a's own commit
    ["update-ref", "-d", f"refs/heads/wave/{RUN}/b"],
])
def test_a_sibling_moving_or_deleting_a_branch_is_seen(run, how):
    """Member ``a`` moves (or deletes) member ``b``'s branch from its own
    worktree -- back to the base ``b`` started from, too, which erases its
    work. Fails if ``b`` is still reported as its own work."""
    run["g"](*how, cwd=run["wt"]["a"])
    why = wave.branch_moved_by_another(RUN, "b")
    assert why and f"{RUN}/b" in why, why
    assert wave.branch_moved_by_another(RUN, "a") == ""


def test_a_moved_branch_is_recorded_once_and_holds_nothing_yet(run):
    """Observed, not enforced (see ``wave.moved_dependencies``): the stage
    still starts, and a person sees the move exactly once as an event.
    Fails if the move goes unrecorded, is recorded on every tick, or holds
    the stage before the measurement says which moves are legitimate."""
    stage = {"id": "int", "after": [f"{RUN}/a", f"{RUN}/b"]}
    assert wave.ready(stage) is True
    run["g"]("update-ref", f"refs/heads/wave/{RUN}/b", "main", cwd=run["wt"]["a"])
    assert wave.ready(stage) is True
    assert wave.ready(stage) is True
    moved = [e for e in _events() if e.get("kind") == "branch_moved"]
    assert len(moved) == 1 and moved[0]["id"] == "b"
    assert "another member moved it" in moved[0]["why"]


def test_missing_evidence_fails_closed(run):
    """No HEAD log, no proof: the branch is not taken for the member's own."""
    git_dir = Path(run["g"]("rev-parse", "--absolute-git-dir", cwd=run["wt"]["b"]))
    (git_dir / "logs" / "HEAD").unlink()
    assert "cannot be shown" in wave.branch_moved_by_another(RUN, "b")


def test_a_head_that_left_its_branch_proves_nothing(run):
    run["g"]("checkout", "-q", "--detach", cwd=run["wt"]["b"])
    assert "not on its branch" in wave.branch_moved_by_another(RUN, "b")


def test_through_the_real_cage(run, monkeypatch):
    """End to end: the move measured from inside member ``a``'s real cage is
    now held by the mount (RT-36), and the detector reports nothing."""
    from delfin.agent import api_client as A
    if shutil.which("bwrap") is None or not A._bwrap_functional():
        pytest.skip("needs a functional bwrap")
    monkeypatch.setenv("DELFIN_SWARM_RUN", RUN)
    A._GIT_ROOTS_CACHE.clear()
    own = run["wt"]["a"]
    perms = A.KitToolPermissions(workspace=str(own), mode="bypassPermissions",
                                 confirm_callback=None)
    before = run["g"]("rev-parse", f"wave/{RUN}/b", cwd=own)
    argv = A._bash_isolation_argv(f"git update-ref refs/heads/wave/{RUN}/b main",
                                  own, perms, mode="bwrap")
    subprocess.run(argv, cwd=own, env=_env(own.parent / "home"),
                   capture_output=True, text=True, timeout=120)
    A._GIT_ROOTS_CACHE.clear()
    assert run["g"]("rev-parse", f"wave/{RUN}/b", cwd=own) == before
    assert wave.branch_moved_by_another(RUN, "b") == ""
