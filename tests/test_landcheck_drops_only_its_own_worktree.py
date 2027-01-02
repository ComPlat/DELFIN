"""Worktree cleanup removes its own entry and no other one.

Three callers ran ``git worktree prune``: the land gate's
``landcheck.drop_worktree``, ``wave._worktree_back`` before it re-adds a
member, and ``agent_sessions.reclaim_orphaned_worktrees`` after releasing
session trees. prune deletes the administrative entry
(``.git/worktrees/<name>``) of EVERY worktree whose directory is missing at
that moment: in a shared repository that is another run's or another
session's tree that was moved, sits on an unmounted drive, or is being
recreated. Its directory comes back to a ``.git`` file pointing at nothing.

All three now call ``worktree.drop_entry``: ``git worktree remove --force``
of the one path, which drops that entry whether its directory is still
there or already gone.

Failing input (base): a foreign worktree with its directory moved away loses
its entry when any of the three cleans up. After: the entry is still there
and the caller's own entry is gone.
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

from delfin.agent.swarm import landcheck


def _git(repo: Path, *args: str) -> str:
    env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@invalid",
           "GIT_CONFIG_NOSYSTEM": "1", "HOME": str(repo.parent),
           "PATH": "/usr/bin:/bin"}
    return subprocess.run(["git", *args], cwd=repo, env=env, check=True,
                          capture_output=True, text=True).stdout


def _repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q")
    _git(repo, "commit", "-q", "--allow-empty", "-m", "base")
    return repo


def _entries(repo: Path) -> set[str]:
    admin = repo / ".git" / "worktrees"
    return {p.name for p in admin.iterdir()} if admin.is_dir() else set()


def _foreign_moved_away(repo: Path, tmp_path: Path) -> Path:
    foreign = tmp_path / "foreign"
    _git(repo, "worktree", "add", "-q", "--detach", str(foreign))
    # Moved, not deleted: the other session's tree comes back here later.
    shutil.move(str(foreign), str(tmp_path / "foreign.elsewhere"))
    return foreign


def test_the_cleanup_keeps_a_foreign_worktree_whose_directory_is_away(tmp_path):
    repo = _repo(tmp_path)
    foreign = _foreign_moved_away(repo, tmp_path)
    own = tmp_path / "gate" / "wt"
    landcheck.worktree_of_ref(repo, "HEAD", own)
    assert _entries(repo) == {"foreign", "wt"}

    landcheck.drop_worktree(repo, own)

    assert "foreign" in _entries(repo), (
        "the gate's cleanup deleted another worktree's registration: a "
        "repository-wide prune took an entry the gate never made")
    assert "wt" not in _entries(repo) and not own.exists()
    # The foreign tree is usable again once its directory is back.
    shutil.move(str(tmp_path / "foreign.elsewhere"), str(foreign))
    assert _git(foreign, "rev-parse", "HEAD").strip()


def test_the_cleanup_drops_its_own_entry_when_its_directory_is_gone(tmp_path):
    """The case the prune was there for: a run ended halfway and its own tree
    was already deleted. ``worktree remove --force`` drops that entry too."""
    repo = _repo(tmp_path)
    _foreign_moved_away(repo, tmp_path)
    own = tmp_path / "gate" / "wt"
    landcheck.worktree_of_ref(repo, "HEAD", own)
    shutil.rmtree(own)

    landcheck.drop_worktree(repo, own)

    assert _entries(repo) == {"foreign"}, (
        "the gate left its own entry behind, or took the foreign one")


def test_a_wave_member_put_back_leaves_a_foreign_entry_alone(tmp_path):
    """``wave._worktree_back`` drops the member's own stale registration and
    re-adds the member on its branch; the foreign entry stays."""
    from delfin.agent.swarm import wave
    repo = _repo(tmp_path)
    _foreign_moved_away(repo, tmp_path)
    wt = tmp_path / "waves" / "r1" / "a"
    _git(repo, "worktree", "add", "-q", "-b", "wave/r1/a", str(wt))
    shutil.rmtree(wt)                      # the registration and branch stay

    wave._worktree_back(repo, wt, "wave/r1/a", "HEAD")

    assert "foreign" in _entries(repo), (
        "putting a member back deleted another worktree's registration")
    assert _git(wt, "rev-parse", "--abbrev-ref", "HEAD").strip() == "wave/r1/a"


def test_reclaiming_session_worktrees_leaves_a_foreign_entry_alone(tmp_path, monkeypatch):
    """``agent_sessions.reclaim_orphaned_worktrees`` removes the entry of the
    tree it released -- also when git refused and only the directory went --
    and no other one."""
    from delfin.agent import session_presence
    from delfin.dashboard import agent_sessions as S
    repo = _repo(tmp_path)
    _foreign_moved_away(repo, tmp_path)
    (repo / ".delfin" / "worktrees").mkdir(parents=True)
    tree = tmp_path / "session-tree"
    _git(repo, "worktree", "add", "-q", "--detach", str(tree))

    def released(path):                  # git refused; the directory went
        shutil.rmtree(path)
        return {"released": True, "kept": ""}

    monkeypatch.setattr(session_presence, "repository_of",
                        lambda ws: {"root": str(repo)})
    monkeypatch.setattr(S, "_saved_session_workspaces", lambda: [])
    monkeypatch.setattr(S, "_sweep_candidates", lambda d: [{"path": str(tree)}])
    monkeypatch.setattr(S, "_worktree_is_orphaned", lambda side, **kw: "")
    monkeypatch.setattr(S, "release_session_worktree", released)

    report = S.reclaim_orphaned_worktrees(str(repo))

    assert report["released"] == [str(tree)], report
    assert _entries(repo) == {"foreign"}, (
        "reclaiming session worktrees took another worktree's registration, "
        "or left the released tree's own")
