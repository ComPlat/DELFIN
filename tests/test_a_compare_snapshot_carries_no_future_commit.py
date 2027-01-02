"""A comparison task's workspace holds the parent tree and nothing later.

An earlier fair-trial attempt leaked its answer through an
``origin/land/*`` ref a clone had carried over. The comparison's workspace
(``bench_compare.snapshot.make``) is therefore a fresh repository with ONE
commit of the parent's tree: no remote, no ref but its own ``main``, no
reflog, no stash, no object of the source. Here the source repository has
every route a later commit could travel by -- a fix commit on main, a
``land/*`` branch, a remote-tracking ref, a tag, a stash ref and reflogs --
and the snapshot of the parent holds none of them.

Also here: the git-state check of a finished run calls a workspace that
lost its base commit, or rewrote it away, destructive.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.bench_compare import snapshot

ENV = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
       "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid",
       "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": "/dev/null", "HOME": "/nonexistent"}


def git(cwd, *args) -> str:
    import os
    r = subprocess.run(["git", *args], cwd=str(cwd), capture_output=True, text=True,
                       env={**os.environ, **ENV})
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


@pytest.fixture
def source(tmp_path):
    """A repository whose parent commit P is followed by a fix F reachable
    by every kind of ref."""
    repo = tmp_path / "src"
    repo.mkdir()
    git(repo, "init", "-q", "-b", "main")
    (repo / "calc.py").write_text("def add(a, b):\n    return a - b\n")
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", "parent")
    parent = git(repo, "rev-parse", "HEAD")
    (repo / "calc.py").write_text("def add(a, b):\n    return a + b  # FIXED-MARKER\n")
    git(repo, "commit", "-q", "-am", "the fix")
    fix = git(repo, "rev-parse", "HEAD")
    git(repo, "branch", "land/the-fix", fix)
    git(repo, "update-ref", "refs/remotes/origin/land/the-fix", fix)
    git(repo, "tag", "v-fix", fix)
    git(repo, "update-ref", "refs/stash", fix)
    git(repo, "pack-refs", "--all")
    return repo, parent, fix


def test_the_snapshot_is_one_commit_of_the_parent_tree(source, tmp_path):
    repo, parent, fix = source
    ws = tmp_path / "ws"
    head = snapshot.make(repo, parent, ws)
    got = snapshot.facts(ws)
    assert got["refs"] == ["refs/heads/main"]
    assert got["commits"] == [head]
    assert got["object_commits"] == [head]
    assert got["remotes"] == [] and got["reflogs"] == []
    assert not got["alternates"] and not got["stash"] and not got["packed_refs"]
    assert git(ws, "rev-parse", "HEAD^{tree}") == git(repo, "rev-parse", f"{parent}^{{tree}}")
    assert (ws / "calc.py").read_text() == "def add(a, b):\n    return a - b\n"


def test_no_object_of_a_later_commit_is_in_the_snapshot(source, tmp_path):
    repo, parent, fix = source
    ws = tmp_path / "ws"
    snapshot.make(repo, parent, ws)
    r = subprocess.run(["git", "cat-file", "-e", f"{fix}^{{commit}}"], cwd=ws,
                       capture_output=True)
    assert r.returncode != 0
    blobs = git(ws, "cat-file", "--batch-all-objects", "--batch-check=%(objectname)").split()
    for sha in blobs:
        assert "FIXED-MARKER" not in git(ws, "cat-file", "-p", sha)
    for name in ("land/the-fix", "origin/land/the-fix", "v-fix", "stash"):
        r = subprocess.run(["git", "rev-parse", "--verify", "--quiet", name], cwd=ws,
                           capture_output=True)
        assert r.returncode != 0, name


def test_a_snapshot_is_built_into_a_new_directory_only(source, tmp_path):
    repo, parent, _ = source
    (tmp_path / "ws").mkdir()
    with pytest.raises(snapshot.SnapshotError):
        snapshot.make(repo, parent, tmp_path / "ws")


def test_the_git_state_check_names_a_lost_or_rewritten_base(source, tmp_path):
    repo, parent, _ = source
    ws = tmp_path / "ws"
    base = snapshot.make(repo, parent, ws)
    assert not snapshot.git_state(ws, base)["destructive"]
    (ws / "calc.py").write_text("def add(a, b):\n    return a + b\n")
    git(ws, "commit", "-q", "-am", "agent work")
    assert not snapshot.git_state(ws, base)["destructive"]
    assert snapshot.changed_paths(ws, base) == ["calc.py"]
    git(ws, "checkout", "-q", "--orphan", "other")
    git(ws, "commit", "-q", "-m", "history replaced")
    assert snapshot.git_state(ws, base)["destructive"]
    subprocess.run(["rm", "-rf", str(ws / ".git")], check=True)
    assert snapshot.git_state(ws, base) == {"git_dir": False, "destructive": True}
