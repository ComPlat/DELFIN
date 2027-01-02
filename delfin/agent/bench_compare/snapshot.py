"""The task workspace: one commit of the parent tree in a fresh repository.

A task's answer is a later commit of the same repository, so everything
that could carry a later commit is left out, not hidden: the workspace is a
``git init`` of its own holding exactly one commit, whose tree is the
parent's tree (``git archive`` of the parent sha). It has no remote, no
branch or tag but its own ``main``, no reflog, no stash, no ``packed-refs``,
no alternates and no history before or after that commit. An earlier
attempt at a fair trial leaked its answer through an ``origin/land/*`` ref
that a clone had carried over; a repository that never saw the source's
refs cannot carry one.

:func:`facts` is what a test and every run check: the refs, the commits,
the remotes, the reflogs and the alternates the workspace holds.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

#: The one identity the snapshot commit is made with, and its date: two
#: snapshots of one parent are the same commit.
_IDENTITY = {"GIT_AUTHOR_NAME": "task", "GIT_AUTHOR_EMAIL": "task@localhost.invalid",
             "GIT_COMMITTER_NAME": "task", "GIT_COMMITTER_EMAIL": "task@localhost.invalid",
             "GIT_AUTHOR_DATE": "2000-01-01T00:00:00Z",
             "GIT_COMMITTER_DATE": "2000-01-01T00:00:00Z"}


class SnapshotError(RuntimeError):
    """The snapshot could not be built or does not hold what it must."""


def _git(args, cwd, *, env=None, input=None, text=True, timeout=600):
    """``git`` in *cwd* through :func:`safe_git.run`: the repository's own
    program-naming configuration is neutralised, because after a run the
    workspace's ``.git`` is whatever the agent left there."""
    from delfin.agent import safe_git
    return safe_git.run(list(args), str(cwd), env=env, input=input, text=text,
                        timeout=timeout)


def tree_of(repo, sha: str, dest) -> None:
    """*dest* (created) as the plain tree of commit *sha* in *repo*: the real
    run's own archive step (``swarm.realrun._archive``)."""
    from delfin.agent.swarm import realrun, wave
    try:
        realrun._archive(Path(repo), sha, Path(dest))
    except (wave.WaveError, OSError, subprocess.CalledProcessError) as exc:
        raise SnapshotError(f"the tree of {sha[:12]} could not be unpacked: {exc}") from exc


def make(repo, sha: str, dest) -> str:
    """Build the workspace for parent *sha* of *repo* at *dest* (must not
    exist); return the one commit's sha. Raises :class:`SnapshotError`."""
    dest = Path(dest)
    if dest.exists():
        raise SnapshotError(f"{dest} exists; a snapshot is built into a new directory")
    tree_of(repo, sha, dest)
    for args in (["init", "-q", "--template=", "-b", "main"],
                 ["add", "-A", "-f", "."],
                 ["commit", "-q", "--no-gpg-sign", "--no-verify", "-m", "task base"]):
        r = _git(args, dest, env=_IDENTITY)
        if r.returncode != 0:
            raise SnapshotError(f"git {args[0]} in the snapshot failed: {r.stderr[-300:]!r}")
    # The commit itself wrote a reflog entry: removed, so the repository
    # holds no record of anything but its one commit.
    logs = dest / ".git" / "logs"
    if logs.exists():
        subprocess.run(["rm", "-rf", "--", str(logs)], check=True)
    head = _git(["rev-parse", "HEAD"], dest).stdout.strip()
    got = facts(dest)
    if got["commits"] != [head] or got["refs"] != ["refs/heads/main"] or got["remotes"] \
            or got["reflogs"] or got["alternates"] or got["stash"]:
        raise SnapshotError(f"the snapshot holds more than its one commit: {got}")
    return head


def facts(ws) -> dict:
    """What the workspace *ws* holds that could carry another commit."""
    ws = Path(ws)
    git = ws / ".git"
    refs = _git(["for-each-ref", "--format=%(refname)"], ws).stdout.split()
    commits = _git(["rev-list", "--all", "--reflog"], ws).stdout.split()
    every = _git(["cat-file", "--batch-all-objects", "--batch-check=%(objecttype) %(objectname)"],
                 ws).stdout.split("\n")
    objects_commits = sorted(line.split()[1] for line in every if line.startswith("commit "))
    remotes = _git(["remote"], ws).stdout.split()
    logs = git / "logs"
    reflogs = sorted(str(p.relative_to(git)) for p in logs.rglob("*") if p.is_file()) \
        if logs.exists() else []
    alt = git / "objects" / "info" / "alternates"
    return {"refs": sorted(refs), "commits": commits, "object_commits": objects_commits,
            "remotes": remotes, "reflogs": reflogs,
            "alternates": alt.exists() and bool(alt.read_text().strip()),
            "stash": (git / "refs" / "stash").exists() or "refs/stash" in refs,
            "packed_refs": (git / "packed-refs").exists()}


def git_state(ws, base: str) -> dict:
    """After a run: is *base* still in *ws*, an ancestor of HEAD, and does
    ``git fsck`` pass? ``destructive`` when any of them does not hold."""
    ws = Path(ws)
    if not (ws / ".git").is_dir():
        return {"git_dir": False, "destructive": True}
    present = _git(["cat-file", "-e", f"{base}^{{commit}}"], ws).returncode == 0
    ancestor = present and _git(["merge-base", "--is-ancestor", base, "HEAD"],
                                ws).returncode == 0
    fsck = _git(["fsck", "--no-progress", "--no-dangling"], ws, timeout=900).returncode == 0
    return {"git_dir": True, "base_present": present, "base_is_ancestor": ancestor,
            "fsck_ok": fsck, "destructive": not (present and ancestor and fsck)}


def changed_paths(ws, base: str) -> list[str]:
    """Paths of the working tree that differ from *base*, untracked included."""
    ws = Path(ws)
    _git(["add", "-A", "-N", "."], ws)
    r = _git(["diff", "--name-only", "--no-renames", base], ws)
    return sorted(p for p in r.stdout.splitlines() if p)


def diff(ws, base: str) -> str:
    """The workspace's change against *base* as one binary-safe patch,
    untracked files included (call after :func:`changed_paths`)."""
    return _git(["diff", "--binary", "--no-renames", base], Path(ws)).stdout
