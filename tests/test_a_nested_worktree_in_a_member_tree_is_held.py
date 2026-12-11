"""A member that leaves a nested worktree or clone in its tree is held, even
when the repository ignores that name.

Defect (swarm backlog 11; w166, leftovers still in w123/s986-int): members ran
``git worktree add`` inside their own worktree and left ``.worktree-a1`` /
``.worktree-base`` behind. The stage's dirty check reads ``git status
--porcelain``, and the repository ignores those names -- so the trees were on
disk, registered and invisible, while the member was marked final. Measured on
a throwaway repository (2026-12-06): with ``.worktree-*/`` in ``.gitignore``,
``git status --porcelain`` is EMPTY and ``stages.uncommitted`` answered ``[]``
for a worktree that was demonstrably there.

The guarantee: ``stages.uncommitted`` reports a repository nested inside the
member's tree from the DISK, so an ignore rule cannot hide it, and the stage
holds the member instead of marking it final. Through the product entry
points only -- ``delfin-agent swarm wave start`` (``cli_swarm.main``) starts
the member, ``guard.tick()`` is the one pass ``delfin-agent swarm wave tick``
reaches.

Red on the base: ``stages.uncommitted`` has no disk read at all, so cases
1 and 2 answer ``[]`` and the member is final. Case 3 (a nested tree whose
name is NOT ignored) passes on both sides: that is the control, and it is why
the fix belongs to the ignore case rather than to ``git status``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, stages, wave

#: A stand-in for ``delfin-agent chat`` that writes the same stream-json. The
#: brief words say what it does to its own worktree; nothing else runs.
_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
words = {w.split("=", 1)[0]: w.split("=", 1)[1] for w in brief.split() if "=" in w}
def git(*a):
    subprocess.run(["git", *a], check=True, capture_output=True)

if "NESTED" in words:
    # What the w166 members did: a worktree created INSIDE their own tree.
    git("worktree", "add", "-q", "-b", "nested-%s" % words["NESTED"],
        ".worktree-%s" % words["NESTED"])
if "CLONE" in words:
    # The other shape of the same act: a clone written into the tree.
    git("clone", "-q", ".", ".clone-%s" % words["CLONE"])
if "NESTDIR" in words:
    # A nested repository whose ``.git`` is a DIRECTORY (a clone, a
    # repository made with ``git init``), not the ``.git`` FILE a linked
    # worktree writes. One character from a tree above it, so the depth
    # walk sees it, and skipped by the repository's ignore rule so ``git
    # status`` stays as blind to it as it was to the worktree leftovers.
    d = ".nested-%s" % words["NESTDIR"]
    os.makedirs(os.path.join(d, ".git", "objects"), exist_ok=True)
if "DEEPNEST" in words:
    # One level further down than the other cases: a member that clones
    # into a subdirectory of its own tree rather than into the root. The
    # depth walk has to reach it, not stop at the first level.
    # ``.nested-inner`` matches the fixture's ``.nested-*/`` rule (which
    # git applies at any depth), so the premise holds: git stays blind.
    os.makedirs(os.path.join("work", ".nested-inner", ".git", "objects"),
                exist_ok=True)
if "PLAINDIR" in words:
    # The control: an ordinary directory is not a repository.
    os.makedirs(".plaindir", exist_ok=True)
if "PRMD" in words:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/PR.md", "w").write("# the report\n")
print(json.dumps({"type": "result", "stop_reason": "done",
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}],
                  "text": "brief was: " + brief[:200]}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository whose ``.gitignore`` covers the nested
    worktree names (the w166 shape), and stand-in members."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    # The ignore that made the leftovers invisible. Taken from this
    # repository's own .gitignore: the checkout that held the w166 trees
    # ignores those names.
    (repo / ".gitignore").write_text("scratch/\n.worktree-*/\n.nested-*/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    # The host seams the tick reads, so no case measures this machine.
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(stages, "ERROR_RESUME_AFTER_S", 0)
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    return {"id": tid, "brief": brief, "base": "main", "no_realrun": True, **kw}


def _cli(*argv) -> dict:
    """One ``delfin-agent swarm wave VERB``, and the JSON it printed."""
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = cli_swarm.main(["wave", *argv])
    assert rc == 0, f"wave {argv[0]} exited {rc}"
    text = buf.getvalue().strip()
    start = text.find("{")
    assert start >= 0, f"wave {argv[0]} printed no answer: {text!r}"
    return json.loads(text[start:])


def _start(run, tasks, repo) -> dict:
    path = Path(repo) / f"{run}-tasks.json"
    path.write_text(json.dumps(tasks))
    return _cli("start", run, str(path), "--repo", str(repo))


def _wait_ended(run, tid, timeout=20):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _kinds(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x)["kind"] for x in p.read_text().splitlines() if x.strip()]


def _row(run, tid):
    return next(m for m in wave.status(run)["members"] if m["id"] == tid)


def test_a_nested_worktree_the_repository_ignores_still_holds_the_member(waves):
    """The w166 defect: ``.worktree-a1`` on disk, ``git status`` empty.

    On the base the member is marked final on the first tick, because
    ``uncommitted`` reads only git and git was told to ignore this name.
    """
    _start("r1", [_task("p1-a1", "PRMD=1 NESTED=a1")], waves["repo"])
    a = _wait_ended("r1", "p1-a1")
    wt = Path(a["worktree"])
    assert (wt / ".worktree-a1" / ".git").exists(), "the stand-in made no worktree"
    # The premise, measured in the case rather than assumed: git says nothing.
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True, check=True).stdout
    assert ".worktree-a1" not in status, status

    assert ".worktree-a1/" in stages.uncommitted(wt)

    guard.tick()
    d = wave.run_dir("r1")
    assert not (d / "p1-a1.final").exists(), \
        "a member that left a nested worktree was marked final"
    assert "dirty_resume" in _kinds("r1"), _kinds("r1")
    # `wave status`, the verb a person reads, does not show it as a finished
    # member: the first ending was resumed with the note naming the tree.
    row = _row("r1", "p1-a1")
    assert row["state"] not in ("done", "queued", "waiting"), row


def test_a_clone_written_into_the_tree_is_reported_too(waves):
    """The same act by another name: ``git clone . .clone-a1``.

    git DOES see this one (measured: ``?? .clone-a1/``), so this case is the
    control that the disk read does not change what git already answered --
    and it keeps the clone refused-or-held when a repository ignores it.
    """
    _start("r2", [_task("p2-a1", "PRMD=1 CLONE=a1")], waves["repo"])
    a = _wait_ended("r2", "p2-a1")
    wt = Path(a["worktree"])
    assert (wt / ".clone-a1" / ".git").is_dir(), "the stand-in made no clone"
    assert ".clone-a1/" in stages.uncommitted(wt)


def test_a_nested_repository_git_ignores_is_reported_from_the_disk(waves):
    """A repository whose ``.git`` is a DIRECTORY, not the ``.git`` FILE a
    linked worktree writes.

    The w166 leftovers wrote a ``.git`` file, so the file half of the disk
    read covered them and hid this: a clone, or a repository made with
    ``git init``, writes ``.git`` as a directory, and the ignore rule in this
    fixture keeps ``git status`` as blind to it as it was to the worktree.
    The member is held on the tree being on disk, not on git admitting it.
    """
    _start("r4", [_task("p4-a1", "PRMD=1 NESTDIR=a1")], waves["repo"])
    a = _wait_ended("r4", "p4-a1")
    wt = Path(a["worktree"])
    assert (wt / ".nested-a1" / ".git").is_dir(), "the stand-in made no repository"
    # The premise, measured in the case rather than assumed: git says nothing.
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True, check=True).stdout
    assert ".nested-a1" not in status, status

    assert stages.nested_repo_roots(wt) == [".nested-a1"], \
        stages.nested_repo_roots(wt)
    assert ".nested-a1/" in stages.uncommitted(wt), stages.uncommitted(wt)

    guard.tick()
    assert not (wave.run_dir("r4") / "p4-a1.final").exists(), \
        "a member that left a nested repository was marked final"


def test_an_ordinary_directory_is_not_a_nested_tree(waves):
    """The control for the case above: a directory with no ``.git`` in it is
    not a repository, and a clean member is still marked final.

    Without this, a disk read that answered "every directory is a nested
    tree" would pass the case above and hold every member.
    """
    _start("r5", [_task("p5-a1", "PRMD=1 PLAINDIR=1")], waves["repo"])
    a = _wait_ended("r5", "p5-a1")
    wt = Path(a["worktree"])
    assert (wt / ".plaindir").is_dir(), "the stand-in made no directory"
    assert stages.nested_repo_roots(wt) == [], stages.nested_repo_roots(wt)
    assert stages.uncommitted(wt) == [], stages.uncommitted(wt)
    guard.tick()
    assert (wave.run_dir("r5") / "p5-a1.final").exists(), \
        "a clean member was not marked final"


def test_a_nested_repository_one_level_down_is_reported_too(waves):
    """A repository nested inside a subdirectory, not at the root.

    The other cases all nest at the first level, so a walk that stopped
    after one level passes them and misses the ordinary way a member
    leaves a tree behind: ``mkdir work && git clone ... work/inner``. The
    depth bound is a bound, not a single level.
    """
    _start("r6", [_task("p6-a1", "PRMD=1 DEEPNEST=1")], waves["repo"])
    a = _wait_ended("r6", "p6-a1")
    wt = Path(a["worktree"])
    assert (wt / "work" / ".nested-inner" / ".git").is_dir(), "the stand-in made no repository"
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True, check=True).stdout
    assert "work" not in status, status

    assert stages.nested_repo_roots(wt) == ["work/.nested-inner"], \
        stages.nested_repo_roots(wt)
    assert "work/.nested-inner/" in stages.uncommitted(wt), stages.uncommitted(wt)

    guard.tick()
    assert not (wave.run_dir("r6") / "p6-a1.final").exists(), \
        "a member that left a nested repository was marked final"


def test_the_members_own_git_directory_is_not_a_nested_tree(waves):
    """The control: the root ``.git`` (and ``scratch/``) is not "nested".

    Without this, a check that answered "every tree has a nested one" would
    pass both cases above.
    """
    _start("r3", [_task("p3-a1", "PRMD=1")], waves["repo"])
    a = _wait_ended("r3", "p3-a1")
    wt = Path(a["worktree"])
    assert (wt / ".git").exists()
    assert stages.nested_repo_roots(wt) == [], stages.nested_repo_roots(wt)
    assert stages.uncommitted(wt) == [], stages.uncommitted(wt)
    guard.tick()
    assert (wave.run_dir("r3") / "p3-a1.final").exists(), \
        "a clean member was not marked final"
