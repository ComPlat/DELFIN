"""A second repository in a member's tree is found in EVERY shape git gives
it, and the hold it earns can be cleared.

Rework of PR #1098 (review 2026-12-07). The first cut read two shapes -- a
``.git`` FILE (linked worktree, submodule) and a real ``.git`` DIRECTORY
(clone, ``git init``) -- and stopped at depth 4. Every case below is a shape
git itself accepts and the first cut could not see, plus the two ways the
check fires on something that is NOT a second repository (a member's own
``scratch/``, a committed submodule).

Where the guarantee lives: ``stages.nested_repo_roots`` reads the disk by
``lstat`` whatever entry type a ``.git`` is; ``stages.uncommitted`` carries
its answer; ``stages.advance`` holds the member rather than marking it final.
The entry point is ``guard.tick()`` -- the one pass ``delfin-agent swarm wave
tick`` reaches -- driven by the same stand-in member the existing holding
test uses.

Red on the base for the HOLD, not for an import error: every case asserts
``stages.uncommitted(wt)`` first, which exists on the base and answers ``[]``
for these shapes (``nested_repo_roots`` reports only the file and directory
kinds) and then asserts the member is not final.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import guard, stages, wave

#: A stand-in for ``delfin-agent chat`` that makes one shape in its own
#: worktree and writes the report its role owes.
_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
words = {w.split("=", 1)[0]: w.split("=", 1)[1] for w in brief.split() if "=" in w}
env = dict(os.environ, GIT_CONFIG_GLOBAL="/dev/null", GIT_CONFIG_SYSTEM="/dev/null",
           GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@x.invalid",
           GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@x.invalid")

def git(*a, **kw):
    subprocess.run(["git", *a], check=True, capture_output=True, env=kw.get("env", env))

if "BARE" in words:
    # `git init --bare` and a bare clone both write NO `.git` at all: the
    # directory IS the repository. Nothing in the first cut looked for this.
    subprocess.run(["git", "init", "-q", "--bare", "bare-%s.git" % words["BARE"]],
                   check=True, capture_output=True, env=env)
if "BARECLONE" in words:
    subprocess.run(["git", "clone", "-q", "--bare", ".", "bc-%s.git" % words["BARECLONE"]],
                   check=True, capture_output=True, env=env)
if "SYMLINK" in words:
    # A real repository reached through a `.git` SYMLINK. `is_regular` says
    # no (it is a link) and `list_dirs` says no (that list never follows
    # one), so the first cut saw nothing -- yet git works here: measured,
    # `git status` in this tree exits 0.
    d = "lnk-%s" % words["SYMLINK"]
    store = os.path.join(d, "store")
    os.makedirs(store)
    subprocess.run(["git", "init", "-q", "-b", "main", store], check=True,
                   capture_output=True, env=env)
    os.symlink(os.path.join("store", ".git"), os.path.join(d, ".git"))
if "GITDIR" in words:
    # `GIT_DIR=meta git init`: the repository's state directory is called
    # `meta`, so no `.git` exists here at all -- the state the first cut
    # missed. Absolute, because a relative GIT_DIR is resolved against the
    # directory `git` runs in, not against the member's tree.
    d = "gd-%s" % words["GITDIR"]
    os.makedirs(d)
    subprocess.run(["git", "init", "-q"], cwd=d, check=True, capture_output=True,
                   env=dict(env, GIT_DIR=os.path.abspath(os.path.join(d, "meta"))))
if "DEEP" in words:
    # Six levels down: past the `_NESTED_DEPTH = 4` frontier of the first cut.
    p = os.path.join("a", "b", "c", "d", "e", "f")
    os.makedirs(p)
    subprocess.run(["git", "clone", "-q", ".", os.path.join(p, "inner")],
                   check=True, capture_output=True, env=env)
if "SCRATCHREPO" in words:
    # What `wave._copy_in` does to an integrator: a member's scratch lives
    # inside this worktree, and another member's scratch/ (with its own
    # `.git`) is copied in there. Not this member's second repository.
    d = os.path.join("scratch", "arms", "other")
    os.makedirs(d)
    subprocess.run(["git", "clone", "-q", ".", os.path.join(d, "c")],
                   check=True, capture_output=True, env=env)
if "SUBMODULE" in words:
    # A COMMITTED submodule: a gitlink (mode 160000), a `.git` file in the
    # subdirectory, AND the `.gitmodules` entry that declares it. All three
    # are what `git submodule add` writes. The entry is not decoration: git
    # calls a path a submodule because `.gitmodules` declares it at that
    # commit, and a gitlink without one is a repository `git add` swallowed
    # -- a separate case, held on purpose.
    sub = "submod"
    os.makedirs(sub, exist_ok=True)
    subprocess.run(["git", "init", "-q"], cwd=sub, check=True,
                   capture_output=True, env=env)
    open(os.path.join(sub, "s"), "w").write("s\n")
    subprocess.run(["git", "add", "s"], cwd=sub, check=True,
                   capture_output=True, env=env)
    git("-c", "user.email=t@x.invalid", "-c", "user.name=t", "commit", "-qm", "s",
        env=env) if False else subprocess.run(
            ["git", "commit", "-qm", "s"], cwd=sub, check=True,
            capture_output=True, env=env)
    sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=sub, check=True,
                         capture_output=True, text=True, env=env).stdout.strip()
    subprocess.run(["git", "update-index", "--add", "--cacheinfo",
                    "160000,%s,submod" % sha], check=True,
                   capture_output=True, env=env)
    with open(".gitmodules", "w") as fh:
        fh.write('[submodule "submod"]\n\tpath = submod\n'
                 '\turl = https://example.invalid/s.git\n')
    subprocess.run(["git", "add", ".gitmodules"], check=True,
                   capture_output=True, env=env)
    subprocess.run(["git", "commit", "-qm", "add the submodule"], check=True,
                   capture_output=True, env=env)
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
    """A waves root, a git repository whose ``.gitignore`` covers scratch and
    the names a member uses, and stand-in members."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    env = dict(os.environ, GIT_CONFIG_GLOBAL="/dev/null",
               GIT_CONFIG_SYSTEM="/dev/null", GIT_AUTHOR_NAME="t",
               GIT_AUTHOR_EMAIL="t@example.org", GIT_COMMITTER_NAME="t",
               GIT_COMMITTER_EMAIL="t@example.org")
    for args in (["init", "-q", "-b", "main"],):
        subprocess.run(["git", *args], cwd=repo, check=True, env=env)
    (repo / "README").write_text("r\n")
    # The w166 premise, and the reason the stage cannot simply ask git: with
    # these names ignored, `git status --porcelain` is EMPTY while the tree is
    # on disk. Without it every case below would pass on the base too, because
    # git would list an untracked repository of its own accord.
    (repo / ".gitignore").write_text(
        "scratch/\nbare-*\nbc-*\nlnk-*\ngd-*\na/\nsubmod/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True, env=env)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True, env=env)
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
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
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


def _wait_ended(run, tid, timeout=30):
    import time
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


def _held(run: str, tid: str) -> bool:
    """The guarantee, as the stage shows it: after the tick the member is NOT
    final, and the stage recorded that it was resumed for work its branch did
    not carry.

    A member is held on the SECOND such ending; the first is a resume naming
    the tree. Asserting the first is what the existing holding test does, and
    it is the half that is red on the base -- there ``uncommitted`` is empty,
    no resume happens, and the member is marked final on the same tick.
    """
    guard.tick()
    d = wave.run_dir(run)
    if (d / f"{tid}.final").exists():
        return False
    return ((d / f"{tid}.dirty").exists()
            or (d / f"{tid}.dirty_resumed").exists()
            or "dirty_resume" in _kinds(run))


# --------------------------------------------------------------------------
# The shapes git accepts and the first cut could not see.
# --------------------------------------------------------------------------

def test_a_bare_repository_is_reported_and_held(waves):
    """No ``.git`` at all: the directory IS the repository.

    ``git init --bare`` and ``git clone --bare`` both write ``HEAD``,
    ``objects/`` and ``refs/`` and nothing named ``.git``, so a check that
    asked about ``.git`` entries never saw one.
    """
    _start("r1", [_task("p1-a1", "PRMD=1 BARE=a1")], waves["repo"])
    a = _wait_ended("r1", "p1-a1")
    wt = Path(a["worktree"])
    bare = wt / "bare-a1.git"
    assert (bare / "HEAD").is_file() and (bare / "objects").is_dir() \
        and (bare / "refs").is_dir(), "the stand-in made no bare repository"

    # The premise, measured: git is blind to it, so only a disk read finds it.
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True).stdout
    assert "bare-a1" not in status, status
    assert "bare-a1.git/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert _held("r1", "p1-a1"), "a member that left a bare repository was final"


def test_a_bare_clone_is_reported_and_held(waves):
    """The other way to a bare repository, and therefore the other spelling
    of the shape: ``git clone --bare``."""
    _start("r2", [_task("p2-a1", "PRMD=1 BARECLONE=a1")], waves["repo"])
    a = _wait_ended("r2", "p2-a1")
    wt = Path(a["worktree"])
    assert (wt / "bc-a1.git" / "objects").is_dir(), "the stand-in made no bare clone"
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True).stdout
    assert "bc-a1" not in status, status
    assert "bc-a1.git/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert _held("r2", "p2-a1"), "a member that left a bare clone was final"


def test_a_git_symlink_is_reported_and_held(waves):
    """A repository reached through a ``.git`` SYMLINK (``GIT_DIR=meta git
    init`` leaves one, and so does a hand-made link).

    ``is_regular`` answers False (it is a link) and ``list_dirs`` never lists
    ``.git`` (no list follows a link), so the first cut saw nothing.
    """
    _start("r3", [_task("p3-a1", "PRMD=1 SYMLINK=a1")], waves["repo"])
    a = _wait_ended("r3", "p3-a1")
    wt = Path(a["worktree"])
    link = wt / "lnk-a1" / ".git"
    assert link.is_symlink(), "the stand-in made no .git symlink"
    assert "lnk-a1/" in stages.uncommitted(wt) or \
        "lnk-a1/.git/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert _held("r3", "p3-a1"), "a member whose .git was a symlink was final"


def test_a_git_directory_named_something_else_is_reported(waves):
    """``GIT_DIR=meta git init``: the repository's state directory is called
    ``meta``, so no ``.git`` exists anywhere in the tree.

    Held as the tree the scan cannot vouch for. The member is told to reduce
    its tree, not offered a file name it could ``git add`` -- there is none.
    """
    _start("r4", [_task("p4-a1", "PRMD=1 GITDIR=a1")], waves["repo"])
    a = _wait_ended("r4", "p4-a1")
    wt = Path(a["worktree"])
    assert (wt / "gd-a1" / "meta" / "HEAD").is_file(), "no GIT_DIR repository was made"
    loose = stages.uncommitted(wt)
    assert loose, "a GIT_DIR repository was reported as clean"
    held = _held("r4", "p4-a1")
    assert held, "a member with an unnamed git directory was final"
    note = (wave.run_dir("r4") / "p4-a1.dirty_resumed").read_text()
    assert note, note


def test_a_repository_deeper_than_four_levels_is_reported(waves):
    """The depth cap, in the shape a member actually makes:
    ``mkdir -p a/b/c/d/e/f && git clone . a/b/c/d/e/f/inner``."""
    _start("r5", [_task("p5-a1", "PRMD=1 DEEP=1")], waves["repo"])
    a = _wait_ended("r5", "p5-a1")
    wt = Path(a["worktree"])
    inner = wt / "a" / "b" / "c" / "d" / "e" / "f" / "inner"
    assert (inner / ".git").is_dir(), "the stand-in made no deep repository"
    status = subprocess.run(["git", "status", "--porcelain"], cwd=wt,
                            capture_output=True, text=True).stdout
    assert "a/" not in status and "inner" not in status, status
    assert "a/b/c/d/e/f/inner/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert _held("r5", "p5-a1"), "a repository six levels down was final"


# --------------------------------------------------------------------------
# The two shapes that are NOT a second repository.
# --------------------------------------------------------------------------

def test_a_repository_copied_into_scratch_is_not_the_members(waves):
    """``wave._copy_in`` puts another member's ``scratch/`` inside this one's
    worktree. A ``.git`` that arrives that way is not this member's tree, and
    three of twelve real member trees already carried one.

    ``uncommitted`` already excluded ``scratch/``; the disk walk did not, so
    the two halves of the check disagreed about the same paths.
    """
    _start("r6", [_task("p6-a1", "PRMD=1 SCRATCHREPO=1")], waves["repo"])
    a = _wait_ended("r6", "p6-a1")
    wt = Path(a["worktree"])
    assert (wt / "scratch" / "arms" / "other" / "c" / ".git").is_dir(), \
        "the stand-in made no repository under scratch/"
    assert stages.uncommitted(wt) == [], stages.uncommitted(wt)
    guard.tick()
    assert (wave.run_dir("r6") / "p6-a1.final").exists(), \
        "a member was held for a repository in its own scratch/"


def test_a_submodule_the_member_adds_is_held(waves):
    """A gitlink the BASE does not have is the member adding a repository.

    This case used to assert the opposite -- that a committed submodule is
    never held -- and that is what made the exemption member-controlled: the
    stand-in below clones a repository, declares it in ``.gitmodules`` and
    commits both, and reading the exemption at ``HEAD`` then called the
    member clean. Measured 2026-12-08 (rework round 3): ``uncommitted()`` was
    ``[]`` with the clone on disk.

    A submodule the base ALREADY declares is still exempt, and that is the
    other half of the pair
    (``test_a_second_repository_is_found_in_every_shape.py::
    test_a_committed_submodule_is_not_held``), so this is not "hold every
    gitlink": it is "hold the one the member made".
    """
    _start("r7", [_task("p7-a1", "PRMD=1 SUBMODULE=1")], waves["repo"])
    a = _wait_ended("r7", "p7-a1")
    wt = Path(a["worktree"])
    assert (wt / "submod" / ".git").exists(), "the stand-in made no submodule"
    status = subprocess.run(["git", "ls-files", "-s"], cwd=wt,
                            capture_output=True, text=True).stdout
    assert "160000" in status, status
    # The base the member started from has no such gitlink -- the premise.
    # The hold is asserted first, so the base fails on the hold it does not
    # apply (it reads the gitlink at HEAD, where the member put it) and not on
    # a helper's existence.
    assert "submod/" in stages.uncommitted(wt), stages.uncommitted(wt)
    assert stages._base_commit(wt), "the member's base was not recorded"
    assert stages._committed_gitlinks(wt) == set(), \
        stages._committed_gitlinks(wt)
    guard.tick()
    assert not (wave.run_dir("r7") / "p7-a1.final").exists(), \
        "a member was called final with the repository it added still in it"


# --------------------------------------------------------------------------
# The note, which is the half that makes the hold clearable.
# --------------------------------------------------------------------------

def test_a_nested_root_is_sent_out_of_the_tree_not_staged(tmp_path):
    """The note is what a held member reads, and its advice has to be
    POSSIBLE. ``rm`` is refused to a member by its own policy, and ``git add``
    of a ``.git`` that is a gitlink commits the submodule -- so "git add or
    rm" named no act that both works and is allowed.

    The repository is real and the note is given the worktree, because either
    alone proves nothing: a trailing ``/`` is what git writes for an untracked
    folder too, so the move-out paragraph may only be said about a path the
    scan confirmed.
    """
    tree = tmp_path / "wt"
    tree.mkdir()
    subprocess.run(["git", "init", "-q", "--bare", str(tree / "other-repo")],
                   check=True, capture_output=True)
    # The half that can be asked without the worktree: git names it dirty at
    # all, which is what makes the note reachable.
    paths = stages.uncommitted(tree)
    assert "other-repo/" in paths, paths
    # Without the worktree nothing is confirmed, so the note must NOT say
    # "SECOND REPOSITORY" -- a trailing slash is what git writes for an
    # untracked folder of ordinary files too, and this call is the one both
    # sides accept. On the base it says exactly the wrong thing here.
    unconfirmed = stages._dirty_note(["other-repo/"])
    assert "SECOND REPOSITORY" not in unconfirmed, unconfirmed
    assert "move" not in unconfirmed.lower(), unconfirmed
    # ... and with the worktree, which is the repair: the same path is still
    # a tree, because the scan confirms it.
    note = stages._dirty_note(["other-repo/"], tree)
    assert "move" in note.lower(), note
    assert "$TMPDIR" in note or "scratch" in note, note
    assert "git add" in note and "do not" in note.lower(), note
    # Without the worktree nothing is confirmed, so the note asks for the
    # commit instead -- the act that keeps the work.
    assert "move" not in stages._dirty_note(["other-repo/"]).lower(), \
        stages._dirty_note(["other-repo/"])
    # The ordinary commit advice still applies to ordinary files.
    assert "git commit" in stages._dirty_note(["src/x.py"], tree)


def test_an_unfinished_scan_is_held_and_never_reported_as_a_path():
    """The budget fails closed: a tree nobody finished reading is held, and
    the mark that says so is never handed to a model as a file name."""
    mark = stages._NESTED_BUDGET_MARK
    note = stages._dirty_note([mark])
    assert mark not in note, "the scan mark reached the note"
    assert "too large" in note.lower() or "cannot" in note.lower(), note
    assert mark not in stages._listing([mark, "a.txt"])
    assert stages._listing([mark, "a.txt"]) != "(no file name could be read)"


def test_a_git_that_cannot_answer_still_reports_the_tree(tmp_path, monkeypatch):
    """``uncommitted`` must not answer ``[]`` when ``git status`` fails.

    The surviving mutant (rework round 3, item 6) returns the empty list on
    the failure path instead of the nested trees and scan marks, so a member
    whose git cannot answer is called clean with a repository still in its
    tree. The two halves are measured apart: the tree IS a repository (read
    from the disk, git never asked), and git DOES fail (``wave._git`` raises
    what a non-repository produces).
    """
    tree = tmp_path / "wt"
    tree.mkdir()
    subprocess.run(["git", "init", "-q", "--bare", str(tree / "other-repo")],
                   check=True, capture_output=True)
    # The disk half, measured without git at all.
    assert "other-repo" in stages.nested_repo_roots(tree)

    def refuses(*a, **k):
        raise subprocess.CalledProcessError(128, ["git", "status"])

    monkeypatch.setattr(stages.wave, "_git", refuses)
    got = stages.uncommitted(tree)
    # The mutant answers [] here, and the member is called clean.
    assert "other-repo/" in got, got
    # A scan that could not finish is carried the same way.
    monkeypatch.setattr(stages, "nested_repo_roots",
                        lambda wt, base=None: [stages._NESTED_BUDGET_MARK])
    assert stages._NESTED_BUDGET_MARK in stages.uncommitted(tree)

