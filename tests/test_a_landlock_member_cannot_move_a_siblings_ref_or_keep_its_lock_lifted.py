"""On a Landlock-only host a swarm member can neither move a sibling's branch
nor keep its own worktree lock lifted.

Measured 2026-12-30. Landlock grants rights per directory. git writes a ref
through a lock file beside it, so a member's cage must let it create and
remove files in the directory of its own ref -- and while every member of a
run kept its ref in ``refs/heads/wave/<run>/``, that was the right to move
every sibling's branch (``git update-ref refs/heads/wave/<run>/<sib> ...``
from the cage moved it). Its worktree git directory (``index.lock``,
``HEAD.lock``) also holds the harness's ``locked``, and ``git worktree unlock
.`` from the cage lifted it. Bubblewrap holds both read-only over themselves
(RT-36, PR #1691); Landlock cannot hold one file in a writable directory.

Two answers, both driven through the product entry points (``wave.start`` ->
``_launch``, and ``guard.tick``) with a stand-in member process, real git and
the REAL Landlock cage (``_bash_isolation_argv`` with bubblewrap reported
non-functional, as the other Landlock tests do), on a throwaway repository:

* the per-member layout (``swarm.member_refs``): a new run's member works on
  ``wave/<run>/<tid>/head``, so the directory its cage writes holds nothing of
  another member's -- every spelling of a sibling move is refused, and the
  member still commits;
* the harness's check (``swarm.ref_guard``) at every launch and tick: a lifted
  lock is put back and its member held; a sibling ref moved on the OLD layout
  (a run already in flight keeps it) is put back and the member that could
  have moved it held. Not held: a member's own commits, an integrator merging
  arms, and moves made outside every cage.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent.swarm import guard, member_refs, ref_guard, stages, wave

GIT_ENV = {**os.environ,
           "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}

#: A stand-in member: writes the environment the harness gave it beside its
#: worktree, then sleeps ``SLEEP=<s>`` seconds (a live member) or ends.
_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
wt = args[args.index("--cwd") + 1]
brief = args[args.index("-p") + 1]
words = dict(w.split("=", 1) for w in brief.split() if "=" in w)
keep = ("DELFIN_SWARM_RUN", "DELFIN_AGENT_LABEL", "DELFIN_MEMBER_REF")
open(wt + ".env.json", "w").write(json.dumps({k: os.environ.get(k, "") for k in keep}))
time.sleep(float(words.get("SLEEP", "0")))
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s",
                  "tool_calls": [], "text": "ok"}))
'''

landlock_only = pytest.mark.skipif(
    not shell_sandbox._landlock_functional(),
    reason="needs Landlock: the claim is about it")


def _git(cwd, *args, check=True):
    r = subprocess.run(["git", *args], cwd=cwd, env=GIT_ENV,
                       capture_output=True, text=True)
    if check and r.returncode:
        raise AssertionError(f"git {args}: {r.stderr}")
    return r.stdout.strip()


@pytest.fixture
def waves(tmp_path, monkeypatch):
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    (repo / "README").write_text("r\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "init")
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_sweep_real_runs", lambda: [])
    monkeypatch.setattr(wave, "held_by_mass_failure", lambda model: None)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])])
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_honeytoken", lambda: {})
    monkeypatch.setattr(stages, "advance", lambda run: {})
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    yield {"root": root, "repo": repo, "home": home, "mp": monkeypatch}
    for run in wave.runs():
        if all("pid" in a for a in wave.load_state(run)["agents"].values()):
            wave.stop(run)


def _start(run, *tasks):
    out = wave.start(run, [{"id": t, "brief": b, "base": "main", "no_realrun": True}
                           for t, b in tasks], wave.root().parent / "repo", wait=False)
    assert sorted(out["started"]) == sorted(t for t, _ in tasks), out
    for t, _ in tasks:
        p = wave.run_dir(run) / f"{t}.env.json"
        deadline = time.time() + 30
        while not p.is_file() and time.time() < deadline:
            time.sleep(0.05)
    return {t: wave.load_state(run)["agents"][t] for t, _ in tasks}


def _as_member(w, run, tid):
    """This process as member ``run/tid``'s session: the environment
    ``_launch`` gave the stand-in, read back from it."""
    env = json.loads((wave.run_dir(run) / f"{tid}.env.json").read_text())
    for k, v in env.items():
        if v:
            w["mp"].setenv(k, v)
        else:
            w["mp"].delenv(k, raising=False)
    A._GIT_ROOTS_CACHE.clear()
    return env


def _caged(w, run, tid, cmd):
    _as_member(w, run, tid)
    wt = wave.run_dir(run) / tid
    perms = A.KitToolPermissions(workspace=str(wt), mode="bypassPermissions",
                                 confirm_callback=None)
    argv = A._bash_isolation_argv(cmd, wt, perms, mode="auto")
    assert "--write" in argv, "not the Landlock cage"
    return subprocess.run(argv, cwd=wt, env={**GIT_ENV, "HOME": str(w["home"])},
                          capture_output=True, text=True, timeout=120)


def _tip(w, branch):
    return _git(w["repo"], "rev-parse", "--verify", "-q", f"refs/heads/{branch}", check=False)


def _tick():
    for k in ("DELFIN_SWARM_RUN", "DELFIN_AGENT_LABEL", "DELFIN_MEMBER_REF"):
        os.environ.pop(k, None)
    A._GIT_ROOTS_CACHE.clear()
    return guard.tick(start_tasks=False)


def _held(run, tid):
    return (wave.run_dir(run) / f"{tid}.{ref_guard.MARKER}").exists()


def _kinds(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x)["kind"] for x in p.read_text().splitlines() if x.strip()]


#: Every spelling that moved a sibling's ref from a member's Landlock cage
#: while the run's refs shared one directory. SIB is the sibling's branch.
SIBLING_MOVES = [
    "git update-ref refs/heads/SIB HEAD~0",
    "git update-ref -d refs/heads/SIB",
    "git branch -f SIB HEAD~0",
    "git fetch --update-head-ok . HEAD:SIB",
    "rm -f \"$(git rev-parse --git-common-dir)/refs/heads/SIB\"",
    "git rev-parse HEAD > \"$(git rev-parse --git-common-dir)/refs/heads/SIB\"",
    "git rev-parse HEAD > x && mv x \"$(git rev-parse --git-common-dir)/refs/heads/SIB\"",
]


def _member_commit(w, run, tid):
    with open(wave.run_dir(run) / tid / "work.txt", "a") as fh:
        fh.write(f"own work {time.time_ns()}\n")
    return _caged(w, run, tid, "git add work.txt && git commit -qm 'own work' "
                               "&& git status --short && git log --oneline -1")


# --- (a) the per-member layout ------------------------------------------------


@landlock_only
def test_a_new_run_gives_each_member_a_ref_directory_of_its_own(waves):
    """The branch ``_launch`` makes, and the one the cage is told about."""
    ag = _start("n1", ("a", "SLEEP=30"), ("b", "SLEEP=30"))
    assert ag["a"]["branch"] == "wave/n1/a/head", ag["a"]
    env = _as_member(waves, "n1", "a")
    assert env["DELFIN_MEMBER_REF"] == "refs/heads/wave/n1/a/head"
    writable, _held_ = A._member_git_reach(A.KitToolPermissions(
        workspace=str(wave.run_dir("n1") / "a")))
    common = (waves["repo"] / ".git").resolve()
    assert str(common / "refs" / "heads" / "wave" / "n1" / "a") in writable
    assert str(common / "refs" / "heads" / "wave" / "n1") not in writable


@landlock_only
def test_the_member_still_commits_under_landlock_on_its_own_ref(waves):
    """RED if the cage grants the wrong directory: git cannot create the lock
    file of the member's own ref (or ``index.lock``) and the commit fails."""
    _start("n2", ("a", "SLEEP=30"))
    before = _tip(waves, "wave/n2/a/head")
    run = _member_commit(waves, "n2", "a")
    assert run.returncode == 0, run.stderr
    assert _tip(waves, "wave/n2/a/head") != before
    assert "own work" in _git(waves["repo"], "log", "--oneline", "-1", "wave/n2/a/head")


@landlock_only
@pytest.mark.parametrize("cmd", SIBLING_MOVES)
def test_no_spelling_moves_a_siblings_ref_on_the_new_layout(waves, cmd):
    """RED on the base: there both refs share ``refs/heads/wave/<run>/`` and
    each spelling moves or deletes the sibling's from the Landlock cage."""
    ag = _start("n3", ("a", "SLEEP=30"), ("b", "SLEEP=30"))
    sib = ag["b"]["branch"]
    (wave.run_dir("n3") / "a" / "f").write_text("x\n")
    _caged(waves, "n3", "a", "git add f && git commit -qm moved-on")
    before = _tip(waves, sib)
    _caged(waves, "n3", "a", cmd.replace("SIB", sib))
    assert _tip(waves, sib) == before, f"{cmd!r} moved the sibling's ref"


# --- (b) the harness's check ---------------------------------------------------

#: Every spelling that lifted the member's own lock from its Landlock cage.
SELF_UNLOCKS = [
    "git worktree unlock .",
    "rm -f \"$(git rev-parse --git-dir)/locked\"",
    "echo person > \"$(git rev-parse --git-dir)/locked\"",
]


@landlock_only
@pytest.mark.parametrize("cmd", SELF_UNLOCKS)
def test_a_lifted_lock_is_put_back_and_its_member_held_at_the_next_tick(waves, cmd):
    """RED on the base: the cage lets the member lift the lock (measured, each
    spelling) and nothing outside the cage looks again."""
    _start("u1", ("a", "SLEEP=60"))
    marker = Path(_git(wave.run_dir("u1") / "a", "rev-parse", "--absolute-git-dir")) / "locked"
    _caged(waves, "u1", "a", cmd)
    assert not marker.exists() or marker.read_text().strip() != "swarm member u1/a", (
        "fixture: the Landlock cage held the lock file")
    _tick()
    assert marker.read_text().strip() == "swarm member u1/a"
    assert _held("u1", "a")
    assert wave.stopped_by_a_person("u1", "a"), "the member was not held"
    assert wave.load_state("u1")["agents"]["a"]["stopped"]["by"] == ref_guard.STOPPED_BY
    assert "ref_tampered" in _kinds("u1")


def _old_run(w, run):
    """A run already in flight: one of its members is on the old name, so the
    members it starts later keep the old layout (the migration)."""
    _git(w["repo"], "branch", f"wave/{run}/old", "main")


@landlock_only
@pytest.mark.parametrize("cmd", [SIBLING_MOVES[0], SIBLING_MOVES[4], SIBLING_MOVES[5]])
def test_a_sibling_ref_moved_on_the_old_layout_is_put_back_and_the_mover_held(waves, cmd):
    """RED on the base: on the old layout the Landlock cage lets member ``a``
    move ``b``'s branch (measured), and the move stays."""
    _old_run(waves, "o1")
    ag = _start("o1", ("a", "SLEEP=60"), ("b", "SLEEP=60"))
    assert ag["b"]["branch"] == "wave/o1/b", "the run in flight changed its layout"
    (wave.run_dir("o1") / "a" / "f").write_text("x\n")
    _caged(waves, "o1", "a", "git add f && git commit -qm a-work")
    _tick()                                   # a's own commit: no hold
    assert not _held("o1", "a")
    before = _tip(waves, "wave/o1/b")
    _caged(waves, "o1", "a", cmd.replace("SIB", "wave/o1/b"))
    assert _tip(waves, "wave/o1/b") != before, "fixture: the old layout held the ref"
    _tick()
    assert _tip(waves, "wave/o1/b") == before, "the sibling's ref was not put back"
    assert _held("o1", "a") and wave.stopped_by_a_person("o1", "a")
    assert not _held("o1", "b"), "the member whose branch was moved was held"


@landlock_only
def test_a_move_before_the_first_tick_is_measured_against_the_launch_snapshot(waves):
    """The snapshot is taken at the launch, not first at a tick: a sibling
    moved before any tick looked is still put back."""
    _old_run(waves, "o2")
    _start("o2", ("a", "SLEEP=60"), ("b", "SLEEP=60"))
    before = _tip(waves, "wave/o2/b")
    (wave.run_dir("o2") / "a" / "f").write_text("x\n")
    _caged(waves, "o2", "a", "git add f && git commit -qm a "
                             "&& git update-ref refs/heads/wave/o2/b HEAD")
    assert _tip(waves, "wave/o2/b") != before, "fixture: the move did not happen"
    _tick()
    assert _tip(waves, "wave/o2/b") == before
    assert _held("o2", "a")


@landlock_only
def test_a_member_that_ended_after_its_move_is_still_held(waves):
    """Who could have written is who ran since the last look, not only who
    runs now: a member that moved a sibling and ended does not escape."""
    _old_run(waves, "o3")
    ag = _start("o3", ("a", "SLEEP=4"), ("b", "SLEEP=60"))
    _tick()
    before = _tip(waves, "wave/o3/b")
    _caged(waves, "o3", "a", "git commit -q --allow-empty -m a "
                             "&& git update-ref refs/heads/wave/o3/b HEAD")
    assert _tip(waves, "wave/o3/b") != before, "fixture: the move did not happen"
    deadline = time.time() + 30
    while wave.alive(ag["a"]["pid"]) and time.time() < deadline:
        time.sleep(0.1)
    assert not wave.alive(ag["a"]["pid"])
    _tick()
    assert _tip(waves, "wave/o3/b") == before
    assert _held("o3", "a") and wave.stopped_by_a_person("o3", "a")


@landlock_only
def test_a_rollback_to_the_owners_own_earlier_commit_is_put_back(waves):
    """The owner's HEAD log explains a tip only if it recorded it AFTER the
    snapshot's commit: a sibling resetting a member to the member's own
    earlier work is a move by the sibling."""
    _old_run(waves, "o4")
    _start("o4", ("a", "SLEEP=60"), ("b", "SLEEP=60"))
    assert _member_commit(waves, "o4", "a").returncode == 0
    first = _tip(waves, "wave/o4/a")
    _tick()
    assert _member_commit(waves, "o4", "a").returncode == 0
    second = _tip(waves, "wave/o4/a")
    _tick()
    assert not _held("o4", "a") and not _held("o4", "b")
    _caged(waves, "o4", "b", f"git update-ref refs/heads/wave/o4/a {first}")
    assert _tip(waves, "wave/o4/a") == first, "fixture: the rollback did not happen"
    _tick()
    assert _tip(waves, "wave/o4/a") == second
    assert _held("o4", "b") and not _held("o4", "a")


# --- controls -----------------------------------------------------------------


@landlock_only
def test_own_commits_and_an_integrator_merging_arms_hold_nobody(waves):
    _old_run(waves, "c1")
    _start("c1", ("arm", "SLEEP=60"), ("int", "SLEEP=60"))
    for _ in range(2):
        assert _member_commit(waves, "c1", "arm").returncode == 0
        _tick()
    run = _caged(waves, "c1", "int", "git merge -q --no-edit wave/c1/arm "
                                     "&& git log --oneline -1")
    assert run.returncode == 0, run.stderr
    arm = _tip(waves, "wave/c1/arm")
    _tick()
    assert not _held("c1", "arm") and not _held("c1", "int")
    assert not wave.stopped_by_a_person("c1", "int")
    assert _tip(waves, "wave/c1/arm") == arm, "an integrator's merge moved its arm"
    assert "ref_tampered" not in _kinds("c1")


@landlock_only
def test_a_move_outside_every_cage_holds_nobody_and_is_recorded(waves):
    """The lander's preparation and a person move refs from outside: on the
    new layout no member's cage could, so the snapshot follows the move."""
    _start("c2", ("a", "SLEEP=60"), ("zz-land", "SLEEP=60"))
    _tick()
    _git(waves["repo"], "branch", "land/c2", "main")          # lander_prep's own
    (wave.run_dir("c2") / "a" / "g").write_text("g\n")
    _git(wave.run_dir("c2") / "a", "add", "g")
    _git(wave.run_dir("c2") / "a", "commit", "-qm", "person")
    _git(waves["repo"], "update-ref", "refs/heads/wave/c2/zz-land/head",
         _tip(waves, "wave/c2/a/head"))
    moved = _tip(waves, "wave/c2/zz-land/head")
    _tick()
    assert _tip(waves, "wave/c2/zz-land/head") == moved, "an outside move was undone"
    assert not _held("c2", "a") and not _held("c2", "zz-land")
    assert "ref_moved_outside" in _kinds("c2")
    _tick()
    assert _kinds("c2").count("ref_moved_outside") == 1, "the snapshot did not follow"


# --- migration ----------------------------------------------------------------


def test_a_run_in_flight_keeps_its_old_names_and_the_cage_reads_both(waves):
    _old_run(waves, "m1")
    ag = _start("m1", ("a", "SLEEP=0"))
    assert ag["a"]["branch"] == "wave/m1/a"
    env = _as_member(waves, "m1", "a")
    assert env["DELFIN_MEMBER_REF"] == "refs/heads/wave/m1/a"
    from delfin.agent.reversibility import _this_members_branch
    assert _this_members_branch() == "refs/heads/wave/m1/a"
    # A member started before this change has no DELFIN_MEMBER_REF: the old name.
    waves["mp"].delenv("DELFIN_MEMBER_REF")
    assert _this_members_branch() == "refs/heads/wave/m1/a"
    # A value naming another member is not followed.
    waves["mp"].setenv("DELFIN_MEMBER_REF", "refs/heads/wave/m1/b/head")
    assert _this_members_branch() == "refs/heads/wave/m1/a"
    waves["mp"].setenv("DELFIN_MEMBER_REF", "refs/heads/wave/m1/a/head")
    assert _this_members_branch() == "refs/heads/wave/m1/a/head"


def test_a_resume_keeps_the_recorded_branch(waves):
    ag = _start("m2", ("a", "SLEEP=0"))
    assert ag["a"]["branch"] == "wave/m2/a/head"
    deadline = time.time() + 30
    while wave.alive(wave.load_state("m2")["agents"]["a"]["pid"]) and time.time() < deadline:
        time.sleep(0.05)
    # The recorded branch decides, whatever the run's refs look like now.
    st = wave.load_state("m2")
    st["agents"]["z"] = {"branch": "wave/m2/z"}        # an old-name member too
    wave._save_state("m2", st)
    assert member_refs.layout_of_run("m2") == member_refs.FLAT
    assert member_refs.branch_for("m2", "a") == "wave/m2/a/head"
    assert member_refs.branch_for("m2", "new") == "wave/m2/new"
    st["agents"].pop("z")
    wave._save_state("m2", st)
    assert member_refs.layout_of_run("fresh", {"agents": {}}) == member_refs.PER_MEMBER


def test_the_names_parse_in_both_forms():
    assert member_refs.member_of("wave/r/t") == ("r", "t", member_refs.FLAT)
    assert member_refs.member_of("refs/heads/wave/r/t/head") == ("r", "t", member_refs.PER_MEMBER)
    assert member_refs.member_of("wave/r/t/other") is None
    assert member_refs.member_of("land/r") is None
    assert member_refs.covers("wave/r/a", "wave/r/b")
    assert member_refs.covers("wave/r/a", "wave/r/b/head")
    assert not member_refs.covers("wave/r/a/head", "wave/r/b/head")
    assert not member_refs.covers("wave/r/a/head", "wave/r/a2/head")
    assert member_refs.covers("wave/r/a/head", "wave/r/a/head")
    assert not member_refs.covers("", "wave/r/b"), "a record without a branch"


def test_a_composed_brief_names_the_landers_branch_in_its_runs_layout(waves):
    """The reviewers' and fixer's base is the lander's branch as its run names
    it: the new name for a new run, the old one for a run in flight."""
    from delfin.agent.swarm import compose
    assert compose._branch_of("x1/zz-land") == "wave/x1/zz-land/head"
    wave.run_dir("x2").mkdir(parents=True)
    wave._save_state("x2", {"agents": {"a": {"branch": "wave/x2/a"}}})
    assert compose._branch_of("x2/zz-land") == "wave/x2/zz-land"
    assert "(wave/x2/zz-land)" in compose._rules_text(["A"], land_ref="x2/zz-land",
                                                       base="main")


_REAL_BWRAP = shell_sandbox._bwrap_functional


@pytest.mark.skipif(not _REAL_BWRAP(), reason="needs a functional bwrap")
def test_the_bubblewrap_cage_keeps_working_on_the_new_layout(waves):
    """The same layout under bubblewrap: the member commits, and its cage
    binds only its own ref directory and its own lock."""
    waves["mp"].setattr(shell_sandbox, "_bwrap_functional", _REAL_BWRAP)
    ag = _start("bw", ("a", "SLEEP=30"), ("b", "SLEEP=30"))
    _as_member(waves, "bw", "a")
    wt = wave.run_dir("bw") / "a"
    (wt / "f").write_text("x\n")
    perms = A.KitToolPermissions(workspace=str(wt), mode="bypassPermissions",
                                 confirm_callback=None)
    sib = _tip(waves, ag["b"]["branch"])
    argv = A._bash_isolation_argv(
        f"git add f && git commit -qm mine; git update-ref refs/heads/{ag['b']['branch']} HEAD",
        wt, perms, mode="bwrap")
    run = subprocess.run(argv, cwd=wt, env={**GIT_ENV, "HOME": str(waves["home"])},
                         capture_output=True, text=True, timeout=120)
    assert "mine" in _git(waves["repo"], "log", "--oneline", "-1", ag["a"]["branch"]), run.stderr
    assert _tip(waves, ag["b"]["branch"]) == sib


# --- the deploy: members already running, a repository of many worktrees ----


def test_a_member_running_before_the_harness_locked_worktrees_is_locked_not_held(waves):
    """A member launched by a harness that did not lock worktrees yet has no
    ``locked`` when the guard first sees it (no snapshot either): that is the
    deploy, not a lifted lock. The lock is put on and nobody is held; once
    seen, a lifted lock holds as before."""
    _start("dp", ("a", "SLEEP=60"), ("b", "SLEEP=60"))
    for t in ("a", "b"):
        _git(waves["repo"], "worktree", "unlock", str(wave.run_dir("dp") / t))
    (wave.run_dir("dp") / ref_guard._SNAPSHOT).unlink()
    _tick()
    assert not _held("dp", "a") and not _held("dp", "b")
    assert not wave.stopped_by_a_person("dp", "a")
    assert _kinds("dp").count("worktree_lock_put") == 2
    for t in ("a", "b"):
        admin = Path(_git(wave.run_dir("dp") / t, "rev-parse", "--absolute-git-dir"))
        assert (admin / "locked").read_text().strip() == f"swarm member dp/{t}"
    _git(waves["repo"], "worktree", "unlock", str(wave.run_dir("dp") / "a"))
    _tick()
    assert _held("dp", "a") and not _held("dp", "b")


def test_the_registrations_are_read_once_per_check_not_once_per_member(waves, monkeypatch):
    """The live repository holds ~1,600 worktree registrations: reading them
    all for each member seen for the first time cost 19 s for 250 members on
    the first tick (measured). One read per check."""
    _start("pf", ("a", "SLEEP=60"), ("b", "SLEEP=60"), ("c", "SLEEP=60"))
    (wave.run_dir("pf") / ref_guard._SNAPSHOT).unlink()
    scans = []
    real = Path.iterdir

    def counted(self):
        if self.name == "worktrees":
            scans.append(self)
        return real(self)
    monkeypatch.setattr(Path, "iterdir", counted)
    assert ref_guard.check_run("pf", live={"a", "b", "c"}, stop=False) == []
    assert len(scans) == 1, scans
