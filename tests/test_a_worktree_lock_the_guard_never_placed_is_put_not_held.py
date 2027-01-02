"""A worktree lock the harness never placed is put on, not held; a launch whose
lock does not stick is refused; the cage hands no member a writable worktree
git directory without a lock to hold.

Observed 2027-01-01 in a live run's ref-guard holds; reproduced by the tests
below on a throwaway repository:

* ``ref_guard.check_run`` held a live member with "the harness lock on its
  worktree was removed from inside the cage" when the lock had never been
  put: the member got its snapshot entry while idle, its worktree never
  locked (launched before the harness locked worktrees, or resumed through
  stale code), and the deploy exemption applied only at the first snapshot.
  The exemption now keys on whether this check has verified or put the lock.
* ``at_launch`` swallowed every failure of ``lock_member_worktree`` and
  nothing read the result: the launch went on with no ``locked`` file.
* ``api_client._member_git_binds`` binds the member's worktree git directory
  writable and holds ``<admin>/locked`` with ``--ro-bind-try``, which skips a
  file that does not exist: a member whose worktree is unlocked at the build
  of its cage can create, change or delete ``locked``.

Real git and real worktrees on a throwaway repository; the check driven
directly (``check_run`` with an explicit ``live`` set, no stop).
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent.swarm import ref_guard, wave, wtlock

GIT_ENV = {**os.environ,
           "GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_SYSTEM": os.devnull,
           "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@x.invalid",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@x.invalid"}
RUN = "lk1"


def _git(cwd, *args):
    r = subprocess.run(["git", *args], cwd=cwd, env=GIT_ENV,
                       capture_output=True, text=True)
    assert r.returncode == 0, f"git {args}: {r.stderr}"
    return r.stdout.strip()


@pytest.fixture
def run(tmp_path, monkeypatch):
    """Run ``lk1`` with members ``a`` and ``b``: real worktrees on
    ``wave/lk1/<tid>/head``, registered, NOT locked."""
    repo, root, home = tmp_path / "repo", tmp_path / "waves", tmp_path / "home"
    repo.mkdir()
    (home / ".delfin").mkdir(parents=True)
    _git(repo, "init", "-q", "-b", "main")
    (repo / "README").write_text("r\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "init")
    cfg = dict(wave._DEFAULTS, waves_root=str(root))
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls, *a, **k: home))
    monkeypatch.setenv("HOME", str(home))
    d = wave.run_dir(RUN)
    d.mkdir(parents=True)
    agents = {}
    for t in ("a", "b"):
        branch = f"wave/{RUN}/{t}/head"
        _git(repo, "worktree", "add", "-q", "-b", branch, str(d / t), "main")
        agents[t] = {"id": t, "branch": branch, "worktree": str(d / t)}
    (d / "state.json").write_text(json.dumps({"repo": str(repo), "agents": agents}))
    return {"repo": repo, "dir": d}


def _admin(w, tid):
    return Path(_git(w["dir"] / tid, "rev-parse", "--absolute-git-dir"))


def _lock(w, tid):
    wtlock.lock_member_worktree(w["repo"], w["dir"] / tid, RUN, tid, wave._git)


def _kinds():
    p = wave.run_dir(RUN) / "events.jsonl"
    return [json.loads(x)["kind"] for x in p.read_text().splitlines()
            if x.strip()] if p.is_file() else []


def _held(tid):
    return (wave.run_dir(RUN) / f"{tid}.{ref_guard.MARKER}").exists()


# --- (1) the guard: a lock it never placed is put, not held -------------------


def test_a_member_first_seen_idle_and_never_locked_is_locked_when_it_runs(run):
    """B gets its snapshot entry while idle (its worktree never locked), then
    runs with no launch through the guard: the lock is put, B not held."""
    _lock(run, "a")
    assert ref_guard.check_run(RUN, live={"a"}, stop=False) == []
    assert not (_admin(run, "b") / "locked").exists(), "fixture: b is locked"
    assert ref_guard.check_run(RUN, live={"a", "b"}, stop=False) == []
    assert not _held("b") and not _held("a")
    assert _kinds().count("worktree_lock_put") == 1, _kinds()
    assert (_admin(run, "b") / "locked").read_text().strip() == f"swarm member {RUN}/b"


def test_a_relock_that_does_not_stick_is_not_recorded_as_put(run):
    """B first seen idle, never locked, and its ``locked`` path a directory
    git can neither write nor remove: the relock does not read back, so the
    event says so instead of ``worktree_lock_put``."""
    _lock(run, "a")
    assert ref_guard.check_run(RUN, live={"a"}, stop=False) == []
    (_admin(run, "b") / "locked").mkdir()
    assert ref_guard.check_run(RUN, live={"a", "b"}, stop=False) == []
    assert "worktree_lock_put" not in _kinds(), _kinds()
    assert _kinds().count("worktree_lock_unreflected") == 1, _kinds()


def test_a_lock_the_guard_verified_and_that_is_then_removed_is_held(run):
    """The control: once the guard has seen B's lock, a missing one is a
    lifted lock -- put back and held."""
    _lock(run, "a")
    _lock(run, "b")
    assert ref_guard.check_run(RUN, live={"a"}, stop=False) == []
    assert ref_guard.check_run(RUN, live={"a", "b"}, stop=False) == []
    (_admin(run, "b") / "locked").unlink()
    holds = ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
    assert [h["id"] for h in holds] == ["b"], holds
    assert _held("b") and "removed" in (wave.run_dir(RUN) / "b.ref_tampered").read_text()
    assert (_admin(run, "b") / "locked").read_text().strip() == f"swarm member {RUN}/b"
    assert "worktree_lock_put" not in _kinds()


def test_a_lock_the_guard_put_and_that_is_then_removed_is_held(run):
    """A lock the guard itself put counts as placed: removed later, held."""
    _lock(run, "a")
    ref_guard.check_run(RUN, live={"a"}, stop=False)
    ref_guard.check_run(RUN, live={"a", "b"}, stop=False)          # puts b's
    (_admin(run, "b") / "locked").unlink()
    assert [h["id"] for h in ref_guard.check_run(RUN, live={"a", "b"}, stop=False)] == ["b"]


def test_a_lock_with_another_reason_is_held_even_unverified(run):
    """Only a MISSING lock is exempt; one carrying another reason was written
    by someone."""
    _lock(run, "a")
    ref_guard.check_run(RUN, live={"a"}, stop=False)
    (_admin(run, "b") / "locked").write_text("someone\n")
    assert [h["id"] for h in ref_guard.check_run(RUN, live={"a", "b"}, stop=False)] == ["b"]


# --- (2) the launch: a lock that does not stick refuses the launch ------------


def test_a_launch_whose_lock_is_not_put_is_refused(run, monkeypatch):
    calls = []
    monkeypatch.setattr(wtlock, "lock_member_worktree", lambda *a: calls.append(a))
    with pytest.raises(wave.WaveError, match="not launched"):
        ref_guard.at_launch(run["repo"], run["dir"] / "b", RUN, "b",
                            f"wave/{RUN}/b/head", wave._git)
    assert len(calls) == 2, "no retry"
    assert "worktree_lock_failed" in _kinds()
    assert not (_admin(run, "b") / "locked").exists()


def test_a_launch_whose_lock_sticks_at_the_retry_goes_on(run, monkeypatch):
    real, calls = wtlock.lock_member_worktree, []

    def flaky(*a):
        calls.append(a)
        if len(calls) > 1:
            real(*a)
    monkeypatch.setattr(wtlock, "lock_member_worktree", flaky)
    ref_guard.at_launch(run["repo"], run["dir"] / "b", RUN, "b",
                        f"wave/{RUN}/b/head", wave._git)
    assert len(calls) == 2
    assert (_admin(run, "b") / "locked").read_text().strip() == f"swarm member {RUN}/b"
    assert "worktree_lock_failed" not in _kinds() and not _held("b")


def test_a_launch_locks_once_when_the_lock_sticks(run, monkeypatch):
    real, calls = wtlock.lock_member_worktree, []
    monkeypatch.setattr(wtlock, "lock_member_worktree",
                        lambda *a: calls.append(a) or real(*a))
    ref_guard.at_launch(run["repo"], run["dir"] / "a", RUN, "a",
                        f"wave/{RUN}/a/head", wave._git)
    assert len(calls) == 1 and not _held("a")


def test_a_launch_into_a_directory_that_is_no_linked_worktree_reads_no_lock(run, tmp_path):
    """No ``.git`` file naming a worktree git directory: the cage binds no
    such directory writable, so there is no lock to read back."""
    plain = tmp_path / "plain"
    plain.mkdir()
    ref_guard.at_launch(run["repo"], plain, RUN, "c", f"wave/{RUN}/c/head", wave._git)
    assert "worktree_lock_failed" not in _kinds()


# --- (3) the cage: no writable worktree git directory without a lock ---------


def _binds(w, tid, monkeypatch):
    wt = w["dir"] / tid
    monkeypatch.setenv("DELFIN_SWARM_RUN", RUN)
    monkeypatch.setenv("DELFIN_AGENT_LABEL", f"{RUN}/{tid}")
    monkeypatch.setenv("DELFIN_MEMBER_REF", f"refs/heads/wave/{RUN}/{tid}/head")
    A._GIT_ROOTS_CACHE.clear()
    b = A._member_git_binds(str(wt), shell_sandbox._git_metadata_roots(str(wt)))
    return [b[i + 1] for i in range(0, len(b), 3) if b[i] == "--bind-try"], b


def test_a_locked_member_gets_its_worktree_git_directory_writable(run, monkeypatch):
    """The control: with ``locked`` present the binds are today's."""
    _lock(run, "a")
    writable, b = _binds(run, "a", monkeypatch)
    assert str(_admin(run, "a")) in writable, b
    assert str(_admin(run, "a") / "locked") in b


def test_an_unlocked_member_gets_no_writable_worktree_git_directory(run, monkeypatch):
    """``--ro-bind-try`` skips a ``locked`` that does not exist, so a
    writable worktree git directory would let the member make its own lock:
    the common dir read-only instead, as the failure path gives."""
    assert not (_admin(run, "b") / "locked").exists()
    writable, b = _binds(run, "b", monkeypatch)
    assert str(_admin(run, "b")) not in writable, b
    assert writable == [], b


# --- (4) review of the exemption: what it must not excuse ---------------------


def _snap():
    return json.loads((wave.run_dir(RUN) / ref_guard._SNAPSHOT).read_text())


def _unputtable(w, tid):
    """``locked`` made a directory: no reason reads back, and git neither
    unlocks nor locks it (the relock below cannot succeed)."""
    lk = _admin(w, tid) / "locked"
    lk.unlink(missing_ok=True)
    lk.mkdir()


def test_a_verified_lock_that_cannot_be_put_back_stays_held_at_every_look(run):
    """Once verified, a lock stays verified: a relock that does not stick
    must not turn the next look into the never-locked exemption."""
    _lock(run, "a")
    _lock(run, "b")
    ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
    _unputtable(run, "b")
    for _ in range(2):
        (wave.run_dir(RUN) / f"b.{ref_guard.MARKER}").unlink(missing_ok=True)
        holds = ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
        assert [h["id"] for h in holds] == ["b"], holds
    assert "worktree_lock_put" not in _kinds()


def test_a_member_live_at_the_last_look_is_not_excused_as_never_locked(run):
    """A snapshot entry live at the last look (written before ``locked`` was
    recorded) had its lock put or verified then: missing now, it is held."""
    _lock(run, "a")
    _lock(run, "b")
    ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
    snap = _snap()
    for v in snap.values():
        v.pop("locked", None)                      # the format before this change
    (wave.run_dir(RUN) / ref_guard._SNAPSHOT).write_text(json.dumps(snap))
    (_admin(run, "b") / "locked").unlink()
    holds = ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
    assert [h["id"] for h in holds] == ["b"], holds
    assert "worktree_lock_put" not in _kinds()


def test_the_never_locked_exemption_still_compares_the_refs(run, monkeypatch):
    """Excusing a missing lock excuses the lock only: a sibling that moved the
    member's branch meanwhile is found at that same look."""
    _lock(run, "a")
    ref_guard.check_run(RUN, live={"a"}, stop=False)     # b snapshotted idle
    wt_a, branch_b = run["dir"] / "a", f"wave/{RUN}/b/head"
    (wt_a / "x").write_text("x\n")
    _git(wt_a, "add", "x")
    _git(wt_a, "commit", "-qm", "x")
    _git(run["repo"], "update-ref", f"refs/heads/{branch_b}",
         _git(wt_a, "rev-parse", "HEAD"))
    monkeypatch.setattr(ref_guard.member_refs, "covers",
                        lambda w, b: w.endswith("/a/head") and b == branch_b)
    holds = ref_guard.check_run(RUN, live={"a", "b"}, stop=False)
    assert "worktree_lock_put" in _kinds()
    assert [h["id"] for h in holds] == ["a"], holds


def test_a_launch_onto_a_lock_without_a_reason_goes_on(run):
    """``git worktree lock`` without ``--reason`` leaves an empty ``locked``:
    the worktree IS locked (the cage holds the file), so the launch goes on
    and the check puts the harness's reason."""
    _git(run["repo"], "worktree", "lock", str(run["dir"] / "b"))
    assert (_admin(run, "b") / "locked").read_text() == ""
    ref_guard.at_launch(run["repo"], run["dir"] / "b", RUN, "b",
                        f"wave/{RUN}/b/head", wave._git)
    assert "worktree_lock_failed" not in _kinds()
