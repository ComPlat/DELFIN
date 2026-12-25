"""A git ``index.lock`` is removed only when a process was PROVEN not to hold it.

``delfin.dashboard.git_write`` clears a stale ``index.lock`` before every
dashboard/agent git write. On the base tree its keeper asked ``lsof`` and
answered "not in use" whenever ``lsof`` itself failed — missing binary,
timeout, odd exit code — so ``ensure_git_index_lock_clear`` deleted a lock
a LIVE git still held, corrupting that git's index write. The rule these
tests pin: absence of evidence of freedom is evidence to keep the lock
(fail closed), and the removal itself goes through the one safe break step
(:func:`delfin.agent.bash_jobs.break_stale_lock`: rename aside, re-check,
put back untouched if a holder turned up in between), so a breaker can
never delete a lock another holder just took.

Each fake ``lsof`` here is a ``subprocess.run`` stand-in returning the real
lsof exit codes (0 = some process has the file open, 1 = nothing matched);
the code under test reads only the exit code, exactly like production.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.dashboard import git_write


class _FakeLsof:
    """subprocess.run stand-in answering per lsof's real exit codes."""

    def __init__(self, script):
        # script: list of exit codes, consumed per call; the last repeats.
        self.script = list(script)
        self.calls: list[str] = []
        self.kwargs: list[dict] = []

    def __call__(self, cmd, *args, **kwargs):
        self.calls.append(" ".join(str(c) for c in cmd))
        self.kwargs.append(dict(kwargs))
        code = self.script.pop(0) if len(self.script) > 1 else self.script[0]
        return subprocess.CompletedProcess(cmd, code, stdout="", stderr="")

    def missing(self, cmd, *args, **kwargs):
        """The lsof binary itself is absent — what subprocess.run raises."""
        self.calls.append(" ".join(str(c) for c in cmd))
        raise FileNotFoundError(2, "lsof: command not found")


@pytest.fixture
def repo(tmp_path):
    """A checkout holding an index.lock; returns (repo_dir, lock_path)."""
    gitdir = tmp_path / ".git"
    gitdir.mkdir()
    lock = gitdir / "index.lock"
    lock.write_bytes(b"index being written")
    return tmp_path, lock


def _patch(monkeypatch, fake):
    monkeypatch.setattr(git_write.subprocess, "run", fake)


# -- the real bug: an unknown verdict must mean 'do not remove' --------------

def test_a_missing_lsof_never_removes_the_lock(repo, monkeypatch):
    """lsof absent -> wait fails with a clear error; the lock survives.

    Red on the base: git_index_lock_in_use swallowed the FileNotFoundError
    and answered False, so the lock was unlinked and True returned."""
    fake = _FakeLsof([])
    monkeypatch.setattr(git_write.subprocess, "run", fake.missing)
    with pytest.raises(RuntimeError, match="lsof cannot tell"):
        git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                              wait_seconds=0.0)
    assert repo[1].exists(), "a lock nobody proved free was deleted"
    assert repo[1].read_bytes() == b"index being written"


def test_an_unexpected_lsof_exit_code_never_removes_the_lock(repo, monkeypatch):
    """lsof failing (exit 2) is 'unknown', not 'free' — same rule, other path.

    Red on the base: returncode 2 answered 'not in use' and the lock was
    removed."""
    _patch(monkeypatch, _FakeLsof([2]))
    with pytest.raises(RuntimeError, match="lsof cannot tell"):
        git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                              wait_seconds=0.0)
    assert repo[1].exists()


def test_in_use_reads_true_when_lsof_cannot_answer(repo, monkeypatch):
    """The public verdict fails closed: unknown counts as in use.

    Red on the base: the swallowed exception returned False — 'free' — for
    a lock nothing had cleared."""
    monkeypatch.setattr(git_write.subprocess, "run", _FakeLsof([]).missing)
    assert git_write.git_index_lock_in_use(repo[0]) is True


# -- controls: behaviour that must not drift (green on both trees) -----------

def test_a_lock_a_live_process_holds_is_kept(repo, monkeypatch):
    """lsof says held (exit 0): wait out the deadline, raise, keep the lock —
    and every lsof call is bounded by a timeout.

    Red on the base: the base asked lsof with no ``timeout``, so a hung lsof
    hung the whole dashboard git path indefinitely; a bounded lsof can only
    slow the wait, never wedge it."""
    fake = _FakeLsof([0])
    _patch(monkeypatch, fake)
    with pytest.raises(RuntimeError, match="another git process is still using"):
        git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                              wait_seconds=0.0)
    assert repo[1].exists()
    assert fake.kwargs and all(
        kw.get("timeout") == 10.0 for kw in fake.kwargs), (
        f"lsof was called without the 10 s bound: {fake.kwargs}")


def test_a_proven_free_lock_is_removed_once(repo, monkeypatch):
    """lsof positively says free (exit 1): the stale lock goes, once, through
    the safe break step, and no break debris is left behind.

    Red on the base: the base removed the lock with a bare unlink right after
    the one judgement lsof — no rename aside, no recheck on it. The second
    lsof call naming the renamed-aside file is the removal proving it went
    through :func:`bash_jobs.break_stale_lock`."""
    fake = _FakeLsof([1])
    _patch(monkeypatch, fake)
    assert git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                                 wait_seconds=0.0) is True
    assert not repo[1].exists()
    leftovers = [p.name for p in repo[0].glob(".git/index.lock.broken-*")]
    assert leftovers == [], f"break debris left: {leftovers}"
    assert len(fake.calls) == 2, (
        f"expected judgement + recheck on the aside, saw: {fake.calls}")
    assert ".broken-" in fake.calls[1], (
        f"the removal did not go through the rename-aside break step; "
        f"recheck call was: {fake.calls[1]!r}")


# -- the two-holder race: the break step's recheck ----------------------------

def test_a_lock_reclaimed_during_the_break_is_put_back_untouched(repo, monkeypatch):
    """A git took the lock between the judgement and the rename.

    The first lsof says free; the recheck on the renamed-aside file says
    held. The owner step must put the lock back byte-identical and the
    caller must then treat it as live — never delete what the new holder
    just took. Red on the base: the bare unlink removed the live lock."""
    _patch(monkeypatch, _FakeLsof([1, 0]))   # free at judgement, held at recheck
    with pytest.raises(RuntimeError, match="another git process"):
        git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                              wait_seconds=0.0)
    assert repo[1].exists(), "a lock a fresh holder took was deleted"
    assert repo[1].read_bytes() == b"index being written"
    leftovers = [p.name for p in repo[0].glob(".git/index.lock.broken-*")]
    assert leftovers == [], f"break debris left: {leftovers}"


def test_a_reclaim_then_release_returns_that_nothing_was_removed(repo, monkeypatch):
    """A break that was reclaimed, then released by its fresh holder, ends
    with NOTHING claimed as removed: the caller's 'stale lock cleared' flag
    must stay False, because what stood at the path at the end was someone
    else's lock, released — not a stale one we broke.

    The fake deletes the (put-back) lock when it is asked a third time,
    standing in for the fresh holder releasing it."""
    calls: list[int] = []

    def scripted(cmd, *args, **kwargs):
        calls.append(1)
        if len(calls) == 2:                   # the recheck inside the break
            code = 0                          # a holder appeared: put back
        elif len(calls) >= 3:
            repo[1].unlink(missing_ok=True)   # that holder releases
            code = 1
        else:
            code = 1                          # judged free
        return subprocess.CompletedProcess(cmd, code, stdout="", stderr="")

    monkeypatch.setattr(git_write.subprocess, "run", scripted)
    result = git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                                   wait_seconds=0.0)
    assert result is False, "a reclaimed lock was reported as one we removed"
    assert not repo[1].exists()


def test_a_lock_broken_without_ever_being_removable_is_never_spun_on(
        repo, monkeypatch):
    """A pathological re-claim cycle terminates with an error, never spins.

    The break is reclaimed every round (the recheck always says held), so
    the caller must give up with a clear message instead of looping for the
    whole wait. Red under a loop without the reclaim bound: it hangs."""
    n = {"i": 0}

    def scripted(cmd, *args, **kwargs):
        n["i"] += 1
        # odd = judgement (free), even = the break's recheck (held): put back
        code = 1 if n["i"] % 2 else 0
        return subprocess.CompletedProcess(cmd, code, stdout="", stderr="")

    monkeypatch.setattr(git_write.subprocess, "run", scripted)
    with pytest.raises(RuntimeError, match="removable 4 times"):
        git_write.ensure_git_index_lock_clear(repo[0], "Git write",
                                              wait_seconds=30.0)
    assert repo[1].exists()
    # exactly 4 judged-free breaks are tried (judge + recheck each); an
    # off-by-one in the cap would try a different number and say so.
    assert n["i"] == 8, f"expected 4 break attempts, saw {n['i'] // 2}"


# -- the product path reaches it (rule 2): every dashboard/agent git write ----

def test_run_git_write_refuses_to_touch_the_repository_while_lsof_is_blind(
        repo, monkeypatch):
    """The real entry point: run_git_write must not run git — nor delete the
    lock — when the lock's freedom cannot be established.

    Red on the base: ensure_git_index_lock_clear removed the lock and the
    git command ran anyway.
    """
    monkeypatch.setattr(git_write.subprocess, "run", _FakeLsof([]).missing)
    with pytest.raises(RuntimeError, match="lsof cannot tell"):
        git_write.run_git_write(repo[0], "status")
    assert repo[1].exists()
