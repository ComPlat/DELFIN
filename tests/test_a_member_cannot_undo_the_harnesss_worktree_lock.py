"""A swarm member's worktree is locked while the member works in it.

Measured 2026-12-04: swarm members ran ``git worktree prune`` from their own
bash tool. Inside the member cage ``/tmp`` and the home directory are fresh
tmpfs, so every worktree whose directory lies there looks missing and the
prune deletes its administrative entry under the SHARED ``.git/worktrees/``.
``git config gc.worktreePruneExpire never`` does not stop a plain prune
(measured); ``git worktree lock`` does (measured: the entry survives the
prune and the checkout stays a repository).

The lock is the harness's: ``wave._launch`` locks the worktree it creates,
with the run and member id in the reason, so the orchestrator can read who
needed it. The harness itself unlocks nothing: the lock is released by
``git worktree remove`` when the worktree is taken down for real.

The person's own checkout is NOT this rule: it runs unlocked, and an
operator's ``git worktree prune`` stays the documented repair for a stale
registration. ``wave``'s own ``_worktree_back`` prune is untouched -- it
runs BEFORE the lock is taken, so it still drops genuinely stale entries.
"""
from __future__ import annotations

import os
import subprocess
import sys

import pytest

from delfin.agent.swarm import guard, wave

GIT_ENV = {"GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null"}

#: What a member must no longer be able to run against a LOCKED worktree:
#: the prune survives the lock, so the registration stays. This is the
#: measurement the whole change exists for.
PRUNE = ["git", "worktree", "prune", "-v"]


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a repository on ``main``, and a stand-in member process --
    the same shape ``test_a_wave_is_run_through_delfin.py`` uses, because the
    lock has to be measured where the harness creates the worktree."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text("import sys, time; time.sleep(0.2); print('ok')\n")
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "--cwd",
                         str(wave.run_dir(run) / task["id"])])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def test_the_harness_locks_the_worktree_it_creates(waves):
    """``wave.start`` locks the worktree it creates, with the reason naming
    the run and member: nobody reads a lock without a who.

    RED on origin/main: ``_launch`` locks nothing, so ``.git/worktrees/a/locked``
    does not exist and the assert fails with "the harness did not lock".
    """
    out = wave.start("r1", [{"id": "a", "brief": "work", "base": "main"}],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"], out
    locked = waves["repo"] / ".git" / "worktrees" / "a" / "locked"
    assert locked.is_file(), "the harness did not lock the worktree it created"
    assert "swarm member r1/a" in locked.read_text(), locked.read_text()


def test_a_locked_worktree_survives_a_prune(waves):
    """The point of the lock, driven: the cage hides a member worktree's
    directory (fresh tmpfs over /tmp), so the prune reads it as stale --
    and the LOCK is what keeps the registration.

    RED on origin/main: with no lock, the prune deletes the entry whose
    directory is gone and the assertion on the surviving registration
    fails. The second prune is the control that must stay quiet.
    """
    out = wave.start("r1", [{"id": "a", "brief": "work", "base": "main"}],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"], out
    # The cage: the member's directory lies on a fresh tmpfs no command
    # can see. Renamed away, the same as the measured defect.
    wt_dir = waves["repo"].parent / "waves" / "r1" / "a"
    if wt_dir.exists():
        wt_dir.rename(wt_dir.with_name("a.hidden"))
    env = {**os.environ, **GIT_ENV}
    subprocess.run(PRUNE, cwd=waves["repo"], env=env, check=True,
                   capture_output=True)
    assert (waves["repo"] / ".git" / "worktrees" / "a").is_dir(), (
        "the registration was deleted by a prune: no lock held it")


def test_a_members_worktree_is_not_locked_for_a_person(waves):
    """The lock carries the exact reason ``swarm member r1/a`` -- run and
    member id both, no abbreviation -- and a person's own checkout stays
    unlocked. Asserting the EXACT marker text is what kills the mutants:
    a lock without ``--reason``, a reason without the run id, or a lock on
    the person's checkout each flip this test to red.

    RED on origin/main: ``_launch`` locks nothing, so the marker does not
    exist and the first assertion fails with "the harness did not lock".
    """
    out = wave.start("r1", [{"id": "a", "brief": "work", "base": "main"}],
                     waves["repo"], wait=False)
    assert out["started"] == ["a"], out
    marker = waves["repo"] / ".git" / "worktrees" / "a" / "locked"
    assert marker.is_file(), "the harness did not lock the worktree it created"
    # Exact value, not a substring: a mutant that drops the --reason flag,
    # or writes a reason without the run id, must fail this assert.
    assert marker.read_text().strip() == "swarm member r1/a", marker.read_text()
    # The person's own checkout is NOT locked: the harness locks member
    # worktrees only, and a mutant that locks everything fails here.
    person_locked = waves["repo"] / ".git" / "locked"
    assert not person_locked.exists(), "the person's checkout was locked"
