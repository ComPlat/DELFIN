"""The final door refuses an empty-integrator final while its arms have
commits, and defers a final while the member is live (package items b/c).

RED on origin/main for the reason each test names: ``_final_guard`` — the
ONE door every final passes (``stages._mark_final`` calls
``final_guard.final_guard`` at stages.py:1082) — had no empty-branch-arm
check and no fresh-state liveness re-read, so a 0-commit integrator was
finalised while its arms had commits (t-tui-p0, measured 2026-12-27: ``git
rev-list --count origin/main..wave/t-tui-p0/t-tui-p0-int`` = 0 with
``<tid>.final`` written 6.7 s after the resume, the session ending 650 s
later on the empty branch), and a final was marked while the member was
live. Every test drives the ONE final writer ``stages._mark_final``, the
product path the tick's pass walks, so the door refusal is observable as the
hold row it returns and the defect as the ``.final`` marker main wrote. A
control shows what must not change.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import final_guard, stages, wave

_MEMBER = r'''
import json
import os
import sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
Path = __import__("pathlib").Path
Path("scratch/PR.md").write_text("nothing to merge because\n")
res = "incomplete" if "incomplete" in brief else "done"
print(json.dumps({"type": "result", "stop_reason": res,
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] * 3, "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository and stand-in members (no model, no
    network): the fixture of test_a_member_stopped_by_the_output_ceiling_is_
    resumed_once.py. The stub imports nothing of delfin."""
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"], ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member = tmp_path / "member.py"
    member.write_text(_MEMBER)
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9, slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    t = {"id": tid, "brief": brief, "provider": "", "model": "",
         "base": "main", "no_realrun": True}
    t.update(kw)
    return t


def _wait_ended(run, tid, n_results, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            text = Path(a["log"]).read_text(errors="replace")
            if text.count('{"type": "result"') >= n_results:
                return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end session {n_results}")


def _commit_one(wt, name, n):
    (wt / name).write_text(f"{name} {n}\n")
    subprocess.run(["git", "add", name], cwd=wt, check=True)
    subprocess.run(["git", "commit", "-qm", f"{name} {n}"], cwd=wt, check=True)


def _start_integrator_with_arms(waves, run, arm_commits, pr_reason=True):
    """One ``<pkg>-int`` integrator plus two arms; each arm commits ahead as
    ``arm_commits`` names (real commits in a real tiny git repository). The
    integrator's task carries ``collect`` naming the arms — the same shape
    ``stages._arm_commits`` reads in production."""
    tasks = [_task("pkg-int", "done", collect=["" + run + "/pkg-a",
                                               "" + run + "/pkg-b"]),
             _task("pkg-a", "done"), _task("pkg-b", "done")]
    wave.start(run, tasks, str(waves["repo"]), wait=False)
    for t in tasks:
        _wait_ended(run, t["id"], 1)
    st = wave.load_state(run)
    for tid, n in arm_commits.items():
        wt = Path(st["agents"][tid]["worktree"])
        for i in range(n):
            _commit_one(wt, f"work-{tid}.txt", i)
    if not pr_reason:
        wt = Path(st["agents"]["pkg-int"]["worktree"])
        (wt / "scratch/PR.md").write_text("# no reason line\n")


def test_an_empty_integrator_branch_with_arms_ahead_is_never_final(waves):
    """RED on main: ``_final_guard`` (stages.py:1082) had no empty-branch-arm
    check, so ``_mark_final`` wrote ``pkg-int.final`` on a 0-commit branch
    while its arms had commits (t-tui-p0's shape). On the branch the door
    refuses: ``_mark_final`` returns the undelivered hold, why starting
    ``needs manager:``, and no final is written."""
    _start_integrator_with_arms(waves, "r1", {"pkg-a": 3, "pkg-b": 0})
    held = stages._mark_final("r1", "pkg-int", "after its real run\n")
    assert held is not None, "the door must refuse a 0-commit integrator"
    assert str(held.get("why") or "").startswith("needs manager:")
    assert not (wave.run_dir("r1") / "pkg-int.final").exists()


def test_an_empty_reason_line_is_refused(waves):
    """RED on main: ``_mark_final`` finalised it either way — no check
    existed. ``nothing to merge because`` with NOTHING after it names no
    reason and is refused on the branch: no final, a ``needs manager:``
    hold."""
    _start_integrator_with_arms(waves, "r3", {"pkg-a": 3, "pkg-b": 0})
    held = stages._mark_final("r3", "pkg-int", "ended twice with an empty branch\n")
    assert held is not None
    assert str(held.get("why") or "").startswith("needs manager:")
    assert not (wave.run_dir("r3") / "pkg-int.final").exists()


def test_the_reason_line_lets_an_empty_integrator_final_pass(waves):
    """REWRITTEN (was the pass-path control): ``nothing to merge because
    the arms duplicate main`` — a NON-EMPTY reason — no longer passes the
    door. The reason is the member's OWN text about ITS OWN work; it cannot
    certify the arms' work merged, so the door holds ``needs manager:`` and
    names what the member said. A person decides (the safety review's
    self-certification finding)."""
    _start_integrator_with_arms(waves, "r2", {"pkg-a": 3, "pkg-b": 0})
    wt = Path(wave.load_state("r2")["agents"]["pkg-int"]["worktree"])
    (wt / "scratch/PR.md").write_text(
        "nothing to merge because the arms duplicate main\n")
    held = stages._mark_final("r2", "pkg-int", "after its real run\n")
    assert held is not None, "the member's own reason cannot pass the door"
    assert str(held.get("why") or "").startswith("needs manager:"), held
    assert "the member says:" in str(held.get("why") or ""), held
    assert not (wave.run_dir("r2") / "pkg-int.final").exists()


def test_a_final_is_deferred_while_the_member_is_live(waves):
    """RED on main: ``_final_guard`` read liveness from the snapshot the pass
    started with, so a member whose resume brought it back was marked final
    mid-session (F1: ``pkg-int.final`` landed 6.7 s after the resume; the
    session ended 650 s later on an empty branch). On the branch the door
    re-reads the state FRESH and defers: ``_mark_final`` returns a hold row
    naming the live member, and no ``.final`` is written."""
    _start_integrator_with_arms(waves, "r4", {"pkg-a": 3, "pkg-b": 0})
    wt = Path(wave.load_state("r4")["agents"]["pkg-int"]["worktree"])
    (wt / "scratch/PR.md").write_text(
        "nothing to merge because the arms duplicate main\n")
    # The member is live again: a fresh process holds its recorded pid, no
    # fingerprint and no started stamp (the plain-pid record shape).
    st = wave.load_state("r4")
    st["agents"]["pkg-int"] = dict(st["agents"]["pkg-int"],
                                   pid=os.getpid(), proc_start="")
    st["agents"]["pkg-int"].pop("started", None)
    wave._save_state("r4", st)
    held = stages._mark_final("r4", "pkg-int", "after its real run\n")
    assert held is not None, "the door must defer a live member"
    assert "live" in str(held.get("why") or "")
    assert not (wave.run_dir("r4") / "pkg-int.final").exists()


def test_an_arm_with_commits_ending_done_is_final_as_today(waves):
    """CONTROL (green on main and on the branch): an arm that ends ``done``
    with commits on its branch is final as today — the refusal and the
    deferral change nothing for it (the arm is not an integrator and its
    branch is ahead)."""
    _start_integrator_with_arms(waves, "r10", {"pkg-a": 3, "pkg-b": 0})
    held = stages._mark_final("r10", "pkg-a", "after its real run\n")
    assert held is None, held
    assert (wave.run_dir("r10") / "pkg-a.final").exists()


def test_a_non_integrator_final_pays_no_git_call(waves, monkeypatch):
    """Review point 4: the empty-integrator check's git read is the
    INTEGRATOR's. Before the fix ``branch_commits`` ran for EVERY final, so a
    non-integrator (an arm) paid a ``git rev-list --count`` per final whose
    answer decides nothing for it. Killed by: counting ``gitrefs.count_ahead``
    calls during a non-integrator's final — zero after the fix, >=1 before
    (the mutant hoists the call back out of the ``is_integrator`` check). The
    integrator's own final still reads (the control below)."""
    _start_integrator_with_arms(waves, "r-gitcost", {"pkg-a": 3, "pkg-b": 0})
    from delfin.agent.swarm import gitrefs
    calls = []
    real = gitrefs.count_ahead

    def counted(*args, **kw):
        calls.append(1)
        return real(*args, **kw)

    monkeypatch.setattr(gitrefs, "count_ahead", counted)
    # A non-integrator final: no git read for its branch count.
    held = stages._mark_final("r-gitcost", "pkg-a", "after its real run\n")
    assert held is None, held
    assert calls == [], f"a non-integrator final paid {len(calls)} git call(s)"
    # The integrator's own final still reads its branch (the check is not dead).
    calls.clear()
    held = stages._mark_final("r-gitcost", "pkg-int", "after its real run\n")
    assert calls, "the integrator's final must still read its branch count"


def test_an_empty_integrator_branch_with_NO_arms_ahead_is_not_refused(waves):
    """MUTATION KILLER: the arm-commit comparison is load-bearing. A mutant
    that refuses whenever the branch is empty (arms ignored) would hold an
    integrator whose arms delivered nothing — the shape
    ``stages._integrator_empty`` already owns with its own resume, and the
    door must not double-hold it. Killed by: the refusal fires ONLY when an
    arm has commits."""
    _start_integrator_with_arms(waves, "r5", {"pkg-a": 0, "pkg-b": 0})
    held = stages._mark_final("r5", "pkg-int", "after its real run\n")
    assert held is None, held
    assert (wave.run_dir("r5") / "pkg-int.final").exists()


def test_a_git_failure_reading_the_arms_does_not_pass_the_door(waves, monkeypatch):
    """RED on the base (final_guard.py answered git failure as ``n = 0``, so
    ``if x["commits"]`` filtered the arm away and the door returned None):
    ``gitrefs.count_ahead`` raising for an arm (pruned base ref, rebase,
    corrupt worktree) must NOT read as "arm has zero commits". A guard that
    cannot answer refuses — fail closed — so the door holds the integrator
    ``needs manager: cannot read the arms`` instead of letting the final
    through (final-tier Q1: the rule satisfied without its intent)."""
    _start_integrator_with_arms(waves, "r6gitfail", {"pkg-a": 3, "pkg-b": 0})
    from delfin.agent.swarm import gitrefs
    real = gitrefs.count_ahead

    def broken(*args, **kw):
        raise subprocess.CalledProcessError(1, "git rev-list")

    monkeypatch.setattr(gitrefs, "count_ahead", broken)
    held = stages._mark_final("r6gitfail", "pkg-int", "after its real run\n")
    assert held is not None, (
        "a git failure reading the arms must not pass the door (fail open)")
    assert str(held.get("why") or "").startswith("needs manager:"), held
    assert not (wave.run_dir("r6gitfail") / "pkg-int.final").exists()


def test_the_members_own_reason_line_does_not_pass_the_door(waves):
    """RED on the base (final_guard.py returned None — no hold — when
    ``scratch/PR.md`` carried ``nothing to merge because <any non-empty
    excuse>``): the reason is the MEMBER'S OWN text about ITS OWN work, so it
    cannot certify the arms' work merged. A person decides: the door holds
    ``needs manager:`` naming what the member said, and no ``.final`` is
    written. (final-tier Q1: the member's say-so must not satisfy the
    empty-branch rule — the hold exists because arms' work was silently
    unlanded.)"""
    _start_integrator_with_arms(waves, "r7selfcert", {"pkg-a": 3, "pkg-b": 0})
    wt = Path(wave.load_state("r7selfcert")["agents"]["pkg-int"]["worktree"])
    (wt / "scratch/PR.md").write_text(
        "nothing to merge because the arms duplicate main\n")
    held = stages._mark_final("r7selfcert", "pkg-int", "after its real run\n")
    assert held is not None, (
        "the member's own reason line must not pass the door")
    assert str(held.get("why") or "").startswith("needs manager:"), held
    assert not (wave.run_dir("r7selfcert") / "pkg-int.final").exists()
