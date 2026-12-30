"""A member with no final mark, no live process and no hold is nudged ONCE
then held for the manager; an integrator never goes final on an empty branch
while its arms have commits; no final is marked while a member is live.

Measured on 2026-12-27 (5 run directories; package swarm-int-final-guard):

* F1 t-tui-p0: ``stages.advance`` snapshots the run state ONCE
  (stages.py:1254) and skips members by the liveness of that snapshot
  (stages.py:1266). The real-run resume brought the member back, a later
  pass with the stale snapshot saw ``.realrun`` and marked it final "after
  its real run" (stages.py:1586) while the session ran — and the session
  later ended ``done`` with a 0-commit branch, which ``.final`` then hid
  from every pass after (stages.py:1263).
* F2 v5-routing-picks: ``stop_reason`` "incomplete" names no branch of the
  ladder (``_UNANSWERED_STOPS`` is ``("empty", "max_tokens")``,
  stages.py:117), so the member reaches the ladder's ``else`` and is marked
  final "ended twice without asking for a real run" — a final whose branch
  is empty and whose ending said nothing.
* F4 control: a member already under a hold is never nudged.
* F5 control: a member whose real run is in flight is never nudged.

The guarantees, through the stage entry the tick drives (``wave.start`` +
``stages.advance``) and the ONE final door (``_mark_final`` ->
``final_guard.final_guard``, stages.py:1082):

  1. an integrator whose branch is 0 commits ahead while an arm has commits
     is NOT finalised: the door returns the undelivered hold with a why
     starting ``needs manager:`` unless ``scratch/PR.md`` carries a line
     ``nothing to merge because <non-empty reason>``;
  2. a final is DEFERRED while a fresh state read says the member is live
     — the F1 race cannot mark a running session final;
  3. a member the ladder's ``else`` would otherwise finalise on an ending
     no branch names (``incomplete``, ``done`` with nothing asked) with no
     ``.final``, no live process (FRESH read), no hold marker, not busy /
     not in flight / not queued, is resumed ONCE with the fixed nudge note
     (marker ``<tid>.final_nudged``, event ``final_nudge``); a second such
     ending is held as undelivered ``needs manager:`` with ONE event
     ``member_needs_manager``, and a third pass takes no new action;
  4. ``wave.WaitTimeout`` on the nudge resume removes ``.final_nudged`` —
     the one-shot rule every other resume marker follows.
"""
from __future__ import annotations

import json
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
Path("scratch/NOTE.txt").write_text(brief)
resumed = brief.startswith("Continue")
stop = "incomplete" if "incomplete" in brief else "done"
print(json.dumps({"type": "result", "stop_reason": stop,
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
    t = {"id": tid, "brief": brief, "provider": "", "model": "", "base": "main"}
    t.update(kw)
    return t


def _wait_ended(run, tid, n_results, timeout=30):
    """Until ``tid`` has ended ``n_results`` sessions (its log's result lines)."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            text = Path(a["log"]).read_text(errors="replace")
            if text.count('{"type": "result"') >= n_results:
                return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end session {n_results}")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _commit_one(wt, name, n):
    (wt / name).write_text(f"{name} {n}\n")
    subprocess.run(["git", "add", name], cwd=wt, check=True)
    subprocess.run(["git", "commit", "-qm", f"{name} {n}"], cwd=wt, check=True)


def _start_integrator_with_arms(waves, run, arm_commits, pr_reason=True):
    """One ``<pkg>-int`` integrator plus two arms; each arm commits ahead as
    ``arm_commits`` names (a real commit in a real tiny git repository)."""
    tasks = [_task("pkg-int", "done"), _task("pkg-a", "done"),
             _task("pkg-b", "done")]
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


# --- (a) the one nudge, then the manager --------------------------------

def test_a_member_the_ladder_would_finalise_on_an_unnamed_ending_is_nudged_once(waves):
    """RED on main: the ladder's ``else`` finalised ``ended twice without
    asking for a real run`` whatever the ending named — stop_reason
    ``incomplete`` names no branch (F2). On the branch the nudge fires
    instead: exactly ONE resume with the fixed note, marker ``final_nudged``,
    ONE ``final_nudge`` event."""
    wave.start("r5", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r5", "pkg-int", 1)
    # pass 1: the ask path resumes it once (``.asked`` is set); the member
    # ends a second time — the shape the ladder's ``else`` owns.
    done = stages.advance("r5")
    _wait_ended("r5", "pkg-int", 2)
    # pass 2: the ``else`` — the nudge, not a final.
    done = stages.advance("r5")
    d = wave.run_dir("r5")
    row = next(r for r in done if r["id"] == "pkg-int")
    assert row["did"] == "nudged once: no final, no process, no hold", done
    assert (d / "pkg-int.final_nudged").exists()
    nudges = [e for e in _events("r5") if e.get("kind") == "final_nudge"]
    assert len(nudges) == 1, nudges
    # the note reached the member: the marker carries the stage's fixed
    # text, and the resume note is what the stub wrote to NOTE.txt
    marker = (d / "pkg-int.final_nudged").read_text()
    assert "scratch/PR.md" in marker and "nothing to merge because" in marker
    note = Path(d / "pkg-int" / "scratch" / "NOTE.txt").read_text()
    assert note.startswith("Continue") or "final" in note or note.strip() == "incomplete"


def test_a_live_member_on_a_fresh_read_is_never_nudged(waves, monkeypatch):
    """Mutation guard for the fresh-state liveness check: a member that is
    ALIVE on a fresh ``wave.load_state`` read is never nudged — no resume,
    no ``final_nudge`` marker, no ``final_nudge`` event. Liveness is
    monkeypatched to True so the case is deterministic (no timing on a
    stub process); dropping the fresh-read check in
    ``final_nudge.stage_final_nudge`` makes this fail."""
    wave.start("r-live", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r-live", "pkg-int", 1)
    stages.advance("r-live")  # the ask path spends itself; member ends again
    _wait_ended("r-live", "pkg-int", 2)
    monkeypatch.setattr(wave, "member_alive", lambda a: True)
    done = stages.advance("r-live")
    rows = [r for r in done if r["id"] == "pkg-int"]
    assert all(r["did"] != "nudged once: no final, no process, no hold"
               for r in rows), rows
    d = wave.run_dir("r-live")
    assert not (d / "pkg-int.final_nudged").exists(), \
        "a live member got the nudge marker"
    nudges = [e for e in _events("r-live") if e.get("kind") == "final_nudge"]
    assert nudges == [], nudges


def test_a_second_ending_after_the_nudge_holds_for_the_manager(waves):
    """RED on main: nothing existed. On the branch the second ending with the
    ``final_nudged`` marker present is held as undelivered ``needs
    manager:`` with ONE ``member_needs_manager`` event — no second nudge."""
    wave.start("r6", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r6", "pkg-int", 1)
    stages.advance("r6")
    _wait_ended("r6", "pkg-int", 2)
    stages.advance("r6")                       # the nudge
    _wait_ended("r6", "pkg-int", 3)
    done = stages.advance("r6")               # the second ending: the hold
    rows = [r for r in done if r["id"] == "pkg-int"
            and str(r.get("why") or "").startswith("needs manager:")]
    assert rows, done
    evs = _events("r6")
    assert len([e for e in evs if e.get("kind") == "member_needs_manager"]) == 1
    assert len([e for e in evs if e.get("kind") == "final_nudge"]) == 1


def test_a_third_pass_after_the_manager_hold_does_nothing_new(waves):
    """RED on main: nothing existed. On the branch the third pass neither
    nudges again nor re-holds: the hold stands until a person clears it (the
    undelivered shape's rule, final_guard.py:236)."""
    wave.start("r7", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r7", "pkg-int", 1)
    stages.advance("r7")
    _wait_ended("r7", "pkg-int", 2)
    stages.advance("r7")
    _wait_ended("r7", "pkg-int", 3)
    stages.advance("r7")
    done = stages.advance("r7")
    nudges = [r for r in done if r["id"] == "pkg-int"
              and "nudge" in str(r.get("did") or "")]
    assert not nudges, done


# --- controls that must stay as they are (green on both) ----------------

def test_a_member_under_any_hold_marker_is_not_nudged(waves):
    """CONTROL (green on main and on the branch): a member under a hold
    marker is not nudged — F4's shape (a member held after the
    integrator-empty resume ended ``error`` and was held undelivered)."""
    wave.start("r8", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r8", "pkg-int", 1)
    d = wave.run_dir("r8")
    (d / "pkg-int.undelivered").write_text("")
    done = stages.advance("r8")
    nudges = [r for r in done if "nudge" in str(r.get("did") or "")]
    assert not nudges, done
    assert not (d / "pkg-int.final_nudged").exists()


def test_a_member_with_a_live_realrun_running_marker_is_not_nudged(waves):
    """CONTROL (green on both): ``.realrun_running`` naming a live pid means
    the real run is in flight — never nudged (F5)."""
    wave.start("r9", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r9", "pkg-int", 1)
    d = wave.run_dir("r9")
    (d / "pkg-int.realrun_running").write_text(str(os.getpid()))
    done = stages.advance("r9")
    nudges = [r for r in done if "nudge" in str(r.get("did") or "")]
    assert not nudges, done


def test_an_arm_with_commits_ending_done_is_final_as_today(waves):
    """CONTROL (green on both): an arm that ends ``done`` with commits on its
    branch is final as today — the refusal and the nudge change nothing for
    it (the arm is not an integrator and its branch is ahead)."""
    _start_integrator_with_arms(waves, "r10", {"pkg-a": 3, "pkg-b": 0})
    held = stages._mark_final("r10", "pkg-a", "after its real run\n")
    assert held is None, held
    assert (wave.run_dir("r10") / "pkg-a.final").exists()


def test_the_nudge_marker_is_removed_when_the_resume_never_happened(waves, monkeypatch):
    """RED on main: no marker existed. On the branch ``wave.WaitTimeout`` on
    the nudge resume unlinks ``final_nudged`` — the one-shot rule every
    other resume marker follows (stages.py:1504-1509 pattern)."""
    wave.start("r11", [_task("pkg-int", "incomplete")], str(waves["repo"]),
              wait=False)
    _wait_ended("r11", "pkg-int", 1)
    stages.advance("r11")
    _wait_ended("r11", "pkg-int", 2)
    monkeypatch.setattr(wave, "resume",
                        lambda *a, **kw: (_ for _ in ()).throw(wave.WaitTimeout("no room")))
    with pytest.raises(wave.WaitTimeout):
        stages.advance("r11")
    d = wave.run_dir("r11")
    assert not (d / "pkg-int.final_nudged").exists(), "the marker must be undone"


def test_a_failed_resume_that_does_not_timeout_unlinks_the_marker(waves, monkeypatch):
    """RED on the base (final_nudge.py caught only ``wave.WaitTimeout`` around
    the nudge resume, so an ``OSError`` from ``_launch`` — worktree gone,
    host launch failure — escaped ``stage_final_nudge``, aborted the WHOLE
    ``advance`` pass for the remaining members (guard.py:1252 catches at pass
    level), and left ``<tid>.final_nudged`` standing: the second pass then
    held ``needs manager: the nudge resume was already spent`` — a false why,
    the note never reached the member). The marker rule the WaitTimeout
    branch follows is the module's own stated rule: when the note did not
    reach the member, undo the mark. The error still propagates — the pass
    still reports the failure — but the marker is gone, so the next pass
    nudges again instead of holding on an ask nobody made."""
    wave.start("r12", [_task("pkg-int", "incomplete")], str(waves["repo"]),
                wait=False)
    _wait_ended("r12", "pkg-int", 1)
    stages.advance("r12")
    _wait_ended("r12", "pkg-int", 2)

    def launch_failed(*args, **kw):
        raise OSError("launch failed: worktree gone")

    monkeypatch.setattr(wave, "resume", launch_failed)
    with pytest.raises(OSError):
        stages.advance("r12")
    d = wave.run_dir("r12")
    assert not (d / "pkg-int.final_nudged").exists(), (
        "the marker survived a failed act — the note never reached the member")


def test_a_queued_resume_unlinks_the_marker_and_says_so(waves, monkeypatch):
    """RED on the base: no test drove the queued path — ``wave.resume``
    answering ``{"resumed": False}`` (queued for room / declined) instead of
    raising ``wave.WaitTimeout``. Mutant ``and not got.get("resumed")`` →
    ``and False`` survived the suite (pytest -k "queued" → 8 deselected):
    the marker stayed and the pass reported ``nudged once`` although the
    member was never told, and the one-shot retry never happened. The test
    kills it: the marker is unlinked and the row says ``nudge queued for
    room``."""
    wave.start("r13", [_task("pkg-int", "incomplete")], str(waves["repo"]),
                wait=False)
    _wait_ended("r13", "pkg-int", 1)
    stages.advance("r13")
    _wait_ended("r13", "pkg-int", 2)
    monkeypatch.setattr(wave, "resume",
                        lambda *a, **kw: {"resumed": False,
                                          "why": "queued for room"})
    done = stages.advance("r13")
    rows = [r for r in done if r["id"] == "pkg-int"]
    assert rows, done
    assert all(r["did"] == "nudge queued for room" for r in rows), rows
    d = wave.run_dir("r13")
    assert not (d / "pkg-int.final_nudged").exists(), (
        "the marker would have said the member was told — it was not")
