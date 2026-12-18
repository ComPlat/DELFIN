"""A resumed lander that commits nothing is held as rework-not-done, never re-finalled.

The jam root cause, measured 2026-12-18. A lander that already carries a
``final`` is resumed with review findings (a rework note); its resumed session
then ends WITHOUT a new commit. Three landers ended this way the same morning:
q-r1092-branch-prefix ended on budget after 222 tool calls and 0 commits with
its ``zz-land.final`` standing from before the resume; f-incremental-land-check
the same at 09:08; q-reviewers-learn after a refused start. The final never
reopened, so the stage never looked at the ending again, and what was pushed as
a "rework" was the unchanged PR: the requested fixes silently vanished.

Through the product entry the tick drives (``wave.start`` -> ``stages.advance``
-> ``wave.resume`` -> ``stages.advance``), a member resumed while final:

  1. is REOPENED (its ``final`` no longer stands; the resume note and the
     branch head at the resume are recorded);
  2. may be finalled again only if ``final_guard.resume_produced_work`` holds:
     at least one commit made after the reopen AND -- for a lander -- the land
     duty having re-measured the CURRENT head;
  3. otherwise it is HELD as ``rework_not_done`` -- "rework not done: <stop
     reason>, 0 commits since the resume note" -- visible in ``wave.status``
     and in the tick's jam report (``guard.find_stalls``), never final, so the
     ``after: [run/tid.final]`` waits and every consumer of a finalled branch
     never see the stale one;
  4. gets ONE automatic retry, fresh and with the note prefixed "Do not
     explore; commit after each step"; a second failure stays held for a
     person.

The member stub is driven by a ``mode:<name>`` token the resume note carries
(the same brief-token seam ``test_a_member_ended_on_an_error_or_budget_is_
never_final.py`` uses); the land record is written through ``landcheck.
write_record`` -- the harness's OWN writer -- so the final path reads it through
the real ``_measured``/``read_record`` route, never a stand-in reader.

WHICH CASE IS RED ON THE BASE, for which named reason (the base has no reopen:
the stale final stands and every resumed ending is either accepted with it or
buried behind it):

* ``test_a_resumed_budget_end_with_no_commit_is_held_not_final`` -- the base
  leaves the final standing: no reopen, no retry, no hold;
* ``test_the_retry_happens_once_with_the_prefixed_note`` -- the base never
  retries, so the retried ending never happens and the hold never appears;
* ``test_a_stale_final_never_satisfies_an_after_wait`` -- on the base a
  resumed member that ended unanswered still satisfies ``run/tid.final``;
* ``test_a_reopened_final_member_is_named_in_the_jam_report`` -- the base's
  jam report skips any member whose final stands, so this row does not exist;
* ``test_a_resumed_lander_that_commits_is_final_after_remeasurement`` and
  ``test_a_commit_with_a_record_of_the_old_head_is_not_final`` -- both assert
  the reopen first, which the base never performs;
* ``test_resume_produced_work_answers_the_three_states`` -- the base has no
  such predicate (AttributeError).

GREEN ON BOTH (the controls): ``test_an_unresumed_ending_still_closes`` -- a
member nobody resumed closes exactly as before, with no reopen marker.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import final_guard, guard, landcheck, stages, wave

#: The resume note of the rework case. ``mode:<name>`` steers the stub:
#: budget = explore and end on the allowance with no commit, fix = commit.
NOTE_BUDGET = "Your bundle carries blocking findings; you ended on budget. mode:budget"
NOTE_FIX = "Apply the fix and commit it. mode:fix"

_MEMBER = r'''
import json, os, re, subprocess, sys
from pathlib import Path
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
Path("scratch").mkdir(exist_ok=True)
Path("scratch/landtest.json").write_text('{"base": "main"}\n')
m = re.search(r"mode:(\w+)", brief)
mode = m.group(1) if m else "land"
stop, calls = "done", [{"name": "bash"}]
if mode in ("fix", "land"):
    Path(f"landed-{os.getpid()}.txt").write_text(mode + "\n")
    for a in (["git", "add", f"landed-{os.getpid()}.txt"],
              ["git", "commit", "-qm", mode + " on the branch"]):
        subprocess.run(a, check=True)
elif mode == "budget":
    # The field shape: 222 tool calls of exploration, then the allowance ran
    # out -- and nothing was committed.
    stop = "budget"
    calls = [{"name": "read_file"}] * 222
print(json.dumps({"type": "result", "stop_reason": stop,
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": calls, "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members (no model, no
    network) -- the fixture the endpoint-error suite uses. The member stub
    imports nothing of delfin, so the child writes nothing to a user state.
    """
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
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    return {"root": root, "repo": repo}


def _task():
    # no_realrun: this file is about the final door, not the real-run flow.
    return {"id": "zz-land", "brief": "land the bundle mode:land", "provider": "",
            "model": "", "base": "main", "no_realrun": True}


def _wait_ended(run, tid, timeout=60):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]


def _wt(run):
    return Path(wave.load_state(run)["agents"]["zz-land"]["worktree"])


def _head(run):
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(_wt(run)),
                          capture_output=True, text=True, check=True).stdout.strip()


def _measure(run):
    """The land duty's own product: a clean harness record for the CURRENT
    head, written through ``landcheck.write_record`` (the route the real duty
    writes by) and read back by the final path through the real reader."""
    landcheck.write_record(run, "zz-land",
                           {"head": _head(run), "findings": [], "base": "main"})


def _to_final(waves, run):
    """Start the lander, deliver its branch, measure it clean, drive the tick
    until it carries ``final`` -- the normal close, identical on both sides."""
    wave.start(run, [_task()], str(waves["repo"]), wait=False)
    _wait_ended(run, "zz-land")
    st = wave.load_state(run)
    st["driven"] = True                    # the jam report judges driven runs
    wave._save_state(run, st)
    _measure(run)
    for _ in range(6):
        if (wave.run_dir(run) / "zz-land.final").exists():
            return
        stages.advance(run)
    raise AssertionError("never final")


def _resume(waves, run, note):
    """The rework case: a person resumes the final lander with its findings."""
    got = wave.resume(run, "zz-land", note)
    assert got.get("resumed"), got
    _wait_ended(run, "zz-land")
    return got


# ---------------------------------------------------------------------------
# RED ON MAIN: the resumed ending that delivered nothing is held, not final.
# ---------------------------------------------------------------------------

def test_a_resumed_budget_end_with_no_commit_is_held_not_final(waves):
    """RED on main: the final stands untouched and the ending is never looked
    at. On the branch: reopen, ONE prefixed retry, and after the retry's SAME
    failure the hold -- never a final."""
    _to_final(waves, "r1")
    d = wave.run_dir("r1")
    assert (d / "zz-land.final").exists()
    _resume(waves, "r1", NOTE_BUDGET)
    assert not (d / "zz-land.final").exists(), "the resume did not reopen the final"
    assert NOTE_BUDGET in (d / "zz-land.resume_note").read_text()
    # The hold is not written yet: the ONE automatic retry comes first.
    assert not (d / "zz-land.rework_not_done").exists()
    did = stages.advance("r1")
    row = next(r for r in did if r["id"] == "zz-land")
    assert row["did"] == "rework retry", row
    assert [e for e in _events("r1") if e["kind"] == "rework_retry"]
    _wait_ended("r1", "zz-land")           # the retry ends the same way
    did = stages.advance("r1")
    row = next(r for r in did if r["id"] == "zz-land")
    assert row["did"] == "held as rework-not-done", row
    why = (d / "zz-land.rework_not_done").read_text()
    assert "rework not done: budget" in why, why
    assert "0 commits since the resume note" in why, why
    assert not (d / "zz-land.final").exists(), "a held rework was finalled"
    assert [e for e in _events("r1") if e["kind"] == "member_rework_held"]
    # wave status shows the hold -- it is visible, never a final row.
    member = next(m for m in wave.status("r1")["members"] if m["id"] == "zz-land")
    assert member["state"] == "rework-not-done", member
    assert "rework not done" in member["rework_not_done"]
    assert "final" not in member["marks"]
    # Every later tick says the hold and does nothing else, once-recorded.
    for _ in range(2):
        again = stages.advance("r1")
        assert next(r for r in again if r["id"] == "zz-land")["did"] \
            == "held as rework-not-done"
    assert [e["kind"] for e in _events("r1")].count("member_rework_held") == 1


def test_the_retry_happens_once_with_the_prefixed_note(waves):
    """RED on main (no retry exists: the ending is accepted beside the stale
    final). The retry is ONE, fresh, and its brief carries the prefix; no
    later tick starts a second one."""
    _to_final(waves, "r2")
    d = wave.run_dir("r2")
    _resume(waves, "r2", NOTE_BUDGET)
    did = stages.advance("r2")
    assert next(r for r in did if r["id"] == "zz-land")["did"] == "rework retry"
    _wait_ended("r2", "zz-land")
    brief = wave.load_state("r2")["agents"]["zz-land"]["task"]["brief"]
    assert "Do not explore; commit after each step" in brief, brief
    stages.advance("r2")                   # the retry failed -> the hold
    assert (d / "zz-land.rework_not_done").exists()
    for _ in range(3):
        did = stages.advance("r2")
        assert next(r for r in did if r["id"] == "zz-land")["did"] \
            == "held as rework-not-done"
    assert [e["kind"] for e in _events("r2")].count("rework_retry") == 1
    assert (d / "zz-land.rework_retry").read_text().strip() == "1"


def test_a_stale_final_never_satisfies_an_after_wait(waves):
    """RED on main: after a resumed ending with nothing committed, the stale
    final still satisfies ``run/tid.final`` -- the wait a later stage names,
    and the shape every consumer of a finalled branch then pushed: the
    unchanged PR, presented as a rework. On the branch the reopen takes the
    satisfaction away and the hold keeps it away."""
    _to_final(waves, "r3")
    assert wave.ended("r3/zz-land.final")
    _resume(waves, "r3", NOTE_BUDGET)
    assert not wave.ended("r3/zz-land.final"), "the stale final still answers"
    stages.advance("r3")                   # retry
    _wait_ended("r3", "zz-land")
    stages.advance("r3")                   # -> held
    assert not wave.ended("r3/zz-land.final")
    assert (wave.run_dir("r3") / "zz-land.rework_not_done").exists()


def test_a_reopened_final_member_is_named_in_the_jam_report(waves):
    """RED on main: the tick's jam report (``guard.find_stalls``) skips every
    member whose final stands, so this member appeared nowhere. On the branch
    the hold names itself, with its reason."""
    _to_final(waves, "r4")
    _resume(waves, "r4", NOTE_BUDGET)
    stages.advance("r4")
    _wait_ended("r4", "zz-land")
    stages.advance("r4")
    found = guard.find_stalls(dict(guard._GUARD_DEFAULTS), now=time.time() + 3 * 3600)
    row = next((r for r in found
                if r["run"] == "r4" and r["id"] == "zz-land"), None)
    assert row is not None, found
    assert row["kind"] == "rework"
    assert "rework not done" in row["why"], row


# ---------------------------------------------------------------------------
# The rework DONE: what may close, and what may not.
# ---------------------------------------------------------------------------

def test_a_resumed_lander_that_commits_is_final_after_remeasurement(waves):
    """RED on main for the reopen it asserts first. The rework was DONE -- one
    commit after the resume and the land duty measured the new head -- so the
    member may close. The reopen is a door with a predicate, not a trap."""
    _to_final(waves, "r5")
    d = wave.run_dir("r5")
    _resume(waves, "r5", NOTE_FIX)
    assert not (d / "zz-land.final").exists(), "the resume did not reopen the final"
    _measure("r5")                         # the duty re-measures the new head
    for _ in range(6):
        if (d / "zz-land.final").exists():
            break
        stages.advance("r5")
    assert (d / "zz-land.final").exists()
    assert not (d / "zz-land.rework_not_done").exists()
    assert [e["kind"] for e in _events("r5")].count("rework_retry") == 0


def test_a_commit_with_a_record_of_the_old_head_is_not_final(waves):
    """RED on main for the reopen it asserts first. The resumed session
    commits, but the land record still names the pre-resume head: no final
    (the duty has to re-measure), and no rework hold -- the resume DID
    produce work, so the hold's predicate does not fire."""
    _to_final(waves, "r6")
    d = wave.run_dir("r6")
    _resume(waves, "r6", NOTE_FIX)
    assert not (d / "zz-land.final").exists()
    ok, why = final_guard.resume_produced_work("r6", "zz-land")
    assert not ok and "the land duty measured" in why, (ok, why)
    stages.advance("r6")
    assert not (d / "zz-land.final").exists(), "finalled on a record of the old head"
    assert not (d / "zz-land.rework_not_done").exists()
    assert [e["kind"] for e in _events("r6")].count("rework_retry") == 0


def test_resume_produced_work_answers_the_three_states(waves):
    """RED on main (no such predicate). ONE function answers the resume
    question for every caller (the hold, the retry, and the security-posture
    resume case of the sibling wave): no reopen is not a resume case, no
    commit since the note is no work, a commit plus a record of the NEW head
    is work."""
    _to_final(waves, "r7")
    ok, why = final_guard.resume_produced_work("r7", "zz-land")
    assert ok and "no resume note" in why, (ok, why)       # not a resume case
    _resume(waves, "r7", NOTE_BUDGET)
    ok, why = final_guard.resume_produced_work("r7", "zz-land")
    assert not ok and "0 commits" in why, (ok, why)        # nothing delivered
    # A person delivers the work by hand the same way a session would: one
    # commit on the branch, then the duty's record of its head.
    wt = _wt("r7")
    (wt / "by-hand.txt").write_text("work\n")
    for a in (["git", "add", "by-hand.txt"], ["git", "commit", "-qm", "by hand"]):
        subprocess.run(a, cwd=str(wt), check=True)
    ok, why = final_guard.resume_produced_work("r7", "zz-land")
    assert not ok and "the land duty measured" in why, (ok, why)   # not yet measured
    _measure("r7")
    ok, why = final_guard.resume_produced_work("r7", "zz-land")
    assert ok and "1 commit" in why, (ok, why)             # delivered and measured


# ---------------------------------------------------------------------------
# GREEN ON BOTH (control): the normal close is untouched.
# ---------------------------------------------------------------------------

def test_an_unresumed_ending_still_closes(waves):
    """Control (green on main and on the branch): a member nobody resumed
    closes exactly as before -- final, and no reopen machinery touched it."""
    _to_final(waves, "r0")
    d = wave.run_dir("r0")
    assert (d / "zz-land.final").exists()
    assert not (d / "zz-land.resume_note").exists()
    assert not (d / "zz-land.rework_not_done").exists()
    assert [e["kind"] for e in _events("r0")].count("final_reopened") == 0
