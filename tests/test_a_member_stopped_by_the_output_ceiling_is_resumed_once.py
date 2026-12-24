"""A member whose session the output ceiling stopped, with no commit on its
branch, is resumed once with a commit-now note before it is held.

Measured over the 7 days to 2026-12-24 (313 ``member_undelivered`` holds):
131 ended 'budget' on the engine's per-turn output backstop ("This turn
generated an unusually large amount of output ..."), all on a reasoning
model, at a median 40% of the arm's time allowance. The result line folds
that stop to 'budget' like the run's own allowance, so ``final_guard`` held
every one of them as undelivered at once, while an arm resumed after such an
ending committed in its next session in 14 of 21 measured cases.

The guarantees, through the stage entry the tick drives (``wave.start`` +
``stages.advance``):

  1. a 'budget' ending whose last session carries the ceiling notice and
     whose branch has no commit is resumed (marker ``ceiling_resumed``, event
     ``ceiling_resume``), not held; the note asks for a commit now;
  2. it is resumed ONCE: a second such ending is held as undelivered;
  3. a resumed session that commits closes as final;
  4. a plain 'budget' ending (no ceiling notice) is held as today, and so is
     one whose ceiling notice belongs to an EARLIER session of the log.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import final_guard, stages, wave

_MEMBER = r'''
import json, os, subprocess, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
os.makedirs("scratch", exist_ok=True)
Path = __import__("pathlib").Path
Path("scratch/PR.md").write_text("# report\nunfinished\n")
resumed = brief.startswith("Continue your task")
if resumed:
    # The note the stage sent, for the test to read.
    Path("scratch/NOTE.txt").write_text(brief)
ceiling = "ceiling" in brief and not (resumed and "then-commit" in brief)
if resumed and "then-commit" in brief:
    Path("delivered.txt").write_text("work\n")
    for a in (["git", "add", "delivered.txt"],
              ["git", "commit", "-qm", "delivered one file"]):
        subprocess.run(a, check=True)
if ceiling:
    print(json.dumps({"type": "notice", "text": "\n\u26a0\ufe0f This turn generated an "
                      "unusually large amount of output and was stopped as a "
                      "safety backstop. Send 'continue' to resume if this was "
                      "intended.\n"}))
stop = "budget" if ("budget" in brief and not (resumed and "then-commit" in brief)) else "done"
print(json.dumps({"type": "result", "stop_reason": stop,
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] * 3, "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository and stand-in members (no model, no
    network): the fixture of test_a_member_ended_on_an_error_or_budget_is_
    never_final.py. The stub imports nothing of delfin."""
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
    t = {"id": tid, "brief": brief, "provider": "", "model": "", "base": "main",
         "no_realrun": True}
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


def _start(waves, run, brief, **kw):
    wave.start(run, [_task("m1", brief, **kw)], str(waves["repo"]), wait=False)
    _wait_ended(run, "m1", 1)


def test_a_ceiling_ending_without_commit_is_resumed_not_held(waves):
    """RED on main: the 'budget' ending was held as undelivered at once, the
    ceiling notice unread. On the branch the member is resumed with a note
    that asks for a commit now."""
    _start(waves, "c1", "budget ceiling")
    did = stages.advance("c1")
    d = wave.run_dir("c1")
    row = next(r for r in did if r["id"] == "m1")
    assert row["did"] == "resumed: output ceiling", did
    assert not (d / "m1.undelivered").exists(), did
    assert not (d / "m1.final").exists(), did
    assert (d / f"m1.{final_guard.CEILING_RESUMED}").exists()
    assert [e["kind"] for e in _events("c1")].count("ceiling_resume") == 1
    a = _wait_ended("c1", "m1", 2)
    note = (Path(a["worktree"]) / "scratch" / "NOTE.txt").read_text()
    assert "output ceiling" in note and "commit it now" in note, note
    wave.stop("c1")


def test_the_ceiling_resume_is_given_once_then_the_member_is_held(waves):
    _start(waves, "c2", "budget ceiling")
    stages.advance("c2")
    _wait_ended("c2", "m1", 2)
    did = stages.advance("c2")
    d = wave.run_dir("c2")
    assert next(r for r in did if r["id"] == "m1")["did"] == "held as undelivered", did
    assert "no commit" in (d / "m1.undelivered").read_text()
    assert [e["kind"] for e in _events("c2")].count("ceiling_resume") == 1


def test_a_resumed_member_that_commits_is_final(waves):
    _start(waves, "c3", "budget ceiling then-commit")
    stages.advance("c3")
    _wait_ended("c3", "m1", 2)
    did = stages.advance("c3")
    d = wave.run_dir("c3")
    assert any(r["id"] == "m1" and r["did"] == "final" for r in did), did
    assert (d / "m1.final").exists()
    assert not (d / "m1.undelivered").exists()


def test_a_plain_budget_ending_is_still_held(waves):
    """Control (green on main and on the branch): the run's own allowance
    ran out -- no ceiling notice -- and the hold is unchanged."""
    _start(waves, "c4", "budget")
    did = stages.advance("c4")
    d = wave.run_dir("c4")
    assert next(r for r in did if r["id"] == "m1")["did"] == "held as undelivered", did
    assert not (d / "m1.ceiling_resumed").exists()


@pytest.mark.parametrize("run,kw", [("x-c6", {}), ("c7", {"report_only": True})])
def test_a_report_only_member_is_held_not_resumed(waves, run, kw):
    """An explorer's deliverable is a report, not a commit: the ceiling
    resume would ask it for something its task forbids. Held as before --
    by the ``x-`` run prefix, or by the task's own ``report_only``."""
    _start(waves, run, "budget ceiling", **kw)
    did = stages.advance(run)
    d = wave.run_dir(run)
    assert next(r for r in did if r["id"] == "m1")["did"] == "held as undelivered", did
    assert not (d / "m1.ceiling_resumed").exists()


def test_the_report_only_answer_reads_the_task_before_the_run_name():
    assert final_guard.is_report_only("x-explore-2", {})
    assert final_guard.is_report_only("w1", {"report_only": "True"})
    assert not final_guard.is_report_only("x-explore-2", {"report_only": False})
    assert not final_guard.is_report_only("w1", None)


def _line(**kw):
    return json.dumps(kw)


def test_only_the_last_session_of_the_log_is_read(tmp_path):
    notice = _line(type="notice", text="This turn generated an unusually large "
                   "amount of output and was stopped as a safety backstop.")
    result = _line(type="result", stop_reason="budget")
    log = tmp_path / "m.log"
    log.write_text("\n".join([notice, result]) + "\n")
    assert final_guard.ended_on_output_ceiling(log)
    # The ceiling stopped an EARLIER session; the last one ended on the run's
    # allowance: not this case.
    log.write_text("\n".join([notice, result, _line(type="tool_use", name="bash"),
                              result]) + "\n")
    assert not final_guard.ended_on_output_ceiling(log)
    assert not final_guard.ended_on_output_ceiling(tmp_path / "missing.log")


def test_the_notice_is_the_engines_own_text():
    """The marker is read from the engine's stop notice: if the engine's
    wording moves, this fails instead of every ceiling ending silently being
    held again."""
    src = (Path(__file__).resolve().parents[1] / "delfin" / "agent"
           / "api_client.py").read_text()
    flat = re.sub(r'"\s*\n\s*"', "", src)     # implicit string joins
    assert final_guard.OUTPUT_CEILING_NOTICE in flat
