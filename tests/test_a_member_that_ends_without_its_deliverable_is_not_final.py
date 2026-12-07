"""A member that ended empty/max_tokens with no deliverable is not done.

w100 field case (hf1): a reviewer ran 3.8 h, 102 tool calls, ended
``[empty turn] ... 3245 characters of reasoning`` with no commit and no
report -- and was marked final. PR #977 folds the engine's ``empty_turn``
to the stop reason ``"empty"`` and a backend cut-off to ``"max_tokens"``
(turn_outcome._ENGINE_STOP); on the base both reasons fall through every
resume branch of ``stages.advance`` and reach a final door -- a reviewer
(``no_realrun``) at once. The session submitted nothing, so when the role's
deliverable (reviewer: its committed report ``scratch/REVIEW.md``; lander,
fixer, integrator, arm: ``scratch/PR.md``) is missing, nothing of the work
survives -- and the wave counted it as done.

The guarantees, through the product entry point ``guard.tick()`` -- the one
pass ``delfin-agent swarm wave tick`` reaches -- and ``wave.status``:

  1. a member whose last result says stop_reason ``empty`` (or
     ``max_tokens``) with its deliverable missing is resumed ONCE with a
     note naming the missing file ("commit your work after each step");
     the note reaches the relaunched session (asserted through the note
     the stand-in member writes back);
  2. a SECOND such ending holds it: ``<tid>.no_deliverable`` + one
     ``member_no_deliverable`` event, ``wave status`` shows state
     ``no-deliverable``, and ``<tid>.final`` never exists; further ticks
     keep the hold with one event, not one per tick.

Control (passes on base AND branch): the same ``empty`` ending WITH the
deliverable present is final as today (a reviewer at once), and a normal
``done`` ending is untouched by the new path.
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

_MEMBER = '''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
if "commit your work after each step" in brief.lower():
    open("saw_note", "w").write(brief[:2000])
mode = "done"
for word in brief.split():
    if word.startswith("MODE="):
        mode = word[5:]
if "GIVES_REVIEW" in brief:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/REVIEW.md", "w").write("REVIEW x: 0 findings\\n")
if "GIVES_PRMD" in brief:
    os.makedirs("scratch", exist_ok=True)
    open("scratch/PR.md", "w").write("# report\\n")
resumed = "--session" in args
print(json.dumps({"type": "result", "stop_reason": mode,
                  "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}] if mode == "done" else [],
                  "text": "ok" if mode == "done" else "",
                  "resumed_from": "yes" if resumed else ""}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and stand-in members (no model, no
    network) -- the fixture test_a_wave_is_run_through_delfin.py uses."""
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
    monkeypatch.setattr(guard, "_systemctl", lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv", lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])]
                        + (["--session", session] if session else []))
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    # The host seams the tick reads, so no case measures this machine.
    monkeypatch.setattr(guard, "outside_envelope", lambda: "")
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(stages, "ERROR_RESUME_AFTER_S", 0)
    return {"root": root, "repo": repo}


def _task(tid, brief, **kw):
    return {"id": tid, "brief": brief, "base": "main", **kw}


def _cli(*argv) -> dict:
    """Run one ``delfin-agent swarm wave VERB`` and read what it printed."""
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


def test_a_reviewer_that_ends_empty_without_its_report_is_resumed_then_held(waves):
    """The w100 case through the real tick: a reviewer (no_realrun) whose
    session ends ``empty`` with no scratch/REVIEW.md is NOT final. On the
    base the first tick marks it final at once (assert 1 fails there). On
    the branch the first tick resumes it once with the missing-deliverable
    note; its second empty ending holds it as no-deliverable -- visible in
    wave status, never counted done."""
    _start("r1", [_task("zz-rev-claims", "MODE=empty GIVES_NOTHING",
                        no_realrun=True)], waves["repo"])
    _wait_ended("r1", "zz-rev-claims")
    d = wave.run_dir("r1")
    guard.tick()
    # 1st such ending: resumed once, note naming the missing report; not final.
    assert not (d / "zz-rev-claims.final").exists(), "marked final on the first empty ending"
    assert (d / "zz-rev-claims.deliverable_asked").exists()
    kinds = [e["kind"] for e in _events("r1")]
    assert "deliverable_resume" in kinds, kinds
    # The note reached the relaunched session (it wrote what it was told).
    _wait_ended("r1", "zz-rev-claims")
    wt = Path(wave.load_state("r1")["agents"]["zz-rev-claims"]["worktree"])
    assert (wt / "saw_note").exists(), "the resume note never reached the member"
    assert "scratch/REVIEW.md" in (wt / "saw_note").read_text()
    # 2nd such ending: held as no-deliverable, no final mark, one event.
    guard.tick()
    assert not (d / "zz-rev-claims.final").exists(), "held member was marked final"
    assert (d / "zz-rev-claims.no_deliverable").exists()
    kinds = [e["kind"] for e in _events("r1")]
    assert kinds.count("member_no_deliverable") == 1, kinds
    row = next(m for m in wave.status("r1")["members"] if m["id"] == "zz-rev-claims")
    assert row["state"] == "no-deliverable", row
    assert "final" not in row["marks"]
    # Further ticks keep the hold and stay silent about it (one event).
    guard.tick()
    guard.tick()
    kinds = [e["kind"] for e in _events("r1")]
    assert kinds.count("member_no_deliverable") == 1, kinds
    assert not (d / "zz-rev-claims.final").exists()


def test_a_member_that_ends_max_tokens_without_pr_md_is_resumed_then_held(waves):
    """Item 1 for the PR.md roles (arm/integrator/lander/fixer) and the
    max_tokens reason: the deliverable checked is scratch/PR.md, and the
    held member is released by a resume (the hold is a hold, not a death)."""
    _start("r2", [_task("p1-a2", "MODE=max_tokens GIVES_NOTHING",
                        no_realrun=True)], waves["repo"])
    _wait_ended("r2", "p1-a2")
    d = wave.run_dir("r2")
    guard.tick()
    assert not (d / "p1-a2.final").exists(), "final after the first max_tokens ending"
    _wait_ended("r2", "p1-a2")
    guard.tick()
    assert (d / "p1-a2.no_deliverable").exists()
    assert not (d / "p1-a2.final").exists()
    row = next(m for m in wave.status("r2")["members"] if m["id"] == "p1-a2")
    assert row["state"] == "no-deliverable", row
    # A person's resume lifts the hold and clears the marker (way out =
    # resume, the endpoint_failed rule); it then ends empty again without
    # the note, so the ask (already used) does not repeat -- the held state
    # returns rather than a final mark.
    wave.resume("r2", "p1-a2", "go on", after_stop=False)
    assert not (d / "p1-a2.no_deliverable").exists()
    _wait_ended("r2", "p1-a2")
    guard.tick()
    assert not (d / "p1-a2.final").exists(), "resumed member marked final"


def test_an_empty_ending_with_the_deliverable_is_final_as_today(waves):
    """Control (green on base AND branch): the reviewer that wrote its
    scratch/REVIEW.md and ended empty is final at once -- the deliverable
    check must not hold work that exists."""
    _start("r3", [_task("zz-rev-safe", "MODE=empty GIVES_REVIEW",
                        no_realrun=True)], waves["repo"])
    _wait_ended("r3", "zz-rev-safe")
    guard.tick()
    d = wave.run_dir("r3")
    assert (d / "zz-rev-safe.final").exists(), "deliverable present but not final"
    assert not (d / "zz-rev-safe.deliverable_asked").exists()
    assert not (d / "zz-rev-safe.no_deliverable").exists()


def test_a_normal_ending_is_untouched_by_the_deliverable_path(waves):
    """Control (green on base AND branch): a member that ends ``done``
    without a report goes through the real-run flow as before -- no
    deliverable marker, no hold."""
    _start("r4", [_task("g1", "MODE=done GIVES_NOTHING")], waves["repo"])
    _wait_ended("r4", "g1")
    guard.tick()
    d = wave.run_dir("r4")
    assert not (d / "g1.deliverable_asked").exists()
    assert not (d / "g1.no_deliverable").exists()
    assert (d / "g1.asked").exists() or (d / "g1.final").exists()
