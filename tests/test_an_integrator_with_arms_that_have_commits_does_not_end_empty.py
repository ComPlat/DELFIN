"""An integrator with arms that have commits does not end with an empty branch.

w85 (2026-11-30): 9 of 10 integrators ended 0 commits ahead of their base
although their arms had built code; the stage marked them final and the
lander landed 1 package of 10. The work of 36 arms was lost and nothing in
the wave said so.

The cases here drive the real tick path ``guard.tick()`` -- the entry the
service, the scheduler and ``wave tick`` reach -- with stand-in members (no
model, no network), the way ``test_a_wave_is_run_through_delfin.py`` does.
Every claim in the package's PR.md is asserted against the run's own
state: the resume after the first empty ending, the integrator-empty
record after the second, the report the lander collects, and the
per-package section of ``wave.status``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, wave

_MEMBER = r'''
import json, os, subprocess, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
wt = args[args.index("--cwd") + 1]
os.chdir(wt)
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
    if word == "commit":
        open("work.txt", "a").write("x\n")
        subprocess.run(["git", "add", "work.txt"], check=True)
        subprocess.run(["git", "-c", "user.name=m", "-c", "user.email=m@example.org",
                        "commit", "-qm", "member work"], check=True)
    if word == "prmd":
        os.makedirs("scratch", exist_ok=True)
        open("scratch/PR.md", "w").write("# this package should land\n")
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s" + str(os.getpid()),
                  "tool_calls": [{"name": "bash"}],
                  "text": "brief was: " + brief[:200]}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root, a git repository, and members that are the stand-in."""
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
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo}


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _driven(run):
    st = wave.load_state(run)
    st["driven"] = True
    st["stages"] = True
    wave._save_state(run, st)


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(line) for line in p.read_text().splitlines() if line.strip()]


def _planted(waves, run, *, arm_commits=True, integrator_commits=False):
    """A package p1 with two arms (the first committing, the second empty)
    and an integrator. ``integrator_commits`` makes the integrator's second
    ending carry commits -- the control case."""
    tasks = [
        {"id": "p1-a1", "brief": "prmd commit" if arm_commits else "prmd",
         "base": "main", "no_realrun": True},
        {"id": "p1-a2", "brief": "prmd", "base": "main", "no_realrun": True},
        {"id": "p1-int", "brief": "prmd" if not integrator_commits else "prmd commit",
         "base": "main", "no_realrun": True,
         "after": [f"{run}/p1-a1", f"{run}/p1-a2"],
         "collect": [f"{run}/p1-a1", f"{run}/p1-a2"]},
    ]
    wave.start(run, tasks, waves["repo"], wait=False)
    for tid in ("p1-a1", "p1-a2"):
        _wait_ended(run, tid)
    wave.start(run, tasks, waves["repo"], wait=False)
    _wait_ended(run, "p1-int")
    return


def test_an_empty_integrator_with_arms_that_have_commits_is_resumed_then_handed_on(waves):
    _planted(waves, "r1")
    _driven("r1")
    # First tick: the integrator has ended empty, an arm has commits ->
    # resumed once, with the arms named.
    out = guard.tick()["runs"]["r1"]["stage"]
    assert any(d["id"] == "p1-int" and d["did"] == "resumed with empty branch"
               for d in out), out
    kinds = [e["kind"] for e in _events("r1")]
    assert "integrator_empty_resume" in kinds
    st = wave.load_state("r1")["agents"]["p1-int"]
    assert st["resumes"] == 1
    # The resumed session runs again (the stand-in ends fast; a model
    # session would not) -- wait for its second ending, then the next tick
    # sees the empty branch a second time.
    _wait_ended("r1", "p1-int")
    # Second empty ending: recorded, never silently.
    guard.tick()
    kinds = [e["kind"] for e in _events("r1")]
    assert "integrator_empty" in kinds
    ev = next(e for e in _events("r1") if e["kind"] == "integrator_empty")
    assert "p1-a1" in ev["arms"]
    assert (wave.run_dir("r1") / "p1-int.integrator_empty").exists()
    report = (wave.run_dir("r1") / "p1-int" / "scratch" / "integrator-empty.md").read_text()
    assert "wave/r1/p1-a1" in report
    assert "scratch/arms/p1-a1/PR.md" in report
    row = next(m for m in wave.status("r1")["members"] if m["id"] == "p1-int")
    assert "final" in row["marks"]
    assert row["state"] == "ended"
    # The wave status says, per package, what the arms had and what was
    # decided -- the report the field case never gave anyone.
    pkg = next(p for p in wave.status("r1")["packages"] if p["package"] == "p1")
    assert pkg["arms_with_commits"] == 1
    assert pkg["integrator"]["commits"] == 0
    assert "integrator-empty" in pkg["decision"]
    assert "best arm" in pkg["decision"]


def test_an_integrator_that_committed_is_final_without_any_of_it(waves):
    # Control: an integrator with commits, arms with commits -> final at
    # once, no resume, no integrator-empty record. This passes on the base
    # and on the branch.
    _planted(waves, "r2", integrator_commits=True)
    _driven("r2")
    guard.tick()
    row = next(m for m in wave.status("r2")["members"] if m["id"] == "p1-int")
    assert "final" in row["marks"]
    assert not (wave.run_dir("r2") / "p1-int.empty_resumed").exists()
    kinds = [e["kind"] for e in _events("r2")]
    assert "integrator_empty" not in kinds and "integrator_empty_resume" not in kinds


def test_an_integrator_that_committed_shows_final_in_the_package_status(waves):
    # The per-package section of wave.status reports an integrator with
    # commits as final (red on the base: wave.status has no packages
    # section there).
    _planted(waves, "r5", integrator_commits=True)
    _driven("r5")
    guard.tick()
    pkg = next(p for p in wave.status("r5")["packages"] if p["package"] == "p1")
    assert pkg["integrator"]["commits"] == 1
    assert pkg["decision"] == "final"
    assert pkg["arms_with_commits"] == 1


def test_an_empty_integrator_with_nothing_to_salvage_is_final_empty(waves):
    # Control: arms without commits and an empty integrator -> final at
    # once (nothing to salvage), no resume loop. This passes on the base
    # and on the branch.
    _planted(waves, "r3", arm_commits=False)
    _driven("r3")
    guard.tick()
    row = next(m for m in wave.status("r3")["members"] if m["id"] == "p1-int")
    assert "final" in row["marks"]
    assert not (wave.run_dir("r3") / "p1-int.empty_resumed").exists()


def test_the_best_arm_is_chosen_by_its_own_measured_report(waves):
    # Two committing arms: the one whose report says it should land is the
    # one the integrator-empty report names, not merely the one with more
    # commits.
    tasks = [
        {"id": "p1-a1", "brief": "prmd commit commit", "base": "main", "no_realrun": True},
        {"id": "p1-a2", "brief": "prmd commit", "base": "main", "no_realrun": True},
        {"id": "p1-int", "brief": "prmd", "base": "main", "no_realrun": True,
         "after": ["r4/p1-a1", "r4/p1-a2"], "collect": ["r4/p1-a1", "r4/p1-a2"]},
    ]
    wave.start("r4", tasks, waves["repo"], wait=False)
    for tid in ("p1-a1", "p1-a2"):
        _wait_ended("r4", tid)
    wave.start("r4", tasks, waves["repo"], wait=False)
    _wait_ended("r4", "p1-int")
    _driven("r4")
    guard.tick()
    _wait_ended("r4", "p1-int")
    guard.tick()
    report = (wave.run_dir("r4") / "p1-int" / "scratch" / "integrator-empty.md").read_text()
    assert "wave/r4/p1-a2" in report, report
