"""A run's priority orders which run the tick spends a free place on first,
through the product entry point (the MCP wave handler that the CLI
``delfin-agent swarm wave`` verb drives), never bypassing the caps.

An urgent wave started late waits behind every older wave for hours when the
model endpoint is the bottleneck; a person could not say "this first".
Package p3: a run carries an integer priority (default 0), set at start and
changeable later (``wave priority <run> <n>``, also over MCP). The tick
starts runs by priority (high first) then by age as today; priority never
bypasses the caps: max_live, provider_caps and the host guard all stay.

These tests run real git worktrees and real member processes (the member is
the stand-in from test_a_wave_is_run_through_delfin.py, which writes the
same stream-json), so they need no model and no network. They drive the
same handlers the CLI and an MCP orchestrator reach -- not the sort helper
alone.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, mcp_server as M, wave

_MEMBER = r'''
import json, os, subprocess, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
    if word == "commit":
        open("work.txt", "a").write("x\n")
        subprocess.run(["git", "add", "work.txt"], check=True)
        subprocess.run(["git", "-c", "user.name=m", "-c", "user.email=m@example.org",
                        "commit", "-qm", "member work"], check=True)
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s" + str(os.getpid()),
                  "tool_calls": [], "text": "brief was: " + brief[:200], "resumed_from": ""}),
      flush=True)
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root and a git repository with a main branch; members are the
    stand-in instead of a model session."""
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
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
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


def _plant(waves, run, priority=0):
    """A driven run whose EARLIEST member ("a") has started and ended (so the
    run has a real age) leaving a second task "b" (ready once "a" ended). The
    tick can spend a free place on "b". Returns the run name."""
    tasks = [_task("a", "sleep:0.02"), _task("b", "prmd", after=[f"{run}/a"])]
    kwargs = {"priority": priority} if priority else {}
    out = M.h_start(run, tasks, str(waves["repo"]), **kwargs)
    assert '"error"' not in out
    _wait_ended(run, "a")
    return run


def _task(tid, brief="prmd", **kw):
    t = {"id": tid, "brief": brief, "provider": "", "model": "", "base": "main"}
    t.update(kw)
    return t


def _one_cap(waves, monkeypatch):
    """Patches the settings to one live member at a time, so the tick's free
    place is the run-order we measure; captures the original settings dict
    first (a lambda wrapping the patched name would recurse)."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings", lambda: dict(base, max_live=1, max_parallel=1))


def _tick_repo(waves):
    """A product tick: the same handler ``wave_tick`` reaches (the CLI verb
    ``delfin-agent swarm wave tick`` and the MCP ``wave_tick`` both call
    guard.tick through h_tick)."""
    return json.loads(M.h_tick())


def test_the_tick_starts_the_highest_priority_run_first(waves, monkeypatch):
    """Three driven runs, equal at 0 except the NEWEST is mark priority 5:
    the tick spends its single free place on the priority-5 (newest) run, not
    on an older priority-0 run. On the base the tick follows age, so the
    OLDEST starts; the priority field is what flips it."""
    # One free place at a time -- the caps still gate, and the order is what
    # chooses which run's ready member consumes it.
    _one_cap(waves, monkeypatch)
    _plant(waves, "old1", priority=0)
    _plant(waves, "old2", priority=0)
    _plant(waves, "urgent", priority=5)          # newest, and the only high one

    did = _tick_repo(waves)
    runs_dbg = {r: dict(priority=wave.priority(r), started=did["runs"].get(r, {}).get("started"))
                for r in ("old1", "old2", "urgent")}
    # The single free place went to the priority-5 run, not to either older one.
    # (The tick records an empty "started" list for a run it did not touch.)
    assert runs_dbg["urgent"]["started"], runs_dbg
    assert not runs_dbg["old1"]["started"], runs_dbg
    assert not runs_dbg["old2"]["started"], runs_dbg
    # The caps held: exactly one member started across all three runs.
    started_total = sum(1 for r in did["runs"].values() if r.get("started"))
    assert started_total == 1, runs_dbg


def test_oldest_still_first_on_a_priority_tie(waves, monkeypatch):
    """The tiebreak is still age: with all priorities equal, the tick spends
    the free place on the OLDEST run, never on a newer one. Green on the base
    too -- the age order is unchanged, only priority outranks it."""
    _one_cap(waves, monkeypatch)
    _plant(waves, "old1", priority=0)
    _plant(waves, "old2", priority=0)

    did = _tick_repo(waves)
    assert did["runs"]["old1"].get("started"), did["runs"]
    assert not did["runs"]["old2"].get("started"), did["runs"]


def test_the_priority_verb_and_priority_in_status(waves):
    """``wave priority <run> <n>`` (and the MCP ``wave_priority`` it stands
    for) sets a run's priority, and ``wave runs`` / ``wave status`` show it:
    the person who says "this first" can read the effect back."""
    M.h_start("p", [_task("a")], str(waves["repo"]))
    out = M.h_priority("p", 5)
    assert json.loads(out)["priority"] == 5
    runs = json.loads(M.h_runs())
    row = next(r for r in runs["runs"] if r["run"] == "p")
    assert row["priority"] == 5
    status = json.loads(M.h_status("p"))
    assert status["priority"] == 5


def test_a_priority_is_an_integer(waves):
    """A non-integer priority is refused, not silently coerced."""
    wave.start("q", [_task("a")], str(waves["repo"]), wait=False)
    assert '"error"' in M.h_priority("q", "not-a-number")


def test_the_cli_wave_priority_verb_and_runs_show_it(waves, capsys):
    """Through the real CLI entry point ``delfin-agent swarm wave ...``: the
    ``priority`` verb sets it, and ``runs`` / ``status`` print it back -- the
    person who says "this first" reads it in the verb's own output."""
    from delfin.agent import cli_swarm
    M.h_start("p", [_task("a")], str(waves["repo"]))
    rc = cli_swarm.main(["wave", "priority", "p", "7"])
    capsys.readouterr()  # drain the priority verb's own print
    assert rc == 0
    assert cli_swarm.main(["wave", "runs"]) == 0
    runs_out = capsys.readouterr().out
    row = next(r for r in json.loads(runs_out)["runs"] if r["run"] == "p")
    assert row["priority"] == 7
    assert cli_swarm.main(["wave", "status", "p"]) == 0
    status_out = capsys.readouterr().out
    assert json.loads(status_out)["priority"] == 7
