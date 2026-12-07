"""A person running the swarm CLI sees the mass failure, within one tick.

w98 p1 (2026-12-01 field case): for days every member on one model died at
its first request with the same HTTP 400; the stage marked them final and
``delfin-agent swarm wave status`` showed finished-looking rows. Nothing in
the CLI told the person running the wave that the model was down.

The guarantee, through the human entry point ``cli.main(["swarm","wave",...])``
-- the verbs ``delfin-agent swarm wave tick|status`` run:

  * after two members of a run end on the SAME endpoint error within the
    hour, ``swarm wave tick`` prints a ``model_holds`` entry of kind
    ``mass-failure`` naming the model, the message and the members;
  * ``swarm wave status`` carries that hold (one line for the model, not
    one row per member) and shows the dead members' state as
    ``endpoint-failed``, not as work;
  * a third task added on the held model is never started by the tick.

On the base the tick prints no ``model_holds``, the status shows the dead
members as ended/final rows, and the tick starts the third member anyway.

Control: a run whose member ends normally shows the same status on both
sides -- the CLI keeps reporting ordinary work normally.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import guard, wave

_MEMBER = r'''
import json, os, sys
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
os.chdir(args[args.index("--cwd") + 1])
if "error" in brief:
    print(json.dumps({"type": "result", "stop_reason": "error",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [], "text": "", "resumed_from": "",
                      "error": "Unexpected reasoning effort high. Supported types are "
                               "xhigh (default), medium, and low."}))
else:
    print(json.dumps({"type": "result", "stop_reason": "done",
                      "session_id": "s" + str(os.getpid()),
                      "tool_calls": [{"name": "bash"}], "text": "ok"}))
'''


@pytest.fixture
def waves(tmp_path, monkeypatch):
    """A waves root and a git repository; stand-in members (no model, no
    network) -- the fixture the endpoint-error suite uses."""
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
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    return {"root": root, "repo": repo, "tmp": tmp_path}


def _task(tid, model="alias-qwen3.8-flash-next", brief="error work"):
    return {"id": tid, "brief": brief, "provider": "", "model": model, "base": "main"}


def _wave_cli(capsys, *argv):
    """One real verb: delfin-agent swarm wave <argv...> through cli.main;
    returns (exit code, parsed stdout JSON -- the verb prints one object)."""
    rc = cli.main(["swarm", "wave", *argv])
    out = capsys.readouterr().out.strip()
    return rc, json.loads(out)


def _start(waves, capsys, run, tasks):
    tf = waves["tmp"] / f"{run}-tasks.json"
    tf.write_text(json.dumps(tasks))
    rc, res = _wave_cli(capsys, "start", run, str(tf), "--repo", str(waves["repo"]))
    assert rc == 0 and "started" in res, res
    return res


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def test_the_cli_tick_and_status_show_the_hold_and_hold_the_third(waves, capsys):
    """Two members end on the same 400; the CLI's own tick and status verbs
    carry the mass-failure hold, and a task added on the held model is never
    started. Red on the base: no model_holds in either verb's output, the
    members read as ended work, and the third member starts."""
    _start(waves, capsys, "r1", [_task("m1"), _task("m2")])
    for tid in ("m1", "m2"):
        _wait_ended("r1", tid)
        (wave.run_dir("r1") / f"{tid}.error_resumes").write_text("3")
    tf = waves["tmp"] / "r1-more.json"
    tf.write_text(json.dumps([_task("m3")]))
    rc, _ = _wave_cli(capsys, "add", "r1", str(tf))
    assert rc == 0, rc

    rc, did = _wave_cli(capsys, "tick")
    assert rc == 0
    holds = did["model_holds"]                      # base: KeyError -- no holds
    hold = holds["alias-qwen3.8-flash-next"]        # what the item names
    assert hold["kind"] == "mass-failure", hold
    assert set(hold["members"]) >= {"r1/m1", "r1/m2"}, hold

    rc, st = _wave_cli(capsys, "status", "r1")
    assert rc == 0
    assert st["model_holds"]["alias-qwen3.8-flash-next"]["kind"] == "mass-failure"
    by = {m["id"]: m for m in st["members"]}
    for tid in ("m1", "m2"):
        assert by[tid]["state"] == "endpoint-failed", by[tid]
        assert "final" not in by[tid]["marks"], by[tid]

    # One more tick: the starter keeps its hands off the held model.
    rc, _ = _wave_cli(capsys, "tick")
    assert rc == 0
    assert "m3" not in wave.load_state("r1")["agents"], \
        "the CLI tick started a member on the held model"


def test_a_normally_ended_member_still_reads_as_finished_work(waves, capsys):
    """Control on BOTH sides: a member that ends with a result (a tool call
    made) goes through the normal stage flow -- the status verb reports it
    ended, and no model hold appears. The hold machinery must not touch
    ordinary ends."""
    _start(waves, capsys, "r2", [_task("ok1", brief="fine work")])
    _wait_ended("r2", "ok1")
    rc, did = _wave_cli(capsys, "tick")
    assert rc == 0
    assert not (did.get("model_holds") or {}), did.get("model_holds")
    rc, st = _wave_cli(capsys, "status", "r2")
    row = next(m for m in st["members"] if m["id"] == "ok1")
    assert row["state"] != "endpoint-failed", row
