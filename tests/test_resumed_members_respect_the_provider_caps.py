"""Resumed members respect the provider caps, through the product entry
points (the MCP wave handler the CLI ``delfin-agent swarm wave`` verb drives,
and the verb itself -- never the function alone).

Field case (2026-12-01): ``provider_caps.blablador`` was 2 and 13 Blablador
members ran. ``wave.start`` honours ``provider_caps`` and ``max_live``, but
``wave.resume`` -- the stage's error resume, the "ended from outside" resume,
the real-run resume, and the verb by hand -- launched without looking at
them, so a burst of endings restarted everyone at once on one key.

Package p3: a resume with no room under the same caps as ``start`` waits
(queued by run priority, then age; visible in ``wave status``) and launches
when a place frees up. ``--ignore-caps`` on the verb is the person's explicit
override; no automatic path passes it.

The members here are the stand-in from
``test_a_priority_run_starts_first_in_the_tick.py``: real processes writing
the same stream-json, no model and no network.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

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


def _task(tid, provider="", brief="sleep:0.02", **kw):
    t = {"id": tid, "brief": brief, "provider": provider, "model": "", "base": "main"}
    t.update(kw)
    return t


def _live(run):
    st = wave.load_state(run)
    return sorted(t for t, a in st["agents"].items() if wave.alive(a["pid"]))


def _wait_ended(run, tid, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        a = wave.load_state(run)["agents"].get(tid)
        if a and not wave.alive(a["pid"]):
            return a
        time.sleep(0.05)
    raise AssertionError(f"{run}/{tid} did not end")


def _plant(waves, run, tid, provider, tasks, **start_kw):
    """Start the tasks through the MCP start handler and wait until ``tid``
    has ended, leaving the rest of the task list still queued or live."""
    out = M.h_start(run, tasks, str(waves["repo"]), stages_on=False, **start_kw)
    assert "error" not in json.dumps(out).lower(), out
    _wait_ended(run, tid)
    return out


def _longer_brief(run, tid, brief="sleep:60"):
    """Make the brief the member *will* be relaunched with a long one.

    Read and written through ``wave``'s own state functions, and at the key
    ``_launch_resume`` reads (``agents[tid]['task']['brief']``), so this is
    the state the product acts on and not a stand-in beside it.  A run's
    brief is fixed at start; the drain is about to launch it again, and what
    the test needs is only that the relaunched process is still there when
    the next line samples it.
    """
    with wave._state_lock(run):
        st = wave.load_state(run)
        st["agents"][tid]["task"]["brief"] = brief
        wave._save_state(run, st)


def _one_cap(waves, monkeypatch, provider, cap, max_live=0):
    """Patches the settings to the given provider cap (the original settings
    dict is captured first: a lambda wrapping the patched name would
    recurse)."""
    base = wave.settings()
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(base, provider_caps={provider: cap},
                                     max_live=max_live))


def test_a_resume_over_the_provider_cap_waits(waves, monkeypatch):
    """Planted state: the provider's cap is 2, two of its members are live,
    a third has ended. Resuming the third through the MCP resume handler
    (what the CLI verb and every automatic restarter reach) launches it on
    the base -- three members of one capped provider ran, and the answer
    said ``resumed: True``. On the branch the same call reports
    ``resumed: False`` with the cap in the ``why`` and queues the member;
    the tick's drain launches it once a live member ends."""
    # a ends at once; b and c stay live (sleeping members).  a's brief stays
    # short because the test needs it to END, and the place it waits for is
    # freed below.  What then has to outlive the last assertion is the
    # RELAUNCH: the drain launches the queued resume and the next line samples
    # whether it is alive, and with the 20 ms brief the process was gone
    # before the sample was taken (CI red, 2026-12-07: the launch happened and
    # the test read it as absent -- a measurement of how fast the host reaps a
    # process, not of whether the drain launched it).  The brief the relaunch
    # runs is the one in the run's state, so it is lengthened there rather
    # than by guessing at another timing.
    _plant(waves, "r", "a", "prov",
           [_task("a", "prov"),
            _task("b", "prov", brief="sleep:60"),
            _task("c", "prov", brief="sleep:60")])
    assert _live("r") == ["b", "c"], _live("r")
    _one_cap(waves, monkeypatch, "prov", 2)

    # The resume's brief carries a sleep token, like the two members planted
    # above, so the relaunched member is still a live process when the line
    # below reads the state.  Measured 2026-12-08: a member whose brief has no
    # `sleep:` token exits in 25 ms, and `_live()` then reports the member it
    # just watched launch as gone -- the launch happened, the assertion about
    # it raced it.  That is the flake CI reported for this test on 2026-12-07,
    # not a cap that let a third member of one provider run.
    got = json.loads(M.h_resume("r", "a", "sleep:60 take your turn"))
    assert got["resumed"] is False, got
    assert "prov" in got.get("why", ""), got
    assert got.get("queued") is True, got
    assert _live("r") == ["b", "c"], "a queued resume must not launch"

    # A live member ends; the tick's drain launches the queued resume.
    wave.stop("r", "b")
    _longer_brief("r", "a")
    did = json.loads(M.h_tick())
    launched = [e for e in did.get("resumes", []) if e.get("resumed")]
    assert [(e["run"], e["id"]) for e in launched] == [("r", "a")], did.get("resumes")
    # "a" ends at once after its launch (see _plant), so it may already be
    # gone here; the launch itself is asserted above. What must hold: "b"
    # stays stopped and "c" stays live.
    assert [m for m in _live("r") if m != "a"] == ["c"], _live("r")


def test_a_resume_with_room_still_launches(waves, monkeypatch):
    """Control, green on BOTH sides: with room under the caps a resume
    launches as before -- the normal case keeps its behaviour.

    The note carries a sleep token, as in the tests above: the stand-in
    member sleeps on any ``sleep:N`` word of the brief it is handed, and a
    resume hands it the note. With the bare note "go on" the relaunched
    member exited about 25 ms after its launch, and on a busy runner the
    ``_live`` sample below came later than that and read ``[]`` (CI red on
    2026-12-22, two PR runs) -- a measurement of how fast the host ran the
    next line, not of whether the resume launched."""
    _plant(waves, "r", "a", "prov", [_task("a", "prov")])
    _one_cap(waves, monkeypatch, "prov", 2)
    got = json.loads(M.h_resume("r", "a", "sleep:60 go on"))
    assert got["resumed"] is True, got
    assert _live("r") == ["a"], _live("r")


def test_the_queue_orders_by_run_priority_then_age(waves, monkeypatch):
    """Two ended members of one capped provider, in two runs: the queue --
    read back in ``wave status`` as well as from the queue itself -- puts
    the high-priority run first. The cap is 1 and one member of the
    provider is live, so both resumes wait; the drain launches the
    priority run's member first and leaves the other queued."""
    # In each run: "keeper" stays live, "worker" ends at once.
    _plant(waves, "old", "worker", "prov",
           [_task("keeper", "prov", brief="sleep:60"),
            _task("worker", "prov")])
    _plant(waves, "new", "worker", "prov",
           [_task("keeper", "prov", brief="sleep:60"),
            _task("worker", "prov")])
    _one_cap(waves, monkeypatch, "prov", 2)

    first = json.loads(M.h_resume("old", "worker", "one"))
    time.sleep(0.05)                      # age is the tiebreak; keep it real
    second = json.loads(M.h_resume("new", "worker", "two"))
    assert first["queued"] and second["queued"], (first, second)

    M.h_priority("new", 5)
    assert [e["run"] for e in wave.resume_queue()] == ["new", "old"], wave.resume_queue()
    status = json.loads(M.h_status("old"))
    assert [e["id"] for e in status["resume_queue"]] == ["worker"], status["resume_queue"]

    # The live member of "new" ends: one free place, the queue's head is
    # "new" (priority 5) -- it launches, "old"'s entry stays queued (the
    # relaunched member of "new" fills the cap again at once).
    wave.stop("new", "keeper")
    did = json.loads(M.h_tick())
    launched = [e for e in did.get("resumes", []) if e.get("resumed")]
    assert [(e["run"], e["id"]) for e in launched] == [("new", "worker")], did.get("resumes")
    assert [e["run"] for e in wave.resume_queue()] == ["old"], wave.resume_queue()


def test_the_verb_launches_over_the_caps_only_when_a_person_says_so(waves, capsys,
                                                                   monkeypatch):
    """Through the real CLI entry point: ``delfin-agent swarm wave resume``
    with no flag waits for room (queued, nothing launched); with
    ``--ignore-caps`` -- the person's explicit override -- it launches at
    once even over the cap. The override is the person's to pass; an
    automatic path cannot."""
    from delfin.agent import cli_swarm
    _plant(waves, "r", "a", "prov",
           [_task("a", "prov"), _task("b", "prov", brief="sleep:60"),
            _task("c", "prov", brief="sleep:60")])
    _one_cap(waves, monkeypatch, "prov", 2)
    assert _live("r") == ["b", "c"], _live("r")

    rc = cli_swarm.main(["wave", "resume", "r", "a", "--note", "go"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["resumed"] is False and out.get("queued"), out
    assert _live("r") == ["b", "c"], "no launch without the override"

    # The note carries sleep:60 like the other resumes here: without it the
    # stand-in exits after its 20 ms brief, and on a loaded runner _live()
    # no longer sees it (CI red on batch #1816, green on the same tree here).
    rc = cli_swarm.main(["wave", "resume", "r", "a", "--ignore-caps",
                         "--note", "sleep:60 go on"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["resumed"] is True, out
    assert _live("r") == ["a", "b", "c"], _live("r")


def test_the_queue_drains_one_place_at_a_time(waves, monkeypatch):
    """The drain never launches past the cap with several queued entries:
    with a cap of 1 and no live member, one tick launches exactly the
    queue's head, and a second queued entry waits for the next freed
    place."""
    _plant(waves, "r", "a", "prov",
           [_task("a", "prov"), _task("b", "prov", brief="sleep:0.05"),
            _task("c", "prov", brief="sleep:60")])
    _wait_ended("r", "b")
    _one_cap(waves, monkeypatch, "prov", 1)
    # a's note carries sleep:60: the stand-in sleeps on any sleep:N word in
    # the brief it is handed, and a resume places its note into the session's
    # brief -- so the relaunched a KEEPS the one place while b asks. The old
    # test resumed a into its old 0.02 s brief: the relaunched session usually
    # ended before the second tick looked, b launched legally, and the test
    # went red on machine speed, not on behaviour (2026-12-03 review, S3:
    # 1-3 of 3 runs red).
    got = json.loads(M.h_resume("r", "a", "sleep:60 first"))
    assert got["queued"], got

    # The last live member ends on a person's stop (it is not the member
    # being resumed, so the stop does not block anything).
    wave.stop("r", "c")
    did = json.loads(M.h_tick())
    launched = [e for e in did.get("resumes", []) if e.get("resumed")]
    assert [(e["run"], e["id"]) for e in launched] == [("r", "a")], did.get("resumes")
    assert len(_live("r")) == 1, _live("r")

    # The second resume waits: its provider is at the cap again. The note
    # carries sleep:60 -- the stand-in sleeps on any sleep:N word in its
    # brief (the resume hands the note to the session), so the relaunched a
    # KEEPS the one place while b asks. The old test let a resume into its
    # old 0.02 s brief: the relaunched session usually ended before the
    # second tick looked, b launched legally, and the test went red on
    # machine speed, not on behaviour (2026-12-03 review, S3: 1-3 of 3
    # runs red).
    got2 = json.loads(M.h_resume("r", "b", "sleep:60 second"))
    assert got2["queued"], got2
    assert wave.resume_queued("r", "b"), wave.resume_queue()
    did2 = json.loads(M.h_tick())
    assert [e for e in did2.get("resumes", []) if e.get("resumed")] == [], \
        did2.get("resumes")
    assert [e["id"] for e in wave.resume_queue()] == ["b"], wave.resume_queue()
