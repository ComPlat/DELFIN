"""The swarm's decision judges the endpoint's answer time, not the member's work.

Retrospective review of ``swarm/autoscale.py`` (2026-12-03), four defects, each
fixed with the case it names. Every case drives ``guard.tick`` or ``wave.start``
/ ``wave.resume`` -- what the tick, the CLI and the orchestrator reach -- never
the helper underneath.

1. ``_kind`` called a turn slow when its WHOLE turn (every tool round) passed
   ``slow_s``. The engine records ``total_ms`` as the whole turn and
   ``ttft_ms`` as the first token (engine.py:4619), so a working member --
   first token in 2 s, 15 minutes of tool work -- read as a slow endpoint and
   the swarm could only shrink. The size must follow how fast the endpoint
   ANSWERS, not how long the member had to think.
2. A turn record joined the swarm's evidence on ``subagent_name`` alone --
   which ordinary (non-swarm) sessions' sub-agents set too, so a person's
   side-session 429 shrank the swarm. Only rows whose
   ``(workflow_id, subagent_name)`` names a real member count.
3. The stored target was never clamped: ``max`` lowered to 4 with a stored
   40 left ``live_cap`` at 40, and a stored 0 read as "no limit" -- the
   opposite of a decided allowance. Every path through ``target`` clamps to
   [min, max].
4. ``wave.policy_cap`` (the resume drain's cap) read the raw ``max_live``, so
   a resume ignored the decided size; ``wave.start`` read the allowance once
   before its wait loop, so a decision landing mid-wait applied only to the
   next start.

Base/branch: every case that asserts the FIXED behaviour is red on
origin/main for the reason its docstring names; the controls named GREEN ON
BOTH pin what must not change (the off default, a true slow answer, a legacy
record without the ttft field, a member's own rate limit, room under the cap).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from delfin.agent.swarm import guard, wave

try:                          # the branch writes this module; origin/main does not
    from delfin.agent.swarm import autoscale
except ImportError:           # ...and a red import would hide WHY each case failed
    autoscale = None


def _autoscale():
    assert autoscale is not None, (
        "delfin/agent/swarm/autoscale.py does not exist on this tree: the tick "
        "cannot judge the members' records at all")
    return autoscale


_MEMBER = r'''
import json, os, sys, time
args = sys.argv[1:]
brief = args[args.index("-p") + 1]
wt = args[args.index("--cwd") + 1]
os.chdir(wt)
for word in brief.split():
    if word.startswith("sleep:"):
        time.sleep(float(word[6:]))
print(json.dumps({"type": "result", "stop_reason": "done", "session_id": "s1",
                  "tool_calls": []}))
'''


class _ReadingOs:
    def __init__(self, real, reading):
        self._real = real
        self._reading = reading

    def getloadavg(self):
        return (self._reading["load1"],) * 3

    def cpu_count(self):
        return self._reading["cores"]

    def __getattr__(self, name):
        return getattr(self._real, name)


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """Same surface as the shipped autoscale suite: waves root in tmp, stand-in
    members, a fake host and clock, the members' turn records in a redirected
    metrics dir."""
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
    member_py = tmp_path / "member.py"
    member_py.write_text(_MEMBER)
    metrics = tmp_path / "turn_metrics"
    metrics.mkdir()
    clock = {"now": 1_700_000_000.0}
    host = {"load1": 0.2, "cores": 8, "avail_gb": 500.0, "total_gb": 1000.0}

    own: dict = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                     max_load_per_core=1e9, min_available_frac=0.0,
                     slice=f"delfin-test-{os.getpid()}.slice")

    def settings(**kw):
        own.update(kw)
        monkeypatch.setattr(wave, "settings", lambda: dict(own))
        return own

    settings()
    import delfin.user_settings as _us
    monkeypatch.setattr(_us, "load_settings",
                        lambda: {"agent": {"swarm": dict(own)}})
    monkeypatch.setattr(guard, "os", _ReadingOs(guard.os, host))
    real_path = guard.Path

    class _HostFile:
        def __init__(self, *parts):
            self._p = real_path(*parts)

        def read_text(self, *a, **k):
            if str(self._p) != "/proc/meminfo":
                return self._p.read_text(*a, **k)
            text = f"MemTotal:       {int(host['total_gb'] * 1048576)} kB\n"
            if host["avail_gb"] is not None:
                text += f"MemAvailable:   {int(host['avail_gb'] * 1048576)} kB\n"
            return text

        def __getattr__(self, name):
            return getattr(self._p, name)

        def __str__(self):
            return str(self._p)

    monkeypatch.setattr(guard, "Path", _HostFile)
    monkeypatch.setattr(guard, "_children", lambda pid: {int(pid)})
    monkeypatch.setattr(guard, "listeners_beyond_loopback", lambda pids: [])
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(guard, "_now", lambda: clock["now"], raising=False)
    if autoscale is not None:
        monkeypatch.setattr(autoscale, "_now", lambda: clock["now"], raising=False)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member_py), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])])
    from delfin.agent import turn_metrics as tm
    monkeypatch.setattr(tm, "_DIR", metrics)

    def turn(*, member_="a", provider="p1", run="r1", ts=None, drop=(), **fields) -> dict:
        """One member turn record in the shape ``turn_metrics.record`` writes.
        ``drop`` removes keys -- that is how a pre-``ttft_ms`` record is made."""
        row = {"ts": clock["now"] if ts is None else ts,
               "provider": provider, "model": "m", "role": "",
               "total_ms": 1000, "ttft_ms": 500, "first_event_ms": 400,
               "output_chars": 10, "tool_calls": 0, "stopped": False,
               "error": "", "retries": None, "input_tokens": 1,
               "output_tokens": 1, "cached_tokens": 0,
               "molecule_id": None, "workflow_id": run, "task_id": None,
               "agent_role": None, "subagent_name": member_,
               "parent_session": None}
        row.update(fields)
        for k in drop:
            row.pop(k, None)
        with (metrics / f"{run}.jsonl").open("a") as fh:
            fh.write(json.dumps(row) + "\n")
        return row

    def members(run="r1", tids=("a",), *, alive=True, key="", provider="p1") -> list[str]:
        """``alive``: one bool for all, or a {tid: bool} dict -- the resume
        cases need members that ended while others keep running."""
        st = wave.load_state(run)
        st["driven"] = True
        st["repo"] = str(repo)
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        pids = {}
        for i, tid in enumerate(tids):
            pid = 900000 + i
            pids[pid] = bool(alive.get(tid, False) if isinstance(alive, dict)
                             else alive)
            st.setdefault("agents", {})[tid] = {
                "pid": pid, "branch": f"wave/{run}/{tid}",
                "worktree": str(wave.run_dir(run) / tid),
                "log": str(wave.run_dir(run) / f"{tid}.log"),
                "started": clock["now"], "key": key,
                "task": {"id": tid, "brief": "work", "base": "main",
                         "provider": provider}}
        wave._save_state(run, st)
        monkeypatch.setattr(wave, "alive", lambda pid: bool(pids.get(int(pid), False)))
        return list(tids)

    def advance(seconds: float) -> None:
        clock["now"] += float(seconds)

    def kill(*tids: str) -> None:
        """Report started members as ended: their sessions are stood in for
        by the test, exactly as the shipped resume suite does."""
        dead = set(tids)
        pids = {t: a["pid"] for rn in wave.runs()
                for t, a in wave.load_state(rn)["agents"].items()}
        prev = wave.alive
        gone = {pids[t] for t in dead if t in pids}
        monkeypatch.setattr(wave, "alive", lambda pid: pid not in gone and prev(pid))

    def seed(target: int, clean: int = 0) -> None:
        _autoscale()._save({"at": clock["now"] - 61, "target": target,
                            "clean": clean})

    return {"root": root, "repo": repo, "host": host, "clock": clock,
            "turn": turn, "members": members, "advance": advance,
            "kill": kill, "settings": settings, "seed": seed, "own": own,
            "metrics": metrics}


def _task(tid, brief="work", **kw):
    return {"id": tid, "brief": brief, "base": "main", **kw}


# -- item 1: a working member is not a slow endpoint ------------------------------------

def test_a_working_member_with_a_fast_first_token_is_not_slow(swarm):
    """First token after 2 s, then 15 minutes of tool rounds: the engine
    records that as ``ttft_ms=2000, total_ms=900000`` -- a HEALTHY endpoint
    and a busy member. RED ON BASE: ``_kind`` judges ``total_ms`` and the
    tick answers "down" 12->8 (the measured field case). Branch: "up" to 16
    with zero slow rows."""

    swarm["settings"](autoscale={"min_records": 0, "interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=2)
    swarm["turn"](member_="m0", total_ms=900_000, ttft_ms=2_000)
    swarm["turn"](member_="m1", total_ms=840_000, ttft_ms=1_500)
    out = guard.tick()["autoscale"]
    assert out["slow"] == 0, out
    assert out["decision"] == "up", out
    assert out["target"] == 16, out


def test_a_slow_first_token_still_takes_the_step_down(swarm):
    """GREEN ON BOTH (control): a first token that itself took 3 minutes IS a
    slow endpoint; the fix must not lose the signal it was built from."""

    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=3)
    swarm["turn"](member_="m0", total_ms=180_000, ttft_ms=180_000)
    out = guard.tick()["autoscale"]
    assert out["slow"] == 1, out
    assert out["decision"] == "down", out
    assert out["target"] == 8, out


def test_a_record_without_the_first_token_field_is_still_judged(swarm):
    """GREEN ON BOTH (control): a record written before ``ttft_ms`` existed
    carries no such key; the documented rule is that it is judged on its
    total, so the fix must keep shrinking on those rows."""

    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=3)
    swarm["turn"](member_="m0", total_ms=180_000, drop=("ttft_ms",))
    out = guard.tick()["autoscale"]
    assert out["slow"] == 1, out
    assert out["decision"] == "down", out


# -- item 2: only a member's row is the swarm's evidence ---------------------------------

def test_an_ordinary_sessions_subagent_row_is_not_the_swarms_evidence(swarm):
    """A person's side session runs an ``explore`` sub-agent and its request
    hits a 429. Ordinary sub-agents set ``subagent_name`` too
    (subagents.py), and its ``workflow_id`` is a chat session, not a run --
    it must not touch the swarm's size. RED ON BASE: the row joins the
    evidence and the tick answers "down". Branch: the member's intervals
    stay clean and the size rises. The member's OWN 429 in the control case
    below still steps down on both sides."""

    swarm["settings"](autoscale={"min_records": 0, "interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=2)
    swarm["turn"](member_="m0")                      # the members answered fine
    swarm["turn"](member_="explore", provider="p1", run="chat-abc",
                  total_ms=2_000, error="429 Too Many Requests")
    out = guard.tick()["autoscale"]
    assert out["rate_limits"] == 0, out
    assert out["decision"] == "up", out
    assert out["target"] == 16, out


def test_a_members_own_rate_limit_still_steps_down(swarm):
    """GREEN ON BOTH (control): the member's own 429 stays the swarm's
    evidence -- the join is a filter on WHO wrote the row, not on the row."""

    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=3)
    swarm["turn"](member_="m0", total_ms=2_000, error="429 Too Many Requests")
    out = guard.tick()["autoscale"]
    assert out["rate_limits"] == 1, out
    assert out["decision"] == "down", out
    assert out["target"] == 8, out


def test_a_members_own_delegation_is_the_swarms_evidence(swarm):
    """A member delegates; its ``explore`` child keeps the run as
    ``workflow_id`` and names its own type (attribution.with_subagent), on
    the same key. Its 429 is the swarm's load: with the join on the exact
    ``(run, member)`` pair it was ignored and the swarm held (review of
    #1018). The run decides, not the child's name."""

    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](12, clean=3)
    swarm["turn"](member_="explore", total_ms=2_000, error="429 Too Many Requests")
    out = guard.tick()["autoscale"]
    assert out["rate_limits"] == 1, out
    assert out["decision"] == "down", out


# -- item 3: the stored target is always within [min, max] --------------------------------

def test_a_stored_target_above_the_max_is_brought_down_to_it(swarm):
    """The person lowers ``max`` to 4 while the stored allowance is 40, and
    the interval is clean. Every path through ``target`` clamps to
    [min, max]: RED ON BASE, the tick holds at 40 -- the stored number with
    no bearing on the settings -- and ``live_cap`` says 40. Branch: the
    decided target is the ceiling 4 and ``live_cap`` agrees."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 4})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)))
    swarm["seed"](40, clean=2)
    swarm["turn"](member_="m0")
    out = guard.tick()["autoscale"]
    assert out["decision"] == "hold" and out["target"] == 4, out
    assert auto.target() == 4 and auto.live_cap() == 4, out


def test_a_stored_zero_never_reads_as_no_limit(swarm):
    """A stored allowance of 0 is a corrupt/out-of-range state, never the
    sentinel "no limit": RED ON BASE, ``live_cap`` returns 0, ``wave.start``
    treats the swarm as unbounded and starts the second task. Branch: the
    target clamps up to ``min`` (1), so the second task keeps waiting. The
    off path is untouched (next control)."""

    auto = _autoscale()
    swarm["settings"](max_live=0, autoscale={"interval_s": 60, "min": 1, "max": 100})
    auto._save({"at": swarm["clock"]["now"], "target": 0, "clean": 0})
    assert auto.target() == 1, "a stored 0 must clamp to min, not read as no limit"
    wave.start("z1", [_task("a", "sleep:20")], str(swarm["repo"]), wait=False)
    out = wave.start("z2", [_task("b", "sleep:1")], str(swarm["repo"]),
                     parallel=5, wait=False)
    assert out["started"] == [] and out["waiting"] == ["b"], out
    wave.stop("z1")


def test_with_autoscale_off_the_persons_number_still_rules(swarm):
    """GREEN ON BOTH (control): the shipped default -- autoscale unset --
    means ``live_cap`` returns exactly the person's ``max_live``, and the
    clamp of item 3 changes nothing on that path."""

    auto = _autoscale()
    swarm["settings"](max_live=3, autoscale=None)
    assert auto.live_cap() == 3


# -- item 4: the decided size bounds the resume path too ----------------------------------

def test_a_resume_respects_the_decided_size_not_only_max_live(swarm):
    """Autoscale decided 2, two members are live, ``max_live`` is 0 (no
    person's limit). A resume of a dead member must queue for room. RED ON
    BASE: ``policy_cap`` reads the raw ``max_live`` (0 = unbounded), so
    ``wave.resume`` launches it past the decided size. Branch: it is queued,
    and the tick's drain does not launch it while the decided cap is full."""

    auto = _autoscale()
    swarm["settings"](max_live=0, autoscale={"interval_s": 3600, "min": 1, "max": 100})
    auto._save({"at": swarm["clock"]["now"], "target": 3, "clean": 1})
    out = wave.start("r1", [_task(t, "sleep:30") for t in "abc"],
                     str(swarm["repo"]), parallel=3, wait=False)
    assert sorted(out["started"]) == ["a", "b", "c"], out
    auto._save({"at": swarm["clock"]["now"], "target": 2, "clean": 1})
    swarm["kill"]("c")
    got = wave.resume("r1", "c", note="continue", wait_for_room=False)
    assert got.get("queued") is True and got.get("resumed") is not True, got
    launched = [e for e in guard.tick().get("resumes", []) if e.get("resumed")]
    assert launched == [], launched                  # the drain holds too
    wave.stop("r1")


def test_a_resume_with_room_under_the_decided_size_launches(swarm):
    """GREEN ON BOTH (control): with the decided size leaving room, the
    resume launches right away -- item 4 must not queue what fits."""

    auto = _autoscale()
    swarm["settings"](max_live=0, autoscale={"interval_s": 3600, "min": 1, "max": 100})
    auto._save({"at": swarm["clock"]["now"], "target": 5, "clean": 1})
    out = wave.start("r1", [_task(t, "sleep:30") for t in "ab"],
                     str(swarm["repo"]), parallel=2, wait=False)
    assert sorted(out["started"]) == ["a", "b"], out
    swarm["kill"]("b")
    got = wave.resume("r1", "b", note="continue", wait_for_room=False)
    assert got.get("resumed") is True, got
    wave.stop("r1")


def test_a_start_honours_a_size_decided_while_it_waits(swarm):
    """A start that waits for a place must re-read the allowance every turn
    of its loop: RED ON BASE, ``wave.start`` reads ``live_cap`` once before
    the loop, so raising the decided size mid-wait changes nothing and the
    task stays waiting. Branch: it starts on the next turn of the loop."""

    auto = _autoscale()
    swarm["settings"](max_live=0, wait_max_s=10.0,
                      autoscale={"interval_s": 3600, "min": 1, "max": 100})
    auto._save({"at": swarm["clock"]["now"], "target": 1, "clean": 1})
    wave.start("s1", [_task("a", "sleep:120")], str(swarm["repo"]), wait=False)

    def raise_size():
        time.sleep(0.5)
        auto._save({"at": swarm["clock"]["now"], "target": 3, "clean": 1})

    t = threading.Thread(target=raise_size)
    t.start()
    out = wave.start("s2", [_task("b", "sleep:1")], str(swarm["repo"]),
                     parallel=5, wait=True, poll_s=0.2)
    t.join()
    assert out["started"] == ["b"], out               # red on base: ["waiting"]
    wave.stop("s1")
