"""The per-model cap holds where it is read, on logs shaped like the real ones.

Every case here comes from the 2026-12-05 review of the per-model capacity
change, and each replays the situation that review measured. They are written
to be RED on that branch for the reason named in each docstring, and GREEN
after the rework.

The population is the wrapped member logs of a wave whose commands are
``sleep:N``: nothing reaches a model, the waves root is a ``tmp_path``, and the
members' records are the fixtures written below. No test reads or writes the
live swarm's store or its settings, and none depends on what this host has
installed.

Three of these are reached through the PRODUCT's entry points, because a
function called directly only measures that the function exists:

* ``test_a_start_never_lands_on_a_model_that_is_full`` and
  ``test_a_reroute_skips_a_held_sibling`` go through ``wave.start``;
* ``test_a_direct_resume_honours_the_model_cap`` goes through ``wave.resume``;
* ``test_a_corrupt_state_file_does_not_lift_every_cap`` goes through
  ``guard.tick``, which is the systemd unit, the scheduler entry and
  ``wave tick``.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

import _swarm_stand_ins as stand_ins

from delfin.agent.swarm import capacity, guard, wave


def _models(out: dict) -> dict:
    """``{model: row}`` from one tick's capacity answer."""
    return {r["model"]: r for r in out.get("models") or []}


def _audit() -> list[dict]:
    try:
        text = capacity.audit_path().read_text()
    except OSError:
        return []
    return [json.loads(x) for x in text.splitlines() if x.strip()]


def _task(tid, brief="work", **kw):
    return {"id": tid, "brief": brief, "base": "main", **kw}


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


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members and a test clock.

    One helper per thing a member leaves on disk, each writing the shape the
    real writer writes: ``turn`` a turn record, ``request`` a per-request
    record, ``log`` a member's stream-json log, ``give_up`` the retry ladder's
    last rung.
    """
    root = tmp_path / "waves"
    repo = tmp_path / "repo"
    repo.mkdir()
    for args in (["init", "-q", "-b", "main"],
                 ["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    member_py = tmp_path / "member.py"
    member_py.write_text(_MEMBER)
    launched = stand_ins.started_by(monkeypatch, wave)
    # Fabricated member records get pids from a range of their own, and a
    # test that reaches kill/killpg with one fails: on this machine the
    # number may be somebody's process.
    fabricated = stand_ins.no_signal_for_a_fabricated_pid(monkeypatch)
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

    class _ReadingOs:
        def __init__(self, real):
            self._real = real

        def getloadavg(self):
            return (host["load1"],) * 3

        def cpu_count(self):
            return host["cores"]

        def __getattr__(self, name):
            return getattr(self._real, name)

    monkeypatch.setattr(guard, "os", _ReadingOs(guard.os))
    real_path = guard.Path

    class _HostFile:
        def __init__(self, p):
            self._p = real_path(p)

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
    monkeypatch.setattr(capacity, "_now", lambda: clock["now"], raising=False)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member_py), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])])
    from delfin.agent import turn_metrics as tm
    monkeypatch.setattr(tm, "_DIR", metrics)

    def turn(*, member_="a", provider="p1", model="model-a-1", run="r1",
             ts=None, session=None, **fields):
        """One TURN record, in the shape ``turn_metrics.record`` writes.

        Every field the recorder writes is present, ``error`` and
        ``first_event_ms`` included: the recorder writes nulls, not omissions,
        and a fixture that omits them is not the shape a consumer reads.
        ``session`` names the file the way ``turn_metrics.metrics_path`` does
        (one file per session); the run's name when it is not given.
        """
        row = {"ts": clock["now"] if ts is None else ts,
               "provider": provider, "model": model, "role": "",
               "total_ms": 1000, "ttft_ms": 500, "first_event_ms": 400,
               "output_chars": 10, "tool_calls": 0, "stopped": False,
               "error": "", "retries": None, "input_tokens": 1,
               "output_tokens": 1, "cached_tokens": 0,
               "molecule_id": None, "workflow_id": run, "task_id": None,
               "agent_role": None, "subagent_name": member_,
               "parent_session": None}
        row.update(fields)
        with (metrics / f"{session or run}.jsonl").open("a") as fh:
            fh.write(json.dumps(row) + "\n")
        return row

    def request(*, member_="a", model="model-a-1", run="r1", ts=None, **fields):
        """One REQUEST record, as ``turn_metrics.record_request`` writes it.

        The keys are the recorder's own: no ``error``, no ``stopped``, no
        ``first_event_ms`` -- and, as the production logs show, a request row
        need not carry ``finish_reason`` either, which is why the two kinds
        cannot be told apart by their fields alone.
        """
        row = {"ts": clock["now"] if ts is None else ts,
               "model": model, "ttft_ms": 500, "total_ms": 900,
               "input_tokens": 10, "cached_tokens": 0, "output_tokens": 5,
               "tool_calls": 1, "finish_reason": "tool_calls",
               "molecule_id": None, "workflow_id": run, "task_id": None,
               "agent_role": None, "subagent_name": member_,
               "parent_session": None}
        row.update(fields)
        with (metrics / f"{run}.requests.jsonl").open("a") as fh:
            fh.write(json.dumps(row) + "\n")
        return row

    def members(run="r1", specs=None, *, alive=True, provider="p1"):
        specs = list(specs or [("a", "model-a-1")])
        st = wave.load_state(run)
        st["driven"] = True
        st["repo"] = str(repo)
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        pids = {}
        for i, (tid, model) in enumerate(specs):
            pid = fabricated + i
            pids[pid] = bool(alive)
            st.setdefault("agents", {})[tid] = {
                "pid": pid, "branch": f"wave/{run}/{tid}",
                "worktree": str(wave.run_dir(run) / tid),
                "log": str(wave.run_dir(run) / f"{tid}.log"),
                "started": clock["now"], "key": "",
                "task": {"id": tid, "brief": "work", "base": "main",
                         "provider": provider, "model": model}}
        wave._save_state(run, st)
        monkeypatch.setattr(wave, "alive",
                            lambda pid: bool(pids.get(int(pid), False)))
        return [tid for tid, _ in specs]

    def log(tid, lines, run="r1"):
        p = wave.run_dir(run) / f"{tid}.log"
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("a") as fh:
            for line in lines:
                fh.write(line + "\n")
        return p

    def notice(tid, text, run="r1"):
        return log(tid, [json.dumps({"type": "notice", "text": text})], run=run)

    def retry(tid, attempt=1, ceiling=7, exc="RateLimitError", run="r1"):
        """One ``Transient API error`` notice, as the client prints it."""
        return notice(tid, (f"\n⏳ Transient API error ({exc}); retrying "
                            f"{attempt}/{ceiling} in 8s…\n"), run=run)

    def give_up(tid, attempt=7, ceiling=7, run="r1"):
        """The retry ladder's last rung."""
        return retry(tid, attempt, ceiling, run=run)

    def ended(tid, run="r1", reason="done", t=None):
        ev = {"t": clock["now"] if t is None else t, "run": run,
              "kind": "ended", "id": tid, "stop_reason": reason}
        p = wave.run_dir(run) / "events.jsonl"
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("a") as fh:
            fh.write(json.dumps(ev) + "\n")
        return ev

    def advance(seconds: float) -> None:
        clock["now"] += float(seconds)

    yield {"root": root, "repo": repo, "host": host, "clock": clock,
           "turn": turn, "request": request, "members": members,
           "advance": advance, "settings": settings, "own": own,
           "metrics": metrics, "log": log, "notice": notice, "retry": retry,
           "give_up": give_up, "ended": ended}
    # The stand-in members this test started are real processes in their
    # own sessions: nothing else ends them when the test returns.
    stand_ins.end_stand_ins(launched, member_py)


M_A = "model-a-1"
M_B = "model-b-1"
M_C = "model-c-1"


# -- the control: nothing a person did not set binds ---------------------------------

def test_a_start_is_unchanged_with_the_new_settings_unset(swarm):
    """GREEN ON BASE AND BRANCH. With ``model_caps``, ``model_siblings`` and
    ``capacity`` unset -- the shipped state -- a task starts as it always did
    and ``policy_cap`` answers for the provider alone. This is the control: it
    says the rework did not change what an unchanged setting means, and it
    names nothing the base does not have, so it runs on both sides."""
    swarm["settings"](capacity=None, model_caps={}, model_siblings={},
                      provider_caps={}, max_live=0)
    out = wave.start("c1", [_task("a", "sleep:1")], str(swarm["repo"]),
                     parallel=5, wait=False)
    assert out["started"] == ["a"], out
    ok, why = wave.policy_cap("p1")
    assert ok is True and why == "", (ok, why)
    wave.stop("c1")


# -- 1. a start never lands on a model that is full -----------------------------------

def test_a_start_never_lands_on_a_model_that_is_full(swarm):
    """REVIEW 1 (P1). Two tasks are queued: the first wants a model at its cap
    with no sibling, the second a model at its cap whose sibling has room. The
    fallback pick used to filter on ``capacity.room(...)``, which answers with
    the SIBLING's name when the task's own model is full -- so the second task
    passed the filter, was never rerouted, and launched on the full model
    (measured: q2 started on ``b`` while ``c`` sat idle).

    RED ON BASE: q2 lands on ``b``. GREEN: it lands on ``c``, and the run
    records the move.
    """
    swarm["settings"](capacity=None, model_caps={M_A: 1, M_B: 1, M_C: 4},
                      model_siblings={M_B: [M_C]}, provider_caps={})
    swarm["members"](specs=[("h0", M_A), ("g0", M_B)])
    out = wave.start("r2", [_task("q1", "sleep:120", model=M_A),
                            _task("q2", "sleep:120", model=M_B)],
                     str(swarm["repo"]), parallel=5, wait=False)
    st = wave.load_state("r2")["agents"]
    try:
        assert "q1" not in st, out                      # full, no sibling: waits
        assert st["q2"]["task"]["model"] == M_C, st      # the sibling, not the full model
        live = {}
        for m in wave.live_members():
            live[m["model"]] = live.get(m["model"], 0) + 1
        assert live.get(M_B, 0) <= 1, live                # never over its cap of 1
        seen = wave.events("r2")["events"]
        assert any(e.get("kind") == "rerouted" and e.get("id") == "q2"
                   and e.get("asked") == M_B and e.get("started_on") == M_C
                   for e in seen), [e for e in seen if e.get("kind") == "rerouted"]
    finally:
        wave.stop("r2")


def test_a_reroute_skips_a_held_sibling_and_takes_an_uncapped_one(swarm,
                                                                  monkeypatch):
    """REVIEW 9 (P7/P7b). A sibling the tick holds for a mass failure is not a
    place to move work to, and a sibling with no cap is unlimited room. The
    reroute knew neither: it moved a task onto the held sibling, and it passed
    over an uncapped one because "no cap" was not a number it could compare.

    RED ON BASE: with ``c`` held and ``d`` uncapped, the task starts on ``c``.
    GREEN: it starts on ``d``; and with every sibling held it stays queued.
    """
    swarm["settings"](capacity=None, model_caps={M_A: 1, M_C: 4},
                      model_siblings={M_A: [M_C, M_C + "x"]}, provider_caps={})
    swarm["members"](specs=[("h0", M_A)])
    held = {M_C}
    monkeypatch.setattr(wave, "held_by_mass_failure",
                        lambda m: "mass-failure" if m in held else None)
    free = M_C + "x"                       # named as a sibling, no cap set
    out = wave.start("r2", [_task("q1", "sleep:120", model=M_A)],
                     str(swarm["repo"]), parallel=5, wait=False)
    st = wave.load_state("r2")["agents"]
    try:
        assert "q1" in st, out
        assert st["q1"]["task"]["model"] == free, st      # the uncapped sibling
    finally:
        wave.stop("r2")
    # Every sibling held: nothing to move to, so the task waits.
    held.add(free)
    out = wave.start("r3", [_task("q1", "sleep:120", model=M_A)],
                     str(swarm["repo"]), parallel=5, wait=False)
    try:
        assert out["started"] == [] and out["waiting"] == ["q1"], out
    finally:
        wave.stop("r3")
        wave.stop("r1")


# -- 2. a resume is under the model's cap too ----------------------------------------v
def test_a_direct_resume_honours_the_model_cap(swarm, monkeypatch):
    """REVIEW 2 (P8). ``resume`` asked ``policy_cap(provider)`` without the
    model. That is the path ``stages.advance`` takes after endpoint errors --
    exactly the saturated case a per-model cap exists for -- so the resume
    launched a second member onto a model already at its cap of 1.

    RED ON BASE: the member is resumed. GREEN: it is queued with the model's
    reason, and nothing new is live.
    """
    swarm["settings"](capacity=None, model_caps={M_A: 1}, provider_caps={})
    swarm["members"](specs=[("h0", M_A), ("h1", M_A)])
    # h1 live, h0 ended: the shape the stage resumes from.
    monkeypatch.setattr(wave, "alive", lambda pid: int(pid) == 900001)
    assert wave.policy_cap("p1")[0] is True            # the provider has room
    assert wave.policy_cap("p1", model=M_A)[0] is False
    out = wave.resume("r1", "h0", note="", wait_for_room=False)
    assert out["resumed"] is False, out
    assert out.get("queued") is True, out
    assert "at its cap" in str(out.get("why") or ""), out
    assert wave.resume_queued("r1", "h0") is True
    wave.stop("r1")


# -- 3. the refusals the members retried through are counted -------------------------

def test_the_refusals_a_member_retried_through_are_counted(swarm):
    """REVIEW 3 (P3). In the production shape a refused request is RETRIED and
    the turn survives, so it never appears as a turn record's ``error``; the
    request records are written per request and carry ``tool_calls`` too, so
    counting both files' ``tool_calls`` counted every call twice. Measured on
    40 members: 80 of 280 requests refused, ``rl_share`` 0.0, ``calls`` 400 for
    200 real ones, the model judged healthy and its cap RAISED 48 -> 56.

    RED ON BASE: calls 400, rl_share 0.0, action ``up``. GREEN: calls 200,
    rl_share 80/280, action ``down``.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(40)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 48, "clean": 1,
                                     "hist": [400.0, 400.0]}}})
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=5, retries=2)
        for _ in range(5):
            swarm["request"](member_=tid, model=M_A)
        swarm["retry"](tid, 1)
        swarm["retry"](tid, 2)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["calls"] == 200, row                 # 40 turns x 5, counted once
    assert row["requests"] == 200, row
    assert row["retries"] == 80, row
    assert row["rl_share"] == 0.2857, row           # 80 / 280
    assert row["action"] == "down", row
    assert row["cap"] < 48, row


def test_a_refusal_the_member_survived_lowers_the_cap_where_no_turn_died(swarm):
    """The same fact without the doubling: a model refusing 20 % of its
    requests, no turn record carrying an error at all. Only the ledger rows
    show it. RED ON BASE: ``rl_share`` 0.0 and a raise."""
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    tids = swarm["members"](specs=[(f"h{i}", M_A) for i in range(10)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 16, "clean": 0}}})
    for tid in tids:
        for _ in range(10):
            swarm["request"](member_=tid, model=M_A)
        swarm["turn"](member_=tid, model=M_A, tool_calls=1)      # no error
        for _ in range(2):
            swarm["retry"](tid, 1)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["rl_share"] > 0.125, row
    assert row["action"] == "down", row


# -- 4. a trial and a hold belong to the model that earned them ----------------------

def test_a_trial_and_a_hold_belong_to_one_model(swarm):
    """REVIEW 4 (P2). ``trial`` and ``hold_until`` were single values for the
    whole swarm. Two models raised 8 -> 12 in the same interval; only the last
    one's trial survived, so the other kept its 12 unpaid, and the failure of
    one model's raise held every model's raises for two hours.

    RED ON BASE: A stays at 12 and the hold is global. GREEN: both are back at
    8, and a raise on another model is not blocked by A's hold.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    # Both models sit AT their cap: a raise of a slack cap is now a no-op of
    # its own (review 8), and this case is about whose raise is judged.
    swarm["members"](specs=[(f"a{i}", M_A) for i in range(4)]
                           + [(f"b{i}", M_B) for i in range(4)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 4, "clean": 2, "hist": [60.0, 60.0]},
                               M_B: {"cap": 4, "clean": 2, "hist": [60.0, 60.0]}}})
    for i in range(60):
        swarm["turn"](member_=f"a{i % 4}", model=M_A, tool_calls=1)
        swarm["turn"](member_=f"b{i % 4}", model=M_B, tool_calls=1)
    first = _models(guard.tick()["capacity"])
    assert first[M_A]["action"] == "up" and first[M_B]["action"] == "up", first
    assert capacity.decided(M_A) == 8 and capacity.decided(M_B) == 8

    # Neither raise pays: 3 calls per interval each.
    for _ in range(2):
        swarm["advance"](61)
        for _ in range(3):
            swarm["turn"](member_="a0", model=M_A, tool_calls=1)
            swarm["turn"](member_="b0", model=M_B, tool_calls=1)
        guard.tick()
    assert capacity.decided(M_A) == 4, capacity.decided(M_A)
    assert capacity.decided(M_B) == 4, capacity.decided(M_B)
    # Both earned their own hold, and neither is a swarm-wide one.
    st = capacity._load()
    holds = st.get("hold_by_model") or {}
    assert set(holds) == {M_A, M_B}, holds
    assert "hold_until" not in st, st

    # A THIRD model, clean, is not held by A's failed raise.
    swarm["members"](specs=[("a0", M_A), ("b0", M_B)]
                           + [(f"c{i}", M_C) for i in range(4)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 4, "clean": 0},
                               M_B: {"cap": 4, "clean": 0},
                               M_C: {"cap": 4, "clean": 2,
                                     "hist": [60.0, 60.0]}},
                    "hold_by_model": {M_A: swarm["clock"]["now"] + 7200}})
    swarm["advance"](61)
    for i in range(60):
        swarm["turn"](member_=f"c{i % 4}", model=M_C, tool_calls=1)
    rows = _models(guard.tick()["capacity"])
    assert rows[M_C]["action"] == "up", rows[M_C]
    assert rows[M_C]["cap"] == 8, rows[M_C]


# -- 5. a corrupt state file is not an empty one -------------------------------------

def test_a_corrupt_state_file_does_not_lift_every_cap(swarm):
    """REVIEW 5 (P4). A torn state file was read as ``{}``, so every cap became
    "no limit", and the next decision OVERWROTE the file with a fresh blank.

    RED ON BASE: ``cap_of`` is None after the tear and the file is rewritten.
    GREEN: the caps are rebuilt from the audit file, the torn bytes are kept
    beside it, and no cap is lifted.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    swarm["members"](specs=[("a", M_A)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 4}}})
    assert capacity.cap_of(M_A) == 4
    # One decision's audit row, so the rebuild has something to read.
    capacity._append({"t": swarm["clock"]["now"] - 61, "decision": "decide",
                      "models": [{"model": M_A, "action": "hold", "cap": 4,
                                  "what": "healthy"}]})
    capacity._state_file().write_text('{"at": 1, "models": {"A": {"cap": 4}')
    # The caps are the ones the audit row names, not "no limit".
    assert capacity.cap_of(M_A) == 4, capacity.cap_of(M_A)
    # The torn bytes are kept, and the rebuilt state is on disk.
    aside = capacity._state_file().with_name(
        capacity._state_file().name + ".corrupt")
    assert aside.exists(), sorted(p.name for p in swarm["root"].iterdir())
    guard.tick()                       # a decision, which used to blank the file
    assert capacity.cap_of(M_A) == 4, capacity.cap_of(M_A)
    assert json.loads(capacity._state_file().read_text()), "state was blanked"


def test_an_unrecoverable_state_binds_the_provider_cap_rather_than_nothing(swarm):
    """The other half of REVIEW 5: nothing to rebuild from. The caps are
    UNKNOWN, so the provider cap answers -- never "no limit" -- and a decision
    does not write a blank over the marker that says so.

    RED ON BASE: ``cap_of`` is None. GREEN: the provider's cap.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={}, provider_caps={"p1": 3})
    swarm["members"](specs=[("a", M_A)])
    capacity._state_file().write_text("{not json at all")
    assert capacity.cap_of(M_A, provider="p1") == 3
    guard.tick()
    st = json.loads(capacity._state_file().read_text())
    assert st.get("corrupt") is True, st      # the marker survived the decision
    assert capacity.cap_of(M_A, provider="p1") == 3


# -- 6. a model that emptied keeps its cap, and a slack cap is not raised ------------

def test_a_model_with_no_live_member_keeps_its_cap(swarm):
    """REVIEW 7 (P5). A bad interval for a model whose members had all ended
    lowered its cap to live minus a step, i.e. to 1, so the next start of that
    model was refused by a cap of its own making. A cap bounds STARTS; with
    none running there is nothing to lower it for.

    RED ON BASE: cap 40 -> 1. GREEN: held at 40.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(40)], alive=False)
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 40}}})
    # 12 of 80 turns died on a 429: the shape the base DOES see, so this case
    # fails there for the cap rule and not for the counting rule.
    for i in range(80):
        swarm["turn"](member_=f"h{i % 40}", model=M_A, tool_calls=1,
                      error="(RateLimitError) 429" if i < 12 else "")
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["action"] == "hold", row
    assert row["cap"] == 40, row


def test_a_cap_that_is_not_binding_is_not_raised(swarm):
    """REVIEW 8 (P10). 2 live under a cap of 40, two clean intervals: the cap
    was raised to 48. A raise of a cap nothing is pressing against changes no
    load, so it cannot have been measured to pay -- it only drifts every cap to
    ``max`` on noise.

    RED ON BASE: action ``up``, cap 48. GREEN: hold, cap 40.
    """
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={})
    swarm["members"](specs=[("a", M_A), ("b", M_A)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 40, "clean": 1,
                                     "hist": [60.0, 60.0]}}})
    for _ in range(60):
        swarm["turn"](member_="a", model=M_A, tool_calls=1)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["action"] == "hold", row
    assert row["cap"] == 40, row
    # ...and a BINDING cap (live at the cap) is still raised, so the rule is
    # "not raised when slack", not "never raised".
    swarm["advance"](61)
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(12)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 12, "clean": 1,
                                     "hist": [60.0, 60.0]}}})
    for i in range(60):
        swarm["turn"](member_=f"h{i % 12}", model=M_A, tool_calls=1)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["action"] == "up", row
    assert row["cap"] == 16, row


# -- 7. capacity switched off means the settings as before ---------------------------

def test_a_stale_decided_cap_stops_binding_when_capacity_is_switched_off(swarm):
    """REVIEW 6 (P9). ``decided()`` answered with the stored cap even with
    ``agent.swarm.capacity`` unset, so a cap of 1 the decision had left behind
    kept refusing starts after the person switched the decision off -- while
    the docs say off is the settings as before.

    RED ON BASE: cap_of 1, ``policy_cap`` False. GREEN: no cap, and a start.
    """
    swarm["settings"](capacity={"interval_s": 60}, model_caps={})
    capacity._save({"at": 1, "models": {M_A: {"cap": 1}}})
    swarm["settings"](capacity=None, model_caps={})
    swarm["members"](specs=[("a", M_A)])
    assert capacity.cap_of(M_A) is None, capacity.cap_of(M_A)
    assert wave.policy_cap("p1", model=M_A)[0] is True
    out = wave.start("r9", [_task("q1", "sleep:120", model=M_A)],
                     str(swarm["repo"]), parallel=5, wait=False)
    try:
        assert out["started"] == ["q1"], out
    finally:
        wave.stop("r9")
        wave.stop("r1")


# -- 8. a cap belongs to a (provider, model) pair ------------------------------------

def test_two_providers_serving_one_model_keep_two_caps(swarm):
    """REVIEW 10. Caps were keyed by the model string alone, so two keys
    serving the same model id shared one cap -- which reads as the stricter
    key throttling the other. A cap belongs to a (provider, model) pair.

    RED ON BASE: the second provider's four live members are counted against
    the first provider's cap. GREEN: each pair has its own.
    """
    # The decision is ON: this case is about where a DECIDED cap is filed, so
    # switching it off would test the other rule (off binds nothing).
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={}, provider_caps={})
    swarm["members"](run="r1", specs=[(f"a{i}", M_A) for i in range(4)],
                     provider="p1")
    st = wave.load_state("r2")
    st["driven"] = True
    st["repo"] = str(swarm["repo"])
    wave.run_dir("r2").mkdir(parents=True, exist_ok=True)
    for i in range(2):
        st.setdefault("agents", {})[f"b{i}"] = {
            "pid": 910000 + i, "branch": f"wave/r2/b{i}",
            "worktree": str(wave.run_dir("r2") / f"b{i}"),
            "log": str(wave.run_dir("r2") / f"b{i}.log"),
            "started": swarm["clock"]["now"], "key": "",
            "task": {"id": f"b{i}", "brief": "work", "base": "main",
                     "provider": "p2", "model": M_A}}
    wave._save_state("r2", st)
    pids = {900000 + i: True for i in range(4)}
    pids.update({910000 + i: True for i in range(2)})
    import unittest.mock as _m
    with _m.patch.object(wave, "alive", lambda pid: bool(pids.get(int(pid)))):
        capacity._save({"at": swarm["clock"]["now"] - 61,
                        "models": {capacity._key("p1", M_A): {"cap": 6}}})
        # p1 is at 4 of 6; p2 must not be counted against that cap at all.
        assert capacity.cap_of(M_A, provider="p1") == 6
        assert capacity.cap_of(M_A, provider="p2") is None
        assert wave.policy_cap("p2", model=M_A)[0] is True
        # ...and three more live on p1 does bind it.
        assert wave.policy_cap("p1", model=M_A)[0] is True
        st = wave.load_state("r1")
        for i in range(4, 6):
            st["agents"][f"a{i}"] = {
                "pid": 900000 + i, "branch": f"wave/r1/a{i}",
                "worktree": str(wave.run_dir("r1") / f"a{i}"),
                "log": str(wave.run_dir("r1") / f"a{i}.log"),
                "started": swarm["clock"]["now"], "key": "",
                "task": {"id": f"a{i}", "brief": "work", "base": "main",
                         "provider": "p1", "model": M_A}}
            pids[900000 + i] = True
        wave._save_state("r1", st)
        assert wave.policy_cap("p1", model=M_A)[0] is False
        assert wave.policy_cap("p2", model=M_A)[0] is True
    wave.stop("r2")
    wave.stop("r1")
