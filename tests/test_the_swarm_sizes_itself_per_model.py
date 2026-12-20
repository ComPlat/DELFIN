"""The swarm sizes itself per MODEL, and the three measured situations replay.

The size was one number for every model. On 2026-12-04 the endpoint limited per
key AND per model: one model's deployment refused 20-24 % of its calls and 27
members gave up after seven retries while two other models on the same key sat
at 0 %, a stall-only rule saw none of it, and the first rate-limit rule
lowered every round while its cap already bound -- 100 down to 4 under 40
running members.

Each case below replays one of those situations from fixture member records
and asks the PRODUCT what it does, through its own entry points: ``guard.tick``
(the systemd unit, the scheduler entry and ``wave tick`` all reach it),
``wave.start`` (the harness that starts a member), and the real CLI parser for
``delfin-agent swarm wave capacity``. A test that called ``capacity.decide``
would measure that the function exists.

Base/branch: this file is ADDED by the change, so it is red on origin/main
because it is not there; inside it, the control case
(``test_with_capacity_off_the_caps_are_the_ones_a_person_set``) is the one that
passes on both and pins that the shipped default is unchanged.

Nothing here reaches this machine or the network: the waves root is a tmp dir,
the members' records are written into the metrics directory the tests
redirect, the give-up lines are written into fixture member logs, and the host
is faked at the seams the guard reads.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

import _swarm_stand_ins as stand_ins

from delfin.agent.swarm import guard, wave

try:                          # the branch writes this module; origin/main does not
    from delfin.agent.swarm import capacity
except ImportError:           # ...and a red import would hide WHY each case failed
    capacity = None


def _capacity():
    """The module under test, or a failure that names what is missing."""
    assert capacity is not None, (
        "delfin/agent/swarm/capacity.py does not exist on this tree: no cap is "
        "decided per model and no start is moved to a sibling")
    return capacity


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
    """``os`` as the guard sees it: the test's load and core count."""

    def __init__(self, real, reading):
        self._real = real
        self._reading = reading

    def getloadavg(self):
        return (self._reading["load1"],) * 3

    def cpu_count(self):
        return self._reading["cores"]

    def __getattr__(self, name):
        return getattr(self._real, name)


#: The three models of the 2026-12-04 roster, as settings would name them.
#: The ids are placeholders on purpose: no provider or deployment name belongs
#: in a test that ships.
M_HZDR = "model-a-1"
M_GLM = "alias-b-1"
M_MISTRAL = "alias-c-1"


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members and a clock the test
    decides, plus one helper per thing a member leaves on disk."""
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
    monkeypatch.setattr(guard, "os", _ReadingOs(guard.os, host))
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
    if capacity is not None:
        monkeypatch.setattr(capacity, "_now", lambda: clock["now"], raising=False)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, c: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member_py), "-p", task["brief"],
                         "--cwd", str(wave.run_dir(run) / task["id"])])
    from delfin.agent import turn_metrics as tm
    monkeypatch.setattr(tm, "_DIR", metrics)

    def turn(*, member_="a", provider="p1", model=M_HZDR, run="r1", ts=None, **fields):
        """One member turn record, in the shape ``turn_metrics.record`` writes."""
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
        with (metrics / f"{run}.jsonl").open("a") as fh:
            fh.write(json.dumps(row) + "\n")
        return row

    def members(run="r1", specs=None, *, alive=True, provider="p1"):
        """Members in the run's state. ``specs`` is a list of ``(tid, model)``;
        ``alive`` decides whether the tick sees them as running -- faked,
        because a fabricated pid belongs to somebody else on this machine."""
        specs = list(specs or [("a", M_HZDR)])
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
        monkeypatch.setattr(wave, "alive", lambda pid: bool(pids.get(int(pid), False)))
        return [tid for tid, _ in specs]

    def log(tid, lines, run="r1"):
        """A member's own stream-json log, as the harness writes it."""
        p = wave.run_dir(run) / f"{tid}.log"
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("a") as fh:
            for line in lines:
                fh.write(line + "\n")
        return p

    def give_up(tid, attempt=7, ceiling=7, run="r1"):
        """The retry ladder's last rung, in the shape the client prints it."""
        return log(tid, [json.dumps({
            "type": "notice",
            "text": (f"\n⏳ Transient API error (RateLimitError); retrying "
                     f"{attempt}/{ceiling} in 96s…\n")})], run=run)

    def ended(tid, run="r1", reason="done", t=None):
        """The event ``wave.observe`` writes when a member ends."""
        ev = {"t": clock["now"] if t is None else t, "run": run,
              "kind": "ended", "id": tid, "stop_reason": reason}
        p = wave.run_dir(run) / "events.jsonl"
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("a") as fh:
            fh.write(json.dumps(ev) + "\n")
        return ev

    def advance(seconds: float) -> None:
        clock["now"] += float(seconds)

    def seed(target, clean=0):
        _capacity()._save({"at": clock["now"] - 301, "models": target,
                           "clean": clean})

    yield {"root": root, "repo": repo, "host": host, "clock": clock,
           "turn": turn, "members": members, "advance": advance,
           "settings": settings, "seed": seed, "own": own, "metrics": metrics,
           "log": log, "give_up": give_up, "ended": ended}
    # The stand-in members this test started are real processes in their
    # own sessions: nothing else ends them when the test returns.
    stand_ins.end_stand_ins(launched, member_py)


def _task(tid, brief="work", **kw):
    return {"id": tid, "brief": brief, "base": "main", **kw}


def _audit() -> list[dict]:
    assert capacity is not None
    try:
        text = capacity.audit_path().read_text()
    except OSError:
        return []
    return [json.loads(x) for x in text.splitlines() if x.strip()]


def _models(out: dict) -> dict:
    """``{model: row}`` from one tick's capacity answer."""
    return {r["model"]: r for r in out.get("models") or []}


# -- the control: off is the caps a person set -----------------------------------------

def test_with_the_new_settings_unset_a_start_is_unchanged(swarm):
    """GREEN ON BASE AND BRANCH. With ``model_caps``, ``model_siblings`` and
    ``capacity`` unset -- the shipped state -- a task starts as it always did
    and ``policy_cap`` answers for the provider alone. This is the control: it
    says the change did not alter what an unchanged setting means, and it
    names no module the base does not have, so it runs on both sides."""
    swarm["settings"](capacity=None, model_caps={}, model_siblings={},
                      provider_caps={}, max_live=0)
    out = wave.start("c1", [_task("a", "sleep:1")], str(swarm["repo"]),
                     parallel=5, wait=False)
    assert out["started"] == ["a"], out
    ok, why = wave.policy_cap("p1")
    assert ok is True and why == "", (ok, why)
    wave.stop("c1")


def test_with_capacity_off_no_cap_is_decided_from_evidence(swarm):
    """RED ON BASE (no ``capacity`` module). With ``agent.swarm.capacity``
    unset, the tick decides nothing per model, writes no audit row, and the
    person's ``model_caps`` entry alone binds."""
    swarm["settings"](capacity=None, model_caps={"m-a": 1})
    swarm["members"](specs=[("a", "m-a")])
    out = guard.tick()
    assert out["capacity"].get("decision") == "off", out["capacity"]
    assert _audit() == []                       # nothing was decided
    assert _capacity().cap_of("m-a") == 1       # the person's cap still binds
    assert _capacity().cap_of("m-b") is None


# -- 1. hzdr saturated while its siblings idle -----------------------------------------

def test_a_saturated_model_loses_cap_and_its_start_goes_to_the_sibling(swarm):
    """REPLAY 1. One model's deployment refuses more than one call in eight
    while two sibling deployments of the same model answer cleanly. The
    saturated model's cap falls; the siblings' do not; and the task queued for
    the saturated model starts on a sibling IN THE SAME TICK, named in the
    run's events. On origin/main nothing knows about a sibling, so the task
    stays queued and no cap moves."""
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={M_HZDR: 16, M_GLM: 16, M_MISTRAL: 16},
                      model_siblings={M_HZDR: [M_GLM, M_MISTRAL]})
    # 12 live on the saturated model, at its cap; the siblings idle.
    swarm["members"](specs=[(f"h{i}", M_HZDR) for i in range(12)])
    _capacity()._save({"at": swarm["clock"]["now"] - 61,
                       "models": {M_HZDR: {"cap": 16, "clean": 0},
                                  M_GLM: {"cap": 16, "clean": 0},
                                  M_MISTRAL: {"cap": 16, "clean": 0}},
                       "clean": 0})
    # The evidence: 80 calls, 12 of them refused (15 %), and two give-ups.
    for i in range(80):
        swarm["turn"](member_=f"h{i % 12}", model=M_HZDR, tool_calls=1,
                      error="(RateLimitError) 429 too many requests" if i < 12 else "")
    swarm["give_up"]("h0")
    swarm["give_up"]("h1")
    out = guard.tick()
    rows = _models(out["capacity"])
    assert rows[M_HZDR]["action"] == "down", out["capacity"]
    assert rows[M_HZDR]["cap"] == 8, rows[M_HZDR]      # live 12 - step 4
    assert rows[M_GLM]["cap"] == 16 and rows[M_MISTRAL]["cap"] == 16, rows
    assert "refused" in rows[M_HZDR]["what"], rows[M_HZDR]

    # And a start queued for the saturated model goes to a sibling. The
    # saturated members are another run's, as they are in the field: a run's
    # own ``parallel`` is a different limit from the model's cap.
    _capacity()._save({"at": swarm["clock"]["now"] - 61,
                       "models": {M_HZDR: {"cap": 1, "clean": 0},
                                  M_GLM: {"cap": 4, "clean": 0},
                                  M_MISTRAL: {"cap": 4, "clean": 0}}})
    started = wave.start("r2", [_task("q1", "sleep:120", model=M_HZDR)],
                         str(swarm["repo"]), parallel=5, wait=False)
    assert started["started"] == ["q1"], started
    moved = wave.load_state("r2")["agents"]["q1"]["task"]
    assert moved["model"] != M_HZDR, moved
    assert moved["model"] in (M_GLM, M_MISTRAL), moved
    # Read through the product's own reader, which is what `wave watch`, the
    # MCP verb and a person's terminal all see -- not the raw file.
    seen = wave.events("r2")["events"]
    assert any(e.get("kind") == "rerouted" and e.get("id") == "q1"
               and e.get("asked") == M_HZDR for e in seen), seen[-4:]
    wave.stop("r2")
    wave.stop("r1")


# -- 2. a cap at or below the live count is not lowered again --------------------------

def test_a_cap_below_the_live_count_is_not_lowered_again(swarm):
    """REPLAY 2. The first rate-limit rule lowered every round while its cap
    already bound and took the allowance from 100 to 4 under 40 running
    members. Here 40 are live, the cap is 36, and the second bad interval
    leaves it at 36 -- said plainly in the row. On origin/main the swarm-wide
    target steps down again on the second interval."""
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps={M_HZDR: 100})
    swarm["members"](specs=[(f"h{i}", M_HZDR) for i in range(40)])
    _capacity()._save({"at": swarm["clock"]["now"] - 61,
                       "models": {M_HZDR: {"cap": 36, "clean": 0}}, "clean": 0})
    for i in range(60):
        swarm["turn"](member_=f"h{i % 40}", model=M_HZDR, tool_calls=1,
                      error="(RateLimitError) 429" if i < 15 else "")
    first = _models(guard.tick()["capacity"])[M_HZDR]
    assert first["cap"] == 36, first                # already binds: untouched
    assert "already binds" in first["what"], first
    swarm["advance"](61)
    for i in range(60):
        swarm["turn"](member_=f"h{i % 40}", model=M_HZDR, tool_calls=1,
                      error="(RateLimitError) 429" if i < 15 else "")
    second = _models(guard.tick()["capacity"])[M_HZDR]
    assert second["cap"] == 36, second               # ...and still
    assert second["action"] == "hold", second
    assert len(_audit()) == 2


# -- 3. a raise is kept only when it pays ---------------------------------------------

def test_a_raise_that_does_not_pay_is_put_back(swarm):
    """REPLAY 3a. Two clean intervals raise the cap; the two intervals after the
    raise do less work than the two before it, so the cap goes back and the row
    says what the raise produced. The score is ``calls + 20 * finals``."""
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100}, model_caps={})
    # Eight live under a cap of 8: the cap BINDS, which is the only cap a raise
    # may touch (a raise of a slack cap changes no load, 2026-12-05 review).
    swarm["members"](specs=[(f"a{i}", M_GLM) for i in range(8)], provider="p1")
    # A history worth a raise: two intervals of 60 calls each.
    _capacity()._save({"at": swarm["clock"]["now"] - 61,
                       "models": {M_GLM: {"cap": 8, "clean": 2,
                                          "hist": [60.0, 60.0]}}, "clean": 2})
    for i in range(60):
        swarm["turn"](member_=f"a{i % 8}", model=M_GLM, tool_calls=1)
    up = _models(guard.tick()["capacity"])[M_GLM]
    assert up["action"] == "up", up
    assert up["cap"] == 12, up                       # 8 + step 4
    # The raise did not pay: two intervals of 3 calls.
    for _ in range(2):
        swarm["advance"](61)
        for _ in range(3):
            swarm["turn"](member_="a0", model=M_GLM, tool_calls=1)
        guard.tick()
    last = _audit()[-1]
    assert "gained x" in str(last.get("trial") or ""), last
    assert "back to 8" in str(last.get("trial") or ""), last
    assert _capacity().decided(M_GLM) == 8


def test_a_raise_that_pays_is_kept(swarm):
    """REPLAY 3b. The same shape, but the raise produces 1.1x the work: it
    stays. Two cases and not one, because a rule that only ever puts a raise
    back is not the measured rule -- the script keeps a raise that pays."""
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100}, model_caps={})
    # Eight live under a cap of 8: binding, so a raise is allowed to try.
    swarm["members"](specs=[(f"a{i}", M_GLM) for i in range(8)])
    _capacity()._save({"at": swarm["clock"]["now"] - 61,
                       "models": {M_GLM: {"cap": 8, "clean": 2,
                                          "hist": [60.0, 60.0]}}, "clean": 2})
    for i in range(60):
        swarm["turn"](member_=f"a{i % 8}", model=M_GLM, tool_calls=1)
    assert _models(guard.tick()["capacity"])[M_GLM]["cap"] == 12
    for _ in range(2):
        swarm["advance"](61)
        for i in range(75):
            swarm["turn"](member_=f"a{i % 8}", model=M_GLM, tool_calls=1)
        swarm["ended"]("a0")
        guard.tick()
    last = _audit()[-1]
    assert "paid" in str(last.get("trial") or ""), last
    assert _capacity().decided(M_GLM) == 12


# -- 4. a model at its cap queues its start, and the cap is the harness's --------------

def test_a_model_at_its_cap_queues_its_start_and_leaves_siblings_alone(swarm):
    """The cap is enforced WHERE MEMBERS ARE STARTED, as ``provider_caps`` is.
    One live member of the model, its cap 1, no sibling named: the task stays
    queued and the answer says why. On origin/main ``model_caps`` is not a
    known setting, so the task starts on the model at once."""
    swarm["settings"](capacity=None, model_caps={M_HZDR: 1}, model_siblings={})
    swarm["members"](specs=[("h0", M_HZDR)])
    out = wave.start("r1", [_task("q1", "sleep:120", model=M_HZDR)],
                     str(swarm["repo"]), parallel=5, wait=False)
    assert out["started"] == [] and out["waiting"] == ["q1"], out
    assert wave.policy_cap("p1", model=M_HZDR)[0] is False
    ok, why = wave.policy_cap("p1", model=M_HZDR)
    assert "at its cap" in why and M_HZDR in why, why
    # Another model on the same provider is untouched.
    assert wave.policy_cap("p1", model=M_GLM)[0] is True


# -- 5. the verb a person reads --------------------------------------------------------

def test_wave_capacity_reports_every_model_and_not_only_the_ones_it_displays(
        swarm, capsys):
    """``delfin-agent swarm wave capacity`` -- through the real CLI parser --
    prints one row per model with live, cap, refused share, give-ups and the
    last decision, and a count over EVERY model, not the ones it displays.
    Here 12 models carry capacity state and the display cap is 8."""
    auto = _capacity()
    from delfin.agent import cli, cli_swarm
    assert auto.SHOWN == 8
    caps = {f"m{i}": 4 for i in range(12)}
    swarm["settings"](capacity={"interval_s": 60, "min": 1, "max": 100},
                      model_caps=caps)
    for i in range(12):
        swarm["members"](specs=[(f"a{i}", f"m{i}")], run=f"r{i}")
    args = cli.build_parser().parse_args(["swarm", "wave", "capacity"])
    assert args.func is cli_swarm.run_args
    assert args.func(args) == 0
    shown = json.loads(capsys.readouterr().out)
    assert shown["models_total"] == 12, shown          # the population
    assert len(shown["shown"]) == auto.SHOWN, shown     # ...and the display
    assert shown["hidden"] == 4, shown
    row = shown["shown"][0]
    for key in ("model", "live", "cap", "last"):
        assert key in row, row


def test_the_capacity_verb_is_not_a_helper_a_test_calls_directly(swarm, capsys):
    """The same verb reached through ``delfin-agent``'s own entry point
    (``cli.main``), not through the parser alone: the console script's
    function is what a person runs, and a verb reachable only from a test is
    not reachable."""
    from delfin.agent import cli
    assert cli.main(["swarm", "wave", "capacity"]) == 0
    out = capsys.readouterr().out
    assert "models_total" in out, out[:400]
    assert "models" in out, out[:400]
