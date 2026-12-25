"""The swarm sizes itself by what its members measured, within the host's limits.

The size was a person's number: ``agent.swarm.max_live``, adjusted by hand. The
one signal a person had was a probe, and a probe is not the members'
experience: one-word probes to the endpoint answered in 0.5-1.1 s while the
members' real requests hung past 600 s ("No byte from the endpoint in 600 s").

So the tick decides, from the members' own turn and request records, and
``wave.start`` reads the allowance it decided. Every case here drives
``guard.tick`` -- what the systemd unit, the scheduler entry and ``wave tick``
all reach -- or the real CLI parser, never the helper underneath: a test that
calls ``autoscale.step`` measures that the function exists.

Base/branch: every case that asserts a size exists is red on origin/main,
where the tick returned no ``autoscale`` key at all and ``wave.start`` capped
at ``max_live`` alone. The case that is green on both is the control,
``test_with_autoscale_off_the_size_is_the_one_a_person_set``: it pins that the
shipped default is unchanged, which is the whole safety of the change.

Nothing here reaches this machine: the waves root is a tmp dir, the slice is
named after the test process, the members' records are written into the
metrics directory the conftest redirects, and the host is faked at the seam the
guard reads AND at the files/syscalls the base reads.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

import _swarm_stand_ins as stand_ins

from delfin.agent.swarm import guard, wave

try:                          # the branch writes this module; origin/main does not
    from delfin.agent.swarm import autoscale
except ImportError:           # ...and a red import would hide WHY each case failed
    autoscale = None


def _autoscale():
    """The module under test, or a failure that names what is missing.

    On origin/main ``swarm/autoscale.py`` does not exist, so every case that
    asserts a decided size is red there for that reason -- said plainly, and
    not as an ImportError in the module header, which would fail the control
    case too and leave the file with no green-on-both row.
    """
    assert autoscale is not None, (
        "delfin/agent/swarm/autoscale.py does not exist on this tree: the tick "
        "cannot decide a size and wave.start has no allowance to read")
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


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A waves root, a git repository, stand-in members, a host and a clock the
    test decides, and the members' own turn records.

    ``turn`` writes one member record the tick will read, ``members`` puts
    members in a run's state and says which of them are alive, ``advance``
    moves the interval clock, ``settings`` changes what the product reads.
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

    # What `agent.swarm` says. A case that wants autoscale edits this dict, as
    # a person edits their settings -- the product reads it through the same
    # `wave.settings` every caller uses.
    own: dict = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
                     max_load_per_core=1e9, min_available_frac=0.0,
                     slice=f"delfin-test-{os.getpid()}.slice")

    def settings(**kw):
        own.update(kw)                 # the one dict both readers see
        monkeypatch.setattr(wave, "settings", lambda: dict(own))
        return own

    settings()
    # The guard's envelope is read through `user_settings`, not through
    # `wave.settings`: patching only one of the two would leave the case
    # judging this machine's real envelope while its docstring named a number
    # the test chose (rule 6).
    import delfin.user_settings as _us
    monkeypatch.setattr(_us, "load_settings",
                        lambda: {"agent": {"swarm": dict(own)}})
    monkeypatch.setattr(guard, "os", _ReadingOs(guard.os, host))
    # /proc/meminfo is faked at the file, not only at the reader: the base
    # reads the file directly, and a test that faked only the reader would
    # leave the base judging this host's real memory (rule 6).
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

    def turn(*, member_="a", provider="p1", run="r1", ts=None, **fields) -> dict:
        """One member turn record, in the shape ``turn_metrics.record`` writes,
        attribution columns included -- that is how the tick knows it is a
        swarm member's record and not an ordinary session's."""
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
        with (metrics / f"{run}.jsonl").open("a") as fh:
            fh.write(json.dumps(row) + "\n")
        return row

    def members(run="r1", tids=("a",), *, alive=True, key="", provider="p1") -> list[str]:
        """Members in the run's state. ``alive`` decides whether the tick sees
        them as running -- faked, because a fabricated pid belongs to somebody
        else on this machine."""
        st = wave.load_state(run)
        st["driven"] = True
        st["repo"] = str(repo)
        wave.run_dir(run).mkdir(parents=True, exist_ok=True)
        pids = {}
        for i, tid in enumerate(tids):
            pid = fabricated + i
            pids[pid] = bool(alive)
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

    def seed(target: int, clean: int = 0) -> None:
        """The state an earlier decision left behind, one interval ago."""
        _autoscale()._save({"at": clock["now"] - 61, "target": target,
                            "clean": clean})

    yield {"root": root, "repo": repo, "host": host, "clock": clock,
           "turn": turn, "members": members, "advance": advance,
           "settings": settings, "seed": seed, "own": own, "metrics": metrics}
    # The stand-in members this test started are real processes in their
    # own sessions: nothing else ends them when the test returns.
    stand_ins.end_stand_ins(launched, member_py)


def _task(tid, brief="work", **kw):
    return {"id": tid, "brief": brief, "base": "main", **kw}


def _audit() -> list[dict]:
    """The audit file's rows. No module on this tree means no decisions, which
    is exactly what the control case asserts."""
    if autoscale is None:
        return []
    try:
        text = autoscale.audit_path().read_text()
    except OSError:
        return []
    return [json.loads(x) for x in text.splitlines() if x.strip()]


# -- the control: off is the size a person set -----------------------------------------

def test_with_autoscale_off_the_size_is_the_one_a_person_set(swarm):
    """The shipped default: with ``agent.swarm.autoscale`` unset, ``max_live``
    alone decides, exactly as before. GREEN ON BASE AND BRANCH -- the control
    that says the change did not alter what an unchanged setting means."""
    swarm["settings"](max_live=1, autoscale=None)
    assert wave.settings().get("autoscale") is None
    wave.start("off1", [_task("a", "sleep:20")], str(swarm["repo"]), wait=False)
    out = wave.start("off2", [_task("b", "sleep:1")], str(swarm["repo"]),
                     parallel=5, wait=False)
    assert out["started"] == [] and out["waiting"] == ["b"]
    assert _audit() == []                      # nothing was decided
    wave.stop("off1")


# -- up --------------------------------------------------------------------------------

def test_two_clean_intervals_raise_the_size_and_the_waiting_member_starts(swarm):
    """Two clean intervals in a row raise the allowance (+4 below 24), and the
    member that was queued starts on that same tick -- the decision is a size,
    not a number in a file."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    out = wave.start("up1", [_task("a", "sleep:60"), _task("b", "sleep:60")],
                     str(swarm["repo"]), parallel=1, wait=False)
    assert out["started"] == ["a"]           # one place: the run's parallel
    # The run's own limit is what the tick starts into; the swarm-wide
    # allowance the decision sets is the other half of the question.
    st = wave.load_state("up1")
    st.update(driven=True, parallel=5)
    wave._save_state("up1", st)
    for _ in range(20):                      # a full sample: min_records
        swarm["turn"](member_="a", run="up1")
    first = guard.tick()["autoscale"]
    assert first["decision"] == "hold" and first["target"] == 1, first
    assert "two in a row" in first["why"], first
    assert "b" not in wave.load_state("up1")["agents"]
    swarm["advance"](61)
    for _ in range(20):                      # a full sample: min_records
        swarm["turn"](member_="a", run="up1")
    second = guard.tick()
    assert second["autoscale"]["decision"] == "up", second["autoscale"]
    assert second["autoscale"]["target"] == 5, second["autoscale"]
    assert "b" in wave.load_state("up1")["agents"], second["runs"]
    assert len(_audit()) == 2
    wave.stop("up1")


def test_a_large_swarm_takes_the_big_step(swarm):
    """At 24 live the step is +8, not +4: a big swarm needs fewer rounds to
    reach a big host's capacity."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(24)))
    swarm["seed"](24, clean=2)
    for i in range(24):
        swarm["turn"](member_=f"m{i}")          # each member's OWN record
    out = guard.tick()["autoscale"]
    assert out["decision"] == "up", out
    assert out["target"] == 32 and out["target_before"] == 24, out


# -- down ------------------------------------------------------------------------------

def test_a_stall_takes_one_step_down_at_once(swarm):
    """One bad interval lowers the size immediately: the members' own records
    already said the endpoint was not answering, so no second interval is
    waited out."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(9)))
    swarm["seed"](9, clean=2)
    # The shape the recorder writes for a turn whose first token never came:
    # an instrumented ``ttft_ms`` of None and no exception. (An exception is a
    # crash and is NOT counted -- the next case pins that.)
    swarm["turn"](member_="m0", total_ms=600_000, ttft_ms=None,
                  first_event_ms=None)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down", out
    assert out["target"] == 5 and out["target_before"] == 9, out
    assert out["stalls"] == 1 and "1 stall(s)" in out["why"], out
    assert out["by_provider"]["p1"]["stall"] == 1, out
    assert auto.live_cap() == 5


def test_a_slow_answer_and_a_rate_limit_also_take_a_step_down(swarm):
    """The other two signals the record carries: an answer whose FIRST TOKEN
    took past ``slow_s`` and an endpoint that said 429. Both are counted per
    provider and per key. (The fixture used to mark this row ``ttft_ms=1_000``
    with a 3-minute total -- a healthy endpoint and a busy member, which the
    fixed judgement must NOT call slow: the total is the member's work.)"""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100},
                      key_pool={"p1": ["K1"]})
    swarm["members"](tids=tuple(f"m{i}" for i in range(12)), key="K1")
    swarm["seed"](12, clean=3)
    swarm["turn"](member_="m0", total_ms=180_000, ttft_ms=180_000)
    swarm["turn"](member_="m0", total_ms=2_000, error="429 Too Many Requests")
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down", out
    assert out["slow"] == 1 and out["rate_limits"] == 1, out
    assert out["by_key"]["K1"]["slow"] == 1 and out["by_key"]["K1"]["rate_limit"] == 1, out
    # One key at per_key 8 bounds the size at 8: the stored 12 clamps to the
    # ceiling FIRST (item 3), and the bad interval takes the step from there
    # -- 8 - 4 = 4. Before the clamp the step ran off the un-clamped 12 and
    # landed on 8, which happened to equal the ceiling.
    assert out["target"] == 4, out


def test_a_crash_is_not_a_stall(swarm):
    """A turn that raised says nothing about how much endpoint there is;
    counting it as a stall would shrink the swarm for a bug in the member's own
    code."""

    auto = _autoscale()
    swarm["settings"](autoscale={"min_records": 0, "interval_s": 60, "min": 1, "max": 100})
    swarm["members"](tids=tuple(f"m{i}" for i in range(8)))
    swarm["seed"](8, clean=2)
    swarm["turn"](member_="m0", total_ms=900, ttft_ms=None,
                  error="TypeError: not iterable")
    out = guard.tick()["autoscale"]
    assert out["decision"] == "up", out
    assert out["stalls"] == 0 and out["rate_limits"] == 0, out


# -- the limits that bound it ----------------------------------------------------------

def test_a_host_outside_the_envelope_is_never_raised_into(swarm):
    """The guard's envelope is the ceiling's ceiling: clean evidence is not a
    reason to grow onto a host the guard would stop."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100},
                      guard_max_load_per_core=0.885)
    swarm["host"].update(load1=100.0)          # 100 on 8 cores; the stop is 7.08
    swarm["members"]()
    swarm["seed"](3, clean=5)
    swarm["turn"](total_ms=900, ttft_ms=400)
    out = guard.tick()["autoscale"]
    assert out["decision"] == "hold", out
    assert out["target"] == 3 and "envelope" in out["why"], out
    assert out["load1"] == 100.0 and out["cores"] == 8, out


def test_the_provider_cap_bounds_the_size_even_when_the_evidence_is_clean(swarm):
    """A provider capped at 3 permits 3, whatever the intervals say: the
    ceiling is the smallest of ``max``, the caps and the key count."""

    auto = _autoscale()
    swarm["settings"](autoscale={"min_records": 0, "interval_s": 60, "min": 1, "max": 100, "per_key": 8},
                      provider_caps={"p1": 3}, key_pool={"p1": ["K1", "K2"]})
    swarm["members"](tids=("a", "b", "c"), key="K1")
    swarm["seed"](3, clean=8)
    out = {}
    for _ in range(3):
        swarm["turn"]()
        out = guard.tick()["autoscale"]
        assert out["ceiling"] == 3, out
        assert out["target"] == 3, out
        swarm["advance"](61)
    assert out["decision"] == "hold" and "ceiling" in out["why"], out


def test_the_per_key_cap_bounds_one_provider_by_its_keys(swarm):
    """The number of live members per credential is bounded: one key permits
    ``per_key``, two permit twice that."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "per_key": 8},
                      key_pool={"p1": ["K1"]})
    swarm["members"](key="K1")
    assert auto.ceiling() == 8
    # ...and the tick's own decision is bounded by it, not only the helper.
    swarm["seed"](8, clean=5)
    out = guard.tick()["autoscale"]
    assert out["ceiling"] == 8 and out["target"] == 8, out
    swarm["settings"](key_pool={"p1": ["K1", "K2"]})
    assert auto.ceiling() == 16


def test_the_allowance_is_not_raised_before_the_swarm_uses_the_one_it_has(swarm):
    """A ceiling is a limit, not a target: one member of an allowance of 8
    stays one until the queue behind it occupies the places."""

    auto = _autoscale()
    swarm["settings"](autoscale={"min_records": 0, "interval_s": 60, "min": 1, "max": 100})
    swarm["members"]("r1", ("a",))
    swarm["seed"](8, clean=7)
    swarm["turn"]()
    out = guard.tick()["autoscale"]
    assert out["decision"] == "hold", out
    assert out["live"] == 1 and "not in use" in out["why"], out


def test_an_emergency_stop_leaves_the_size_untouched(swarm):
    """The guard's hold is authoritative: while a person's stop stands, no
    decision is taken, no audit row is written, and the size a previous
    interval decided stands unchanged (it is not reset to a default either)."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60})
    swarm["members"]()
    auto._save({"at": swarm["clock"]["now"] - 61, "target": 6, "clean": 1})
    assert auto.target() == 6
    guard.emergency_stop("a person's decision")
    swarm["advance"](600)
    swarm["turn"]()
    out = guard.tick()
    assert out.get("held") and "autoscale" not in out, out
    assert _audit() == []                 # no interval was judged
    assert auto.target() == 6             # ...and the size did not move


def test_the_minimum_is_never_gone_below(swarm):
    """A bad interval lowers the size by one step and stops at ``min``: the
    swarm a person asked for does not disappear."""

    auto = _autoscale()
    swarm["settings"](autoscale={"interval_s": 60, "min": 3, "max": 100})
    swarm["members"](tids=("a", "b", "c"))
    swarm["seed"](3, clean=4)
    swarm["turn"](total_ms=600_000, ttft_ms=None, error="429")
    out = guard.tick()["autoscale"]
    assert out["decision"] == "down" and out["target"] == 3, out
    assert out["min"] == 3, out


# -- what a person can see --------------------------------------------------------------

def test_wave_status_names_the_reason_and_counts_every_decision(swarm, monkeypatch,
                                                                capsys):
    """``wave status`` -- through the real parser -- carries the last decision
    with the numbers behind it, and its ``decisions`` count is over EVERY row,
    not the few it displays: 25 rows, a display cap of 5."""

    auto = _autoscale()
    from delfin.agent import cli, cli_swarm
    swarm["settings"](autoscale={"interval_s": 60, "min": 1, "max": 100})
    wave.start("r1", [_task("a", "sleep:120")], str(swarm["repo"]), wait=False)
    for _ in range(25):
        # The interval's order as it really is: the decision at T0, the
        # members' work after it, the next decision at T0 + interval.
        swarm["advance"](61)
        swarm["turn"]()
        guard.tick()
    args = cli.build_parser().parse_args(["swarm", "wave", "status", "r1"])
    assert args.func is cli_swarm.run_args
    assert args.func(args) == 0
    shown = json.loads(capsys.readouterr().out)
    view = shown["autoscale"]
    assert view["enabled"] is True, view
    assert view["decisions"] == 25, view
    assert len(view["recent"]) == auto.SHOWN, view
    assert view["last"]["why"], view
    assert view["last"]["ceiling"] >= view["last"]["target"], view
    assert view["last"]["records"] >= 1, view
    wave.stop("r1")
