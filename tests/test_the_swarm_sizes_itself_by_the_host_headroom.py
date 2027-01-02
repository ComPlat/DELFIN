"""The swarm's size follows the host watch's headroom, and ROT pauses it.

The 2026-12-26 ``/home`` ZFS metadata stall hung the host at a load the
start gate accepted. The host's watch publishes a light and a headroom
(0..1) every minute; ``swarm/host_headroom.py`` turns them into the size
(``floor(headroom x max)``, +10 per 5 min, down at once), a start gate
(GELB/ROT/stale/quiet window start nothing) and a pause (ROT freezes each
member's scope, GRUEN/GELB thaws it), and ``swarm/member_tmp.py`` gives
each member a bounded temp folder on the local disk.

Every ``systemctl`` call here goes to a RECORDING stand-in on
``guard._systemctl`` and names only ``delfin-test-*`` units; the real one is
never reached.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent import budget_ledger
from delfin.agent.swarm import autoscale, guard, wave

try:     # the modules this change adds; on the base the tests fail on behaviour
    from delfin.agent.swarm import host_headroom, member_tmp
except ImportError:
    host_headroom = member_tmp = None
_REAL_FILL = getattr(member_tmp, "fill_pct", None)

SLICE = f"delfin-test-hr{os.getpid()}.slice"
T0 = 1_800_000_000.0            # a fixed now, minute 0 of its hour in UTC


def _iso(t: float) -> str:
    return datetime.fromtimestamp(t, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _write(path: Path, ampel="GRUEN", headroom=1.0, t=T0, **extra):
    row = {"ampel": ampel, "t": _iso(t), "headroom": headroom, "limit_by": "-",
           "root_disk_pct": 80, **extra}
    path.write_text(json.dumps(row))


class _Recorder:
    """A systemctl that records and answers 0."""

    def __init__(self):
        self.calls: list[tuple] = []

    def __call__(self, *args):
        self.calls.append(tuple(args))
        return subprocess.CompletedProcess(args, 0, "", "")


@pytest.fixture
def rig(tmp_path, monkeypatch):
    assert host_headroom is not None, "swarm/host_headroom.py is missing"
    ampel = tmp_path / "LAST_AMPEL.json"
    _write(ampel)
    cfg = dict(wave._DEFAULTS, waves_root=str(tmp_path / "waves"), slice=SLICE,
               min_available_gb=0, max_load_per_core=1e9,
               member_tmp_root=str(tmp_path / "mt"),
               host_headroom={"path": str(ampel), "quiet_window": False})
    (tmp_path / "waves").mkdir()
    state = {"cfg": cfg}
    monkeypatch.setattr(wave, "settings", lambda: dict(state["cfg"]))
    rec = _Recorder()
    monkeypatch.setattr(guard, "_systemctl", rec)
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: None)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0)
    monkeypatch.setattr(host_headroom, "_proc_cgroup", lambda pid: (
        f"0::/user.slice/user-1.slice/user@1.service/delfin.slice/{SLICE}/"
        f"delfin-test-m{pid}.scope\n"))
    monkeypatch.setattr(wave, "member_alive", lambda a: bool(a.get("alive")))
    # The host's own temp file system is not the test's: a fixed low fill.
    monkeypatch.setattr(member_tmp, "fill_pct", lambda cfg: 10.0)
    return {"ampel": ampel, "cfg": state, "rec": rec, "tmp": tmp_path}


def _auto(rig):
    return host_headroom.config(rig["cfg"]["cfg"])


def _member(rig, run="r1", tid="m1", pid=4242, alive=True, log_age_s=0.0, **extra):
    d = wave.run_dir(run)
    d.mkdir(parents=True, exist_ok=True)
    log = d / f"{tid}.log"
    log.write_text('{"type": "session"}\n')
    os.utime(log, (T0 - log_age_s, T0 - log_age_s))
    st = wave.load_state(run)
    st["agents"][tid] = {"pid": pid, "alive": alive, "log": str(log),
                         "worktree": str(d / tid), "branch": f"wave/{run}/{tid}",
                         "started": T0 - 7200, "task": {"id": tid}, **extra}
    wave._save_state(run, st)
    (d / "tasks.json").write_text(json.dumps([{"id": t} for t in st["agents"]]))
    return {"run": run, "id": tid, "pid": pid, "provider": "", "model": "", "key": ""}


def _events(run):
    p = wave.run_dir(run) / "events.jsonl"
    return [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []


# -- the reader: fail-safe ---------------------------------------------------------

def test_a_fresh_green_reading_is_the_watch_s_own_headroom(rig):
    _write(rig["ampel"], headroom=0.55)
    got = host_headroom.read(_auto(rig), T0 + 30)
    assert got["headroom"] == pytest.approx(0.55) and got["why"] == ""
    assert got["root_disk_pct"] == 80 and got["ampel"] == "GRUEN"


@pytest.mark.parametrize("shape", ["missing", "garbage", "list", "no_t", "bad_t",
                                   "stale", "future", "rot", "no_headroom",
                                   "text_headroom", "nan", "unknown_light",
                                   "plain_text"])
def test_every_reading_that_is_not_fresh_and_green_or_yellow_is_headroom_zero(rig, shape):
    p = rig["ampel"]
    if shape == "missing":
        p.unlink()
    elif shape == "garbage":
        p.write_text("{not json")
    elif shape == "list":
        p.write_text("[1, 2]")
    elif shape == "no_t":
        p.write_text(json.dumps({"ampel": "GRUEN", "headroom": 1.0}))
    elif shape == "bad_t":
        p.write_text(json.dumps({"ampel": "GRUEN", "headroom": 1.0, "t": "yesterday"}))
    elif shape == "stale":
        _write(p, t=T0 - 181)
    elif shape == "future":
        _write(p, t=T0 + 600)
    elif shape == "rot":
        _write(p, ampel="ROT", headroom=1.0)
    elif shape == "no_headroom":
        p.write_text(json.dumps({"ampel": "GRUEN", "t": _iso(T0)}))
    elif shape == "text_headroom":
        _write(p, headroom="lots")
    elif shape == "nan":
        p.write_text(json.dumps({"ampel": "GRUEN", "t": _iso(T0)})[:-1]
                     + ', "headroom": NaN}')
    elif shape == "unknown_light":
        _write(p, ampel="BLAU")
    elif shape == "plain_text":
        p.write_text("GRUEN headroom=1.0\n")
    got = host_headroom.read(_auto(rig), T0)
    assert got["headroom"] == 0.0 and got["why"], got
    assert host_headroom.desired(_auto(rig), got) == 0


def test_a_reading_just_inside_the_age_limit_counts(rig):
    _write(rig["ampel"], t=T0 - 179)
    assert host_headroom.read(_auto(rig), T0)["headroom"] == 1.0


def test_headroom_above_one_is_clamped(rig):
    _write(rig["ampel"], headroom=3.0)
    assert host_headroom.read(_auto(rig), T0)["headroom"] == 1.0


# -- the size --------------------------------------------------------------------

@pytest.mark.parametrize("h,want", [(1.0, 40), (0.55, 22), (0.5, 20), (0.024, 0),
                                    (0.0, 0), (0.999, 39)])
def test_the_target_is_floor_of_headroom_times_max(rig, h, want):
    assert host_headroom.desired(_auto(rig), {"headroom": h}) == want


def test_the_ramp_rises_ten_per_five_minutes_and_falls_at_once(rig):
    auto = _auto(rig)
    full = {"headroom": 1.0}
    st = host_headroom.ramp(auto, full, {}, T0)
    assert st["allowed"] == 10                         # first step from 0
    st = host_headroom.ramp(auto, full, st, T0 + 60)
    assert st["allowed"] == 10                         # not yet 5 min
    st = host_headroom.ramp(auto, full, st, T0 + 299)
    assert st["allowed"] == 10
    st = host_headroom.ramp(auto, full, st, T0 + 300)
    assert st["allowed"] == 20
    st = host_headroom.ramp(auto, full, st, T0 + 600)
    st = host_headroom.ramp(auto, full, st, T0 + 900)
    assert st["allowed"] == 40
    st = host_headroom.ramp(auto, full, st, T0 + 1200)
    assert st["allowed"] == 40                         # never above max
    st = host_headroom.ramp(auto, {"headroom": 0.3}, st, T0 + 1210)
    assert st["allowed"] == 12                         # down at once
    st = host_headroom.ramp(auto, {"headroom": 0.0}, st, T0 + 1220)
    assert st["allowed"] == 0
    st = host_headroom.ramp(auto, full, st, T0 + 1230)
    assert st["allowed"] == 10                         # rise: last rise 1200 s ago


def test_the_quiet_window_holds_the_rise(rig):
    auto = dict(_auto(rig), quiet_window=True)
    lt = time.localtime(T0)
    at = T0 + (25 - lt.tm_min) * 60 - lt.tm_sec        # minute 25 of that hour
    st = host_headroom.ramp(auto, {"headroom": 1.0}, {"allowed": 10, "last_up": 0}, at)
    assert st["allowed"] == 10 and "quiet" in st["decision"]
    st = host_headroom.ramp(auto, {"headroom": 0.1}, st, at + 1)
    assert st["allowed"] == 4                          # a fall is never held


def test_the_allowance_falls_without_waiting_for_the_tick(rig):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    assert host_headroom.allowance(rig["cfg"]["cfg"], T0) == 10
    _write(rig["ampel"], headroom=0.1)
    assert host_headroom.allowance(rig["cfg"]["cfg"], T0) == 4


def test_the_smallest_limit_wins_in_the_live_cap(rig):
    cfg = rig["cfg"]
    host_headroom.step(cfg["cfg"], T0)                         # allowance 10
    assert autoscale.live_cap(cfg["cfg"]) == 10
    cfg["cfg"] = dict(cfg["cfg"], max_live=6)
    assert autoscale.live_cap(cfg["cfg"]) == 6
    cfg["cfg"] = dict(cfg["cfg"], max_live=30)
    assert autoscale.live_cap(cfg["cfg"]) == 10
    _write(rig["ampel"], headroom=0.0)
    # 0 would read "no limit": held at 1, and the start gate refuses.
    assert autoscale.live_cap(cfg["cfg"]) == 1
    assert host_headroom.start_refusal(cfg["cfg"], T0)


# -- the start gate --------------------------------------------------------------

def _room(rig, monkeypatch):
    from delfin.agent.swarm import host_room
    monkeypatch.setattr(os, "getloadavg", lambda: (1.0, 1.0, 1.0))
    monkeypatch.setattr(guard, "host_readings", lambda: (1.0, 64, 900.0, 1000.0))
    return host_room.start_room(rig["cfg"]["cfg"])


def test_green_with_an_allowance_lets_a_member_start(rig, monkeypatch):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    assert _room(rig, monkeypatch) == (True, "")


def _gelb(rig, mode):
    cfg = rig["cfg"]
    cfg["cfg"] = dict(cfg["cfg"], host_headroom=dict(cfg["cfg"]["host_headroom"],
                                                     gelb=mode))


def test_yellow_starts_nothing_under_the_stop_rule(rig, monkeypatch):
    _gelb(rig, "stop")
    host_headroom.step(rig["cfg"]["cfg"], T0)
    _write(rig["ampel"], ampel="GELB", headroom=0.4)
    ok, why = _room(rig, monkeypatch)
    assert not ok and "GELB" in why


@pytest.mark.parametrize("mode", ["", "Hold ", "bogus"])
def test_an_unknown_gelb_rule_is_the_strict_one(mode):
    got = host_headroom.config({"host_headroom": {"gelb": mode}})
    assert got["gelb"] == ("hold" if mode.strip().lower() == "hold" else "stop")
    assert host_headroom.config({"host_headroom": {}})["gelb"] == "hold"


def test_yellow_holds_the_size_it_had(rig, monkeypatch):
    """GELB keeps the allowance where it was: a low GELB headroom does not
    lower it, a high one does not raise it, and a start that replaces an
    ended member is let through."""
    cfg = rig["cfg"]["cfg"]
    host_headroom.step(cfg, T0)                         # GRUEN: first rise
    assert host_headroom.allowance(cfg) == 10
    _write(rig["ampel"], ampel="GELB", headroom=0.1, t=T0 + 60)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0 + 60)
    got = host_headroom.step(cfg, T0 + 60)
    assert (got["allowed"], got["decision"]) == (10, "GELB: hold")
    assert host_headroom.allowance(cfg, T0 + 60) == 10  # not floor(0.1 x 40) = 4
    assert autoscale.live_cap(cfg) == 10
    ok, why = _room(rig, monkeypatch)              # held, but too low to replace
    assert not ok and "below 0.50" in why
    _write(rig["ampel"], ampel="GELB", headroom=0.5, t=T0 + 60)
    assert host_headroom.allowance(cfg, T0 + 60) == 10
    assert _room(rig, monkeypatch) == (True, "")
    # Past the ramp interval GELB with full headroom still does not rise.
    _write(rig["ampel"], ampel="GELB", headroom=1.0, t=T0 + 900)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0 + 900)
    assert host_headroom.step(cfg, T0 + 900)["allowed"] == 10
    # Back on GRUEN the ramp goes on from the held size.
    _write(rig["ampel"], ampel="GRUEN", headroom=1.0, t=T0 + 1200)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0 + 1200)
    assert host_headroom.step(cfg, T0 + 1200)["allowed"] == 20
    # ROT and a stale reading still go to 0 as before.
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=T0 + 1260)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0 + 1260)
    assert host_headroom.step(cfg, T0 + 1260)["allowed"] == 0


@pytest.mark.parametrize("ampel,t", [("ROT", T0), ("GRUEN", T0 - 600)])
def test_red_and_stale_start_nothing(rig, monkeypatch, ampel, t):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    _write(rig["ampel"], ampel=ampel, t=t)
    ok, why = _room(rig, monkeypatch)
    assert not ok and "headroom 0" in why


def test_the_quiet_window_starts_nothing(rig, monkeypatch):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    cfg = rig["cfg"]
    cfg["cfg"] = dict(cfg["cfg"], host_headroom=dict(cfg["cfg"]["host_headroom"],
                                                     quiet_window=True))
    lt = time.localtime(T0)
    at = T0 + (21 - lt.tm_min) * 60 - lt.tm_sec
    monkeypatch.setattr(host_headroom, "_now", lambda: at)
    _write(rig["ampel"], t=at)
    ok, why = _room(rig, monkeypatch)
    assert not ok and "quiet window" in why


def test_off_by_default_changes_nothing(rig, monkeypatch):
    cfg = rig["cfg"]
    cfg["cfg"] = dict(cfg["cfg"], host_headroom=None)
    rig["ampel"].unlink()                       # no watch at all
    assert host_headroom.config(cfg["cfg"]) is None
    assert host_headroom.start_refusal(cfg["cfg"]) == ""
    assert autoscale.live_cap(cfg["cfg"]) == 0  # max_live 0: no limit, as before
    assert _room(rig, monkeypatch) == (True, "")


# -- settings ----------------------------------------------------------------------

def test_the_settings_defaults():
    d = wave._DEFAULTS
    assert d["host_headroom"] is None
    assert (d["slice_cpu_weight"], d["slice_memory_high"], d["slice_memory_max"]) \
        == (20, "700G", "900G")
    assert d["member_tmp_root"].startswith("/tmp/")
    assert (d["member_tmp_max_gb"], d["member_tmp_orphan_h"]) == (20, 24)
    auto = host_headroom.config({"host_headroom": {}})
    assert (auto["max"], auto["stale_s"], auto["ramp_step"], auto["ramp_every_s"]) \
        == (40, 180.0, 10, 300.0)
    assert (auto["quiet_window"], auto["quiet_from_min"], auto["quiet_to_min"]) \
        == (True, 20, 35)
    assert host_headroom.default_path() == (
        Path.home() / "sicherung" / "check" / "LAST_AMPEL.json")
    assert host_headroom.config({"host_headroom": {"max": 150}})["max"] == 150


# -- the pause ----------------------------------------------------------------------

def test_red_freezes_each_member_and_green_thaws_it(rig):
    m1 = _member(rig, tid="m1", pid=11)
    m2 = _member(rig, tid="m2", pid=12)
    _write(rig["ampel"], ampel="ROT", headroom=0.0)
    did = host_headroom.enforce([m1, m2], rig["cfg"]["cfg"], T0)
    assert sorted(did["frozen"]) == ["r1/m1", "r1/m2"]
    assert ("freeze", "delfin-test-m11.scope") in rig["rec"].calls
    assert ("freeze", "delfin-test-m12.scope") in rig["rec"].calls
    assert not any(c[0] in ("stop", "kill") for c in rig["rec"].calls)
    a = wave.load_state("r1")["agents"]["m1"]
    assert a["frozen_since"] == T0 and a["frozen_by"] == "rot"
    # A second ROT pass freezes nothing again.
    host_headroom.enforce([m1, m2], rig["cfg"]["cfg"], T0 + 60)
    assert sum(1 for c in rig["rec"].calls if c[0] == "freeze") == 2
    # A stale reading thaws nothing.
    _write(rig["ampel"], ampel="GRUEN", t=T0 - 3600)
    host_headroom.enforce([m1, m2], rig["cfg"]["cfg"], T0 + 120)
    assert not any(c[0] == "thaw" for c in rig["rec"].calls)
    _write(rig["ampel"], ampel="GELB", t=T0 + 600, headroom=0.3)
    did = host_headroom.enforce([m1, m2], rig["cfg"]["cfg"], T0 + 600)
    assert sorted(did["thawed"]) == ["r1/m1", "r1/m2"]
    assert ("thaw", "delfin-test-m11.scope") in rig["rec"].calls
    a = wave.load_state("r1")["agents"]["m1"]
    assert "frozen_since" not in a and a["frozen_intervals"] == [[T0, T0 + 600]]
    assert a["frozen_s"] == 600.0
    kinds = [e["kind"] for e in _events("r1")]
    assert kinds.count("frozen") == 2 and kinds.count("thawed") == 2
    paused = json.loads(host_headroom.paused_file("r1", "m1").read_text())
    assert paused == [[T0, T0 + 600]]


def test_nothing_outside_the_swarm_slice_is_frozen(rig, monkeypatch):
    m = _member(rig, pid=13)
    monkeypatch.setattr(host_headroom, "_proc_cgroup", lambda pid: (
        "0::/user.slice/user-1.slice/user@1.service/app.slice/tmux-spawn-x.scope\n"))
    _write(rig["ampel"], ampel="ROT", headroom=0.0)
    assert host_headroom.enforce([m], rig["cfg"]["cfg"], T0)["frozen"] == []
    assert rig["rec"].calls == []


def test_a_frozen_member_is_not_stalled(rig):
    _member(rig, tid="m1", pid=21, log_age_s=3 * 3600, frozen_since=T0 - 3 * 3600 + 60,
            frozen_by="rot")
    st = wave.load_state("r1")
    st["driven"] = True
    wave._save_state("r1", st)
    lim = dict(guard._GUARD_DEFAULTS)
    assert guard.find_stalls(lim, now=T0) == []


def test_a_thawed_member_s_frozen_time_is_not_silence(rig):
    # Log last grew 70 min ago; 65 of those it was frozen: 5 min of silence.
    _member(rig, tid="m1", pid=22, log_age_s=70 * 60,
            frozen_intervals=[[T0 - 65 * 60, T0 - 1]])
    lim = dict(guard._GUARD_DEFAULTS)
    assert guard.find_stalls(lim, now=T0) == []
    # The same member without the freeze is silent: the check is live.
    st = wave.load_state("r1")
    st["agents"]["m1"].pop("frozen_intervals")
    wave._save_state("r1", st)
    assert [s["kind"] for s in guard.find_stalls(lim, now=T0)] == ["silent"]


def test_the_frozen_overlap_counts_only_the_window():
    a = {"frozen_intervals": [[100, 200], [300, 400]], "frozen_since": 900}
    assert host_headroom.frozen_overlap(a, 150, 1000) == 50 + 100 + 100
    assert host_headroom.frozen_overlap({}, 0, 1000) == 0


def test_the_member_s_wall_clock_does_not_count_its_frozen_time(tmp_path, monkeypatch):
    f = tmp_path / "m.paused_s"
    f.write_text(json.dumps([[1000, 1600], [50, 90]]))
    monkeypatch.setenv("DELFIN_PAUSED_S_FILE", str(f))
    assert budget_ledger.paused_s(100.0, 2000.0) == 600.0
    assert budget_ledger.paused_s(1500.0, 2000.0) == 100.0
    f.write_text(json.dumps([[0, 10 ** 9]]))
    assert budget_ledger.paused_s(1000.0, 1300.0) == 300.0     # never above elapsed
    f.write_text("junk")
    assert budget_ledger.paused_s(100.0, 2000.0) == 0.0
    monkeypatch.delenv("DELFIN_PAUSED_S_FILE")
    assert budget_ledger.paused_s(100.0, 2000.0) == 0.0


def test_the_wall_ceiling_fires_only_on_unfrozen_time(tmp_path, monkeypatch):
    class _E:
        run_budget_s = 600.0
        run_budget_usd = 0.0
        cost_usd = 0.0
    eng = _E()
    eng._run_started_at = time.time() - 900          # 900 s wall, 600 s budget
    led = budget_ledger.BudgetLedger(eng)
    monkeypatch.setattr(led, "_run_budget", lambda: (0.0, 600.0))
    monkeypatch.setattr(led, "_run_budget_tokens", lambda: 0)
    monkeypatch.delenv("DELFIN_PAUSED_S_FILE", raising=False)
    check = led._run_ceiling_hit
    assert check() == "run_budget_s"
    f = tmp_path / "p"
    f.write_text(json.dumps([[eng._run_started_at + 10, eng._run_started_at + 610]]))
    monkeypatch.setenv("DELFIN_PAUSED_S_FILE", str(f))
    assert check() == ""


# -- the slice ----------------------------------------------------------------------

def test_the_slice_properties_are_set_on_the_swarm_slice(rig):
    got = host_headroom.apply_slice(rig["cfg"]["cfg"])
    assert got["applied"], got
    assert rig["rec"].calls == [("set-property", "--runtime", SLICE, "CPUWeight=20",
                                 "MemoryHigh=700G", "MemoryMax=900G")]
    assert not any("IOWeight" in str(c) for c in rig["rec"].calls)


def test_a_live_unit_is_refused_under_the_test_suite(rig, monkeypatch):
    monkeypatch.setattr(guard, "_systemctl", lambda *a: pytest.fail("reached systemctl"))
    for verb in ("freeze", "thaw", "set-property"):
        with pytest.raises(RuntimeError):
            host_headroom._systemctl(verb, "delfin-swarm.slice")
    got = host_headroom.apply_slice(dict(rig["cfg"]["cfg"], slice="delfin-swarm.slice"))
    assert not got["applied"]


# -- the members' temp folders -----------------------------------------------------

def test_each_member_gets_its_own_temp_folder_on_the_local_disk(rig):
    cfg = rig["cfg"]["cfg"]
    e1, e2 = {}, {}
    p1 = member_tmp.prepare(cfg, "r1", "m1", e1)
    p2 = member_tmp.prepare(cfg, "r1", "m2", e2)
    assert p1 != p2 and p1.is_dir() and p2.is_dir()
    assert e1["TMPDIR"] == e1["TMP"] == e1["TEMP"] == str(p1)
    assert (p1.stat().st_mode & 0o777) == 0o700
    assert str(p1).startswith(str(member_tmp.root(cfg)) + os.sep)
    assert not str(member_tmp.root(wave._DEFAULTS)).startswith(("/home", "/dev/shm"))


def test_the_cage_scratch_and_pytest_basetemp_land_in_the_member_folder(rig, tmp_path):
    """The caged commands' TMPDIR (the session scratch, bound into every cage)
    is made inside the member's TMPDIR, so the cage needs nothing new."""
    env = child_env(tmp_path)
    path = member_tmp.prepare(rig["cfg"]["cfg"], "r1", "m9", env)
    repo = Path(__file__).resolve().parents[1]
    code = ("from delfin.agent import shell_sandbox as s; import tempfile;"
            "print(s._session_scratch_dir()); print(tempfile.gettempdir())")
    out = subprocess.run([sys.executable, "-c", code], env=dict(env, PYTHONPATH=str(repo)),
                         cwd=str(repo), capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr[-800:]
    scratch, tmp = out.stdout.split()[-2:]
    assert scratch.startswith(str(path) + os.sep), scratch
    assert tmp == str(path)


def test_a_member_start_points_tmpdir_at_its_folder(rig, monkeypatch):
    seen = {}

    class _P:
        pid = 999999

    def spawn(argv, **kw):
        seen.update(kw["env"])
        return _P()
    from delfin.agent.swarm import member_spawn
    monkeypatch.setattr(member_spawn, "spawn", spawn)
    monkeypatch.setattr(wave, "_worktree_back", lambda *a, **k: None)
    monkeypatch.setattr(wave, "_git_config_set", lambda *a, **k: None)
    # No git registration in this rig: the member's own config write (worktree_config) is stubbed.
    from delfin.agent.swarm import worktree_config
    monkeypatch.setattr(worktree_config, "set_member_key", lambda *a, **k: None)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "member_argv", lambda *a, **k: ["true"])
    monkeypatch.setattr(wave, "refuse_launch", lambda run: None)
    monkeypatch.setattr(wave, "collected_refs", lambda *a: [])
    monkeypatch.setattr(wave, "pick_key", lambda *a: "")
    wave.run_dir("r5").mkdir(parents=True)
    wave._launch("r5", {"id": "a", "brief": "x"}, rig["tmp"])
    want = member_tmp.folder(rig["cfg"]["cfg"], "r5", "a")
    assert seen["TMPDIR"] == str(want) and want.is_dir()
    assert seen["DELFIN_PAUSED_S_FILE"] == str(host_headroom.paused_file("r5", "a"))
    # The rig's process sits in a scope of the swarm slice: its properties are set.
    assert rig["rec"].calls == [("set-property", "--runtime", SLICE, "CPUWeight=20",
                                 "MemoryHigh=700G", "MemoryMax=900G")]


def test_a_process_outside_the_slice_sets_no_slice_property(rig, monkeypatch):
    monkeypatch.setattr(host_headroom, "_proc_cgroup", lambda pid: (
        "0::/user.slice/user-1.slice/user@1.service/app.slice/tmux-spawn-x.scope\n"))
    assert not host_headroom.after_spawn(rig["cfg"]["cfg"], 4242)["applied"]
    assert rig["rec"].calls == []


def test_the_observer_reads_frozen_time_as_no_silence(rig, tmp_path):
    log = tmp_path / "m.log"
    log.write_text("x")
    os.utime(log, (T0 - 70 * 60,) * 2)
    assert host_headroom.silent_min({}, log, T0) == pytest.approx(70.0)
    frozen = {"frozen_intervals": [[T0 - 65 * 60, T0]]}
    assert host_headroom.silent_min(frozen, log, T0) == pytest.approx(5.0)
    assert host_headroom.silent_min({"frozen_since": T0 - 10}, log, T0) == 0.0
    assert host_headroom.silent_min({}, tmp_path / "missing.log", T0) == 0.0


def test_the_folder_of_every_ended_member_is_removed(rig):
    cfg = rig["cfg"]["cfg"]
    _member(rig, tid="live", alive=True)
    _member(rig, tid="ended", alive=False)
    _member(rig, tid="frozen-dead", alive=False, frozen_since=T0 - 60, frozen_by="rot")
    for tid in ("live", "ended", "frozen-dead"):
        p = member_tmp.prepare(cfg, "r1", tid, {})
        (p / "f").write_text("x")
    removed = member_tmp.sweep(cfg, T0)
    assert sorted(removed) == ["r1/ended", "r1/frozen-dead"]
    assert member_tmp.folder(cfg, "r1", "live").is_dir()


def test_orphans_go_after_a_day_and_only_below_the_prefix(rig):
    cfg = rig["cfg"]["cfg"]
    young = member_tmp.prepare(cfg, "gone", "a", {})
    old = member_tmp.prepare(cfg, "gone", "b", {})
    outside = rig["tmp"] / "outside"
    outside.mkdir()
    (outside / "keep").write_text("k")
    os.symlink(outside, member_tmp.root(cfg) / "gone" / "c")
    now = time.time()
    os.utime(old, (now - 25 * 3600, now - 25 * 3600))
    os.utime(member_tmp.root(cfg) / "gone" / "c", (now - 25 * 3600,) * 2,
             follow_symlinks=False)
    removed = member_tmp.sweep(cfg, now)
    assert removed == ["gone/b"]
    assert young.is_dir() and not old.exists()
    assert (outside / "keep").exists()


def test_an_orphan_with_a_fresh_file_inside_is_kept(rig):
    cfg = rig["cfg"]["cfg"]
    p = member_tmp.prepare(cfg, "gone", "busy", {})
    (p / "deep").mkdir()
    (p / "deep" / "f").write_text("still written")
    old = time.time() - 25 * 3600
    os.utime(p, (old, old))
    os.utime(p / "deep", (old, old))
    assert member_tmp.sweep(cfg) == [] and p.is_dir()


def test_a_test_never_sweeps_the_shipped_temp_root(rig, monkeypatch):
    seen = []
    monkeypatch.setattr(member_tmp, "_remove", lambda top, path: seen.append(path))
    assert member_tmp.sweep(dict(rig["cfg"]["cfg"],
                                 member_tmp_root=wave._DEFAULTS["member_tmp_root"])) == []
    assert seen == []


def test_a_start_sweeps_the_orphans(rig, monkeypatch):
    cfg = rig["cfg"]["cfg"]
    old = member_tmp.prepare(cfg, "gone", "b", {})
    os.utime(old, (time.time() - 25 * 3600,) * 2)
    repo = rig["tmp"] / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(wave, "_launch", lambda *a, **k: pytest.fail("no launch here"))
    with pytest.raises(Exception):
        wave.start("r6", [{"id": "x", "brief": "b", "after": ["nope"]}], repo, wait=False)
    assert not old.exists()


def test_a_full_temp_folder_pauses_the_member_and_says_so(rig):
    cfg = rig["cfg"]
    cfg["cfg"] = dict(cfg["cfg"], member_tmp_max_gb=1e-5)     # ~10 kB
    m = _member(rig, tid="m1", pid=31)
    p = member_tmp.prepare(cfg["cfg"], "r1", "m1", {})
    (p / "big").write_bytes(b"x" * 200_000)
    did = member_tmp.check_sizes([m], cfg["cfg"], T0)
    assert did["paused"] == ["r1/m1"]
    assert ("freeze", "delfin-test-m31.scope") in rig["rec"].calls
    assert (p / "big").exists()                               # nothing deleted
    kinds = [e["kind"] for e in _events("r1")]
    assert "tmp_full" in kinds and "frozen" in kinds
    assert wave.load_state("r1")["agents"]["m1"]["frozen_by"] == "tmp"
    # GRUEN does not thaw a member paused for its folder ...
    host_headroom.enforce([m], cfg["cfg"], T0)
    assert not any(c[0] == "thaw" for c in rig["rec"].calls)
    # ... a cleaned folder does.
    (p / "big").unlink()
    did = member_tmp.check_sizes([m], cfg["cfg"], T0 + 60)
    assert did["thawed"] == ["r1/m1"]
    assert ("thaw", "delfin-test-m31.scope") in rig["rec"].calls


def test_the_status_shows_the_root_disk(rig):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    v = host_headroom.view(rig["cfg"]["cfg"])
    assert v["enabled"] and v["root_disk_pct"] == 80 and v["ampel"] == "GRUEN"


# -- members follow the headroom without the CPU load (2026-12-28) ---------------

def test_a_gelb_from_the_load_alone_neither_holds_nor_shrinks_the_members(rig, monkeypatch):
    """The host's calculations fill the CPU; members mostly wait on a model
    endpoint. The watch's headroom_ohne_last sizes them, so a load GELB
    lets the ramp rise and a replacement start, where the plain headroom
    would have held it at 0.24 x max."""
    cfg = rig["cfg"]["cfg"]
    _write(rig["ampel"], ampel="GELB", headroom=0.24, limit_by="load",
           headroom_ohne_last=1.0)
    got = host_headroom.step(cfg, T0)
    assert (got["allowed"], got["decision"]) == (10, "up")
    r = host_headroom.read(_auto(rig), T0)
    assert r["headroom"] == 1.0 and r["headroom_cpu"] == 0.24 and r["load_only"]
    assert host_headroom.allowance(cfg, T0) == 10
    assert _room(rig, monkeypatch) == (True, "")


def test_a_gelb_from_the_file_system_still_holds_under_the_member_key(rig, monkeypatch):
    cfg = rig["cfg"]["cfg"]
    host_headroom.step(cfg, T0)
    _write(rig["ampel"], ampel="GELB", headroom=0.3, limit_by="dnodes",
           headroom_ohne_last=0.3, t=T0 + 900)
    monkeypatch.setattr(host_headroom, "_now", lambda: T0 + 900)
    got = host_headroom.step(cfg, T0 + 900)
    assert (got["allowed"], got["decision"]) == (10, "GELB: hold")
    ok, why = _room(rig, monkeypatch)
    assert not ok and "below 0.50" in why


@pytest.mark.parametrize("extra,key,want", [
    ({}, "headroom_ohne_last", 0.4),                         # older watch: fallback
    ({"headroom_ohne_last": "x"}, "headroom_ohne_last", 0.4),
    ({"headroom_ohne_last": 0.9}, "", 0.4),                  # switched off
    ({"headroom_ohne_last": 0.9}, "headroom_ohne_last", 0.9),
])
def test_the_member_key_falls_back_to_the_plain_headroom(rig, extra, key, want):
    _write(rig["ampel"], headroom=0.4, limit_by="load", **extra)
    auto = dict(_auto(rig), member_key=key)
    r = host_headroom.read(auto, T0)
    assert r["headroom"] == want
    assert bool(r.get("load_only")) == (want == 0.9)
    assert host_headroom.config({"host_headroom": {}})["member_key"] == "headroom_ohne_last"


def test_a_full_temp_file_system_starts_no_member(rig, monkeypatch):
    host_headroom.step(rig["cfg"]["cfg"], T0)
    monkeypatch.setattr(member_tmp, "fill_pct", lambda cfg: 80.0)
    ok, why = _room(rig, monkeypatch)
    assert not ok and "80 % full" in why
    monkeypatch.setattr(member_tmp, "fill_pct", lambda cfg: 79.0)
    assert _room(rig, monkeypatch) == (True, "")
    monkeypatch.setattr(member_tmp, "fill_pct", lambda cfg: None)
    assert _room(rig, monkeypatch) == (True, "")


def test_the_fill_pauses_the_largest_members_first_and_thaws_them_below_resume(rig, monkeypatch):
    cfg = rig["cfg"]["cfg"]
    ms = [_member(rig, tid=f"m{i}", pid=20 + i) for i in range(3)]
    gb = 1024 ** 3
    sizes = {"m0": 1 * gb, "m1": 6 * gb, "m2": 3 * gb}
    monkeypatch.setattr(member_tmp, "size_bytes", lambda p: sizes.get(Path(p).name, 0))

    class _St:                                       # a 100 GB file system
        f_blocks, f_frsize, f_bavail = 100 * gb // 4096, 4096, 0
    monkeypatch.setattr(member_tmp.os, "statvfs", lambda p: _St)
    did = member_tmp.check_fill(ms, cfg, T0, pct=90.5)     # 90.5 - 6 < 85: one is enough
    assert did["paused"] == ["r1/m1"]
    assert wave.load_state("r1")["agents"]["m1"]["frozen_by"] == "tmp_fill"
    did = member_tmp.check_fill(ms, cfg, T0 + 60, pct=87.0)  # between: nothing changes
    assert did["paused"] == [] and did["thawed"] == []
    did = member_tmp.check_fill(ms, cfg, T0 + 120, pct=84.0)
    assert did["thawed"] == ["r1/m1"]
    did = member_tmp.check_fill(ms, cfg, T0 + 180, pct=95.0)
    assert sorted(did["paused"]) == ["r1/m0", "r1/m1", "r1/m2"]
    assert not any(c[0] in ("stop", "kill") for c in rig["rec"].calls)


def test_a_member_keeps_only_its_latest_pytest_basetemp(rig):
    cfg = rig["cfg"]["cfg"]
    env: dict = {}
    assert member_tmp.prepare(cfg, "r1", "m1", env) is not None
    assert env["PYTEST_ADDOPTS"] == "-o tmp_path_retention_count=1"
    own = {"PYTEST_ADDOPTS": "-x -o tmp_path_retention_policy=all"}
    member_tmp.prepare(cfg, "r1", "m2", own)
    assert own["PYTEST_ADDOPTS"] == "-x -o tmp_path_retention_policy=all"
    pct = _REAL_FILL(cfg)
    assert pct is not None and 0.0 <= pct <= 100.0


# -- a ROT pause that lasts is said (2026-12-30/31) --------------------------------

# The night of 2026-12-30/31 as the live root recorded it: the watch showed ROT
# (root disk 100 %) from 17:41:51 to 02:14:42 UTC, 33 members were frozen at
# 17:41:51 and thawed at 02:14:42 (``frozen_s`` 30771), and the tick ran at
# these times. Its line read ``"held": false, "why": ""`` and no attention
# item was raised: 33 places were taken for 8.5 h and nobody was told.
NIGHT_FREEZE = 1798652511.0
NIGHT_THAW = NIGHT_FREEZE + 30771.0
NIGHT_TICKS = ["17:59:13", "18:16:59", "18:36:27", "18:55:38", "19:14:33", "19:31:42",
               "19:48:43", "20:05:09", "20:22:38", "20:40:13", "20:58:25", "21:16:10",
               "21:35:15", "21:53:51", "22:11:32", "22:29:03", "22:45:56", "23:01:25",
               "23:16:45", "23:31:51", "23:47:32", "00:03:15", "00:19:17", "00:34:43",
               "00:49:03", "01:03:35", "01:17:48", "01:31:48", "01:45:45", "01:59:27",
               "02:13:32"]


def _night_t(hms: str) -> float:
    day = "2026-12-30" if hms >= "12" else "2026-12-31"
    return datetime.fromisoformat(f"{day}T{hms}+00:00").timestamp()


@pytest.fixture
def alarms(rig, monkeypatch):
    got: list[tuple] = []
    monkeypatch.setattr(guard, "_attention", lambda *a, **k: got.append(a))
    return got


def _night_members(rig, n=33):
    return [_member(rig, run=f"r{i % 7}", tid=f"m{i}", pid=100 + i) for i in range(n)]


def test_the_night_s_rot_pause_raises_an_alarm_and_names_its_cause(rig, alarms):
    members = _night_members(rig)
    cfg = rig["cfg"]["cfg"]
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=NIGHT_FREEZE, root_disk_pct=100)
    did = host_headroom.enforce(members, cfg, NIGHT_FREEZE)
    assert len(did["frozen"]) == 33 and alarms == []          # a short ROT is no news
    notes = []
    for hms in NIGHT_TICKS:
        t = _night_t(hms)
        _write(rig["ampel"], ampel="ROT", headroom=0.0, t=t, root_disk_pct=100)
        host_headroom.step(cfg, t)                            # the ramp writes its file
        did = host_headroom.enforce(members, cfg, t)
        notes.append(host_headroom.tick_note({"pause": did}))
    # First alarm at the first tick 30 min into the pause (18:16:59), then one
    # every 2 h while it lasts: 18:16, 20:22, 22:29, 00:34 -- four, not 31.
    assert len(alarms) == 4
    kind, title, detail = alarms[0]
    assert kind == "session_state"
    assert "33 member(s) frozen by host ROT for 35 min" in title
    assert "root_disk_pct 100" in detail and "2026-12-30 17:41 UTC" in detail
    assert "member-hours" in detail and "thaws them" in detail
    assert notes[0] == "ROT: 33 member(s) frozen for 17 min (9.6 member-hours)"
    assert notes[-1].startswith("ROT: 33 member(s) frozen for 512 min")
    # GRUEN thaws them all; the line goes quiet and a later short ROT is
    # a new episode that waits its own 30 min.
    _write(rig["ampel"], ampel="GRUEN", t=NIGHT_THAW)
    did = host_headroom.enforce(members, cfg, NIGHT_THAW)
    assert len(did["thawed"]) == 33 and host_headroom.tick_note({"pause": did}) == ""
    later = NIGHT_THAW + 3600
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=later, root_disk_pct=96)
    host_headroom.enforce(members, cfg, later)
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=later + 1700, root_disk_pct=96)
    host_headroom.enforce(members, cfg, later + 1700)
    assert len(alarms) == 4
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=later + 1800, root_disk_pct=96)
    host_headroom.enforce(members, cfg, later + 1800)
    assert len(alarms) == 5 and "root_disk_pct 96" in alarms[-1][2]


def test_the_rot_alarm_can_be_switched_off_and_its_default_is_half_an_hour(rig, alarms):
    assert host_headroom.config({"host_headroom": {}})["rot_alert_after_s"] == 1800.0
    cfg = dict(rig["cfg"]["cfg"])
    cfg["host_headroom"] = dict(cfg["host_headroom"], rot_alert_after_s=0)
    rig["cfg"]["cfg"] = cfg
    m = _member(rig)
    for t in (T0, T0 + 7200, T0 + 86400):
        _write(rig["ampel"], ampel="ROT", headroom=0.0, t=t)
        did = host_headroom.enforce([m], cfg, t)
    assert alarms == [] and did["rot"]["members"] == 1


def test_members_frozen_for_their_temp_folder_raise_no_rot_alarm(rig, alarms):
    m = _member(rig, frozen_since=T0 - 86400, frozen_by="tmp")
    _write(rig["ampel"], ampel="ROT", headroom=0.0, t=T0)
    did = host_headroom.enforce([m], rig["cfg"]["cfg"], T0)
    assert alarms == [] and did["rot"] == {"members": 0}
    assert host_headroom.tick_note({"pause": did}) == ""


def test_the_tick_line_carries_the_host_pause(rig, monkeypatch):
    lines: list[str] = []
    monkeypatch.setattr(guard, "tick", lambda: {"host_headroom": {"pause": {"rot": {
        "members": 33, "min": 512, "member_hours": 282.1}}}})
    guard.loop(0, ticks=1, sleep=lambda s: None, log=lines.append)
    assert json.loads(lines[0])["host"] == (
        "ROT: 33 member(s) frozen for 512 min (282.1 member-hours)")
