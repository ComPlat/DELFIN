"""A start the host refuses says WHY, and the hold line holds whatever the share.

2026-12-19 log: a member the queue held showed in ``wave status`` as state
"queued" with EMPTY marks while ``_room`` knew the reason ("load 707 on 384
cores") and ``start`` threw it away with ``_room(cfg)[0]``. The refusal
sentence ``host_room.start_room`` makes is now recorded (with since when),
shown on the queued row, and cleared once the host lets a member start or
the queue drains.

The rule itself is main's: every start holds above ``max_load_per_core`` x
cores. The guard's own-share rule spares RUNNING members from a stop; it
never licenses a START, because a start adds load to a shared host. The
pin below holds the line for every own share, measured or not.

Fakes sit on the seams the guard already documents (``cpu_readings``,
``host_readings``, the ``/proc/meminfo`` Path seam) and on
``os.getloadavg``/``os.cpu_count`` globally, so the same sentences are
decided on every machine.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin import user_settings as _us
from delfin.agent.swarm import guard, wave

try:      # the module this change adds. On the base it is not there, and
    from delfin.agent.swarm import host_room   # the tests then fail on the
except ImportError:                            # behaviour, not on import
    host_room = None

CORES = 384
FIELD_LOAD = 707.0          # the measured 2026-12-19 number
real_path = Path


class _HostFile:
    """``Path``, except /proc/meminfo answers from the test's dict.

    A callable standing in for the name ``Path``: calling it gives a path
    whose ``read_text`` answers /proc/meminfo from the reading; class
    attributes (``home``) pass through to the real class, and attributes
    of the instances pass through to the real Path."""

    def __init__(self, reading):
        self._reading = reading

    def home(self):
        return real_path.home()

    def __call__(self, *parts):
        p = real_path(*parts)
        reading = self._reading

        class _P:
            def read_text(self_inner, *a, **k):
                if str(p) == "/proc/meminfo":
                    r = reading
                    text = f"MemTotal:       {int(r['total_gb'] * 1048576)} kB\n"
                    if r["avail_gb"] is not None:
                        text += f"MemAvailable:   {int(r['avail_gb'] * 1048576)} kB\n"
                    return text
                return p.read_text(*a, **k)

            def __getattr__(self_inner, name):
                return getattr(p, name)

            def __truediv__(self_inner, other):
                return p / other

            def __str__(self_inner):
                return str(p)

        return _P()


@pytest.fixture
def host(tmp_path, monkeypatch):
    """A private waves root, a host the test decides, and a guard state
    the test seeds. ``host["load"]``/``cores`` move the load;
    ``set_own(share)`` seeds the guard's previous CPU sample and makes the
    next reading answer exactly that share of the busy CPU."""
    root = tmp_path / "waves"
    reading = {"load1": 1.0, "cores": CORES, "avail_gb": 900.0,
               "total_gb": 1511.3}
    monkeypatch.setattr(os, "getloadavg",
                        lambda: (reading["load1"],) * 3)
    monkeypatch.setattr(os, "cpu_count", lambda: reading["cores"])
    hostfile = _HostFile(reading)
    monkeypatch.setattr(guard, "Path", hostfile)
    monkeypatch.setattr(wave, "Path", hostfile)   # main's _room reads Path here
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               min_available_frac=0.1)
    monkeypatch.delenv("DELFIN_SWARM_ROOT", raising=False)
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    monkeypatch.setattr(_us, "load_settings", lambda: {"agent": {"swarm": {}}})
    monkeypatch.setattr(guard, "_systemctl",
                        lambda *a: subprocess.CompletedProcess(a, 0, "", ""))
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)

    def set_own(share: float):
        """Seed one previous CPU sample and answer the next reading with
        exactly ``share`` of the busy delta used by the swarm."""
        st = guard._load()
        st["cpu"] = {"busy": 10000, "own": {"m": 1000}}
        guard._save(st)
        busy_delta = 1000

        def readings(trees):
            return (10000 + busy_delta,
                    {"m": 1000 + int(share * busy_delta)})

        monkeypatch.setattr(guard, "cpu_readings", readings)

    host_state = {"reading": reading, "cfg": cfg, "set_own": set_own}
    yield host_state


def _room(cfg, host):
    return wave._room(cfg)


# -- the hold line ------------------------------------------------------------------

@pytest.mark.parametrize("share", [None, 0.0, 0.05, 0.49, 0.5, 0.9])
@pytest.mark.parametrize("load", [400.0, FIELD_LOAD, 900.0, 1000.0])
def test_no_start_above_the_hold_line_whatever_the_share(host, load, share):
    """Above ``max_load_per_core`` x cores (0.885 x 384 = 340) the gate holds,
    with the plain sentence, whatever the swarm's own share -- a low share
    means the load is other people's work on a shared host, which a new
    member would only add to."""
    host["reading"].update(load1=load, cores=CORES)
    if share is not None:
        host["set_own"](share)
    assert _room(dict(host["cfg"], min_available_gb=0), host) == (
        False, f"load {load:.0f} on {CORES} cores")


def test_a_burst_start_launches_nobody_above_the_hold_line(host, tmp_path):
    """The same line through ``wave.start``: eight ready tasks, parallel 8, a
    low own share at load 400 -- nothing starts, every task waits."""
    repo = _repo(tmp_path)
    host["reading"].update(load1=400.0, cores=CORES)
    host["set_own"](0.05)
    tasks = [{"id": f"t{i}", "brief": "work", "base": "main"} for i in range(8)]
    got = wave.start("r-burst", tasks, str(repo), parallel=8, wait=False)
    assert got["started"] == []
    assert sorted(got["waiting"]) == sorted(t["id"] for t in tasks)


def test_a_healthy_host_is_room(host):
    """Control on both trees: a quiet host with room to spare."""
    assert _room(dict(host["cfg"], min_available_gb=0), host) == (True, "")


def test_load_exactly_at_the_threshold_is_still_room(host):
    """The gate's edge: a load EXACTLY at ``cores * max_load_per_core`` is not
    ABOVE it, and one above holds (control on both trees)."""
    host["reading"].update(load1=1.0 * CORES, cores=CORES)
    cfg = dict(host["cfg"], max_load_per_core=1.0, min_available_gb=0,
               min_available_frac=0)
    ok, why = _room(cfg, host)
    assert ok is True, f"load exactly at the threshold refused: {why}"
    host["reading"]["load1"] = 1.0 * CORES + 1.0
    assert _room(cfg, host)[0] is False


def test_memory_under_the_floor_refuses_for_the_memory(host):
    """Control on both trees: memory under the floor refuses with its own
    sentence."""
    host["reading"].update(load1=1.0, cores=CORES, avail_gb=140.0,
                           total_gb=1511.3)
    ok, why = _room(dict(host["cfg"], min_available_gb=0,
                         min_available_frac=0.1), host)
    assert (ok, why) == (False, "140 GB available")


def test_memory_exactly_at_the_floor_is_still_room(host):
    """The memory floor's own edge (control on both trees): available
    EXACTLY at the floor is not below it (152 GB = 159383552 kB)."""
    host["reading"].update(load1=1.0, cores=CORES,
                           avail_gb=152.0, total_gb=1511.3)
    cfg = dict(host["cfg"], min_available_gb=152, min_available_frac=0)
    ok, why = _room(cfg, host)
    assert ok is True, f"memory exactly at the floor refused: {why}"
    host["reading"]["avail_gb"] = 151.0
    assert _room(cfg, host)[0] is False


def test_a_note_without_a_since_stamp_shows_no_line(host):
    """``held_line`` reads a note, it does not invent one: a WHY without a
    SINCE shows nothing rather than an age counted from the epoch."""
    if host_room is None:
        pytest.fail("host_room is not on this tree -- held_line has no home")
    assert host_room.held_line(
        {"room_held": {"why": "load 707 on 384 cores"}}) == ""
    assert host_room.held_line({"room_held": {}}) == ""
    import time as _clock
    line = host_room.held_line({"room_held": {
        "why": "load 707 on 384 cores", "since": _clock.time() - 600.0}})
    assert line.startswith("load 707 on 384 cores (held for 10 min"), line


# -- the held queue names its reason through start -> status ----------------------

def _repo(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, check=True)
    for args in (["config", "user.email", "t@example.org"],
                 ["config", "user.name", "t"]):
        subprocess.run(["git", *args], cwd=repo, check=True)
    (repo / "README").write_text("r\n")
    (repo / ".gitignore").write_text("scratch/\n")
    subprocess.run(["git", "add", "."], cwd=repo, check=True)
    subprocess.run(["git", "commit", "-qm", "init"], cwd=repo, check=True)
    return repo


@pytest.fixture
def launcher(host, tmp_path, monkeypatch):
    """A member that is a stand-in script, so ``wave.start`` really launches."""
    import sys
    member = tmp_path / "member.py"
    member.write_text("print('ok')\n")
    monkeypatch.setattr(wave, "Path", real_path)   # the launch writes real files
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "member_argv",
                        lambda run, task, session="", cfg=None, python=None:
                        [sys.executable, str(member)])
    return host


def test_a_queue_the_gate_holds_names_the_refusal_and_since_when(host, tmp_path):
    """``wave.start`` -> refused by the host -> ``wave.status`` names WHY.
    Base: the row carries no "why" and the state no room_held."""
    repo = _repo(tmp_path)
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    task = {"id": "a", "brief": "work", "base": "main"}
    got = wave.start("r6", [task], str(repo), wait=False)
    assert got["started"] == [] and got["waiting"] == ["a"]
    held = wave.load_state("r6")["room_held"]
    assert held["why"] == f"load {FIELD_LOAD:.0f} on {CORES} cores"
    row = [r for r in wave.status("r6")["members"] if r["id"] == "a"][0]
    assert row["state"] == "queued"
    assert row["why"].startswith(f"load {FIELD_LOAD:.0f} on {CORES} cores")
    assert "held for" in row["why"], row


def test_the_note_counts_from_the_first_refusal_not_the_last_pass(host, tmp_path):
    """Same reason, next pass: the since stamp keeps counting; only a
    DIFFERENT refusal restarts it. Base: no note at all."""
    repo = _repo(tmp_path)
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    task = {"id": "a", "brief": "work", "base": "main"}
    wave.start("r7", [task], str(repo), wait=False)
    first = wave.load_state("r7")["room_held"]["since"]
    host["reading"]["load1"] = FIELD_LOAD + 4.0
    wave.start("r7", [task], str(repo), wait=False)
    held = wave.load_state("r7")["room_held"]
    assert held["since"] == first
    assert held["why"] == f"load {FIELD_LOAD + 4.0:.0f} on {CORES} cores"


def test_a_launch_that_drains_the_queue_clears_the_note(launcher, tmp_path):
    """The host frees up and the next start launches the whole queue: the
    note goes with it, so a task added later that waits on its dependencies
    does not show the old load sentence (review finding: the note used to
    survive a launch that emptied the queue)."""
    repo = _repo(tmp_path)
    host = launcher
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    task = {"id": "a", "brief": "work", "base": "main"}
    wave.start("r8", [task], str(repo), wait=False)
    assert "room_held" in wave.load_state("r8")
    host["reading"]["load1"] = 1.0
    got = wave.start("r8", [task], str(repo), wait=False)
    assert got["started"] == ["a"], got
    assert "room_held" not in wave.load_state("r8")
    later = {"id": "b", "brief": "work", "base": "main", "after": ["r8/zz"]}
    wave.add_tasks("r8", [later])
    row = [r for r in wave.status("r8")["members"] if r["id"] == "b"]
    assert not row or "load" not in str(row[0].get("why") or ""), row
