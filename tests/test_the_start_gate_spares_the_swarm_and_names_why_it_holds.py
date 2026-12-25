"""The start gate spares the swarm when the load is other people's work,
and a queue it holds says WHY.

Two entries of the 2026-12-19 log, one gate:

* the guard already spares the swarm when the host is busy with other
  people's jobs (``guard_min_own_cpu_share``, after the 2026-12-06 field
  case) -- but ``wave._room`` still held EVERY start on the raw load: on
  2026-12-19, load 707 from SQC ORCA and benchmark runners held 8 waiting
  builders plus 35 resumes while the swarm itself used about 5 cores.
  The gate now asks the same question the guard asks, over the guard's
  own ``own_cpu_share`` reading (no second share computation), up to a
  hard ceiling -- and the memory check is unchanged and never spared.

* a member the queue holds showed in ``wave status`` as state "queued"
  with EMPTY marks while ``_room`` knew the reason and ``start`` threw
  it away with ``_room(cfg)[0]``. The refusal sentence ``start_room``
  makes is now recorded (with since when) and shown on the queued row --
  one place, ``_room``'s own words.

Fakes sit on the seams the guard already documents (``cpu_readings``,
``host_readings``, the ``/proc/meminfo`` Path seam) and on
``os.getloadavg``/``os.cpu_count`` globally, so the same sentences are
decided on every machine (rule 6). Controls that pass on the base are
marked in their docstrings.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from delfin import user_settings as _us
from delfin.agent.swarm import guard, wave

try:      # the module this change extracts. On the base it is not there,
    from delfin.agent.swarm import host_room   # and the tests then fail on
except ImportError:                            # the behaviour, not on import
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
    monkeypatch.setattr(wave, "Path", hostfile)   # base _room reads Path here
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


# -- 6. the held queue names its reason through start -> status ----------------------

def _repo(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, check=True)
    return repo


# -- 7. the own-share rule, with a hard ceiling -----------------------------------

def test_other_peoples_work_no_longer_holds_the_queue_for_its_own(host):
    """The defect: load 707 on 384 cores, the swarm's own share small --
    starts are allowed up to the ceiling. Base: refused on the raw load."""
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    host["set_own"](0.05)
    ok, why = _room(dict(host["cfg"], min_available_gb=0), host)
    assert ok is True, f"spared host still refused: {why}"
    assert why == ""


def test_the_swarms_own_load_still_holds_the_queue(host):
    """Control on both trees: a share AT the guard's threshold means the
    swarm is what loads the host, and the start gate holds -- the same
    sentence the gate always gave for the own-share case."""
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    host["set_own"](0.9)
    assert _room(dict(host["cfg"], min_available_gb=0), host) == (
        False, f"load {FIELD_LOAD:.0f} on {CORES} cores")


def test_just_below_the_guard_threshold_spares(host):
    """The threshold is the guard's own number, reused not restated: a
    share of 0.499 under the default 0.5 spares, and the same gate
    refuses at 0.5 (the case above)."""
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    host["set_own"](0.499)
    ok, _ = _room(dict(host["cfg"], min_available_gb=0), host)
    assert ok is True


def test_the_hard_ceiling_holds_even_a_spared_swarm(host):
    """Above 2.5 x cores the host is simply out of room whatever the
    share -- the sparing must not become "start anyway at any load"."""
    host["reading"].update(load1=2.6 * CORES, cores=CORES)
    host["set_own"](0.01)
    ok, why = _room(dict(host["cfg"], min_available_gb=0), host)
    assert ok is False
    assert why.startswith(f"load {2.6 * CORES:.0f} on {CORES} cores")
    assert "hard ceiling" in why, why


def test_a_healthy_host_is_room(host):
    """Control on both trees: a quiet host with room to spare."""
    assert _room(dict(host["cfg"], min_available_gb=0), host) == (True, "")


def test_an_unmeasurable_share_holds_as_the_raw_load_always_did(host):
    """Control (fail-closed): no previous guard sample -- the tick never
    ran here -- cannot prove the load is somebody else's; the gate holds
    with the plain sentence."""
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    ok, why = _room(dict(host["cfg"], min_available_gb=0), host)
    assert ok is False
    assert why == f"load {FIELD_LOAD:.0f} on {CORES} cores"


def test_a_spared_load_still_faces_the_memory_check(host):
    """The memory rule is unchanged and never spared: a load the share
    spares and memory under the floor refuses FOR THE MEMORY."""
    host["reading"].update(load1=FIELD_LOAD, cores=CORES,
                           avail_gb=140.0, total_gb=1511.3)
    host["set_own"](0.05)
    cfg = dict(host["cfg"], min_available_gb=0, min_available_frac=0.1)
    ok, why = _room(cfg, host)
    assert ok is False
    assert why == "140 GB available", why


def test_load_exactly_at_the_threshold_is_still_room(host):
    """The gate's edge, where an off-by-one on the comparison shows: a load
    EXACTLY at ``cores * max_load_per_core`` is not ABOVE it -- the room the
    host still has is room. A ``>=`` on the load comparison holds the queue
    at a host that just touches its limit; the strict ``>`` the envelope
    test pins at 707/384 never reaches this edge."""
    host["reading"].update(load1=1.0 * CORES, cores=CORES)
    ok, why = _room(dict(host["cfg"], max_load_per_core=1.0,
                         min_available_gb=0, min_available_frac=0), host)
    assert ok is True, f"load exactly at the threshold refused: {why}"
    host["reading"]["load1"] = 1.0 * CORES + 1.0     # one above: holds
    assert _room(dict(host["cfg"], max_load_per_core=1.0,
                      min_available_gb=0, min_available_frac=0),
                 host)[0] is False


def test_load_exactly_at_the_hard_ceiling_is_not_past_it(host):
    """The ceiling edge: AT 2.5 x cores the host is not PAST the ceiling,
    so a spared swarm still starts; only above it does the ceiling hold
    (pinned at 2.6x). A ``>=`` here turns the ceiling from a ceiling into
    a lower bar and holds the 2026-12-19 queue at exactly 960."""
    host["reading"].update(load1=2.5 * CORES, cores=CORES)
    host["set_own"](0.05)
    ok, why = _room(dict(host["cfg"], max_load_per_core=1.0,
                         min_available_gb=0, min_available_frac=0), host)
    assert ok is True, f"load exactly at the ceiling refused: {why}"


def test_memory_exactly_at_the_floor_is_still_room(host):
    """The memory floor's own edge: available EXACTLY at the floor is not
    BELOW it. The 140-vs-151 GB case above pins the refusal side; without
    this one, a ``<=`` here holds every start on a host sitting at its
    floor -- an off-by-one no other test can see. Both numbers are exact
    through the kB round-trip (152 GB = 159383552 kB)."""
    host["reading"].update(load1=1.0, cores=CORES,
                           avail_gb=152.0, total_gb=1511.3)
    ok, why = _room(dict(host["cfg"], min_available_gb=152,
                         min_available_frac=0), host)
    assert ok is True, f"memory exactly at the floor refused: {why}"
    host["reading"]["avail_gb"] = 151.0              # below it: refuses
    assert _room(dict(host["cfg"], min_available_gb=152,
                      min_available_frac=0), host)[0] is False


def test_a_note_without_a_since_stamp_shows_no_line(host):
    """``held_line`` reads a note, it does not invent one: a WHY without a
    SINCE (a state written by an older build, or half a write after a
    crash) shows nothing rather than an age counted from the epoch. This
    kills the boolean/comparison slips on that guard that no valid note
    can reach."""
    if host_room is None:
        pytest.fail("host_room is not on this tree -- held_line has no home")
    assert host_room.held_line(
        {"room_held": {"why": "load 707 on 384 cores"}}) == ""
    assert host_room.held_line({"room_held": {}}) == ""
    import time as _clock
    line = host_room.held_line({"room_held": {
        "why": "load 707 on 384 cores", "since": _clock.time() - 600.0}})
    assert line.startswith("load 707 on 384 cores (held for 10 min"), line


# -- 6. the held queue names its reason through start -> status ----------------------


def test_a_queue_the_gate_holds_names_the_refusal_and_since_when(host, tmp_path):
    """``wave.start`` -> refused by the host -> ``wave.status`` names WHY.

    Base: the row carries no "why" and the state no room_held -- the
    marks are empty, which is exactly the unreadable "queued" the log
    named.
    """
    repo = _repo(tmp_path)
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)   # no sample: holds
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
    """Same reason, next pass: the since stamp (and the age) keeps
    counting; only a DIFFERENT refusal restarts it. Base: no note at all."""
    repo = _repo(tmp_path)
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    task = {"id": "a", "brief": "work", "base": "main"}
    wave.start("r7", [task], str(repo), wait=False)
    first = wave.load_state("r7")["room_held"]["since"]
    host["reading"]["load1"] = FIELD_LOAD + 4.0     # the number drifts...
    wave.start("r7", [task], str(repo), wait=False)
    held = wave.load_state("r7")["room_held"]
    assert held["since"] == first                    # ...the age does not reset
    assert held["why"] == f"load {FIELD_LOAD + 4.0:.0f} on {CORES} cores"


def test_a_freed_host_clears_the_note_so_status_stops_naming_it(host, tmp_path):
    """A stale reason misleads more than none: once the host is free, the
    next pass clears the note. The clear itself is the base-proof of the
    note's ABSENCE on base; the clearing call is what the branch offers."""
    repo = _repo(tmp_path)
    host["reading"].update(load1=FIELD_LOAD, cores=CORES)
    task = {"id": "a", "brief": "work", "base": "main"}
    wave.start("r8", [task], str(repo), wait=False)
    assert "room_held" in wave.load_state("r8")
    host["reading"]["load1"] = 1.0
    # The freed host: a later pass that finds the host free must clear the
    # note -- a stale reason would mislead more than none.
    host_room.note_room("r8", True, "", False, False)
    st = wave.load_state("r8")
    assert "room_held" not in st, st
