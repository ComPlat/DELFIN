"""The wave's tick: one idempotent pass that keeps every run moving and the
host safe.

Each tick, for every run under the waves root:

  * starts the tasks that became ready, within the limits (``wave.start``
    without waiting), so no long-lived starter can die and leave a queue;
  * advances the stage of a run started with stages (``stages.advance``);
  * records what changed (``wave.observe``): a member ended, went silent,
    left a traceback, became final;

and for the host:

  * leaves the envelope two ticks in a row: less than
    ``min_available_gb()`` (the larger of a floor and a share of the host's
    total) stops every running member; a load above
    ``guard_max_load_per_core`` x cores stops them only when the swarm's
    own processes used at least ``guard_min_own_cpu_share`` of the host's
    busy CPU since the last tick. Below that share the load is other
    people's work: the tick says so once (``host_busy``) and the start gate
    (``wave._room``) holds new starts, since stopping the swarm would throw
    its work away and lower the load by almost nothing. Measured 2026-12-06
    01:44 UTC: "load 438 on 384 cores" stopped the swarm while the CPUs
    were 24-46 % idle, iowait 0 and 1 TB free; another account's job
    forking hundreds of short processes swung the run queue 114..884, and
    the swarm used about ten cores of it;
  * a process a member started listens beyond the loopback: every member is
    stopped. The socket guard binds every member's socket to the loopback,
    so this should never happen; it is the check that the guard held
    (2026-11-24: an agent's MPI listened on 0.0.0.0 for three minutes, and
    this check, run outside DELFIN then, ended it).
  * a member sits stalled -- ended 15+ minutes ago with nothing done by its
    stage, alive with a log that has not grown for 60 minutes, or a real run
    past its ceiling -- is raised once through the attention path
    (``find_stalls``);
  * what the members ran into is counted as it appears (``friction.sweep``,
    each log read from where the last tick stopped) into
    ``<root>/.friction.jsonl``, and ``<root>/friction.json`` is rewritten
    at most once an hour.

A stop writes ``<root>/EMERGENCY_STOPPED``; while it exists a tick only
records, and starts or resumes nothing, until a person clears it
(``clear_stop``). A stop marks only the members it found running -- by
their own process, not by a pid number that may have been handed out
again (``wave.member_alive``) -- and the envelope's stop marks them as the
host guard's: clearing it queues their resumes, because their sessions
were cut off by the host and not ended by a review. Alerts go to the
attention inbox: a stop as a security alert, a stalled member or a host
busy with other work as a session state.

The tick runs in one of three ways, whichever the host has:

  * a systemd user service (``install_unit``): ``wave tick --every 60``
    from the harness, restarted when it fails, started again at boot;
  * the scheduler daemon (``install_entry``): an interval entry the daemon
    runs as a deterministic pass, never a model turn;
  * ``delfin-agent swarm wave tick --every 60`` under any supervisor
    (a cluster's tmux, a batch job), or ``wave tick`` once from a timer.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from .. import state_file as sf
from . import friction, stages, wave
from ..state_file import StateFileUnreadable, read_json

PROMPT_MARKER = "[swarm-guard]"

#: The envelope the tick holds the host inside, and why these numbers.
#:
#: The operator script the tick replaced (a cron line every five minutes,
#: until 2026-11-24) stopped everything at ``load1 > 340`` or
#: ``MemAvailable < 150 GB``, read twice in a row. The first defaults below
#: were looser than that on every machine: 1.5 x cores is 576 on a 384-core
#: host (1.7x the script's 340) and 4 GB is 2% of its 150 GB -- a shared
#: host was left unguarded, which is the one job this guard has.
#:
#: 0.885 load per core and 10 % of the total are the old
#: protection's numbers on that host; they are now the START gate, measured on it (384 cores, MemTotal 1511.3 GiB,
#: ``os.cpu_count`` 384): 0.885 x 384 = 339.8 against the script's 340, and
#: 10 % of 1511.3 = 151.1 GiB against its 150. It scales with the machine so
#: a small one is not stopped at idle: on 8 cores the load stop is 7.1, and
#: the 4 GB floor -- the number the tick shipped with -- decides below 40 GB
#: of total, so a 16 GB laptop keeps the stop it already had and only hosts
#: above 40 GB get a stricter one. An 8 GB floor would have been 50 % of a
#: 16 GB laptop, far heavier in proportion than 150 GB of 1.5 TB, which is
#: the stopped-at-idle failure this is meant to avoid. The script's numbers
#: were absolute and belonged to one machine; per core and per total, one set
#: of defaults protects a laptop and the cluster host alike.
#:
#: Both stay a setting (``agent.swarm.guard_max_load_per_core`` /
#: ``guard_min_memory_frac`` / ``guard_min_memory_floor_gb``), so a host
#: that genuinely wants the looser 1.5 keeps it by name.
#:
#: The load stop is the envelope's only LOAD number. ``wave._room`` holds
#: the start gate (0.885 per core, a tenth of the memory free), deliberately
#: BELOW this stop line: between the two the host is busy, nothing new
#: starts, and the members already running go on. Pinned by
#: ``test_the_start_gate_stops_before_the_envelope_does``.
# Two stages (decided 2026-11-26): at the old script's numbers the host is
# busy, and the START gate (``wave._room``: 0.885 load per core, 10 % of the
# memory free) launches nothing new while running members go on; only well
# past them does the envelope STOP everything, because a stop throws away
# every member's work and a shared host is often busy with other people's
# jobs (2026-11-26 04:55: load 507 from jobs outside the swarm).
#
# The load line alone still stopped the swarm for other people's jobs: on
# 2026-12-06 01:44 UTC load 438 on 384 cores stopped it while the CPUs were
# 24-46 % idle and the swarm used about ten cores; the load was another
# account's job forking hundreds of short processes. So the load stop needs
# a second condition, ``guard_min_own_cpu_share``: the swarm's own processes
# used at least that share of the host's busy CPU since the last tick. Below
# it the swarm is not what loads the host, a stop would not relieve it, and
# the start gate already holds new starts. 0 restores the load-only stop.
# Memory is not weighed by whose it is: a host running out of memory is in
# danger whoever uses it, and that stop stays unconditional.
_GUARD_DEFAULTS = {"guard_max_load_per_core": 1.5,
                   "guard_min_own_cpu_share": 0.5,
                   "guard_min_memory_frac": 0.0,
                   "guard_min_memory_floor_gb": 4.0,
                   # A member that ended 15+ minutes ago whose stage did
                   # nothing with it: the stage resumes on endpoint errors
                   # only after a 900 s pause, so the floor sits just past
                   # that pause -- below it every resumed member would
                   # raise an alarm on its way to being resumed.
                   "stall_ended_min": 15.0,
                   # A live member whose log has not grown in an hour.
                   # ``wave.observe`` records a "silent" event from 60
                   # minutes; a member that is merely thinking for a few
                   # minutes is normal, so this is an attention item, not a
                   # stop.
                   "stall_silent_min": 60.0,
                   # A member that has not reached its first turn (its log has
                   # no session line yet) is STARTING, not a silent answer: an
                   # import that takes a minute is not a stalled model turn.
                   # Alarmed only past this budget, and then as its own kind
                   # (``start-hung``). A start that cannot finish in ten minutes
                   # on a host whose member start was measured at 0.5 s is not
                   # a start that is going to finish.
                   "stall_start_min": 10.0,
                   # A real run (base + branch, each probe) that is still
                   # going after 2 h 30: each side carries a 1500 s ceiling
                   # of its own, so this is several probes deep, or the
                   # thread that started it died with the marker left
                   # behind (2026-11-24: an integrator's real run held a
                   # wave for hours and nothing said so).
                   "stall_realrun_min": 150.0,
                   # The friction ledger appends every tick (it reads each
                   # log from the byte it stopped at); the grouped report is
                   # rewritten at most this often.
                   "friction_report_min": 60.0,
                   # A model that answers no request successfully for this
                   # long across members is unhealthy (2026-12-01: a model
                   # answered 502 after 60 s for hours while 12 integrators
                   # waited on it, and nothing said so).
                   "model_unhealthy_min": 20.0,
                   # How often the tick runs the honeytoken scan (package
                   # s2). Hourly: a decoy credential in a member log, a
                   # scratch dir, a wave-branch object, a lander's PR body or
                   # a session log is a real key leaking by the same route on
                   # the next pass, and an hour bounds what a leak can spend.
                   "honeytoken_interval_s": 3600.0,
                   # How much of the scan ONE tick may do. The scan over the
                   # operator's 21.5 GB did not finish in 1200 s, and it runs
                   # inside the tick: a pass that takes longer than the tick's
                   # own cadence stops the swarm. So a tick reads one slice --
                   # this many bytes or this many seconds, whichever ends
                   # first -- records where it got to, and HOLDS until a later
                   # tick's slice completes the pass. 20 s of a 60 s tick
                   # leaves the tick its other work. 512 MiB stopped every
                   # slice after 0.8-2.3 s (measured in review of #1085), so a
                   # 21.5 GB first pass took 43 ticks; 8 GiB at the measured
                   # ~470 MiB/s (cached) is ~17 s, so the two bounds end a
                   # slice at about the same point, whichever comes first.
                   "honeytoken_slice_s": 20.0,
                   "honeytoken_slice_bytes": 8 << 30}


#: Two or more members of any run ending on the SAME endpoint error within
#: this window (same model, same normalised message) is a mass failure: one
#: event names it, and no new member starts on that model until it clears.
MASS_FAILURE_WINDOW_S = 3600.0


def _flag() -> Path:
    return wave.root() / "EMERGENCY_STOPPED"


def _state_file() -> Path:
    return wave.root() / ".guard.json"


def _load() -> dict:
    """The tick's own state; a damaged store is KEPT ASIDE, never replaced.

    ``_save`` rebuilds this file from what this function answers, so reading a
    damaged ``.guard.json`` as ``{}`` erased every hold on disk on the next
    tick -- measured 2026-12-08: ``model_holds`` refused the start door with
    ``hold-store-unreadable``, one tick ran, and the same door answered
    ``None`` on the now-empty store. The read door alone cannot hold: the
    writer must not destroy what the reader refused.

    ``state_file.read_json_for_write`` is this repository's one answer for a
    writer facing a damaged file: the bytes are moved aside and the caller
    starts from a default, instead of overwriting them. The damage is
    recorded once (``security_events.record_once``, which never raises) and
    ``_tick`` reports it, so the loss reaches a person instead of only the
    tick's own log.
    """
    global _STORE_NOTE
    from ..state_file import quarantine, read_json_for_write
    got, moved = read_json_for_write(_state_file(), default={})
    _STORE_NOTE = ""
    if moved is not None:
        _STORE_NOTE = (f"the tick's state {moved.name} could not be read and "
                       f"was moved aside; the holds it carried are unknown")
        _record_store_damage(_STORE_NOTE)
        return _lost_holds(got)
    why = _store_shape_damage(got)
    if why is None:
        return got
    # A store that PARSES but is not the shape the tick reads is damage of the
    # same kind as one that does not parse, and ``read_json_for_write`` does
    # not move it aside -- it quarantines only on ``StateFileUnreadable``. Left
    # at that, the tick started from ``{}`` and ``_save`` overwrote the damage
    # (measured 2026-12-08 by the real run on this branch: ``[1, 2]`` and
    # ``null`` kept no copy), and a dict whose ``model_holds`` is a list
    # CRASHED the pass in ``_holds`` (``AttributeError: 'list' object has no
    # attribute 'items'``), so no later check in that tick ran either.
    aside = quarantine(_state_file())
    _STORE_NOTE = (f"the tick's state {aside.name if aside else _state_file().name}"
                   f" {why}; the holds it carried are unknown")
    _record_store_damage(_STORE_NOTE)
    return _lost_holds({})


def _store_shape_damage(got: object) -> str | None:
    """Why *got* is not a state the tick can read, or None when it is one.

    The tick's own writer always produces an object whose ``model_holds`` is
    an object (``_holds`` does ``setdefault("model_holds", {})`` and ``_save``
    dumps the whole state), so anything else came from outside the tick -- a
    truncated write that happens to parse, a hand edit, another tool.
    """
    if not isinstance(got, dict):
        return "does not hold a state object"
    holds = got.get("model_holds")
    if holds is not None and not isinstance(holds, dict):
        return "holds a model_holds that is not an object"
    if holds and not all(isinstance(row, dict) for row in holds.values()):
        return "holds a model_holds row that is not an object"
    return None


#: State key recording that this store's holds were lost, not emptied.
_HOLDS_UNKNOWN = "holds_unknown"
#: When they were lost (``_now``): the mark clears once every hold the lost
#: store could have carried has expired and been rebuilt from the members'
#: own results (``_lost_holds_expired``).
_HOLDS_UNKNOWN_SINCE = "holds_unknown_since"


def _lost_holds_expired(st: dict, lim: dict) -> bool:
    """Whether the holds a quarantined store carried are all past their end.

    A mass-failure hold lasts ``MASS_FAILURE_WINDOW_S`` after its last
    failure and an unhealthy hold ``model_unhealthy_min``; the tick rebuilds
    both from the members' results inside those windows. Past the longer of
    the two, nothing the lost store held can still be in force, so the mark
    that keeps every start refused may go -- otherwise the swarm stood
    still until a person found and edited ``.guard.json``."""
    since = st.get(_HOLDS_UNKNOWN_SINCE)
    if not isinstance(since, (int, float)):
        return False
    window = max(MASS_FAILURE_WINDOW_S,
                 float(lim.get("model_unhealthy_min", 0) or 0) * 60)
    return _now() - float(since) > window


def _lost_holds(got: object) -> dict:
    """The state to carry on with, MARKED with the holds that were lost.

    The tick ``_save``s what ``_load`` answers, so a quarantine alone was not
    enough: the next ``_save`` wrote a fresh ``{"model_holds": {}}``, the file
    parsed again, and the start door -- which had refused with
    ``hold-store-unreadable`` one tick earlier -- answered ``None``, i.e.
    "nothing is held". Measured 2026-12-08 by the real run on this branch and
    reproduced here: ``door BEFORE tick: hold-store-unreadable`` /
    ``door AFTER tick: None``. The held models are still held; only the record
    of them was lost, so the store must say so until a person repairs it.

    The mark lives IN the store rather than in a second file, so the one
    reader every door already goes through (``model_holds``) sees it, it
    survives a restart, and clearing it is the same act as repairing the
    store.
    """
    state = dict(got) if isinstance(got, dict) else {}
    state[_HOLDS_UNKNOWN] = _STORE_NOTE
    state[_HOLDS_UNKNOWN_SINCE] = _now()
    # Written at once, not at the tick's first ``_save``: the quarantine left
    # no file, and every door read in between -- the whole envelope,
    # loopback and honeytoken pass, or for good if that pass raised --
    # answered "nothing is held" (review 2026-12-08).
    _save(state)
    return state


#: What the last ``_load`` found wrong with the store, for ``_tick``'s report.
_STORE_NOTE = ""


def _record_store_damage(detail: str) -> None:
    """Report a damaged hold store once per (store, detail), never silently.

    No ``try`` around the call: ``security_events.record_once`` documents and
    implements "Never raises", so a swallow here would be a second silent
    failure in the very function that exists because a swallow hid a
    damaged store (F7).
    """
    from .. import security_events
    security_events.record_once(("swarm_guard", "guard_state", detail[:120]),
                                "guard_state_unreadable", "swarm",
                                detail[:300], blocked=True)


class _CannotRecord(OSError):
    """The pass cannot write its own state (a full disk, a read-only root).

    One class, so :func:`tick` can answer THIS failure as a held pass and let
    every other ``OSError`` of the pass reach the caller and the loop's
    ``tick failed:`` line. Catching ``OSError`` at the tick's whole body hid
    every other one behind "cannot record" (measured 2026-12-07).
    """


def _save(st: dict) -> None:
    """Write the state so it is never seen half-written
    (``state_file.write_json_atomic``: a temporary file, then a rename). A
    write that cannot happen raises :class:`_CannotRecord` with the
    filesystem's own error text."""
    try:
        sf.write_json_atomic(_state_file(), st, indent=None)
    except OSError as exc:
        raise _CannotRecord(*exc.args) from exc


def _now() -> float:
    """This pass's idea of now. One seam so a test can move the clock the
    stall and report-age checks read without touching the members' timing."""
    return time.time()


def _attention(kind: str, title: str, detail: str) -> None:
    try:
        from delfin.agent.attention import emit_attention
        emit_attention(kind, title=title, detail=detail[:400], workspace=str(wave.root()))
    except Exception:
        pass


def _limits() -> dict:
    """``agent.swarm`` over the defaults, with one translation: a host that
    already set the old absolute ``guard_min_available_gb`` keeps it, as the
    floor -- an override a person wrote must not stop working because the
    ceiling beside it became a share."""
    try:
        from delfin.user_settings import load_settings
        own = ((load_settings() or {}).get("agent") or {}).get("swarm") or {}
    except Exception:
        own = {}
    lim = {k: own.get(k, v) for k, v in _GUARD_DEFAULTS.items()}
    if "guard_min_available_gb" in own and "guard_min_memory_floor_gb" not in own:
        lim["guard_min_memory_floor_gb"] = own["guard_min_available_gb"]
    return lim


def _meminfo_kb() -> dict:
    """``MemTotal`` and ``MemAvailable`` of this host in kB ({} when /proc
    cannot say)."""
    try:
        out = {}
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith(("MemTotal:", "MemAvailable:")):
                parts = line.split()
                out[parts[0][:-1]] = int(parts[1])
        return out
    except (OSError, IndexError, ValueError):
        return {}


def host_readings() -> tuple:
    """``(load1, cores, available_gb, total_gb)`` as this host reports them.

    One seam on purpose: what decides a stop is the arithmetic in
    :func:`outside_envelope`, and a test that fakes this can pin that
    arithmetic on a 384-core host and on a laptop without either reaching
    /proc."""
    try:
        load1 = os.getloadavg()[0]
    except OSError:
        load1 = 0.0
    info = {k: v / 1048576 for k, v in _meminfo_kb().items()}
    # None means "the host did not say", which is not the same as 0.0: an
    # available memory of zero is total exhaustion and must stop, so a test
    # of truthiness here would fail open on exactly the host in trouble.
    return (load1, os.cpu_count() or 1, info.get("MemAvailable"), info.get("MemTotal"))


def min_available_gb(lim: dict | None = None, total_gb: float | None = None) -> float:
    """The memory floor of the envelope: the larger of a floor and a share
    of this host's total, so the same default stops a 1.5 TB host at 151 GB
    and a 16 GB one at the 4 GB floor. With no MemTotal to read, the floor
    alone."""
    lim = lim or _limits()
    if total_gb is None:
        total_gb = host_readings()[3]
    if total_gb is None:
        return float(lim["guard_min_memory_floor_gb"])
    return max(float(lim["guard_min_memory_floor_gb"]),
               float(lim["guard_min_memory_frac"]) * float(total_gb))


def outside_envelope() -> str:
    """Why the host is outside the envelope now, or "".

    Memory is asked first: a host short of memory AND loaded is stopped for
    the memory, which no share of the load excuses (:func:`_spared_by_share`
    reads a reason that starts with ``load`` as the load alone)."""
    lim = _limits()
    load1, cores, avail_gb, total_gb = host_readings()
    if avail_gb is not None and avail_gb < min_available_gb(lim, total_gb):
        return f"{avail_gb:.1f} GB available"
    if load1 > cores * float(lim["guard_max_load_per_core"]):
        return f"load {load1:.0f} on {cores} cores"
    return ""


def cpu_readings(trees: dict) -> tuple:
    """``(host_busy, {key: own})``: CPU time in clock ticks since boot.

    ``host_busy`` is every CPU's time outside idle and iowait (the first
    line of ``/proc/stat``), None when the host cannot say. ``trees`` maps
    a member key to the pids of its process tree, and ``own`` sums each
    tree's ``utime + stime + cutime + cstime``: a child that ended and was
    waited for moves its time into its parent's ``cutime``, so the sum does
    not lose a member's short-lived processes between two ticks.

    Where the swarm's slice has a cgroup (a user service manager), ``own``
    is that slice's whole CPU time under the one key ``slice`` instead: the
    members AND the real runs the tick starts run in it whatever their
    parent, while a tree misses both a real run (the tick's child, not a
    member's) and a process that left its member's tree (review 2026-12-06:
    a double-forked busy loop burned 323 ticks in 3 s and its tree counted
    0). ``own`` is None when a member is alive but its time cannot be read
    (``hidepid``): that is an unmeasured share, never a share of 0.

    The second seam beside :func:`host_readings`, for the same reason: a
    test decides what the host and the members used without /proc."""
    try:
        first = Path("/proc/stat").read_text().splitlines()[0].split()
        # user nice system idle iowait irq softirq steal; guest time is
        # counted inside user already.
        v = [int(x) for x in first[1:9]]
        busy = sum(v) - v[3] - v[4]
    except (OSError, IndexError, ValueError):
        return None, {}
    in_slice = _slice_cpu_ticks()
    if in_slice is not None:
        return busy, {"slice": in_slice}
    own: dict | None = {}
    for key, pids in trees.items():
        total = 0
        root = int(str(key).rsplit(":", 1)[-1]) if ":" in str(key) else None
        for pid in pids:
            try:
                stat = Path(f"/proc/{pid}/stat").read_text()
                total += sum(int(x) for x in stat[stat.rindex(")") + 1:].split()[11:15])
            except (OSError, IndexError, ValueError):
                if pid == root and wave.alive(pid):
                    return busy, None          # alive, unreadable: not measured
                continue                       # ended between the walk and the read
        own[key] = total
    return busy, own


def _slice_cpu_ticks() -> int | None:
    """The swarm slice's CPU time in clock ticks, or None off a cgroup host.

    ``systemctl --user show <slice> -p ControlGroup`` names the cgroup, and
    its ``cpu.stat`` ``usage_usec`` is every process the slice ever held --
    members, their reparented children, the tick's real runs."""
    try:
        name = str(wave.settings().get("slice") or "")
        if not name:
            return None
        cg = _systemctl("show", name, "-p", "ControlGroup", "--value").stdout.strip()
        if not cg:
            return None
        text = (Path("/sys/fs/cgroup") / cg.lstrip("/") / "cpu.stat").read_text()
        for line in text.splitlines():
            if line.startswith("usage_usec "):
                return int(int(line.split()[1]) * os.sysconf("SC_CLK_TCK") / 1_000_000)
    except (OSError, ValueError, IndexError, subprocess.SubprocessError):
        return None
    return None


def own_cpu_share(st: dict, trees: dict) -> float | None:
    """The swarm's share of the host's busy CPU since the previous tick, or
    None when there is no previous sample or the host cannot say.

    The sample is kept in the guard's state (``cpu``) and replaced by this
    one. A member key the previous sample did not have started since, so its
    whole time counts; a member that ended in between takes its last
    interval with it, which errs towards a smaller share."""
    busy, own = cpu_readings(trees)
    prev = st.get("cpu") or {}
    st["cpu"] = {"busy": busy, "own": own} if busy is not None and own is not None else {}
    if busy is None or own is None or not isinstance(prev.get("busy"), int):
        return None
    d_busy = busy - prev["busy"]
    if d_busy <= 0:
        return None
    before = prev.get("own") or {}
    if ("slice" in own) != ("slice" in before):
        return None        # the two samples measured different things
    d_own = sum(max(0, int(v) - int(before.get(k, 0))) for k, v in own.items())
    return min(1.0, d_own / d_busy)


def _spared_by_share(why: str, share: float | None, lim: dict) -> str:
    """Why an envelope breach does NOT stop the swarm, or "" when it does.

    Only the load is weighed: memory stops whatever the share. A share that
    cannot be measured (no /proc, no previous sample) stops as the load
    alone always did -- the guard does not fail open on a host that cannot
    answer."""
    if not why.startswith("load ") or share is None:
        return ""
    need = float(lim["guard_min_own_cpu_share"])
    if share >= need:
        return ""
    return (f"{why}, but the swarm used {share:.0%} of the busy CPU since the "
            f"last tick (a stop needs {need:.0%}): the host is busy with other "
            "work, and the start gate holds new members")


def _children(pid: int) -> set:
    kids: dict = {}
    for name in os.listdir("/proc") if os.path.isdir("/proc") else []:
        if name.isdigit():
            try:
                ppid = int(Path(f"/proc/{name}/stat").read_text().rsplit(")", 1)[1].split()[1])
            except (OSError, IndexError, ValueError):
                continue
            kids.setdefault(ppid, []).append(int(name))
    out, todo = set(), [pid]
    while todo:
        p = todo.pop()
        if p not in out:
            out.add(p)
            todo += kids.get(p, [])
    return out


def listeners_beyond_loopback(pids: set) -> list[str]:
    """``ss`` lines of sockets the given processes listen on beyond the
    loopback ([] when ``ss`` is not there)."""
    out = []
    for flag in ("-tlnpH", "-ulnpH"):
        try:
            text = subprocess.run(["ss", flag], capture_output=True, text=True, timeout=20).stdout
        except (OSError, subprocess.SubprocessError):
            return []
        for line in text.splitlines():
            cols = line.split()
            if len(cols) < 4 or not {int(x) for x in re.findall(r"pid=(\d+)", line)} & pids:
                continue
            addr = cols[3]
            if not addr.startswith(("127.", "[::1]", "::1", "[::ffff:127.")):
                out.append(f"{flag[1]} {addr}")
    return out


def emergency_stop(why: str, *, by: str = "an emergency stop") -> dict:
    """Stop every running member of every run, write the flag, alert.

    Only a member found running is stopped and marked, with ``by`` as who
    stopped it: :data:`wave.STOPPED_BY_THE_HOST_GUARD` for the envelope,
    whose members :func:`clear_stop` resumes; any other name (a person's or
    the orchestrator's brake, a security check) holds its members until a
    person resumes them one by one. A member that had already ended is left
    as it was: marking it made every stage wait on a stop that clearing the
    flag never lifted (2026-12-06)."""
    stopped = {}
    for run in wave.runs():
        got = wave.stop(run, by=by, only_running=True)["stopped"]
        if got:
            stopped[run] = got
        wave.record(run, "emergency_stop", why=why)
    try:
        slice_name = wave.settings()["slice"]
        _systemctl("stop", slice_name)
    except (OSError, subprocess.SubprocessError):
        pass
    flag = _flag()
    flag.parent.mkdir(parents=True, exist_ok=True)
    flag.write_text(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} {why}\n")
    # The per-model caps settle a stop before they judge again, and only a
    # held pass used to record one -- so a stop cleared before the next tick
    # left nothing to settle and its stalls were judged. The brake records it.
    from . import capacity
    capacity.record_stop(_now())
    _attention("security_alert", "Swarm stopped", why)
    return {"stopped": stopped, "why": why}


_AFTER_A_HOST_STOP = (
    "Your session was ended by the host guard's emergency stop (the host "
    "left its load or memory envelope), not by a review of your work. Go on "
    "where you stopped.")

_AFTER_A_REBOOT = (
    "The host rebooted while your session was running, so it was ended by "
    "the machine going down, not by a review of your work. Your worktree "
    "and every commit on your branch are intact. Go on where you stopped.")


def _boot_epoch() -> float | None:
    """When this machine booted, from the product's one reader of it.

    A seam, so a case can state the boot moment it is about instead of
    measuring the host it runs on (``proc_identity.boot_epoch``).
    """
    from .. import proc_identity
    return proc_identity.boot_epoch()


def _launched_before_boot(a: dict, boot: float) -> bool:
    """Whether the member's session was launched BEFORE the host booted.

    A reboot can only cut a session that was running when the machine went
    down, and that session began in the previous boot. A member launched in
    THIS boot was not ended by it, however old its log reads: an old mtime
    alone is not that evidence (a log can be backdated or copied, and on a
    host booted minutes ago every log from before the boot is "older" than
    it -- measured on a freshly started CI runner, where a member killed in
    this boot was resumed as a reboot victim instead of being named ended).

    ``started`` is the wall-clock moment ``wave._launch`` records. A record
    without a readable one answers False, the direction that resumes nobody,
    for the same reason as :func:`_log_stopped_before_boot`.
    """
    started = a.get("started")
    if isinstance(started, bool) or not isinstance(started, (int, float)):
        return False
    return float(started) < boot


def _log_stopped_before_boot(a: dict, boot: float) -> bool:
    """Whether the member's log stopped growing before the host booted.

    The evidence that separates an ending the reboot caused from one the
    member chose: nothing was written after the machine came back, so nothing
    ran after it. A log that cannot be stat'ed is NOT evidence of that -- it
    answers False, and the member keeps whatever its stage would have done.

    False is the answer that resumes NOBODY, and that is the point: this
    decision spends a member's error-resume budget and starts work in its
    worktree, so it needs positive evidence, never the absence of a reading.
    A log that is gone, or a record that names no ``log`` at all, is not a
    reading; answering True there would start a member on nothing.

    The case ``test_a_member_whose_log_cannot_be_read_is_not_resumed`` pins
    this direction at the tick: with the member's log deleted it must not be
    resumed, so a mutant that flips this ``return`` is killed.
    """
    try:
        log = Path(a["log"])
        if log.stat().st_mtime >= boot:
            return False               # the cheap reading first: no parse of a live-era log
        if wave._last_result(log):
            # The session wrote its closing result line: it ENDED, it was not
            # cut. Its stage owns that ending; a resume here would give a
            # finished member new work.
            return False
        return True
    except (OSError, KeyError, TypeError):
        return False


def _resume_after_a_reboot(st: dict) -> list[dict]:
    """Resume ONCE the members a host reboot ended, and say so per member.

    The case (measured 2026-12-08): the host went down and seven members --
    four integrators, a lander and two arms -- stood "ended" with no
    ``<tid>.final``, so every stage waiting on them waited for ever, and
    each was resumed by hand. The tick resumed members only after its OWN
    emergency stop (``clear_stop``), and a reboot writes no stop mark at all:
    the processes are simply gone.

    A member counts when all five hold:
      * its run is one this tick drives (``state["driven"]``) -- a root may
        hold runs another tool started, whose members are not ours to resume;
      * its process is gone (``wave.member_alive`` false);
      * it was launched BEFORE this boot (``_launched_before_boot``): a
        session started in this boot was not cut by it;
      * its log stopped growing BEFORE this boot and holds no closing
        ``result`` line -- the session was cut, not finished
        (``_log_stopped_before_boot``);
      * it is neither final nor held (a held member waits on a person, and a
        hold marker is that person's business -- ``wave.HOLD_MARKERS``).

    A member a person stopped is refused by ``wave.resume`` itself, which is
    the one place that decides it; this function does not restate the rule,
    it goes through the one resume path (``via_queue``, as ``clear_stop``
    does) so the caps and the host's room decide when it launches.

    ONCE is what ``st["resumed_after_boot"]`` keeps: one entry per member,
    stamped with the boot it was resumed after, so a second tick in the same
    boot does not resume it again, and a member that ended again after the
    NEXT boot is new work for that boot. A member the boot did not end is not
    in it at all. The record lives in the tick's own state, next to the
    holds, so restarting the tick service does not lose it.

    ``st`` is the pass's OWN state object, not a fresh ``_load``: the tick
    reads it once, changes it through the pass and saves it at the end
    (``_save(st)`` just before this call), and a second read here would be
    the store-damage case F7 measured -- one pass writing over what another
    reader had already quarantined.
    """
    boot = _boot_epoch()
    if boot is None:
        return []                      # no boot moment to judge by: nothing is claimed
    done = dict(st.get("resumed_after_boot") or {})
    out: list[dict] = []
    changed = False
    for run in wave.runs():
        try:
            state = wave.load_state(run)
        except wave.WaveError:
            continue
        if state.get("driven") is not True:
            continue                   # not this tick's run to resume
        d = wave.run_dir(run)
        for tid, a in state["agents"].items():
            key = f"{run}/{tid}"
            mark = done.get(key) or {}
            if mark.get("boot") == boot:
                # Resumed after THIS boot already -- whether it launched then
                # or was queued and launched a tick later. The record is the
                # once, so it is compared on the boot ALONE: the stamped time
                # and the member's ``started`` cannot be compared (a queued
                # entry is stamped before its launch, so ``started`` is always
                # the newer of the two -- and the comparison then resumed a
                # member it had just resumed, once a minute).
                continue
            if wave.member_alive(a) or (d / f"{tid}.final").exists():
                continue               # running, or its stage is done with it
            if any((d / f"{tid}.{h}").exists() for h in wave.HOLD_MARKERS):
                continue               # held for a person, not for the tick
            if not _launched_before_boot(a, boot):
                continue               # launched in this boot: this boot cannot have cut it
            if not _log_stopped_before_boot(a, boot):
                continue               # it ended after the boot: not the reboot's doing
            try:
                got = wave.resume(run, tid, _AFTER_A_REBOOT, via_queue=True)
            except (wave.WaveError, OSError) as exc:
                out.append({"run": run, "id": tid, "resumed": False,
                            "error": f"{type(exc).__name__}: {str(exc)[:160]}"})
                continue
            out.append(got)
            if not (got.get("resumed") or got.get("queued")):
                # Refused, and by the rules rather than by this tick: a member
                # a person stopped (``wave.resume``'s decision, not restated
                # here) or one that started meanwhile. Said, never recorded as
                # this boot's resume -- the record is what makes it ONCE, and
                # a refusal is not a resume.
                continue
            # Recorded even when ``resume`` only queued it (``resumed: False``,
            # ``queued: True``): the request IS the once, and a second tick
            # that asked again would put the same member on the queue twice.
            done[key] = {"boot": boot, "at": _now(),
                         "why": str(got.get("why") or "resumed")[:200]}
            changed = True
            wave.record(run, "resumed_after_reboot", tid,
                        why=str(got.get("why") or "")[:200],
                        boot=round(boot))
    if changed:
        st["resumed_after_boot"] = done
        _save(st)
    return out


def _release_lost_holds() -> None:
    """Lift the lost-holds mark (``_lost_holds``) on a person's decision.

    The mark refuses every start until the holds it stood for would have
    expired; the notice names ``clear-stop`` as the way to end it sooner, once
    a person has looked at the kept bytes. It goes through the tick's own
    reader and writer (``_load`` quarantines a store that does not parse, and
    ``_save`` is atomic) and leaves ``model_holds`` alone: the holds the store
    does know still stand. A release that cannot be written says nothing.
    """
    try:
        st = _load()
    except _CannotRecord:
        return
    if not st.get(_HOLDS_UNKNOWN):
        return
    st.pop(_HOLDS_UNKNOWN, None)
    st.pop(_HOLDS_UNKNOWN_SINCE, None)
    try:
        _save(st)
    except _CannotRecord:
        return
    _attention("session_state", "Swarm hold store: lost holds released by a person",
               "the mark that refused every start after the hold store was "
               "damaged was lifted by clear-stop; a model that still fails "
               "re-earns its hold from its members' own endings")


def clear_stop() -> dict:
    """Remove the flag a stop wrote (a person's decision), and queue the
    resume of every member the host guard stopped.

    ``{"cleared": bool, "resumed": [...]}``: ``cleared`` True when a flag
    was there, ``resumed`` one answer of ``wave.resume`` per member whose
    stop mark is the host guard's and still holds. The resume goes through
    the queue (``via_queue``), so the tick's drain launches the members under
    the caps and the host's room in the queue's order, instead of all of
    them now. A member someone else stopped -- a person, a security check --
    keeps its stop."""
    try:
        _flag().unlink()
        cleared = True
    except FileNotFoundError:
        cleared = False
    _release_lost_holds()
    resumed = []
    for run in wave.runs():
        try:
            agents = wave.load_state(run)["agents"]
        except wave.WaveError:
            continue
        for tid, a in agents.items():
            mark = a.get("stopped") or {}
            if (mark.get("by") != wave.STOPPED_BY_THE_HOST_GUARD
                    or not wave.stopped_by_a_person(run, tid)):
                continue
            if (wave.run_dir(run) / f"{tid}.final").exists():
                continue          # its stage is done with it: nothing to go on with
            try:
                resumed.append(wave.resume(run, tid, _AFTER_A_HOST_STOP,
                                           after_stop=True, via_queue=True))
            except (wave.WaveError, OSError) as exc:
                resumed.append({"run": run, "id": tid, "resumed": False,
                                "error": f"{type(exc).__name__}: {str(exc)[:160]}"})
    return {"cleared": cleared, "resumed": resumed}


def _honeytoken() -> dict:
    """This tick's slice of the honeytoken scan: once an hour, and it holds.

    Input: none -- the interval, the clock, the slice and the scan's state are
    the product's own. Output: ``{"ran": bool, "held": bool, "hits": n,
    "complete": bool, "why": str}``; ``ran`` False when the last COMPLETED scan
    is younger than the interval, so an hourly duty costs one ``stat`` per
    tick instead of a walk over every member log.

    The tick cannot spend the pass inside its own pass. Measured 2026-12-05:
    the first full scan over the operator's 21.5 GB did not finish in 1200 s,
    and this call runs it inside the tick -- the swarm would have been stopped
    for longer than the hour the scan is charged with. So each tick reads one
    SLICE (``honeytoken_slice_s`` / ``honeytoken_slice_bytes``), which stops
    where it got to and leaves the resume point on disk, and an unfinished
    pass HOLDS: this tick starts nothing.

    The hold is the fail-closed side, and it is not the emergency stop. A
    slice that did not reach the end has NOT shown the tree clean, so nothing
    starts until some later tick's slice does -- the same rule an unreadable
    place already followed. ``mark_run`` is called only when a pass COMPLETED,
    so the hourly gate does not park an unfinished pass for an hour: the next
    tick continues it.

    A hit holds every wave, and that IS the emergency stop. It is not a
    warning: the honeytoken exists only in the credential store, so a copy of
    it in a member log, a scratch directory, a ``wave/*`` object, a lander's
    PR body or a session log was put there by something that read the store
    and printed what it read -- which is a real key leaking by the same route
    on the next pass. The command ``delfin-agent security honeytoken scan``
    reports without holding, because a person asking is not a machine that
    must stop.
    """
    from delfin.agent import honeytoken as _ht
    try:
        lim = _limits()
        if not _ht.due(interval_s=float(lim["honeytoken_interval_s"])):
            return {"ran": False}
        result = _ht.scan(max_seconds=float(lim["honeytoken_slice_s"]),
                          max_bytes=int(lim["honeytoken_slice_bytes"]))
        out = {"ran": True, "held": False, "complete": True,
               "hits": len(result.get("hits") or []), "why": ""}
        # A place the scan could not read is not a clean place. `alarm` holds
        # on a hit (an emergency stop and its flag). A sweep that answered
        # "not searched" -- or a pass that did not finish -- holds too, but it
        # is NOT the emergency stop: this tick starts nothing, and the scan
        # does not count as the hour's scan (no mark_run), so every following
        # tick takes another slice and holds again until a pass completes. A
        # security pass that reports clean because its git call failed is
        # worse than one that never ran. The alarm is inside the try: an
        # emergency stop that raises leaves the hit in the scan's own state,
        # so the next pass still has it.
        alarm = _ht.alarm(result)
        out["held"] = bool(alarm.get("held"))
        out["why"] = alarm.get("why", "")
        out["errors"] = dict(result.get("errors") or {})
        out["complete"] = bool(result.get("complete", True))
        out["unread"] = dict(result.get("unread") or {})
        out["bytes_read"] = int(result.get("bytes_read") or 0)
        out["resumed"] = bool(result.get("resumed"))
        if out["errors"] or not out["complete"]:
            out["held"] = True
            # Silent only for a slice that took over a pass ALREADY under way
            # and read something: that is the many-slice case by design, and
            # one attention item per slice put 43 notifications on a person's
            # inbox for a single 21.5 GB first pass (measured 2026-12-06),
            # which teaches them to ignore the one that matters. The slice
            # that BEGAN the pass is announced (a person must learn the hold
            # when it starts), and so is a slice that read nothing at all (a
            # stall, not progress). An error is announced always.
            quiet = (not out["errors"] and bool(result.get("resumed"))
                     and out["bytes_read"] > 0)
            if out["errors"]:
                detail = ("the honeytoken scan could not search every place: "
                          + "; ".join(f"{k}: {v}" for k, v in
                                      sorted(out["errors"].items())))
            else:
                # Not an error: a slice that ended before the pass did. Said
                # as what it is, so a person reading the tick sees progress
                # and not a failure.
                detail = (f"the honeytoken scan read {out['bytes_read']} byte(s) "
                          f"this tick and did not finish (unread: "
                          + ", ".join(f"{k} {v} file(s)" for k, v in
                                      sorted(out["unread"].items()))
                          + "); the next tick continues from there")
            out["why"] = ((out["why"] + "; ") if out["why"] else "") + detail[:600]
            if not quiet:
                _attention("session_state",
                           "Honeytoken scan incomplete: no member starts until a "
                           "scan completes", out["why"])
        else:
            _ht.mark_run()
    except Exception as exc:
        # A scan that cannot run holds this tick and is not marked as run, so
        # the next tick tries again; a person is told, once per failing tick.
        why = f"{type(exc).__name__}: {str(exc)[:160]}"
        _attention("session_state",
                   "Honeytoken scan failed: no member starts until it runs",
                   why)
        return {"ran": True, "held": True, "complete": False, "error": why,
                "why": "the honeytoken scan could not run: " + why}
    return out


def tick(*, start_tasks: bool = True) -> dict:
    """One pass; returns what it did and saw. One pass at a time: while
    another runs (the service's, one run by hand), this one returns
    ``{"busy": True}`` at once and does nothing."""
    with wave._flock(wave.root() / ".tick.lock", wait=False) as mine:
        if not mine:
            return {"runs": {}, "stopped": None, "busy": True}
        try:
            return _tick(start_tasks)
        except _CannotRecord as exc:
            # A pass that cannot record what it decided (a full disk, a root
            # gone read-only) says so and changes nothing further. Escaping
            # here ended the caller's pass with no word to a person -- the
            # field case (2026-12-07) was a full disk nobody heard about. Only
            # THIS failure: every other ``OSError`` of the pass is a real
            # fault and reaches the loop's ``tick failed:`` line.
            why = f"the pass could not record its state: {exc}"
            _attention("session_state",
                       "Swarm tick could not record its state: nothing starts "
                       "until the disk has room", why)
            return {"runs": {}, "stopped": None, "busy": False,
                    "held": why,
                    "error": f"{exc.__class__.__name__}: {exc}"}


def _tick(start_tasks: bool) -> dict:
    did: dict = {"runs": {}, "stopped": None}
    # A real run's HOME and code copies that a killed harness left behind.
    swept = wave._sweep_real_runs()
    if swept:
        did["swept"] = swept
    st = _load()
    if _STORE_NOTE:
        # F7: the damage _load found is REPEATED in the tick's own report, not
        # only in the security-event ring. The store it read was moved aside,
        # so this tick starts from an empty state -- and a person reading what
        # the tick did must see that the holds it carried are unknown.
        did["hold_store"] = _STORE_NOTE
    lim = _limits()
    if st.get(_HOLDS_UNKNOWN) and not isinstance(st.get(_HOLDS_UNKNOWN_SINCE),
                                                   (int, float)):
        st[_HOLDS_UNKNOWN_SINCE] = _now()   # a mark from before the clock
    if st.get(_HOLDS_UNKNOWN) and _lost_holds_expired(st, lim):
        st.pop(_HOLDS_UNKNOWN, None)
        st.pop(_HOLDS_UNKNOWN_SINCE, None)
        _save(st)
        did["hold_store"] = ("the holds lost to a quarantine have all expired "
                             "and are rebuilt from the members' results; "
                             "starts resume")
    flag = _flag()
    # F7: a hold store that cannot be read is not "no holds". The tick says
    # so once per episode (a marker beside the damaged file, cleared when
    # the store reads again), and still runs every safety check below --
    # the envelope, the loopback and the honeytoken scan do not depend on
    # the store, and a tick that cannot read the holds must not stop
    # protecting the host. Starts stay refused: ``wave.start`` gates every
    # pick through ``held_by_mass_failure``, which answers
    # ``hold-store-unreadable`` while the store cannot be read.
    unreadable_marker = wave.root() / ".guard-unreadable"
    # F7: "unreadable" means the store is still unreadable AFTER this tick's
    # own pass. ``_load`` quarantines a damaged store on the way in, so by the
    # time this line runs the file is absent and ``store_unreadable()`` is
    # False -- measured 2026-12-08: with only that test, the announcement came
    # on the SECOND interval and episode 2 (after a repair) was doubly late.
    # A quarantine this tick performed IS the episode, so ``_STORE_NOTE``
    # counts as unreadable here; the marker then keeps the next interval
    # silent until the store reads again.
    store_is_unreadable = bool(_STORE_NOTE) or store_unreadable()
    if store_is_unreadable:
        if not unreadable_marker.exists():
            _attention("session_state", "Swarm hold store damaged: starts "
                       "refused while its holds are unknown",
                       "the tick's .guard.json could not be read and was "
                       "moved aside (.guard.json.* beside it); the holds it "
                       "carried are unknown, so wave.start refuses every "
                       "model. Starts resume by themselves once those holds "
                       "would have expired (about an hour); to resume now, "
                       "run `delfin-agent swarm wave clear-stop` or "
                       "delete .guard.json in the waves root")
            try:
                unreadable_marker.write_text(
                    time.strftime("%Y-%m-%dT%H:%M:%S"))
            except OSError:
                pass
    else:
        if unreadable_marker.exists():
            try:
                unreadable_marker.unlink()
            except OSError:
                pass
    if flag.exists():
        for run in wave.runs():
            did["runs"][run] = {"events": wave.observe(run)}
        did["held"] = flag.read_text().strip()
        if _STORE_NOTE:
            # The store was moved aside above; without this write the next
            # tick finds no file and the door reads "nothing is held". Before
            # the capacity pass, which sweeps the members' logs: a tick
            # interrupted there must not leave the store unwritten.
            _save(st)
        # Said, not left blank: a pass that judged nothing on purpose has to
        # be distinguishable from one with nothing to judge. The rule itself
        # is ``capacity.held`` -- the same one ``decide`` refuses on -- so the
        # tick's answer and the decision's cannot disagree about whether this
        # swarm is stopped.
        did["capacity"] = _capacity_it(members=[], outside="")
        return did
    why = outside_envelope()
    members = wave.live_members()
    trees = {f"{m['run']}/{m['id']}:{m['pid']}": _children(int(m["pid"])) for m in members}
    # Sampled on every tick, so the tick that decides a stop has the CPU the
    # swarm and the host used over the interval just before it.
    share = own_cpu_share(st, trees)
    st["outside"] = (st.get("outside", 0) + 1) if why else 0
    if _STORE_NOTE and why:
        # The store this pass read was damaged, so how many ticks the host
        # had already been outside is unknown -- not zero. Counting from zero
        # let a store torn on every pass hold a stop off for ever (measured
        # 2026-12-06: four consecutive ticks outside, never stopped). A host
        # outside NOW has had its second chance; the share sparing below
        # still applies.
        st["outside"] = max(st["outside"], 2)
    if not why:
        st.pop("host_busy", None)
    if st["outside"] >= 2:
        spared = _spared_by_share(why, share, lim)
        if not spared:
            st.pop("host_busy", None)
            did["stopped"] = emergency_stop(f"the host left the envelope on two ticks: {why}",
                                            by=wave.STOPPED_BY_THE_HOST_GUARD)
            _save(st)
            return did
        # Said once per episode, not every tick: the item stays until the
        # host is back inside the envelope.
        if not st.get("host_busy"):
            _attention("session_state", "Swarm host busy with other work: not stopped",
                       spared)
            st["host_busy"] = {"since": _now(), "why": spared}
        did["host_busy"] = spared
    mine: set = set()
    for pids in trees.values():
        mine |= pids
    loud = listeners_beyond_loopback(mine) if mine else []
    if loud:
        did["stopped"] = emergency_stop("a member's process listens beyond the loopback: "
                                        + "; ".join(loud[:3]),
                                        by="the loopback check")
        _save(st)
        return did
    # The member join, resolved at most ONCE for both decisions below: the
    # swarm-wide size and the per-model caps read the same
    # ``(run, member) -> {...}``, and each resolved it on its own (measured
    # 2026-12-06: FOUR resolutions of the join in one tick, one state read per
    # run each). The reader is lazy, so a tick where both decisions wait -- or
    # both settings are off -- reads nothing for it.
    #
    # A join that cannot be read is UNKNOWN, not empty: the walk runs inside
    # the decision that first asks, within that decision's own ``try``, so a
    # state file that will not parse costs a decision and never the tick's
    # start, stop and hold work.
    from . import autoscale as _autoscale
    members_index = _autoscale.shared_index()
    did["autoscale"] = _size_it(lim, members, why, index=members_index)
    # The honeytoken scan, at most once an hour (``due`` is one stat when it
    # is not time). A hit is a credential that left the store into a record a
    # person or a stranger can read, which is the invariant this whole
    # package is about -- so it holds every wave, through the same stop the
    # envelope and the loopback check use, rather than only reporting.
    did["honeytoken"] = _honeytoken()
    if did["honeytoken"].get("held"):
        # Nothing is started in the tick that found a hit. ``emergency_stop``
        # has already stopped the live members and written the flag the NEXT
        # tick refuses on, but this tick would otherwise go on to drain
        # resumes, start queued tasks and advance stages -- launching new
        # members under an emergency stop, in the same pass that declared it
        # (measured 2026-12-05: a hit tick started a queued task).
        _save(st)
        return did
    # The per-model caps, decided from the same evidence and in the same
    # pass: ``start`` reads them when it picks the next task, so a decision
    # is a size for the models it names and not a number in a file.
    did["capacity"] = _capacity_it(members, why, index=members_index)
    # The model holds are computed BEFORE any start this tick does: a hold
    # the last tick's failures earned must gate this tick's launches, and the
    # holds live in the tick's state, so a restarted tick inherits them.
    # The member scan, ONE parse+stat per member for the whole pass: the
    # holds read it, and so does the stall reader below (the two used to
    # parse every log on their own).
    member_rows = _member_scan(_now())
    did["model_holds"] = _holds(st, _now(), rows=member_rows)
    _save(st)                    # the starter reads the holds from disk
    # A host that went down under a member writes no stop mark: its processes
    # are simply gone. Asked BEFORE the drain, so the resume it puts on the
    # queue launches in this same pass and the stage waiting on that member
    # waits one tick, not one tick per member. ONCE per member per boot.
    did["reboot_resumes"] = _resume_after_a_reboot(st)
    # Queued resumes launch before and between the runs' start loops: a
    # resume waiting for room under the caps is the end of an existing
    # member's work and outranks a fresh start of a queued task for the
    # same place; otherwise the freed place went to the next run's start
    # loop and the queued resume waited behind a younger task (2026-12-01).
    did["resumes"] = []
    for run in wave.runs_oldest_first():
        rd: dict = {}
        try:
            did["resumes"] += wave.drain_resumes()
        except Exception as exc:                  # a drain that cannot run is said
            did["resumes"].append({"error": f"{type(exc).__name__}: {str(exc)[:160]}"})
        state = wave.load_state(run)
        # Only a run started through this interface (wave_start sets it) is
        # driven: the root may hold runs another tool started, and their
        # queued tasks are not this tick's to launch.
        if start_tasks and state.get("driven") is True:
            try:
                tasks = json.loads((wave.run_dir(run) / "tasks.json").read_text())
                waiting = [t for t in tasks if t["id"] not in state["agents"]]
                if waiting:
                    rd["started"] = wave.start(run, tasks, state.get("repo") or ".", wait=False)["started"]
            except (OSError, ValueError, wave.WaveError, subprocess.CalledProcessError) as exc:
                rd["start_error"] = str(exc)[:300]
        if state.get("stages"):
            try:
                rd["stage"] = stages.advance(run)
            except wave.WaveError as exc:
                rd["stage_error"] = str(exc)[:300]
            except (OSError, subprocess.CalledProcessError) as exc:
                if isinstance(exc, _CannotRecord):
                    raise
                # One run's stage that cannot complete is that run's, never
                # the pass's: a ``CalledProcessError`` from a git refusal (a
                # member worktree whose branch already existed) escaped
                # ``tick``, so every later run of the pass got no stage and no
                # word (measured 2026-12-06).
                rd["stage_error"] = f"{type(exc).__name__}: {str(exc)[:280]}"
                wave.record(run, "stage_failed", why=rd["stage_error"][:280])
        ev = wave.observe(run)
        rd["events"] = ev
        for e in ev:
            # "silent" is NOT alerted here any more: find_stalls below owns
            # every stall and deduplicates it, and alerting the same quiet
            # member from both paths sent it twice per tick. The event is
            # still recorded in the run's log by observe.
            if e["kind"] == "traceback":
                _attention("session_state", f"Swarm {run}/{e['id']}: {e['kind']}",
                           json.dumps({k: v for k, v in e.items() if k not in ("t", "run")}))
        did["runs"][run] = rd
    found = find_stalls(lim, scan={f"{r['run']}/{r['id']}": r for r in member_rows})
    # Called every tick, not only when something is stalled: the call is what
    # forgets the stalls that have cleared, and the tick where the last one
    # clears is the only tick that can forget it. Under `if found:` that tick
    # was skipped, so a member that stalled, recovered and stalled again was
    # never reported the second time -- its key stayed in the state and
    # deduplicated it forever.
    did["stalls"] = raise_stalls(found, st.setdefault("stalls", {}))
    did["friction"] = _ledger(lim)
    did["rework"] = _rework_wave_starts()
    _save(st)
    return did


def _rework_wave_starts() -> list[dict]:
    """Start the rework wave a recorded REWORK verdict asks for, once.

    The tick is the consumer that makes the operator's recipe automatic: a
    review-findings record under ``<waves_root>/reviews/`` whose verdicts
    hold a REWORK starts its wave on the tick that notices it, and a
    second tick starts nothing more (``rework.start_from_record`` is
    idempotent -- the attempt count it already recorded answers "started").
    A rework that cannot be composed is reported, never raised: a record
    with a bad shape must not stop the tick's other work.
    """
    from . import rework
    started: list[dict] = []
    try:
        pending = rework.pending_verdicts()
    except Exception as exc:  # noqa: BLE001 -- the tick's other work goes on
        return [{"error": f"review records unreadable: {str(exc)[:200]}"}]
    if not pending:
        return started
    try:
        repo = rework.tick_repo()
    except rework.RecordError as exc:
        return [{"pr": rec.get("pr"), "error": str(exc)[:200]} for rec in pending]
    for rec in pending:
        try:
            started.append(rework.start_from_record(
                rework._rework_run(rec["pr"]), rec, repo=repo))
        except Exception as exc:  # noqa: BLE001 -- one record never stops the tick
            started.append({"pr": rec.get("pr") if isinstance(rec, dict) else None,
                            "error": str(exc)[:200]})
    return started


def _size_it(lim: dict, members: list[dict], outside: str = "",
             index=None) -> dict:
    """Decide how many members may be live, from what they measured.

    Called once per tick, after the envelope: the decision's only inputs are
    the members' own turn records, the host the guard just read, and the
    limits the person set. It never overrides the guard -- while the host is
    outside the envelope the size is held, and a stop (the flag, checked above)
    returns before this is reached. Off by default; with
    ``agent.swarm.autoscale`` unset this is one dict and no work.
    ``index`` is the tick's once-only member-join reader, shared with the
    per-model decision; a join it cannot read raises inside the ``try`` here,
    so this decision answers ``error`` like any other failure.
    """
    from . import autoscale
    try:
        return autoscale.step(lim, outside=outside,
                              live=members, host=host_readings(), now=_now(),
                              index=index)
    except Exception as exc:      # a size must never stop the tick's real work
        return {"decision": "error", "error": f"{type(exc).__name__}: {str(exc)[:160]}"}


def _capacity_it(members: list[dict], outside: str = "",
                 index=None) -> dict:
    """Decide each model's cap from what that model's members measured.

    Called once per tick beside the swarm-wide size, on the same evidence and
    with the same guarantee: a decision must never stop the tick's real work.
    While the host is outside the envelope the caps are held -- a smaller
    swarm is not the answer to a host problem, and lowering them there would
    charge the models for the host's load. With ``agent.swarm.capacity``
    unset this is one dict and no work. ``index`` is the tick's once-only
    member-join reader; a join it cannot read raises inside the ``try`` here,
    so this answers ``error`` instead of capping on a join it never read.
    """
    if outside:
        return {"decision": "hold", "why": f"the host is outside the envelope ({outside})"}
    from . import capacity
    try:
        return capacity.decide(live=members, now=_now(), index=index)
    except Exception as exc:
        return {"decision": "error", "error": f"{type(exc).__name__}: {str(exc)[:160]}"}


def _ledger(lim: dict) -> dict:
    """Count what the members ran into, once per tick, cheaply.

    ``friction.sweep`` reads each member log from the byte the last sweep
    stopped at, so a tick over a full waves root costs a stat per log plus
    the bytes written since the last one; the grouped report is rewritten
    at most every ``friction_report_min`` minutes (it re-reads the whole
    ledger, and per-model rates do not move every minute). The age that
    decides it is the report file's own mtime, not a counter in the tick's
    state: a report that stopped being rewritten because the root went
    quiet still has to catch up, and a restarted tick inherits the truth
    from disk. A ledger that cannot be written (a full root, a locked file)
    is said in the tick's line and tried again next tick -- the count is the
    point, not the alert."""
    try:
        out = friction.sweep()
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {str(exc)[:160]}"}
    every = float(lim["friction_report_min"]) * 60
    report = wave.root() / "friction.json"
    try:
        age = _now() - report.stat().st_mtime
    except OSError:
        age = every + 1.0                             # never written
    if age >= every:
        try:
            out["report"] = friction.write_report()["records"]
        except Exception as exc:
            out["report_error"] = str(exc)[:160]
    return out


# -- stalls ---------------------------------------------------------------------------

#: The events ``stages.advance`` writes when it DECIDES to stop working a
#: member until a person looks: a lander's self-check that keeps finding (or
#: keeps failing), and a final mark the land hold refused. Both are the
#: stage's own words, so the tick reads them rather than re-deriving the
#: counts that produced them.
_STAGE_HOLD_EVENTS = ("land_selfcheck_held", "land_final_held")

#: The ``<tid>.<mark>`` markers that say a STEP the stage took about a member:
#: ``asked``, ``realrun``, ``dirty_resumed`` … All of them are read together to
#: decide whether the stage's order has a step left, and every name of
#: ``wave.HOLD_MARKERS`` is in this tuple -- a hold is a step the stage stopped
#: at, not "the stage did nothing". ``tests/test_every_recorded_stall_shape_is
#: _found_in_one_tick.py`` holds the two together, so a hold added to
#: ``wave.HOLD_MARKERS`` fails a test here instead of being reported as an
#: unnamed ending.
#:
#: Not every marker ``stages.advance`` writes belongs here, and the ones that do
#: not are read on their own path instead: ``.final`` (a done member, skipped
#: above), ``.realrun_running`` (the real-run branch, above), and the
#: land-test bookkeeping ``.landtest_served`` / ``.landtest_remeasured``, which
#: are written only beside a ``.landtest_done``/``.landtest_seen`` that is in
#: this tuple. They are left out rather than given a row that would answer
#: "silent": a member with one of them still raises the unnamed ending, which is
#: the side to err on.
_STAGE_MARKS = ("asked", "realrun", "realrun_read_pending", "realrun_refused",
                "dirty", "dirty_resumed", "deliverable_asked", "no_deliverable",
                "empty_resumed", "integrator_empty", "error_resumes",
                "start_retried", "start_failed", "endpoint_failed",
                "landtest_asked", "landtest_running", "landtest_done",
                "landtest_failed", "landtest_seen")

#: The ``(kind, id)`` of one run's events, in the order they were written. One
#: parse per run, shared by every member whose question is "what did the stage
#: do with me LAST" -- the event log is the stage's own record, and asking it
#: is what tells a hold the stage decided from a marker nobody continued.
def _event_stream(run: str) -> list[tuple[str, str]] | None:
    """``[(kind, member)]`` from the run's ``events.jsonl``, oldest first.

    ``[]`` when the run has no event log at all -- normal for a run another
    tool started or one whose stages are off, and silence is the answer those
    runs already get. ``None`` when the log is THERE and cannot be read: that
    is a state the tick cannot judge, and answering it with silence would be
    the miss this reader exists to end, so the caller says so instead.

    A LINE that cannot be parsed is skipped, never guessed at: the log is
    append-only and torn by a kill at most on its last line.
    """
    try:
        lines = wave._events_path(run).read_text(errors="replace").splitlines()
    except FileNotFoundError:
        return []
    except OSError:
        return None
    out = []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        try:
            e = json.loads(line)
        except ValueError:
            continue
        if isinstance(e, dict):
            out.append((str(e.get("kind") or ""), str(e.get("id") or "")))
    return out


#: The event ``stages.advance`` writes the moment it starts a member's session
#: again -- one line, whatever the reason (``resume``, ``_launch_resume``).
_RESUME_EVENT = "resumed"


def _held_by_its_stage(stream: list[tuple[str, str]], tid: str) -> str:
    """``""`` when the stage acted on the member and may act again; otherwise
    the reason it cannot, read from the stage's own record.

    Two kinds of hold are the stage's DECISION, and both have a way out that
    is a person's: ``land_selfcheck_held`` (a lander whose bundle carries
    blocking findings ``MAX_RESUMES`` times, or whose duty keeps dying) and
    ``land_final_held`` (a final mark the land hold refused). Every later
    start of the member -- ``resumed`` -- is the stage's "and now it has a
    next step again", so a hold with a resume after it is spent. Only the
    LAST event decides: a member held twice and resumed between is not held.
    """
    for i in range(len(stream) - 1, -1, -1):
        kind, who = stream[i]
        if who != tid:
            continue
        if kind in _STAGE_HOLD_EVENTS:
            return (f"its stage held it ({kind}) and nothing started it again: a "
                    "person decides")
        if kind == _RESUME_EVENT:
            return ""                       # the stage started it again after that
    return ""


def _has_next_step(tid: str, d: Path, marks: set, res: dict) -> str:
    """``""`` when the stage still has something to do with an ENDED member,
    otherwise why it has not.

    ``stages.advance`` walks every ending through one ordered list, and each
    branch of it is a step: the endpoint-error resumes, the ask for real runs,
    the dirty / deliverable / self-check resumes, the real run, the self-check
    duty, the final mark. A MARKER says a step was taken, not that no step is
    left -- ``<tid>.asked`` means "asked for its real runs", and the real run,
    the self-check and the final mark are still ahead of it. The stage abandons
    a member exactly where a branch has nothing left to give:

    * no result line at all (the session was killed): resumed up to
      ``MAX_ERROR_RESUMES``, then ``start_retried`` once and ``start_failed``;
    * ended ``error`` with nothing answered (no tool call: the first request
      died): the same error-resume budget, then ``endpoint_failed``;
    * ended unanswered (``empty``/``max_tokens``) without its report: resume
      once, then ``no_deliverable``;
    * an integrator whose branch is 0 commits ahead while its arms have
      commits: resume once (``empty_resumed``), then recorded and marked final;
    * dirty: resume once (``dirty_resumed``), then ``dirty`` and held;
    * anything else: the stage asks for its real runs (``asked``), runs them
      (``realrun``), measures a lander's HEAD (the land's self-check) and marks
      it final -- a step every one of those markers leaves room for.

    Markers are read only where the stage's own order reads them, and
    ``stop_reason``/``tool_calls`` from the member's last result line, which is
    how the stage decides which branch of that order an ending takes. A run
    without its log (a root whose logs were collected away) answers "" -- the
    step cannot be shown to be spent, and a false alarm on a member the stage
    is still working on is worse than a late one.
    """
    if "start_failed" in marks or "endpoint_failed" in marks:
        return f"held as {'start-failed' if 'start_failed' in marks else 'endpoint-failed'}"
    if "no_deliverable" in marks or "empty_resumed" in marks:
        return "held after its one resume"      # no_deliverable / integrator-empty
    if "dirty_resumed" in marks:
        return "held as dirty after its one dirty resume"
    # A run whose log was collected away cannot be shown to have a step left,
    # so it answers "" (a late report beats a false alarm). A stat answers the
    # same question as the read that used to sit here: the log's CONTENT was
    # never looked at, and reading it re-read every ended, marked member's
    # whole log once a minute for nothing (50 MB measured at 0.10 s per tick
    # against the base's 0.001 s).
    try:
        (d / f"{tid}.log").stat()
    except OSError:
        return ""
    counter = d / f"{tid}.error_resumes"
    n = 0
    if counter.exists():
        try:
            n = int(counter.read_text().strip() or 0)
        except (OSError, ValueError):
            n = 0
    if res.get("stop_reason") == "error" and not res.get("tool_calls"):
        # THE FIELD CASE (``_endpoint_failed``): a member that never received
        # a single answer. The stage resumes it ``MAX_ERROR_RESUMES`` times and
        # then holds it -- and stops there, whatever markers the ask/real-run
        # steps left, because the hold branch of ``advance`` sits ahead of
        # them. A member that worked and then lost the endpoint is NOT this
        # case and is walked on to the steps below, as the stage does.
        if n < stages.MAX_ERROR_RESUMES:
            return ""                           # an error resume is still owed
        if (d / f"{tid}.realrun").exists():
            # Already past the endpoint failure: the work that followed it is
            # what its stage is doing, and a spent error budget from before is
            # not a hold on that.
            return ""
        return "its endpoint-error resumes are spent"
    if not res.get("stop_reason"):
        # A result line with no stop reason: the session was cut (a stop, an
        # OOM kill, a reboot). The error-resume budget bounds the stage's
        # automatic retries; past it the member is left to its own ending.
        if n < stages.MAX_ERROR_RESUMES or "start_retried" not in marks:
            return ""
        return "cut off and its retries are spent"
    return ""


def _stall_kind(tid: str, d: Path,
                stream: list[tuple[str, str]], res: dict) -> tuple[str, str]:
    """The KIND and why of an ENDED member, or ``("", "")``.

    One member, one answer, and the order is the stage's:

    1. a hold the stage RECORDED (a lander's self-check, a refused final mark)
       outranks everything: it is the stage saying "a person decides", and it
       survives every ending the member has afterwards;
    2. a member no stage mark was written for is the base's own cell -- the
       stage did nothing with it, and ``stall_ended_min`` (sized just past the
       stage's 900 s endpoint-error pause) is what makes that a stall. That
       reading is kept exactly: a mark is what this rule changed, and a member
       without one is not what changed it;
    3. a member WITH marks is judged on whether the stage has a step left. A
       mark says a step was taken, not that none is left: ``.asked`` means
       "asked for its real runs", and the run, the self-check and the final
       mark are still ahead of it.
    """
    held = _held_by_its_stage(stream, tid)
    if held:
        return "held", held
    marks = {m for m in _STAGE_MARKS if (d / f"{tid}.{m}").exists()}
    if not marks:
        return "ended", "ended and the stage did nothing with it"
    idle = _has_next_step(tid, d, marks, res)
    if not idle:
        return "", ""
    # Named apart from an ordinary ending: a member whose FIRST request died
    # never got an answer from the model, and it is the case the error-resume
    # budget exists for -- so it is "nothing left" only once that budget and
    # the one start retry are spent, which is what _has_next_step said.
    if (res.get("stop_reason") == "error" and not res.get("tool_calls")
            and not (d / f"{tid}.realrun_running").exists()):
        return "start-died", (f"died at its first request "
                              f"({str(res.get('error') or '')[:160]}); {idle}")
    return "ended", idle


#: A member can sit in three ways, and until the tick took over none of them
#: was said aloud: a member that ended and whose stage did nothing with it
#: (the stage resumes on endpoint errors and asks for real runs; a member
#: that falls through every branch simply stops being anyone's business), a
#: member alive but writing nothing for an hour, and a real run whose thread
#: died and left its ``<tid>.realrun_running`` marker behind -- the stage
#: then refuses the member forever, because the marker says a run is in
#: flight. ``observe`` records the first two as events in the run's own log,
#: which nobody read, so a wave could hold for hours with the tick passing
#: over it happily. Each one goes to the attention inbox ONCE per member and
#: kind (``stalls`` in the tick's state), not once per tick; a member that
#: stops being stalled is forgotten, so it can be reported again later.
def find_stalls(lim: dict | None = None, now: float | None = None,
                scan: dict | None = None) -> list[dict]:
    """Every member sitting stalled, each with ``run``, ``id``, ``kind``,
    ``min`` and ``why``. Reads only; raises nothing.

    ``scan`` is the tick's once-only member scan (``_member_scan``, keyed
    ``run/id``), already parsed for the holds and the caps: the ended members
    read their last result from it instead of parsing the same log a third
    time in one pass. A caller that is NOT the tick passes none, and then each
    such member's log is parsed here -- once per call -- so a bare
    ``find_stalls()`` answers what the tick answers instead of going quiet on
    every member that carries a mark: the two used to disagree, and the tick is
    not the only caller a person reaches."""
    lim = lim or _limits()
    now = _now() if now is None else now
    out = []
    for run in wave.runs():
        try:
            state = wave.load_state(run)
        except wave.WaveError:
            continue
        d = wave.run_dir(run)
        try:
            task_ids = [t["id"] for t in json.loads((d / "tasks.json").read_text())]
        except (OSError, ValueError, KeyError, TypeError):
            task_ids = []
        agents = state["agents"]
        # The stage's own record for this run, read ONCE: which member it held
        # last, and whether anything started that member again afterwards.
        stream = _event_stream(run)
        for tid in (task_ids or list(agents)):
            a = agents.get(tid)
            if a is None or (d / f"{tid}.final").exists():
                continue                              # never started, or done
            at = {"run": run, "id": tid}
            # The real run first, and before the member's own state: the
            # stage starts it for a member that has ENDED, so "ended" must
            # not swallow it -- and while its marker stands, the stage
            # leaves the member alone, which is exactly when a stale marker
            # (a thread that died with it) holds the wave forever.
            marker = d / f"{tid}.realrun_running"
            if marker.exists():
                try:
                    who = int(marker.read_text().strip())
                    written = marker.stat().st_mtime
                    age = (now - written) / 60
                except (OSError, ValueError):
                    out.append({**at, "kind": "realrun", "min": 0,
                                "why": "its real run's marker cannot be read"})
                    continue
                # A process that began after the marker was written did not
                # write it: the starter's pid was handed out again.
                if not (wave.alive(who) and wave.began_by(who, written)):
                    out.append({**at, "kind": "realrun", "min": round(age),
                                "why": "its real run's marker is held by a process "
                                       "that is gone"})
                elif age >= float(lim["stall_realrun_min"]):
                    out.append({**at, "kind": "realrun", "min": round(age),
                                "why": "a real run older than its ceiling"})
                continue
            if not wave.member_alive(a):
                # "Ended with nothing done by its stage" presupposes that a
                # stage of OURS owns the member. Every other action this tick
                # takes is guarded the same way (see the start block below):
                # the root may hold runs another tool started, and their
                # members are not this tick's to judge. Measured on arm a2
                # without this gate: a foreign run and a stages-off run both
                # put an `ended` item in the inbox.
                if state.get("driven") is not True:
                    continue
                # A MARK IS NOT "NOTHING IS LEFT". ``<tid>.asked`` means the
                # stage asked for its real runs -- the real run, the
                # self-check and the final mark are still ahead of it. Every
                # held lander of w252..w275 carries ``.realrun``, and all nine
                # sat 36-64 h unreported behind a bare ``if marks: continue``.
                # What is left is read from the stage's own order, and a hold
                # the stage recorded is read from its own event line.
                # The tick's own scan parsed this log already
                # (``_member_scan``, whose ``res`` is ``wave._last_result``):
                # ``test_one_tick_parses_each_member_log_at_most_twice`` holds
                # a tick to two parses per member, and a third here would be
                # the regression that test exists for.
                row = scan.get(f"{run}/{tid}") if scan else None
                if row is None:
                    # No tick scan (a bare call): parse this member's last
                    # result here, once, rather than reporting less than the
                    # tick would on the same run dir.
                    res = wave._last_result(Path(a["log"])) if a.get("log") else {}
                else:
                    res = row.get("res") or {}
                if stream is None:
                    # The stage's record is there and cannot be read: no rule
                    # can say what it did with this member, and silence here is
                    # exactly the miss this reader was written to end. Reported
                    # under the plain "ended" delay, so a member that only just
                    # ended is not the first thing a person hears about.
                    quiet = (now - wave._ended_at(f"{run}/{tid}")) / 60
                    if quiet >= float(lim["stall_ended_min"]):
                        out.append({**at, "kind": "ended", "min": round(quiet),
                                    "why": "ended and its run's event log cannot be "
                                           "read: a person decides"})
                    continue
                kind, why = _stall_kind(tid, d, stream, res)
                if not kind:
                    continue
                quiet = (now - wave._ended_at(f"{run}/{tid}")) / 60
                # A start that died at its first request is named as soon as
                # it has: what the stage's next step waits for is its own
                # error-resume pause, not a reason to silence the report.
                if quiet >= (float(lim["stall_ended_min"]) if kind == "ended" else 0.0):
                    out.append({**at, "kind": kind, "min": round(quiet), "why": why})
                continue
            try:
                last = Path(a["log"]).stat().st_mtime
            except OSError:
                last = 0
            # A resume keeps the member's log (``wave._launch`` opens it "ab",
            # which does not touch its mtime) and gives it a fresh pid and a
            # fresh ``started``. Judged on the log alone, a member resumed a
            # second ago after two hours of work reads as "silent for 120
            # minutes" -- measured: a member with ``started = now`` and a
            # 90-minute-old log was reported silent 90. The session is the
            # newer of the two, so the newer of the two is what "has not grown"
            # is measured from.
            started = a.get("started")
            if isinstance(started, (int, float)) and started > last:
                last = float(started)
            idle = (now - last) / 60
            # A member whose log is still EMPTY has not reached a turn yet: its
            # start-up is still going, and that is not a silent answer (a
            # stalled model turn). The two get different budgets and different
            # names -- an import that took a minute was reported as a silent
            # ANSWER (measured 2026-12-04: 8 member logs hung in `import
            # numpy`). Its own budget is checked on its own, not behind the
            # silent one: a start that hangs is named after stall_start_min,
            # not after stall_silent_min. A start still within its budget is
            # not a stall and raises nothing.
            #
            # "Empty" and not "no session line": the agent writes its start-up
            # notices (a refused permission, a retry banner) before the session
            # line, so a log with content has said where it is, and a member
            # killed from outside is the outside-kill case the stage owns --
            # not a start-up.
            if wave.log_is_empty(a["log"]):
                up_min = ((now - float(started)) / 60
                          if isinstance(started, (int, float)) else idle)
                if up_min >= float(lim["stall_start_min"]):
                    out.append({**at, "kind": "start-hung", "min": round(up_min),
                                "why": "still starting: its log is empty and its "
                                       "start-up budget is spent"})
            elif idle >= float(lim["stall_silent_min"]):
                out.append({**at, "kind": "silent", "min": round(idle),
                            "why": "alive, nothing written to its log"})
    return out


def raise_stalls(found: list[dict], seen: dict) -> int:
    """Send each newly found stall through the attention path once, and
    forget the ones no longer seen so they can be raised again. Returns how
    many were sent this pass."""
    raised = 0
    for s in found:
        key = f"{s['run']}/{s['id']}:{s['kind']}"
        if key in seen:
            continue
        seen[key] = s["min"]
        raised += 1
        _attention("session_state", f"Swarm {s['run']}/{s['id']} stalled ({s['kind']})",
                   json.dumps({k: v for k, v in s.items() if k != "run"}))
    live = {f"{s['run']}/{s['id']}:{s['kind']}" for s in found}
    for key in [k for k in seen if k not in live]:
        seen.pop(key, None)
    return raised


# -- endpoint failures: held members, mass failures, unhealthy models -----------

def _normalise_error(text: str) -> str:
    """The message two members' identical endpoint errors must share. Numbers
    and ids vary between responses of the same outage (a status code stays,
    a request id does not); digits are folded to ``N`` so the group is the
    outage, not one unlucky response."""
    return re.sub(r"\d+", "N", (text or "").strip().lower())[:300]


def _member_scan(now: float) -> list[dict]:
    """Every member of every run, scanned ONCE per tick: one log parse and
    one stat per member, shared by all of ``_holds``' passes. Before this
    ``_holds`` parsed every member log twice per tick (once for the endpoint
    failures, once again per model for the unhealthy window): 2 s per tick on
    a full root, ~10 s once several models were failing (2026-12-03 review).

    Row: ``run``, ``id``, ``model``, ``alive``, ``final``, ``mtime`` (None
    when the log could not be stat'ed) and ``res`` (its last result line,
    ``{}`` when there is none)."""
    rows = []
    for run in wave.runs():
        try:
            state = wave.load_state(run)
        except wave.WaveError:
            continue
        d = wave.run_dir(run)
        for tid, a in state["agents"].items():
            log = Path(a["log"])
            try:
                mtime = log.stat().st_mtime
            except OSError:
                mtime = None
            rows.append({"run": run, "id": tid,
                         "model": str((a.get("task") or {}).get("model") or ""),
                         "alive": wave.member_alive(a),
                         "final": (d / f"{tid}.final").exists(),
                         "mtime": mtime,
                         "res": wave._last_result(log)})
    return rows


def _endpoint_failures(now: float, rows: list[dict] | None = None) -> list[dict]:
    """Every member of every run whose last result is an endpoint error, one
    row each: run, id, model, normalised message, when its log last grew.
    ``rows`` is the tick's single member scan (it is computed there when
    given, so no log is read twice in one tick)."""
    out = []
    for r in rows if rows is not None else _member_scan(now):
        if r["alive"]:
            continue
        res = r["res"]
        if res.get("stop_reason") != "error":
            continue
        # A member that made tool calls before its error DID get answers
        # from the model: it is not the field case (the first request
        # dying) and its normal stage flow owns it. Only a member that
        # never received a single answer counts here.
        if res.get("tool_calls"):
            continue
        out.append({"run": r["run"], "id": r["id"], "model": r["model"],
                    "error": (res.get("error") or "")[:300],
                    "norm": _normalise_error(res.get("error") or ""),
                    "at": r["mtime"] if r["mtime"] is not None else now})
    return out


def _holds(state: dict, now: float, lim: dict | None = None,
           rows: list[dict] | None = None) -> dict:
    """The tick's model holds, from what the members ran into.

    Mass failure: two or more members of any run ended on the SAME endpoint
    error (same model, same normalised message) within
    ``MASS_FAILURE_WINDOW_S`` -- one ``mass_failure`` event names model,
    message and members, and no new member starts on that model while the
    hold stands (it clears ``MASS_FAILURE_WINDOW_S`` after the last such
    error). Unhealthy: a model that answers no request successfully for
    ``model_unhealthy_min`` minutes across members -- the members waiting on
    it are named in the event. Both are one line per model, never one per
    member: the field case left 36 identical logs and no alarm.

    The holds live in the tick's state, so a restarted tick inherits them
    from disk. Returns ``{model: {kind, reason, members, since}}``."""
    lim = lim or _limits()
    holds: dict = state.setdefault("model_holds", {})
    scan = rows if rows is not None else _member_scan(now)   # ONE parse per member
    fails = _endpoint_failures(now, scan)
    # -- mass failures ---------------------------------------------------
    groups: dict = {}
    for f in fails:
        if now - f["at"] > MASS_FAILURE_WINDOW_S:
            # "within one hour" is part of the fact: a run archived last
            # month whose last line was still the error must not re-raise
            # the alarm and re-block the model on every tick, forever.
            continue
        groups.setdefault((f["model"], f["norm"]), []).append(f)
    for (model, norm), rows in groups.items():
        if len(rows) < 2:
            continue
        if model in holds and holds[model].get("kind") == "mass-failure":
            holds[model]["members"] = sorted({f"{r['run']}/{r['id']}" for r in rows})
            holds[model]["until"] = max(r["at"] for r in rows) + MASS_FAILURE_WINDOW_S
            continue
        members = sorted({f"{r['run']}/{r['id']}" for r in rows})
        holds[model] = {"kind": "mass-failure",
                        "reason": (rows[0]["error"] or "the same endpoint error")[:200],
                        "members": members,
                        "since": round(now, 1),
                        "until": max(r["at"] for r in rows) + MASS_FAILURE_WINDOW_S}
        wave.record(rows[0]["run"], "mass_failure",
                    model=model, members=members,
                    message=(rows[0]["error"] or "")[:200], n=len(rows))
        # Tell a person through the channel they actually watch: the tick's
        # attention notice lands in the inbox the dashboard's /attention
        # shows. The events.jsonl line the field case already had behind it
        # is what nobody read for days. One notice per outage, not per tick.
        _attention("session_state", f"Swarm mass failure on {model}: {members[0]} (+{len(members) - 1})",
                   f"{len(members)} members ended on the same endpoint error "
                   f"within the hour: {(rows[0]['error'] or '')[:160]}. "
                   f"No new member starts on {model} while the hold stands. "
                   f"Members: {', '.join(members[:12])}")
    # -- unhealthy models --------------------------------------------------
    # One member is enough for this verdict, on purpose: the claim is about
    # the MODEL ("it answered nothing successfully for the window"), and a
    # model that let a member through without a single answer is down for
    # every member of it, one or thirty. Mass failure needs >=2 members
    # because it groups ONE error message; a model-level quiet window does
    # not, and raising it only at two members would let a single-member run
    # (the common integrator shape) starve unnoticed.
    for model in sorted({f["model"] for f in fails} | {m for m in holds}):
        held_row = holds.get(model)
        last_ok, waiting, seen = None, [], False
        for r in scan:
            if r["model"] != model:
                continue
            seen = True
            if r["res"].get("stop_reason") != "error":
                if r["mtime"] is not None:
                    last_ok = max(last_ok or 0.0, r["mtime"])
            elif r["alive"] or not r["final"]:
                waiting.append(f"{r['run']}/{r['id']}")
        if seen and (last_ok is not None or not waiting):
            # The model answered again (some member's last result is not an
            # error) or nobody waits on it any more: the hold's reason is
            # over, so POP it. Before the fix this branch only `continue`d,
            # and the hold's until=0 made the expiry loop skip it as well --
            # one flaky member then held the model forever, even after the
            # same model answered the very next member (2026-12-03 review,
            # probe A: the resumed member ended 'done', yet every later tick
            # still refused to start anything on that model).
            if held_row and held_row.get("kind") == "unhealthy":
                holds.pop(model)
            continue
        if not any(f["model"] == model for f in fails):
            # No member of this model sits on an endpoint error any more and
            # none of its members is left on the root (its run was archived
            # or deleted). An unhealthy hold from before this fix carried
            # until=0, which the expiry loop below can never pop -- give
            # such a legacy row a real expiry so it ages out instead of
            # freezing the model.
            if (held_row and held_row.get("kind") == "unhealthy"
                    and not held_row.get("until")):
                held_row["until"] = now + float(lim["model_unhealthy_min"]) * 60
            continue
        if held_row and held_row.get("kind") == "mass-failure":
            # The same outage seen twice: mass-failure is the stronger
            # finding (it names the message and blocks starts with an
            # expiry); an unhealthy verdict must not silently replace it.
            continue
        # The window: the model gets ``model_unhealthy_min`` from the OLDEST
        # member's error -- a first failure is an outage's beginning, not its
        # verdict (a one-off 503 between retries is not an unhealthy model).
        first_fail = min(f["at"] for f in fails if f["model"] == model)
        quiet_min = (now - first_fail) / 60.0
        if quiet_min < float(lim["model_unhealthy_min"]):
            continue
        if held_row and held_row.get("kind") == "unhealthy":
            held_row["members"] = waiting
            # (the quiet continues, so the hold stays and ages below)
            # Refresh the expiry while the quiet continues: the hold stands
            # as long as the model answers nothing, and each tick that sees
            # the quiet pushes the expiry one window ahead. When the evidence
            # leaves the root, the refresh stops and the expiry below clears
            # it within one window.
            held_row["until"] = now + float(lim["model_unhealthy_min"]) * 60
            continue
        holds[model] = {"kind": "unhealthy",
                        "reason": f"no successful answer for "
                                  f"{float(lim['model_unhealthy_min']):.0f} min",
                        "members": waiting,
                        "since": round(now, 1),
                        "until": now + float(lim["model_unhealthy_min"]) * 60}
        wave.record(waiting[0].split("/")[0], "model_unhealthy",
                    model=model, members=waiting,
                    message=f"no successful answer for "
                            f"{float(lim['model_unhealthy_min']):.0f} min",
                    n=len(waiting))
    # -- expiry -------------------------------------------------------------
    for model in [m for m, h in holds.items()
                  if h.get("until") and now > float(h["until"])]:
        holds.pop(model)
    return holds


def model_holds() -> dict:
    """The holds the tick currently keeps, straight from its state on disk
    ({} when there are none). The starter reads this: a member never starts
    on a held model, and ``wave status`` shows the holds beside the runs.

    F7: a store that exists but cannot be parsed is NOT read as "nothing is
    held" -- that would let the start door start members on a model the
    tick may still be holding. It raises :class:`StateFileUnreadable`, so
    the two cases stop being indistinguishable; ``held`` and the start
    door turn the raise into a refusal, and ``wave status`` reports the
    store as unreadable instead of showing ``model_holds: {}``. Read
    through :func:`delfin.agent.state_file.read_json` ``strict`` -- one
    strict reader, one quarantine, not a second parser here. An ABSENT
    file stays "nothing held": nothing was ever stored."""
    path = _state_file()
    if not path.exists():
        return {}
    # A sentinel rather than ``None``: a file that PARSES to ``null`` is a
    # present store holding nothing an object can be read from, while an
    # absent one is "nothing was ever stored". ``read_json`` answers its
    # default for both, and the two must not collapse (measured 2026-12-08:
    # a ``null`` store let the start door answer ``None``).
    absent = object()
    state = read_json(path, default=absent, strict=True)
    if state is absent:
        return {}
    # A store that PARSES but is not an object (``null`` included) is damage of
    # the same kind as one that does not parse: the holds cannot be looked up
    # in it. Left to ``.get`` it raised AttributeError on a list/str/int store --
    # the fail-open this function exists to close, reachable with valid JSON.
    why = _store_shape_damage(state)
    if why:
        raise StateFileUnreadable(f"{path.name} {why}")
    # The tick recorded that this store's holds were lost to a quarantine
    # (``_lost_holds``). They are still held -- only the record of WHICH is
    # gone -- so the store reads exactly like the damaged one it replaced:
    # the door must keep refusing instead of answering "nothing is held".
    if state.get(_HOLDS_UNKNOWN):
        raise StateFileUnreadable(
            f"{path.name} lost its holds to a quarantine: "
            f"{str(state.get(_HOLDS_UNKNOWN))[:200]}")
    return state.get("model_holds") or {}


def held(model: str, holds: dict | None = None) -> str | None:
    """Why ``model`` is held (its kind), or None. A model with no name in the
    task is never held: an empty model cannot be told apart across tasks."""
    if not model:
        return None
    h = holds if holds is not None else model_holds()
    row = h.get(model)
    return row.get("kind") if row else None


def store_unreadable() -> bool:
    """Whether the tick's hold store exists but cannot be read (F7).

    One seam so every door that reads the holds can distinguish "nothing
    is held" from "the holds could not be read" without each one
    re-derving the try/except. False for an absent file (nothing was ever
    stored) and for a store that parses; True only for a store that is
    there and unreadable -- the case that must stop starts."""
    try:
        model_holds()
    except (OSError, ValueError):            # StateFileUnreadable is an OSError
        return True
    return False


# -- the scheduler entry -------------------------------------------------------------

def install_entry(every_minutes: int = 1) -> dict:
    """Add (or replace) the guard's interval entry in the schedule the
    daemon runs. Idempotent; other entries stay as they are."""
    from delfin.agent.scheduler import Scheduler
    every = int(every_minutes) * 60
    if every < 60:
        raise ValueError("every_minutes must be >= 1")
    sched = Scheduler(path=Path.home() / ".delfin" / "cron.json")
    remove_entry(sched)
    root = wave.root()
    root.mkdir(parents=True, exist_ok=True)
    entry = sched.schedule_interval(every_seconds=every,
                                    prompt=f"{PROMPT_MARKER} tick of every wave, deterministic",
                                    reason="swarm guard, installed by the user",
                                    workspace=str(root))
    return {"id": entry.id, "every_seconds": every}


def remove_entry(sched=None) -> bool:
    from delfin.agent.scheduler import Scheduler
    sched = sched or Scheduler(path=Path.home() / ".delfin" / "cron.json")
    removed = False
    for ent in list(sched.list_entries()):
        if PROMPT_MARKER in ent.prompt:
            sched.delete(ent.id)
            removed = True
    return removed


# -- the tick as a loop and as a service ----------------------------------------------

UNIT = "delfin-wave-tick.service"


def _say(line: str) -> None:
    """One tick line, flushed: the loop's output is mostly read through a
    pipe (``| tee``) or a log file, where print's block buffer held an hour
    of lines and a live tick looked hung (field case 2026-12-07)."""
    print(line, flush=True)


def loop(every_s: float = 60, *, ticks: int = 0, sleep=time.sleep, log=_say) -> int:
    """Tick every ``every_s`` seconds, one line per tick; ``ticks`` > 0 ends
    after that many. A tick that raises is logged and the next one runs: the
    loop is the part that must not end. Returns the number of ticks run."""
    n = 0
    while True:
        try:
            did = tick()
            runs = did.get("runs") or {}
            moved = {r: sorted({e.get("kind", "?") for e in d.get("events") or []}
                               | ({"started"} if d.get("started") else set()))
                     for r, d in runs.items()}
            log(json.dumps({"t": time.strftime("%Y-%m-%d %H:%M:%S"), "runs": len(runs),
                            "moved": {r: k for r, k in moved.items() if k},
                            "held": bool(did.get("held")), "busy": bool(did.get("busy")),
                            # The reason, not only the flag: a full disk and a
                            # damaged hold store printed the same bare
                            # ``"held": true`` (2026-12-07).
                            "why": str(did.get("held") or "")[:300],
                            "hold_store": str(did.get("hold_store") or "")[:300],
                            "stopped": bool(did.get("stopped")),
                            "stalls": did.get("stalls") or 0,
                            "friction": (did.get("friction") or {}).get("appended", 0)}))
        except Exception as exc:
            log(f"tick failed: {type(exc).__name__}: {str(exc)[:300]}")
        n += 1
        if ticks and n >= ticks:
            return n
        sleep(every_s)


def _unit_dir() -> Path:
    base = os.environ.get("XDG_CONFIG_HOME") or str(Path.home() / ".config")
    return Path(base) / "systemd" / "user"


def _q(text: str) -> str:
    """One systemd word: quoted, with % written as %%."""
    return '"' + str(text).replace("%", "%%").replace('"', '\\"') + '"'


def unit_text(every_s: int = 60, python: str = "") -> str:
    """The user service that runs ``wave tick --every`` from the harness (or
    the installed DELFIN when none is configured)."""
    cfg = wave.settings()
    harness = str(cfg.get("harness") or "")
    env = ["PYTHONUNBUFFERED=1"]
    if harness:
        env.append("PYTHONPATH=" + str(Path(harness).expanduser()))
    argv = [python or sys.executable, "-P", "-W", "ignore", "-m", "delfin.agent.cli",
            "swarm", "wave", "tick", "--every", str(int(every_s))]
    return "\n".join([
        "[Unit]",
        "Description=DELFIN waves: the tick (start, advance, record, guard)",
        "",
        "[Service]",
        "Type=simple",
        "WorkingDirectory=" + str(wave.root()).replace("%", "%%"),
        *("Environment=" + _q(e) for e in env),
        "ExecStart=" + " ".join(_q(a) for a in argv),
        "Restart=on-failure",
        "RestartSec=30",
        "Nice=10",
        "IOSchedulingClass=idle",
        "NoNewPrivileges=yes",
        "",
        "[Install]",
        "WantedBy=default.target",
        "",
    ])


def _systemctl(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["systemctl", "--user", *args], capture_output=True, text=True, timeout=60)


def install_unit(every_s: int = 60) -> dict:
    """Write the user service, enable and start it (idempotent: a running
    one is restarted on the new text). Raises WaveError where the host has
    no systemd user manager; ``wave tick --every`` runs anywhere."""
    if int(every_s) < 10:
        raise ValueError("every_s must be >= 10")
    try:
        probe = _systemctl("show-environment")
    except (OSError, subprocess.SubprocessError) as exc:
        probe = None
        why = f"{type(exc).__name__}"
    else:
        why = (probe.stderr or "").strip()[:200]
    if probe is None or probe.returncode != 0:
        raise wave.WaveError(f"no systemd user manager here ({why}); run "
                             "`delfin-agent swarm wave tick --every 60` under any supervisor, "
                             "or `wave guard install` for the scheduler daemon")
    path = _unit_dir() / UNIT
    path.parent.mkdir(parents=True, exist_ok=True)
    text = unit_text(every_s)
    changed = not path.exists() or path.read_text() != text
    path.write_text(text)
    wave.root().mkdir(parents=True, exist_ok=True)
    _systemctl("daemon-reload")
    on = _systemctl("enable", "--now", UNIT)
    if changed:
        _systemctl("restart", UNIT)
    active = _systemctl("is-active", UNIT).stdout.strip()
    return {"unit": str(path), "every_s": int(every_s), "active": active,
            "error": (on.stderr or "").strip()[:200] if on.returncode else ""}


def remove_unit() -> bool:
    """Stop, disable and delete the user service. True when one was there."""
    path = _unit_dir() / UNIT
    if not path.exists():
        return False
    try:
        _systemctl("disable", "--now", UNIT)
    except (OSError, subprocess.SubprocessError):
        pass
    path.unlink()
    try:
        _systemctl("daemon-reload")
    except (OSError, subprocess.SubprocessError):
        pass
    return True
