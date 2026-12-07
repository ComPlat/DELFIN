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

# The kind ``held`` answers when the guard's state cannot be read: not a
# hold the tick recorded, but the refusal to call any model free while
# what was recorded is unknown.
HOLD_UNKNOWN = "holds-unknown"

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
    """The state to work on. A file that cannot be parsed is not read as
    "nothing stored" -- torn is not the same as empty.

    Mechanism (from wave/w211/flt-a3, kept over a second inline one): the
    read goes through ``state_file.read_json_for_write``, which moves an
    unreadable file's bytes aside (``quarantine``) and hands back what was
    stored; ``holds_unknown`` goes into the state this pass saves, so a torn
    write cannot lift the holds it was carrying. ``_save`` pairs with
    ``write_json_atomic``, so a torn write cannot recur on the write side.

    Why the mark matters (measured 2026-12-06, wave/w211/flt-a1): ``{}`` says
    "no holds, and the host has been inside its envelope for zero
    consecutive ticks", so a truncated file RELEASED every held model
    (``wave.start`` reads ``model_holds`` through ``held``) and reset the
    envelope counter -- ``outside`` stayed 1 for four consecutive ticks while
    ``outside_envelope()`` returned a real reason every time, and
    ``held('modelY')`` answered None for a model the previous tick held.
    Every reader treats ``holds_unknown`` as "unknown", not as "nothing".

    The read is the writer's read on purpose -- the tick always saves. A
    plain reader uses ``holds_unknown`` instead, which never moves a file.
    Returns ``{}`` only when there is genuinely no state file yet.

    The marker carries ``holds_unknown_since`` as well as the bytes' path, and
    it does NOT stand for ever (measured 2026-12-07, wave/w230/flt-a1): a
    marker with no hold re-earned behind it refused every model on every pass,
    and nothing the tick did could earn one -- a hold comes from failing
    members, no member starts while the marker stands, so no member fails.
    Five ticks left ``held()`` answering ``holds-unknown`` and no member
    running. The stamp bounds that to :data:`MASS_FAILURE_WINDOW_S`, the
    longest a hold can stand; see :func:`holds_unknown`.
    """
    try:
        st, aside = sf.read_json_for_write(_state_file(), default={})
    except OSError:
        # The file exists and could not be moved aside either (a full disk,
        # a read-only root). Nothing may be written over it, so the pass
        # runs on empty state and says the holds are unknown. No stamp is
        # written: :func:`_torn_since` anchors it at the file's own mtime,
        # which is when the torn bytes landed -- the honest time, and one
        # this pass cannot refresh past the window by being run again.
        return {"holds_unknown": str(_state_file())}
    if aside is not None:
        st = dict(st or {})
        st["holds_unknown"] = str(aside)
        st.setdefault("holds_unknown_since", _now())
    return st or {}


class _CannotRecord(OSError):
    """The pass cannot write its own state (a full disk, a read-only root).

    One class, so :func:`tick` can answer THIS failure as a held pass and let
    every other ``OSError`` of the pass reach the caller and the loop's
    ``tick failed:`` line. Catching ``OSError`` at the tick's whole body hid
    every other one behind "cannot record" (measured 2026-12-07).
    """


def _save(st: dict) -> None:
    """Write the state so it is never seen half-written (``write_json_atomic``:
    temporary file, then a rename). A write that cannot happen raises
    :class:`_CannotRecord`, with the filesystem's own error text."""
    try:
        sf.write_json_atomic(_state_file(), st)
    except OSError as exc:
        raise _CannotRecord(*exc.args) from exc


def _now() -> float:
    """This pass's idea of now. One seam so a test can move the clock the
    stall and report-age checks read without touching the members' timing."""
    return time.time()


def _torn_since(state: dict) -> float:
    """When the torn-state marker was stamped.

    A marker written before the stamp existed carries no time; it is anchored
    at the state file's own mtime -- the moment the torn bytes landed -- so an
    old marker cannot refuse for ever by lacking a time. With neither to
    read, the window starts now: that fails closed, and bounded.
    """
    try:
        return float(state.get("holds_unknown_since") or 0.0) or \
            _state_file().stat().st_mtime
    except (OSError, TypeError, ValueError):
        return _now()


def _torn_stands(state: dict, now: float) -> bool:
    """Whether a torn-state marker still refuses every model.

    It may not outlive :data:`MASS_FAILURE_WINDOW_S`: that is the longest a
    hold can stand (mass failure and unhealthy both expire by it), so after
    it a marker protects nothing -- it only refuses, and a refusal nothing can
    lift stops the swarm for good. The deadlock this bounds was measured on
    2026-12-07: a torn state with no holds in it, five ticks, every model
    refused the whole time, and each of those passes counted as a second
    envelope strike (``st["outside"] = max(st["outside"], 2)``) as well.
    """
    if not state.get("holds_unknown"):
        return False
    return now - _torn_since(state) <= MASS_FAILURE_WINDOW_S


def _release_torn() -> None:
    """Lift a torn-state marker on a person's decision.

    The marker refuses every model, so the person who has looked at the kept
    bytes needs one command that ends it -- otherwise the only remedy is to
    wait out the window. It edits the state through the same writer the tick
    uses (read for write, then an atomic save), so it cannot tear the file it
    is repairing, and it leaves ``model_holds`` alone: the holds it does know
    still stand, only the "I do not know" is given up. Nothing is claimed to
    the caller either way -- the notice below is the record, and a release
    that could not be written says nothing rather than a false yes.
    """
    try:
        st = _load()
    except _CannotRecord:
        return
    if not st.get("holds_unknown"):
        return
    st.pop("holds_unknown", None)
    st.pop("holds_unknown_since", None)
    try:
        _save(st)
    except _CannotRecord:
        return
    _attention("session_state", "Swarm guard state's holds were released by a person",
               "the torn-state marker was lifted on request; models the state no "
               "longer knows are free again, and a model that still fails re-earns "
               "its hold from its members' own endings")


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
    _attention("security_alert", "Swarm stopped", why)
    return {"stopped": stopped, "why": why}


_AFTER_A_HOST_STOP = (
    "Your session was ended by the host guard's emergency stop (the host "
    "left its load or memory envelope), not by a review of your work. Go on "
    "where you stopped.")


def clear_stop() -> dict:
    """Remove the flag a stop wrote (a person's decision), and queue the
    resume of every member the host guard stopped.

    ``{"cleared": bool, "resumed": [...]}``: ``cleared`` True when a flag
    was there, ``resumed`` one answer of ``wave.resume`` per member whose
    stop mark is the host guard's and still holds. The resume goes through
    the queue (``via_queue``), so the tick's drain launches the members under
    the caps and the host's room in the queue's order, instead of all of
    them now. A member someone else stopped -- a person, a security check --
    keeps its stop.

    The torn-state marker goes too. It is the guard's own refusal to call any
    model free, and this function is where a person decides the guard's
    refusals end -- the notice for the marker names this command as the
    remedy, so the command has to do it. The answer's shape is unchanged on
    purpose (``test_the_cli_prints_what_clearing_did`` pins it, and the CLI
    prints it): what happened to the holds is said in the attention inbox,
    which is where a person learns what the guard did.
    """
    try:
        _flag().unlink()
        cleared = True
    except FileNotFoundError:
        cleared = False
    _release_torn()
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
            # gone read-only) must say so and change nothing further. Letting
            # it escape kills the caller's loop with no record of why; the
            # answer is the tick's own shape, with ``held`` naming the reason,
            # so a wrapping loop can tell "nothing to do" from "cannot store".
            # The try is THIS failure only: every other ``OSError`` of the pass
            # is a real fault and goes on to the loop's ``tick failed:`` line
            # rather than being reported as a state write that never failed.
            # A person is told here too: the loop's log is a file, and the
            # field case (2026-12-07) was a full disk nobody heard about.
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
    lim = _limits()
    # An unreadable state says nothing about how long the host has been
    # outside its envelope. That is not "zero ticks" -- counting from zero lets
    # a state rewritten corrupt every pass hold a stop off forever (measured
    # 2026-12-06: four consecutive ticks outside, never stopped). The envelope
    # stop is an immediate safety action and does not depend on the history:
    # the "two ticks in a row" rule exists so a momentary spike is not a stop,
    # and a host that is outside NOW has already had its second chance. The
    # share sparing below still applies, so a host that is busy with other
    # work is spared rather than stopped.
    # ``_load`` marks a torn file with ``holds_unknown`` (the quarantine path),
    # not with a ``corrupt`` flag it never sets: reading ``corrupt`` here made
    # this whole block unreachable, so the notice a person needs was never sent
    # and the envelope floor below never applied (measured 2026-12-07: a corrupt
    # state was repaired without a word to anyone).
    unknown = str(st.get("holds_unknown") or "")
    # A marker that has outlived the hold window refuses nothing: it can only
    # coast on evidence no hold is allowed to coast on that long (see
    # :func:`_torn_stands`). Dropping it here also takes it off the envelope's
    # second-strike rule below, which is how the same deadlock used to stop a
    # host that was never outside its envelope.
    torn = _torn_stands(st, _now())
    lapsed = bool(unknown) and not torn
    if lapsed:
        st.pop("holds_unknown", None)
        st.pop("holds_unknown_since", None)
        did["state"] = "released"
        _attention("session_state",
                   "Swarm guard state's holds were given up: models are free again",
                   f"the tick's state file was unreadable and no member re-earned a "
                   f"hold within {MASS_FAILURE_WINDOW_S / 3600:.0f} h, so the marker "
                   f"that refused every model has lapsed (bytes were kept at "
                   f"{unknown}). Any model the lost state held is free again; a "
                   f"model that still fails will earn its hold from its members' "
                   f"own endings within one window.")
    if torn:
        did["state"] = "corrupt"
        _attention("session_state",
                   "Swarm guard state was unreadable: holds re-earned from the "
                   "members' logs, envelope decided on this pass",
                   "the tick's own state file did not parse; what it held is not "
                   f"known and no model is called free until the holds are "
                   f"re-earned (bytes kept at {unknown}). It stops refusing at "
                   f"{time.strftime('%Y-%m-%d %H:%M:%S %Z', time.localtime(_torn_since(st) + MASS_FAILURE_WINDOW_S))}"
                   f" ({MASS_FAILURE_WINDOW_S / 3600:.0f} h, the longest a hold "
                   "stands). Remedy: `delfin-agent swarm wave clear-stop` lifts "
                   "it now, once you have looked at the kept bytes.")
        # The marker is NOT dropped here: ``_holds`` drops it once the members'
        # logs have actually re-earned a hold. Dropping it on the strength of
        # this pass alone freed every model when the logs named none (measured
        # 2026-12-07: the tick lifted a mass-failure hold it had not rebuilt).
        # With no hold re-earned at all, the stamp above is what ends it.
    flag = _flag()
    if flag.exists():
        for run in wave.runs():
            did["runs"][run] = {"events": wave.observe(run)}
        did["held"] = flag.read_text().strip()
        return did
    why = outside_envelope()
    members = wave.live_members()
    trees = {f"{m['run']}/{m['id']}:{m['pid']}": _children(int(m["pid"])) for m in members}
    # Sampled on every tick, so the tick that decides a stop has the CPU the
    # swarm and the host used over the interval just before it.
    share = own_cpu_share(st, trees)
    st["outside"] = (st.get("outside", 0) + 1) if why else 0
    if torn and why:
        # The history is unknown, so it cannot be counted as "one tick outside
        # so far": the stop's floor is met by this pass's own reading.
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
    did["autoscale"] = _size_it(lim, members, why)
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
    did["capacity"] = _capacity_it(members, why)
    # The model holds are computed BEFORE any start this tick does: a hold
    # the last tick's failures earned must gate this tick's launches, and the
    # holds live in the tick's state, so a restarted tick inherits them.
    did["model_holds"] = _holds(st, _now())
    _save(st)                    # the starter reads the holds from disk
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
            except Exception as exc:                      # noqa: BLE001
                # One run's stage that cannot complete is that run's, never the
                # pass's: before this only ``wave.WaveError`` was caught, and a
                # ``CalledProcessError`` from a git refusal (a member worktree
                # whose branch already existed) escaped ``tick``, so every run
                # after it in ``runs_oldest_first`` was skipped for that pass
                # with no stage and no word (measured 2026-12-06). The run is
                # named here and its members are still held or reported by the
                # stall pass below; nothing is started or finalized on its behalf.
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
    found = find_stalls(lim)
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


def _size_it(lim: dict, members: list[dict], outside: str = "") -> dict:
    """Decide how many members may be live, from what they measured.

    Called once per tick, after the envelope: the decision's only inputs are
    the members' own turn records, the host the guard just read, and the
    limits the person set. It never overrides the guard -- while the host is
    outside the envelope the size is held, and a stop (the flag, checked above)
    returns before this is reached. Off by default; with
    ``agent.swarm.autoscale`` unset this is one dict and no work.
    """
    from . import autoscale
    try:
        return autoscale.step(lim, outside=outside,
                              live=members, host=host_readings(), now=_now())
    except Exception as exc:      # a size must never stop the tick's real work
        return {"decision": "error", "error": f"{type(exc).__name__}: {str(exc)[:160]}"}


def _capacity_it(members: list[dict], outside: str = "") -> dict:
    """Decide each model's cap from what that model's members measured.

    Called once per tick beside the swarm-wide size, on the same evidence and
    with the same guarantee: a decision must never stop the tick's real work.
    While the host is outside the envelope the caps are held -- a smaller
    swarm is not the answer to a host problem, and lowering them there would
    charge the models for the host's load. With ``agent.swarm.capacity``
    unset this is one dict and no work.
    """
    if outside:
        return {"decision": "hold", "why": f"the host is outside the envelope ({outside})"}
    from . import capacity
    try:
        return capacity.decide(live=members, now=_now())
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
def find_stalls(lim: dict | None = None, now: float | None = None) -> list[dict]:
    """Every member sitting stalled, each with ``run``, ``id``, ``kind``,
    ``min`` and ``why``. Reads only; raises nothing."""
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
                # put an `ended` item in the inbox, and so did a member whose
                # stage had already acted on it (`<tid>.asked`).
                if state.get("driven") is not True:
                    continue
                marks = [m for m in ("asked", "realrun", "final")
                         if (d / f"{tid}.{m}").exists()]
                if marks:
                    continue                          # the stage did act on it
                quiet = (now - wave._ended_at(f"{run}/{tid}")) / 60
                if quiet >= float(lim["stall_ended_min"]):
                    out.append({**at, "kind": "ended", "min": round(quiet),
                                "why": "ended and the stage did nothing with it"})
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


def _holds(state: dict, now: float, lim: dict | None = None) -> dict:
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
    scan = _member_scan(now)          # ONE parse+stat per member, this tick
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
    # The torn-state marker lives until this point. A torn file means "what it
    # held is unknown", and the answer is only good once the members' own logs
    # have put a hold back (``holds`` is non-empty). With no hold re-earned
    # there is nothing to replace it with, so it stays and every named model
    # is refused for another pass rather than silently freed: the field case
    # was 36 members spending themselves on one HTTP 400.
    # It is capped, though: a marker nothing can lift is a deadlock, not a
    # safeguard -- a hold needs failing members, and no member starts while
    # the marker stands. ``_tick`` drops a marker older than the window (see
    # :func:`_torn_stands`); this is the second exit, and the good one: the
    # holds were rebuilt from the logs before the deadline.
    if state.get("holds_unknown") and (holds or not _torn_stands(state, now)):
        state.pop("holds_unknown", None)
        state.pop("holds_unknown_since", None)
    return holds


def model_holds() -> dict:
    """The holds the tick currently keeps, straight from its state on disk
    ({} when there are none). The starter reads this: a member never starts
    on a held model, and ``wave status`` shows the holds beside the runs.

    A file that cannot be parsed answers ``{}`` -- but ``holds_unknown()``
    then says so, and ``held`` refuses every model on it. Reading is left
    alone here on purpose: a reader never moves a file aside (only the
    tick's own ``_load``, which is about to overwrite it and always saves,
    quarantines), so ``wave status`` cannot shift state as a side effect of
    being called. The fail-closed pair is ``holds_unknown()`` -- non-empty
    there means no model is free -- and ``held`` reads it before answering.
    """
    try:
        return json.loads(_state_file().read_text()).get("model_holds") or {}
    except (OSError, ValueError):
        return {}


def holds_unknown() -> str:
    """Where the holds went if they cannot be read, else "".

    Non-empty means the state file exists but could not be parsed and was not
    rebuilt: what it held is not known, so no model may be called free. The
    answer is the byte copy's path, or the state file's, for the report.

    A marker older than :data:`MASS_FAILURE_WINDOW_S` answers "" -- not because
    the holds came back, but because a refusal nothing can lift stops the
    swarm for good. The tick records the lapse and says so; until then this
    refuses, which is the fail-closed half.
    """
    p = _state_file()
    try:
        st = json.loads(p.read_text())
    except FileNotFoundError:
        return ""                       # nothing was ever stored: no holds
    except (OSError, ValueError):
        # There was a file and it is unreadable: the torn state itself. It
        # refuses for one window from when its bytes landed, then lapses --
        # the same cap the marker inside a quarantined state gets, so both
        # spellings of "torn" end (and neither ends at once).
        try:
            torn_s = p.stat().st_mtime
        except OSError:
            return str(p)                # cannot even date it: refuse, unfixed
        return str(p) if _now() - torn_s <= MASS_FAILURE_WINDOW_S else ""
    if isinstance(st, dict) and st.get("holds_unknown"):
        if not _torn_stands(st, _now()):
            return ""
        return str(st["holds_unknown"])
    return ""


def held(model: str, holds: dict | None = None) -> str | None:
    """Why ``model`` is held (its kind), or None. A model with no name in the
    task is never held: an empty model cannot be told apart across tasks.

    Fails CLOSED: when the holds are unknown, no model is free, and the
    answer says why. A state file that does not parse holds EVERY named
    model with the kind ``holds-unknown``: the tick cannot say which models
    the last pass held, and answering None there is the fail-open the torn
    file caused -- a held model started again on the very pass that lost the
    hold (how one torn write re-armed the endpoint a mass failure had
    already been recorded against). The next tick re-earns the true holds
    from the members' own logs (``_holds`` reads them from disk) and writes
    a fresh state, which clears this.
    """
    if not model:
        return None
    if holds is None:
        h = model_holds()
        if not h and holds_unknown():
            return HOLD_UNKNOWN
    else:
        h = holds
    row = h.get(model)
    return row.get("kind") if row else None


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


def loop(every_s: float = 60, *, ticks: int = 0, sleep=time.sleep, log=print) -> int:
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
                            # The REASON, not just the flag: a bare "held": true
                            # is what a full disk and a lapsed marker looked like
                            # in the log, identically, while they need opposite
                            # responses from the person reading it (2026-12-07).
                            "why": str(did.get("held") or "")[:300],
                            "state": str(did.get("state") or ""),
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
