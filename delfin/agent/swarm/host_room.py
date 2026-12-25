"""The start gate's room question, decided in one place.

``wave._room`` answers "may one more member start on this host?". It
grew two follow-ups in the 2026-12-19 log, and they live HERE rather
than back inside ``wave.py`` (whose size budget has no room left):

* **The refusal reason is the answer's other half.** ``start`` used to
  call ``_room(cfg)[0]`` and throw the sentence away, so ``wave status``
  showed a member as ``queued`` with empty marks while the real reason
  sat unread in the tuple ("load 707 on 384 cores"). This module is the
  ONE place the sentence is produced; ``start`` records it (with since
  when) and ``status`` shows it -- nobody recomputes or restates it.

* **The load hold honours the guard's own-share rule.** The guard
  (:mod:`.guard`) stopped sparing the swarm the moment the load was
  other people's work below ``guard_min_own_cpu_share`` (the measured
  case, 2026-12-19: load 707 from SQC ORCA and benchmark runners held
  8 waiting builders and 35 resumes while the swarm itself used about
  5 cores). ``_room`` still held every start on the RAW load. It now
  spares on the same reading -- the same
  :func:`guard.own_cpu_share` / :func:`guard._spared_by_share` pair the
  guard pass uses over the guard's own state, with no second share
  computation -- up to a hard ceiling: below the ceiling, other
  people's work may hold nothing back; above it the host is simply out
  of room whatever the share is. The memory check is unchanged and is
  never spared by a share (that rule lives in ``_spared_by_share``).

Seam note for tests: this module reads the load through ``os`` (the
whole stdlib module, so a test that patches ``guard.os.getloadavg`` --
which patches the module globally -- is seen here too) and reads
``/proc/meminfo`` through ``guard.Path`` (the name the test fixture
replaces). It is why the host in the envelope suite reads identically
here and in the guard.
"""
from __future__ import annotations

import os
import time

from . import guard

#: Hard ceiling on the start gate, load per core. Below it a low OWN
#: share spares starts (see the module docstring); above it every start
#: holds -- a host at two and a half times its core count is out of room
#: for one more member even when the swarm itself is nearly idle, and
#: without a ceiling the sparing would turn "the host is busy with the
#: neighbours" into "start anyway at any load". Chosen above the
#: measured field case (707 on 384 cores = 1.84 x, spared) and below the
#: point where a member's first minutes of ORCA are a fair share of a
#: host already at crisis load.
HARD_LOAD_PER_CORE = 2.5


def _own_share() -> float | None:
    """The swarm's share of the host's busy CPU over the guard's LAST
    sample window, through the guard's own :func:`guard.own_cpu_share`
    -- no second share computation.

    Read over a COPY of the guard state, never saved: the sample belongs
    to the tick (its 60 s heartbeat sets the window this is measured
    over), and a start loop polling every 30 s must not chop that window
    in half or leave two writers on one store. No sample yet (a host
    where the tick never ran, the first pass after an install) answers
    None, and None holds -- the guard does not fail open on a host that
    cannot answer either, and neither does this.
    """
    from . import wave
    try:
        st = dict(guard._load())          # shallow: own_cpu_share REPLACES
        members = wave.live_members()     # st["cpu"], it does not edit it
        trees = {f"{m['run']}/{m['id']}:{m['pid']}": guard._children(int(m["pid"]))
                 for m in members}
        return guard.own_cpu_share(st, trees)
    except Exception:  # an unreadable host share holds, it never frees a start
        return None


def start_room(cfg: dict) -> tuple[bool, str]:
    """``(ok, why_not)``: whether this host has room for one more member.

    Same contract ``wave._room`` always had -- the sentence is the
    refusal the gate made, word for word -- plus the own-share sparing
    on the load branch. ``cfg`` is the wave settings dict: only
    ``max_load_per_core``, ``min_available_gb`` and ``min_available_frac``
    are read from it.
    """
    try:
        load1 = os.getloadavg()[0]
        cores = os.cpu_count() or 1
        if load1 > cores * float(cfg["max_load_per_core"]):
            why = f"load {load1:.0f} on {cores} cores"
            ceiling = cores * HARD_LOAD_PER_CORE
            if load1 > ceiling:
                return False, f"{why}: past the hard ceiling " \
                              f"{ceiling:.0f}, no share spares a start"
            share = _own_share()
            lim = guard._limits()
            if share is None or guard._spared_by_share(why, share, lim) == "":
                return False, why
            # Spared: other people's work, the swarm's own share is below
            # the threshold and the host is under the ceiling. Fall
            # through -- the memory check is never spared.
    except OSError:
        pass
    try:
        avail_gb, total_gb = guard.host_readings()[2:4]
    except Exception:  # a host that cannot say its memory
        return True, ""
    if avail_gb is not None:
        need = max(float(cfg["min_available_gb"]),
                   float(cfg.get("min_available_frac") or 0) * float(total_gb or 0.0))
        if avail_gb < need:
            return False, f"{avail_gb:.0f} GB available"
    return True, ""


def _kind(why: str) -> str:
    """Which gate said it -- "load" or "memory" -- ignoring the numbers,
    so a hold that goes on for two hours at load 707 then 711 keeps its
    since stamp instead of restarting the clock on every pass."""
    return "load" if str(why).startswith("load") else "memory"


def note_room(run: str, room_ok: bool, why: str, launched: bool,
              ready_waiting: bool) -> None:
    """Fold one pass of the start loop into the run's held-room note.

    The loop calls it once per pass with what it decided; the state rule
    lives here: a pass that launched, or found the host free, ends any
    hold (a stale note is worse than none); a pass the host refused
    while ready tasks waited records the gate's own sentence; anything
    else leaves the note as it is. ``ready_waiting`` matters because a
    queue waiting on its DEPENDENCIES is not waiting on the host.
    """
    if room_ok or launched:
        clear_held(run)
    elif ready_waiting:
        note_held(run, why)


def note_held(run: str, why: str) -> None:
    """Record (or refresh) why the start gate holds THIS run's queue.

    Written the first pass the gate refuses and while it keeps refusing;
    a successful launch or a free host clears it (``clear_held``). The
    since stamp belongs to one KIND of refusal: the sentence may refresh
    with new numbers while the age keeps counting, and a switch (load ->
    memory) starts afresh. Idempotent -- the same sentence changes
    nothing and writes nothing. Written before the sleep it explains, so
    a crash cannot lose it.
    """
    from . import wave
    with wave._state_lock(run):
        st = wave.load_state(run)
        held = st.get("room_held") or {}
        text = str(why)[:200]
        if held.get("why") == text:
            return                             # same sentence: no write
        since = (float(held.get("since") or 0.0)
                 if held.get("kind") == _kind(text) and held.get("since")
                 else time.time())
        st["room_held"] = {"why": text, "since": since, "kind": _kind(text)}
        wave._save_state(run, st)


def clear_held(run: str) -> None:
    """The gate started a member: the queue no longer waits on the host.
    Absent is the normal state; a clear on an empty key writes nothing."""
    from . import wave
    with wave._state_lock(run):
        st = wave.load_state(run)
        if "room_held" not in st:
            return
        st.pop("room_held", None)
        wave._save_state(run, st)


def held_line(st: dict) -> str:
    """The held note as the sentence ``status`` shows it, or \"\".

    Reads what ``note_held`` wrote into the run state -- no re-deriving,
    the reason is the gate's own word plus the since stamp it carries."""
    held = st.get("room_held") or {}
    why, since = str(held.get("why") or ""), float(held.get("since") or 0.0)
    if not why or since <= 0.0:
        return ""
    age_min = max(0.0, (time.time() - since) / 60.0)
    return f"{why} (held for {age_min:.0f} min)"
