"""The start gate's room question, and why a held queue waits.

``wave._room`` answers "may one more member start on this host?". The
answer has two halves, and ``start`` used to keep only the first: it called
``_room(cfg)[0]`` and threw the sentence away, so ``wave status`` showed a
member as ``queued`` with empty marks while the reason sat unread in the
tuple ("load 707 on 384 cores", 2026-12-19 log). This module is the ONE
place the sentence is produced; ``start`` records it (with since when) and
``status`` shows it -- nobody recomputes or restates it.

The rule itself is unchanged: every start holds while the load is above
``max_load_per_core`` x cores, whoever's load it is. The guard's own-share
rule (``guard_min_own_cpu_share``) only decides whether to STOP members
already running; a start adds load, so a busy shared host holds new
members whatever the swarm's own share is.

Seam note for tests: the load is read through ``os`` (the whole stdlib
module) and the memory through :func:`guard.host_readings`, the guard's
own seam, so the host in the envelope suite reads identically here and in
the guard.
"""
from __future__ import annotations

import os
import time

from . import guard


def start_room(cfg: dict) -> tuple[bool, str]:
    """``(ok, why_not)``: whether this host has room for one more member.

    The contract ``wave._room`` always had -- the sentence is the refusal
    the gate made, word for word. ``cfg`` is the wave settings dict: only
    ``max_load_per_core``, ``min_available_gb`` and ``min_available_frac``
    are read from it, and ``host_headroom`` when that block is on: the host
    watch's light (GELB and ROT start nothing), its headroom (0 starts
    nothing, fail-safe on a stale or missing reading) and the quiet window.
    """
    try:
        from . import host_headroom
        why = host_headroom.start_refusal(cfg)
        if why:
            return False, why
    except Exception as exc:  # a broken reader holds, it never waves through
        return False, f"host headroom unreadable ({type(exc).__name__})"
    try:
        load1 = os.getloadavg()[0]
        cores = os.cpu_count() or 1
        if load1 > cores * float(cfg["max_load_per_core"]):
            return False, f"load {load1:.0f} on {cores} cores"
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
    text = str(why)
    if text.startswith("host"):
        return "host"
    return "load" if text.startswith("load") else "memory"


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
