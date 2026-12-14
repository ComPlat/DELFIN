"""The held-lander record: one hold event per hold, and one telling after its deadline.

A lander held by its self-check used to write ``land_selfcheck_held`` on every
tick pass (~2 min), and no person was ever told. This module owns the marker
``<tid>.held`` and the single telling: a hold is recorded once per change of
``(kind, key)``, and once it is older than ``agent.swarm.land_hold_deadline_h``
one attention item reaches a person. ``stages.py`` reaches the four sites in,
through the names re-exported there.
"""
from __future__ import annotations

import time

from . import wave


#: How long a held lander stays silent before a person is told (hours).
#: ``agent.swarm.land_hold_deadline_h``; 0 turns the telling off.
LAND_HOLD_DEADLINE_H = 6.0


def _now() -> float:
    """The wall clock the hold's deadline is measured on.

    One function, so a test can move time without patching the ``time`` module
    for everything else in this module (the scheduler's sleeps and the
    backend's timeouts are not a lander's hold). The stage re-exports this
    name; a caller that replaced ``stages._now`` (the test seam) is honoured.
    """
    from . import stages
    fn = getattr(stages, "_now", None)
    if callable(fn) and fn is not _now:
        return fn()
    return time.time()


def _land_hold_deadline_h() -> float:
    """``agent.swarm.land_hold_deadline_h``, read like the stage's other settings.

    ``land._swarm_settings()`` is the one reader of that section (the same call
    ``_land_test_slot`` makes for ``land_check_max_parallel``), so the setting
    behaves like its neighbours. A value that is not a number, or a negative
    one, is the default: a typo must not turn the telling into "never".
    """
    from . import land
    try:
        raw = land._swarm_settings().get("land_hold_deadline_h")
        h = float(raw) if raw is not None and raw != "" else LAND_HOLD_DEADLINE_H
    except (TypeError, ValueError):
        return LAND_HOLD_DEADLINE_H
    return h if h >= 0 else LAND_HOLD_DEADLINE_H


def _land_hold_tell(run: str, tid: str, held: dict, result: str) -> str:
    """Tell a person about ONE held lander, once per hold. Returns how.

    Two routes, and which one runs is decided here rather than by a caller:
    PR #1178's decision inbox (``proposal.py``) when it is on this tree, and
    else ``attention.emit_attention`` -- the very path ``guard._attention``
    uses, so a held run and a stopped run reach a person the same way.

    The count of findings comes from ``held["findings"]``, which the hold
    helper wrote when it recorded the event; nothing here re-reads the record.
    """
    n = int(held.get("findings") or 0)
    hours = _land_hold_deadline_h()
    title = f"Swarm {run}/{tid}: held on its self-check, silent {hours:g}h"
    detail = (f"{tid} in run {run} has been held for more than {hours:g}h. "
              f"{n} blocking finding(s); the harness's record is {result}. "
              "A person decides: release after a waiver, rework, or close.")
    options = ["release after a person's waiver", "rework", "close"]
    try:
        from . import proposal as _proposal
    except ImportError:
        _proposal = None
    if _proposal is not None and hasattr(_proposal, "proposal"):
        try:
            _proposal.proposal(run, tid, kind="land_hold",
                               question=detail, options=options)
            return "proposal"
        except Exception as exc:      # the inbox is worth a retry, not the telling
            wave.record(run, "land_hold_proposal_failed", tid,
                        error=f"{type(exc).__name__}: {exc}"[:200])
    try:
        from delfin.agent.attention import emit_attention
        emit_attention("session_state", title=title, detail=detail[:400],
                       options=options, workspace=str(wave.root()))
        return "attention"
    except Exception as exc:          # fail CLOSED: the hold stays escalated=0
        wave.record(run, "land_hold_tell_failed", tid,
                    error=f"{type(exc).__name__}: {exc}"[:200])
        return ""


def _land_hold_release(run: str, tid: str, why: str) -> None:
    """End a hold: drop ``<tid>.held``, recorded once.

    Called when the result is clean, or when the hold's key no longer describes
    what the lander is being held for -- a different findings set, a different
    HEAD, a different attempt count. Recording the release ONCE (rather than on
    every pass) is the other half of the same defect: a released hold that is
    reported every 2 minutes is the noise the hold itself used to make.
    """
    marker = wave.run_dir(run) / f"{tid}.held"
    if not marker.exists():
        return
    marker.unlink(missing_ok=True)
    wave.record(run, "land_selfcheck_released", tid, why=why[:200])


def _land_hold(run: str, tid: str, kind: str, key: str, *,
               findings: int = 0, result: str = "") -> dict:
    """The one holder for a lander: record its hold ONCE, and tell a person later.

    THE DEFECT this replaces (measured 2026-12 on nine runs): four sites in this
    module each called ``wave.record(run, "land_selfcheck_held", ...)`` on every
    pass, and the tick runs every ~2 minutes. w252 carried 2,283 held events and
    w275 1,228 over 36-64 h. Nothing read them, and no person was ever told: a
    log nobody reads is not a person being told.

    So the hold lives in a marker, ``<tid>.held``, and an event is recorded only
    when the marker's ``(kind, key)`` CHANGES. ``key`` is what the site is
    holding on -- the findings hash, the attempt count, the reason text -- so a
    lander that gets a different result is a new hold and says so.

    The deadline is the second half: once the marker's ``since`` is older than
    ``land_hold_deadline_h`` and ``escalated`` is not set, a person is told, and
    ``escalated`` is stamped so the telling happens exactly once per hold.

    Returns the row the tick shows, unchanged in shape from what the four sites
    returned before -- the caller adds its own ``why`` sentence.
    """
    from ..state_file import read_json, write_json_atomic
    marker = wave.run_dir(run) / f"{tid}.held"
    now = _now()
    try:
        held = read_json(marker, default=None) or None
    except Exception:                 # a damaged marker is a NEW hold, not a crash
        held = None
    if held is not None and str(held.get("kind")) != kind:
        _land_hold_release(run, tid, f"the hold changed from {held.get('kind')} to {kind}")
        held = None
    if held is not None and str(held.get("key")) != key:
        # Same kind, a different ground: a new result is a new hold, and the one
        # it replaces ends here rather than lingering with a stale deadline.
        _land_hold_release(run, tid, "the result this hold was on changed")
        held = None
    if held is None:
        held = {"since": now, "kind": kind, "key": key,
                "findings": int(findings), "result": result, "escalated": None}
        write_json_atomic(marker, held, mode=0o644, indent=1)
        wave.record(run, "land_selfcheck_held", tid, hold=kind, key=key,
                    findings=int(findings), since=round(now, 1))
        return held
    hours = _land_hold_deadline_h()
    age_h = max(0.0, now - float(held.get("since") or now)) / 3600.0
    if hours and not held.get("escalated") and age_h >= hours:
        how = _land_hold_tell(run, tid, held, str(held.get("result") or result))
        if how:
            held["escalated"] = {"at": round(now, 1), "by": how, "after_h": round(age_h, 2)}
            write_json_atomic(marker, held, mode=0o644, indent=1)
            wave.record(run, "land_hold_escalated", tid, by=how,
                        after_h=round(age_h, 2), findings=int(held.get("findings") or 0))
    return held
