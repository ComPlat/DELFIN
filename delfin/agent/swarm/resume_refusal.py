"""A resume the rules refused is its own event, never a generic one.

The measured defect (package rrd, 2026-12-14): ``wave.resume`` answers a
refusal with ``{"resumed": False, "why": "stopped by a person"}`` and records
NOTHING, and the tick's drain drops a queue entry with the reason
``"launched"`` even when the launch half answered ``resumed: False``. A person
reading ``wave status`` or ``events.jsonl`` therefore cannot tell a resume the
rules refused from one that launched, from one that is merely queued, or from
a member that finished or failed -- the three readings share one silence.

Why a module and not two lines in ``wave.py``: ``swarm/wave.py`` is a
containment path (``land._GATE_SELF_PATHS``), so a member branch that edits it
is refused by the gate that would land it. The constant, the classifier and
the record live here, outside that path, and the same constant is what
``wave.py``'s refused entry needs -- the exact hunk is in ``scratch/PR.md``
for the operator, who applies it where a person, not a member, may write.

What a refusal IS, stated once so every path agrees: an answer that is not a
launch (``resumed`` falsey), not a wait for room (``queued``) and not an error.
The three are different facts and only the first is a refusal:

  ==========================  ==========  ========  ===========
  answer                      resumed     queued    a refusal
  ==========================  ==========  ========  ===========
  the session started again   True        --        no
  no room under the caps      False       True      no (it waits)
  the rules refused it        False       --        YES
  the call raised             --          --        no (an error)
  ==========================  ==========  ========  ===========

A refusal is recorded ONCE per member and reason, the shape
``roster.refuse_start`` already uses for ``start_refused``: the run's event log
IS the record, and a tick (or a person) that asks again would otherwise append
the same sentence on every pass.
"""
from __future__ import annotations

from . import wave

#: The one drop reason a refused resume carries. It is a DROP REASON as well as
#: an event field: ``wave._queue_drop`` truncates its reason to 200 characters,
#: and ``"launched"`` -- the generic word this replaces on the refused path --
#: is what made a refusal read as a launch. Every refusal path uses this
#: string; none of them writes a sentence of its own.
RESUME_REFUSED = "refused: not resumed"

#: The event kind. One kind, so a reader greps one word.
EVENT = "resume_refused"

#: Every reason a resume-queue entry may leave the queue with, as ONE closed
#: set: the drop sites in ``wave._queue_drop`` write from it and the readers
#: (``wave status``, ``events.jsonl``) test membership of it, so a site cannot
#: invent a seventh verdict a reader does not know. ``RESUME_REFUSED`` is the
#: one this package exists for; the other five name what a refusal is NOT --
#: a launch, a member that got what the queue wanted, a wait that ended, a
#: launch that raised.
RESUME_LAUNCHED = "launched"
RESUME_MEMBER_GONE = "the member is gone"
RESUME_SUPERSEDED = "started meanwhile"
RESUME_WAITING = "queued for room"
RESUME_LAUNCH_FAILED = "launch failed"
DROP_REASONS = (RESUME_LAUNCHED, RESUME_REFUSED, RESUME_MEMBER_GONE,
                RESUME_SUPERSEDED, RESUME_WAITING, RESUME_LAUNCH_FAILED)


def is_refusal(answer) -> bool:
    """Whether ``answer`` is a resume the rules refused.

    A launch is not a refusal; a wait for room is not a refusal (it is queued,
    and the tick launches it when a place frees); an error answer is not a
    refusal either -- the call did not run, so nothing refused it. Anything
    that is not a dict cannot be read as an answer and is not classified.
    """
    if not isinstance(answer, dict):
        return False
    if answer.get("error"):
        return False
    return not answer.get("resumed") and not answer.get("queued")


def why(answer) -> str:
    """The refusal's own sentence (``answer["why"]``), or "" when it names
    none. The answer's word is what a person needs -- "stopped by a person",
    "still running", the roster's sentence -- and this function does not
    paraphrase it."""
    return str((answer or {}).get("why") or "")[:200] if isinstance(answer, dict) else ""


def refusals(run: str) -> list[dict]:
    """Every ``resume_refused`` event of ``run``, oldest first.

    Read through ``wave.events``, the module that owns the log's JSONL shape
    and already answers "could not read" as no events. A second parser here
    would be the duplication the census counts.
    """
    try:
        events = wave.events(run)["events"]
    except (wave.WaveError, OSError, ValueError):
        return []
    return [e for e in events if e.get("kind") == EVENT]


def note_refusal(run: str, tid: str, answer) -> dict:
    """Record a refused resume for ``run/tid``, unless that refusal is already
    the newest one this run holds; return what was recorded.

    ``{"recorded": bool, "reason": RESUME_REFUSED, "why": ..., "error": str}``.
    A write that fails says so in ``error`` instead of pretending: the refusal
    already happened, so the caller's answer keeps standing, but the record
    that was NOT written is named rather than hidden (a log the person trusts
    reads as "no refusal" otherwise).

    Recorded once per (member, reason): a person may type the verb again and a
    stage retries, and neither is evidence of a second, different refusal.
    """
    reason = why(answer)
    for e in refusals(run):
        if str(e.get("id") or "") == str(tid or "") and str(e.get("why") or "") == reason:
            return {"recorded": False, "reason": RESUME_REFUSED, "why": reason,
                    "error": ""}
    try:
        wave.record(run, EVENT, tid, reason=RESUME_REFUSED, why=reason)
    except OSError as exc:
        return {"recorded": False, "reason": RESUME_REFUSED, "why": reason,
                "error": f"{type(exc).__name__}: {str(exc)[:160]}"}
    return {"recorded": True, "reason": RESUME_REFUSED, "why": reason, "error": ""}


def last_drop(run: str, tid: str) -> dict:
    """This member's most recent resume-queue verdict, for its ``wave status``
    row: ``{"reason", "why", "at"}``, or ``{}`` when it has none.

    The queue row vanishes when an entry is dropped, so the verdict belongs on
    the MEMBER row -- a person reading ``wave status`` after a refusal must see
    it there, not nowhere. Read through ``wave.events``, the log's one parser,
    and keep the LAST match, so a member resumed, refused and queued again
    never shows a stale verdict. The log both events share is the record; this
    is a projection of it, not a second store.

    ``reason`` is one of :data:`DROP_REASONS`, or "" for an event written
    before the field existed -- which is how a reader tells an old log from one
    that lost the verdict.
    """
    out: dict = {}
    for ev in wave.events(run).get("events") or []:
        if (ev.get("id") == tid
                and ev.get("kind") in ("resume_dequeued", EVENT)):
            out = {"reason": str(ev.get("reason") or ""),
                   "why": str(ev.get("why") or "")[:200],
                   "at": float(ev.get("t") or 0.0)}
    return out


def rows(run: str) -> list[dict]:
    """The refusals of ``run`` as status rows, for ``wave status``.

    ``[{"id", "reason", "why", "at"}]``, oldest first: the member, the one
    constant, the refusal's own sentence, and when it was recorded. The shape
    is a projection of the event, not a second record.
    """
    return [{"id": str(e.get("id") or ""), "reason": str(e.get("reason") or ""),
             "why": str(e.get("why") or ""), "at": e.get("t")}
            for e in refusals(run)]
