"""Which ENDED swarm member will never move again, and why.

The stall reader behind ``guard.find_stalls`` for members whose session has
ended. A stage mark (``<tid>.asked``, ``<tid>.realrun`` ...) says which step
the stage took, not that no step is left; a hold the stage decided is read
from the run's own event log. Reads only; raises nothing.
"""

from __future__ import annotations

import json
from pathlib import Path

from . import stages, wave
from .claim_gate import CLAIMS_HOLD


#: The events ``stages.advance`` writes when it DECIDES to stop working a
#: member until a person looks: a lander's self-check that keeps finding (or
#: keeps failing), and a final mark the land hold refused. Both are the
#: stage's own words, so the tick reads them rather than re-deriving the
#: counts that produced them.
_STAGE_HOLD_EVENTS = ("land_selfcheck_held", "land_final_held", "claims_held",
                      "builder_proof_blocked", "builder_proof_held")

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
#: in ``guard.find_stalls``), ``.realrun_running`` (its real-run branch), and the
#: land-test bookkeeping ``.landtest_served`` / ``.landtest_remeasured``, which
#: are written only beside a ``.landtest_done``/``.landtest_seen`` that is in
#: this tuple. They are left out rather than given a row that would answer
#: "silent": a member with one of them still raises the unnamed ending, which is
#: the side to err on.
_STAGE_MARKS = ("asked", "realrun", "realrun_read_pending", "realrun_refused",
                "dirty", "dirty_resumed", "deliverable_asked", "no_deliverable",
                "empty_resumed", "integrator_empty", "error_resumes",
                "start_retried", "start_failed", "endpoint_failed", "undelivered",
                "held", "claims_resumed", "claims_unsupported", "ceiling_resumed",
                "engine_stop_resumed",
                "landtest_asked", "landtest_running", "landtest_done",
                "landtest_failed", "landtest_seen", "proof_held", "ref_tampered")

#: The ``(kind, id)`` of one run's events, in the order they were written. One
#: parse per run, shared by every member whose question is "what did the stage
#: do with me LAST" -- the event log is the stage's own record, and asking it
#: is what tells a hold the stage decided from a marker nobody continued.
def event_stream(run: str) -> list[tuple[str, str]] | None:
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
        if kind == _RESUME_EVENT or kind == "land_selfcheck_released":
            return ""                       # the stage started it again (or ended the hold)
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
    if "undelivered" in marks:
        # The hold this stage added for an ending that delivered nothing: an
        # endpoint refusal after the member had worked, or a budget/timeout
        # with no commit. ``final_guard`` owns it; a person or the
        # mass-failure alarm decides whether it goes on.
        return "held as undelivered"
    if "held" in marks:
        # The land stage's own hold (``<tid>.held``, land_hold): a held lander
        # waits on a person, and its hold is a step the stage stopped at.
        return "held on its self-check"
    if "ref_tampered" in marks:
        return "held by the ref guard"          # swarm.ref_guard: a person decides
    if "no_deliverable" in marks or "empty_resumed" in marks:
        return "held after its one resume"      # no_deliverable / integrator-empty
    if "dirty_resumed" in marks:
        return "held as dirty after its one dirty resume"
    if CLAIMS_HOLD in marks:
        # claim_gate's hold: the integrator was resumed once with the PR.md
        # claims nothing shows and ended still carrying them. It is re-derived
        # from PR.md on every pass, so a member that fixes its report clears
        # it on the next tick -- the report here is the hold's own reason.
        return "held after its one claim resume"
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


def ended_stall(run: str, tid: str, a: dict, d: Path,
                stream: "list[tuple[str, str]] | None", scan: "dict | None",
                lim: dict, now: float) -> "dict | None":
    """``{kind, min, why}`` for an ended member of a driven run, or None.

    A MARK IS NOT "NOTHING IS LEFT". ``<tid>.asked`` means the stage asked
    for its real runs -- the real run, the self-check and the final mark are
    still ahead of it. Every held lander of w252..w275 carries ``.realrun``,
    and all nine sat 36-64 h unreported behind a bare ``if marks:
    continue``. What is left is read from the stage's own order, and a hold
    the stage recorded is read from its own event line.

    ``scan`` is the tick's own member scan keyed ``run/id``
    (``guard._member_scan``, whose ``res`` is ``wave._last_result``):
    ``test_one_tick_parses_each_member_log_at_most_twice`` holds a tick to
    two parses per member. Without it (a bare ``find_stalls()``) the last
    result is parsed here, once, rather than reporting less than the tick.
    """
    row = scan.get(f"{run}/{tid}") if scan else None
    if row is None:
        res = wave._last_result(Path(a["log"])) if a.get("log") else {}
    else:
        res = row.get("res") or {}
    quiet = (now - wave._ended_at(f"{run}/{tid}")) / 60
    if stream is None:
        # The stage's record is there and cannot be read: no rule can say
        # what it did with this member, and silence here is exactly the miss
        # this reader was written to end. Reported under the plain "ended"
        # delay, so a member that only just ended is not the first thing a
        # person hears about.
        if quiet >= float(lim["stall_ended_min"]):
            return {"kind": "ended", "min": round(quiet),
                    "why": "ended and its run's event log cannot be read: a "
                           "person decides"}
        return None
    kind, why = _stall_kind(tid, d, stream, res)
    if not kind:
        return None
    # A start that died at its first request is named as soon as it has:
    # what the stage's next step waits for is its own error-resume pause,
    # not a reason to silence the report.
    if quiet >= (float(lim["stall_ended_min"]) if kind == "ended" else 0.0):
        return {"kind": kind, "min": round(quiet), "why": why}
    return None
