"""The guard in front of a member's final mark.

Extracted from ``swarm/stages.py`` (the size ratchet: the stage module may
not grow). ``stages._mark_final`` -- the ONE writer of a ``final`` marker --
calls :func:`final_guard` before it marks, so no final path can forget the
check (the measured shape: 2026-12-11, a member ended on the endpoint's
404 'Model alias-... not found' with zero commits and the ``no_realrun``
path finalised it whatever its stop_reason was; the integrator proceeded as
if the arm delivered; an arm that ended 'budget' with no commit was finalised
the same way).

2026-12-14, package clm: the guard is also where the INTEGRATOR's PR.md
claims are checked, because ``_mark_final`` is the one door every final path
walks through -- so an integrator whose report claims what ``scratch/`` does
not show is told at the END of the integrate stage, before the lander ever
sees it (14 of 20 refused land-tests had named exactly such a claim, at up
to 47 minutes each). The check itself lives in :mod:`.claim_gate`, imported:
it is the same implementation the land-test duty runs, so the two cannot
drift.
"""
from __future__ import annotations

from pathlib import Path

from . import claim_gate, gitrefs, wave

#: The endings that deliver nothing: the endpoint or model refused the
#: session (``error``), or the run's own allowance ran out (``budget``,
#: ``timeout``) leaving no commit behind. An ``error`` end is held whatever
#: its commit count -- a refusal is not a result; budget/timeout ends with
#: commits did deliver something measurable and close as today (the dirty
#: hold owns uncommitted work).
ENDED_WITHOUT_ANSWER = ("error", "budget", "timeout")


def branch_commits(run: str, task: dict, a: dict) -> int | None:
    """How many commits ``a``'s branch is ahead of its base, or None when git
    cannot answer. None means UNKNOWN, and the caller reads it as "may have
    delivered": the hold refuses a member it can PROVE left nothing, and a
    git that cannot answer proves nothing."""
    try:
        state = wave.load_state(run)
    except wave.WaveError:
        return None
    repo = Path(state.get("repo") or ".")
    base = str(task.get("base") or gitrefs.DEFAULT_BASE)
    try:
        # wave._git keeps its own cwd/env handling; the range is gitrefs'.
        return gitrefs.count_ahead(wave._git, repo, base, a["branch"])
    except (*gitrefs.GIT_ERRORS, KeyError):
        return None


def undelivered(run: str, tid: str, why: str) -> dict:
    """Hold a member whose session ended without an answer of any kind.

    Writes ``<tid>.undelivered`` carrying the reason, records one
    ``member_undelivered`` event, and returns the stage action. Nothing here
    marks the member final: ``wave.status`` shows the state ``undelivered``
    so a person (or the mass-failure alarm) decides. A resume is the way out,
    but the resume DOOR can itself refuse -- a person's stop the caller may
    not lift, a model the endpoint's roster retired -- and WHERE it refuses
    decides whether this marker survives: ``wave.resume`` unlinks
    ``wave.HOLD_MARKERS`` at the request (before the caps check) and again in
    ``_launch_resume``. A person's stop is refused BEFORE that unlink, so the
    marker stays; the roster check runs inside ``_launch_resume`` AFTER it,
    so the marker is already gone while nothing launched -- the hold is lost,
    not cleared by a launch (a queued resume clears it at the request too, by
    design). The verb records a refusal as ``resume_refusal.RESUME_REFUSED``
    (``mcp_server.h_resume``); a stage's own ``wave.resume`` records it only
    for the roster, and in ``wave.py``'s drain. The same
    hold shape as ``_endpoint_failed`` and ``_no_deliverable``; it differs in
    owning the endings THOSE deliberately leave alone: an error after tool
    calls, and any final path reached after the stage's own flow (asked /
    real run) ran its course."""
    (wave.run_dir(run) / f"{tid}.undelivered").write_text(why + "\n")
    wave.record(run, "member_undelivered", tid, why=why[:200])
    return {"id": tid, "did": "held as undelivered", "why": why[:120]}


def final_guard(run: str, tid: str) -> dict | None:
    """Why ``tid`` may NOT be marked final at its current ending; None when
    the ending may close it.

      * ``stop_reason`` 'error' -- the endpoint or model refused it. The
        error text is named in the hold; a person or the mass-failure alarm
        decides.
      * 'budget'/'timeout' with ZERO commits on its branch -- the run spent
        its allowance and left nothing measurable.
      * an INTEGRATOR whose ``scratch/PR.md`` claims what nothing in its
        worktree shows -- :func:`claim_gate.integrator_end` resumes it once
        with the findings, then holds it. This runs for every ending, not
        only the undelivered ones, and only for ``<pkg>-int`` members: the
        arms' reports are the integrator's to read, the land-test is the
        lander's, and this check is the integrator's own report's.

    A member that never ran (its log names a start failure) keeps its own,
    better-informed hold shape -- ``stages.advance`` classifies that ending
    before any final path can reach it, and
    test_a_member_start_is_pinned_and_a_hung_start_is_classified.py pins it.
    """
    try:
        a = wave.load_state(run)["agents"].get(tid)
    except (wave.WaveError, KeyError, TypeError):
        return None
    if not a:
        return None
    res = wave._last_result(Path(a["log"]))
    stop = str(res.get("stop_reason") or "")
    if stop in ENDED_WITHOUT_ANSWER:
        if not (stop != "error" and (branch_commits(run, a.get("task") or {}, a) or 0) > 0):
            if not wave.never_started(Path(a["log"])):
                err = str(res.get("error") or "")[:160]
                why = (f"ended {stop}" + (f" ({err})" if err else "")
                       + (" with no commit on its branch" if stop != "error" else "")
                       + ": not final until a person or the mass-failure alarm decides")
                # The undelivered hold outranks the claim check: an ending
                # that delivered nothing is the more fundamental fact, and
                # the claim check would otherwise hold the member on a
                # report it may never have been able to write.
                return undelivered(run, tid, why)
    wt = str(a.get("worktree") or "")
    if wt and claim_gate.is_integrator(tid):
        held = claim_gate.integrator_end(run, tid, wt)
        if held:
            return held
    return None
