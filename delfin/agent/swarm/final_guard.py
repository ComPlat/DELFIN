"""The guard in front of a member's final mark.

Extracted from ``swarm/stages.py`` (the size ratchet: the stage module may
not grow). ``stages._mark_final`` -- the ONE writer of a ``final`` marker --
calls :func:`final_guard` before it marks, so no final path can forget the
check (the measured shape: 2026-12-11, a member ended on the endpoint's
404 'Model alias-... not found' with zero commits and the ``no_realrun``
path finalised it whatever its stop_reason was; the integrator proceeded as
if the arm delivered; an arm that ended 'budget' with no commit was finalised
the same way).
"""
from __future__ import annotations

import subprocess
from pathlib import Path

from . import gitrefs, landcheck, wave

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

    A member that never ran (its log names a start failure) keeps its own,
    better-informed hold shape -- ``stages.advance`` classifies that ending
    before any final path can reach it, and
    test_a_member_start_is_pinned_and_a_hung_start_is_classified.py pins it.
    """
    # The rework case (the jam, measured 2026-12-18): a member whose final
    # was reopened by a resume and whose resume delivered nothing is HELD
    # here -- ONE prefixed retry first, then the hold -- never re-finalled
    # from its previous land-duty record. This is the door every final
    # path already passes, so no other stage can forget the check.
    step = rework_step(run, tid)
    if step is not None:
        return step
    try:
        a = wave.load_state(run)["agents"].get(tid)
    except (wave.WaveError, KeyError, TypeError):
        return None
    if not a:
        return None
    res = wave._last_result(Path(a["log"]))
    stop = str(res.get("stop_reason") or "")
    if stop not in ENDED_WITHOUT_ANSWER:
        return None
    if stop != "error" and (branch_commits(run, a.get("task") or {}, a) or 0) > 0:
        return None
    if wave.never_started(Path(a["log"])):
        return None                      # the start's hold owns that ending
    err = str(res.get("error") or "")[:160]
    why = (f"ended {stop}" + (f" ({err})" if err else "")
            + (" with no commit on its branch" if stop != "error" else "")
            + ": not final until a person or the mass-failure alarm decides")
    return undelivered(run, tid, why)


# ---------------------------------------------------------------------------
# The rework-not-done hold.
#
# The jam root cause, measured 2026-12-18: a lander that already carries a
# ``final`` is resumed with review findings (a rework note); its resumed
# session ends WITHOUT a new commit, and the stage never looks at the ending
# again -- ``stages.advance`` skips a member whose final stands and no resume
# reopens it, so the unchanged PR was pushed as a "rework" (q-r1092-branch-
# prefix, f-incremental-land-check, q-reviewers-learn). ONE predicate answers
# "the resume produced work"; the hold is the state machine around it.
# ---------------------------------------------------------------------------

#: The retry prefix the ONE automatic retry carries: the field case was 222
#: tool calls of exploration and nothing committed, so the retry is told to
#: commit after each step.
RETRY_PREFIX = "Do not explore; commit after each step"


def reopen_final(run: str, tid: str, note: str) -> None:
    """REOPEN a member whose ``final`` stands: take the final away, keep the
    resume note, and record the branch head the resume started from.

    Called from ``wave.resume``, so every resume path (a person's verb, the
    stage, the queue drain) reopens the same way. The final is REMOVED, not
    kept: ``stages.advance`` skips a final member, ``guard.find_stalls``
    skips it too, and ``after: [run/tid.final]`` waits on it -- a stale
    final that satisfies any of them is the jam itself.
    """
    d = wave.run_dir(run)
    (d / f"{tid}.final").unlink(missing_ok=True)
    (d / f"{tid}.resume_note").write_text(note)
    (d / f"{tid}.resume_head").write_text(_branch_head(run, tid))
    wave.record(run, "final_reopened", tid, note=note[:400])


def _branch_head(run: str, tid: str) -> str:
    """The member worktree's current HEAD, or '' when git cannot answer."""
    try:
        state = wave.load_state(run)
        wt = Path((state["agents"].get(tid) or {}).get("worktree") or ".")
        return wave._git(wt, "rev-parse", "HEAD")
    except (wave.WaveError, subprocess.CalledProcessError, OSError, KeyError):
        return ""


def resume_produced_work(run: str, tid: str) -> tuple[bool, str]:
    """Did the resume produce work? ``(ok, why)`` -- ONE predicate for every
    caller: the hold in ``stages.advance``, the ONE retry, and the
    security-posture resume case (wave q-audit-verify-lock-r2 builds on the
    same question, so there is no second copy).

    * no ``<tid>.resume_note`` -- not a resume case: ``(True, ...)``, since a
      member nobody resumed is not held and nothing waits on it;
    * no commit on the branch since the note -- nothing was delivered:
      ``False``, naming ``0 commits since the resume note``;
    * commits, but the land duty's record still names the PRE-resume head --
      the duty has not measured the new work: ``False``, naming
      ``the land duty measured``;
    * commits AND a record of the current head -- delivered and measured:
      ``True``, naming the commit count.
    """
    d = wave.run_dir(run)
    note = d / f"{tid}.resume_note"
    if not note.exists():
        return True, "no resume note: not a resumed member, nothing held"
    # Commits SINCE the note: the reopen recorded the head the resume
    # started from (<tid>.resume_head), so the count is that range in the
    # member's worktree -- commits made AFTER the reopen, not commits
    # ahead of the base (which would count pre-resume work as the
    # rework's deliverable).
    start = (d / f"{tid}.resume_head").read_text().strip()
    n = _commits_since(run, tid, start)
    if n == 0:
        return False, "rework not done: 0 commits since the resume note"
    rec = landcheck.read_record(run, tid) or {}
    head = _branch_head(run, tid)
    if str(rec.get("head") or "") != head:
        return False, "the land duty measured the old head, not the new one"
    return True, f"{n} commit since the resume note, and the land duty measured it"


def _commits_since(run: str, tid: str, start: str) -> int | None:
    """Commits HEAD carries that the recorded resume head does not; None
    when git cannot answer (UNKNOWN -- the caller reads it as "may have
    delivered", the same rule ``branch_commits`` keeps)."""
    if not start:
        return None
    try:
        state = wave.load_state(run)
        wt = Path((state["agents"].get(tid) or {}).get("worktree") or ".")
        return int(wave._git(wt, "rev-list", "--count", f"{start}..HEAD") or 0)
    except (wave.WaveError, subprocess.CalledProcessError, OSError, KeyError):
        return None


def rework_step(run: str, tid: str) -> dict | None:
    """The stage's step for a member whose final was reopened and whose
    resume produced nothing: ONE retry, then the hold.

    Called from ``stages.advance`` in the tick, after the ending is known.
    ``<tid>.rework_retry`` carries ``1`` when the retry was spent, so the
    second failure is held instead of being retried again; the hold marker
    ``<tid>.rework_not_done`` carries the reason, ``wave.status`` shows it,
    and ``stall_reader`` reads it as the jam report's ``rework`` row. None
    when the member is not a rework case, so ``advance`` goes on as before.
    """
    d = wave.run_dir(run)
    if not (d / f"{tid}.resume_note").exists():
        return None
    ok, why = resume_produced_work(run, tid)
    if ok:
        return None                      # work delivered: the normal paths own it
    if "0 commits" not in why:
        # Commits, but the duty's record still names the pre-resume head:
        # the resume DID produce work, so the hold's predicate does not
        # fire -- no retry, no hold. The land self-check refuses the final
        # until the duty re-measures, and that is the path that owns it.
        return None
    if (d / f"{tid}.rework_retry").exists():
        # The retry was spent and the resume STILL delivered nothing: held
        # for a person, once recorded -- later ticks say the hold and do
        # nothing else -- visible in wave status and in the jam report,
        # never final, so every ``after: [run/tid.final]`` wait keeps
        # waiting and no consumer sees the stale final.
        if not (d / f"{tid}.rework_not_done").exists():
            a = wave.load_state(run)["agents"].get(tid) or {}
            res = wave._last_result(Path(a.get("log") or ""))
            stop = str(res.get("stop_reason") or "no answer")
            (d / f"{tid}.rework_not_done").write_text(
                f"rework not done: {stop}, 0 commits since the resume note\n")
            wave.record(run, "member_rework_held", tid, why=stop[:200])
        return {"id": tid, "did": "held as rework-not-done",
                "why": (d / f"{tid}.rework_not_done").read_text().strip()[:120]}
    (d / f"{tid}.rework_retry").write_text("1")
    wave.record(run, "rework_retry", tid)
    a = wave.load_state(run)["agents"].get(tid) or {}
    res = wave._last_result(Path(a.get("log") or ""))
    stop = str(res.get("stop_reason") or "no answer")
    from . import stages                # late: stages imports this module
    got = wave.resume(run, tid, f"{RETRY_PREFIX}. mode:{stop}", fresh=True,
                      wait_max_s=stages._stage_wait_s())
    if isinstance(got, dict) and not got.get("resumed"):
        return {"id": tid, "did": "rework retry queued",
                "why": str(got.get("why") or "")}
    return {"id": tid, "did": "rework retry", "why": stop[:120]}


def stall_row(run: str, tid: str) -> tuple[str, str] | None:
    """The jam report's ``rework`` row for a member the hold keeps: the kind
    and why ``stall_reader._stall_kind`` reports, or None when the hold is
    not standing. Read from the marker the hold wrote, the way ``wave.status``
    reads it -- the jam report is the stage's own words, not a re-derivation."""
    why = (wave.run_dir(run) / f"{tid}.rework_not_done")
    if not why.exists():
        return None
    return "rework", f"rework not done: {why.read_text().strip()}"
