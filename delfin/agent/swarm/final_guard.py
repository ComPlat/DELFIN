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

import json
from pathlib import Path

from . import claim_gate, gitrefs, wave

#: The endings that deliver nothing: the endpoint or model refused the
#: session (``error``), or the run's own allowance ran out (``budget``,
#: ``timeout``) leaving no commit behind. An ``error`` end is held whatever
#: its commit count -- a refusal is not a result; budget/timeout ends with
#: commits did deliver something measurable and close as today (the dirty
#: hold owns uncommitted work).
ENDED_WITHOUT_ANSWER = ("error", "budget", "timeout")

#: The engine's own words when its per-turn OUTPUT backstop stops a turn
#: (``api_client``: "This turn generated an unusually large amount of output
#: and was stopped as a safety backstop"). The result line folds that stop
#: to ``stop_reason`` 'budget', the same word as the run's own allowance, so
#: the notice is the one place the two can be told apart. A swarm member's
#: session is ONE turn, so this per-turn ceiling is a per-session ceiling
#: that does not scale with the run's time. Measured over the 7 days to
#: 2026-12-24: 131 of 313 undelivered holds ended on it, every one on a
#: reasoning model (its reasoning counts as output), at a median 40% of the
#: arm's time allowance -- the run's time was not used up. Pinned against
#: the engine's text by
#: tests/test_a_member_stopped_by_the_output_ceiling_is_resumed_once.py.
OUTPUT_CEILING_NOTICE = "generated an unusually large amount of output"

#: The marker of the one resume an output-ceiling ending gets. Not a hold:
#: a later ending that still left nothing is held as undelivered as before.
CEILING_RESUMED = "ceiling_resumed"

_CEILING_NOTE = (
    "Your session was stopped by the output ceiling of one turn (your "
    "reasoning counts toward it) after {calls} tool call(s), and your branch "
    "has no commit: as things stand nothing of your work survives. Your run "
    "time is not used up. Your earlier tool calls may not be in your history "
    "any more, so do not start the reading over: run `git status` and "
    "`git log --oneline -3`, then write the smallest step of your task that "
    "works, add its files by name and commit it now. Continue in small steps "
    "and commit after each one. If your task asks for a report rather than "
    "code, write that report now.")

#: The marker of the one resume a clean ENGINE stop gets (the chat -p result
#: ends 'error' and names the stop in ``error``: ``turn_outcome.stop_text``).
#: Before, such an ending was held at once with no reason at all.
ENGINE_STOP_RESUMED = "engine_stop_resumed"

_ENGINE_STOP_NOTE = (
    "Your session was ended by the engine, not by an error of the endpoint: "
    "{error}. Your branch has no accepted result yet. Do not repeat the call "
    "that ended it: if the same tool call failed or returned the same data "
    "again and again, take a different step (other arguments, a script that "
    "does the whole job, a long command run in the background); if the "
    "context was full, do not re-read what you already read -- run "
    "`git status` and `git log --oneline -3` and go on from there. Commit "
    "each working step by name. If your task asks for a report rather than "
    "code, write that report now.")


#: The run-name prefix of the read-only explorer runs: the fallback when a
#: task does not say ``report_only`` itself (the ops scripts know these runs
#: by the same prefix).
REPORT_ONLY_PREFIX = "x-"


def is_report_only(run: str, task: dict | None) -> bool:
    """Whether a member's deliverable is a report, not a commit.

    The task's own ``report_only`` field decides when it is there (a bool,
    or the strings 'true'/'false' a hand-written tasks.json carries); a task
    without it falls back to the run name (``x-`` runs are the read-only
    explorers). One answer for the whole swarm package: a caller that needs
    to tell a report-only member apart asks here, not its own copy of the
    prefix. Measured: 151 of the 313 undelivered holds of the 7 days to
    2026-12-24 were explorers, which end with zero commits by design."""
    flag = (task or {}).get("report_only")
    if isinstance(flag, bool):
        return flag
    if isinstance(flag, str) and flag.strip().lower() in ("true", "false"):
        return flag.strip().lower() == "true"
    return str(run).startswith(REPORT_ONLY_PREFIX)


#: A report-only member's deliverable (the explorers' rules name it) and the
#: fields every finding in it carries, with their types. The land side's
#: verifier drops an entry missing any of them, so an entry that would be
#: dropped there is not a delivery here either.
FINDINGS_FILE = "scratch/findings.json"
FINDINGS_SUMMARY = "scratch/FINDINGS.md"
FINDING_FIELDS = {"file": str, "line": int, "symbol": str, "claim": str,
                  "evidence": str, "severity": str, "reproduction": str}
FINDING_SEVERITIES = ("high", "medium", "low")


def _finding_valid(entry) -> bool:
    """One findings.json entry with every required field of its type, a
    severity of the three, and a file that names something."""
    if not isinstance(entry, dict):
        return False
    for name, kind in FINDING_FIELDS.items():
        value = entry.get(name)
        if not isinstance(value, kind) or isinstance(value, bool):
            return False
        if kind is str and not value.strip():
            return False
    return (entry["severity"] in FINDING_SEVERITIES
            and entry["file"].strip() != "None")


def report_delivered(wt) -> bool:
    """Whether the report-only member in worktree ``wt`` left its report.

    Its deliverable is ``scratch/findings.json``, a JSON list it rewrites
    after every finding. Delivered: the file parses as a list holding at
    least one schema-valid finding (:func:`_finding_valid`), or it is the
    empty list AND ``scratch/FINDINGS.md`` exists -- the explorers' written
    "nothing real found", which the rules count as a valid result. The empty
    list alone is what a member writes in its first minute, so it proves
    nothing. Read through ``member_files`` (no link is followed: the file is
    the member's to write). Measured over the 7 days to 2026-12-24: 151 of
    313 undelivered holds were explorers, which end with zero commits by
    design; in the x-explore-4 run, members held as undelivered had
    findings.json with 2 and 5 valid entries on disk."""
    from . import member_files
    if not wt:
        return False
    try:
        data = json.loads(member_files.read_text(wt, FINDINGS_FILE,
                                                 limit=8 * 1024 * 1024))
    except (OSError, ValueError):
        return False
    if not isinstance(data, list):
        return False
    if not data:
        return member_files.is_regular(wt, FINDINGS_SUMMARY)
    return any(_finding_valid(e) for e in data)


def ended_on_output_ceiling(log: Path) -> bool:
    """Whether the LAST session in member log ``log`` was stopped by the
    engine's per-turn output backstop. Only the notices between the last
    result line and the one before it count: a log carries every session of
    the member, and an earlier session's stop says nothing about this one."""
    try:
        lines = log.read_text(errors="replace").splitlines()
    except OSError:
        return False
    in_last = False
    for line in reversed(lines):
        if line.startswith('{"type": "result"'):
            if in_last:
                return False
            in_last = True
        elif in_last and line.startswith('{"type": "notice"'):
            try:
                text = str(json.loads(line).get("text") or "")
            except ValueError:
                continue
            if OUTPUT_CEILING_NOTICE in text:
                return True
    return False


def ceiling_resume(run: str, tid: str, res: dict, log: Path,
                   task: dict | None = None) -> dict | None:
    """Resume ONCE a member whose 'budget' ending was the output ceiling,
    not its run's allowance, and that left no commit; None otherwise.

    The same one-resume-then-hold shape as the dirty and claim paths: the
    first such ending is resumed with a note that names the stop and asks
    for a commit now (marker ``<tid>.ceiling_resumed``, event
    ``ceiling_resume``); a later ending finds the marker and the caller
    holds it as undelivered, as it held every such ending before.

    Why a resume and not the hold: over the same 7 days, an arm resumed
    after a zero-commit output-ceiling ending committed in its next session
    in 14 of 21 measured cases; of the 71 arms held instead, 1 was resumed
    by a person and 3 carry a commit today.

    A report-only member (:func:`is_report_only`) is never resumed here: its
    deliverable is not a commit, so a resume asking for one is spent for
    nothing (43 of the 153 ceiling endings of those 7 days were explorers).
    """
    if is_report_only(run, task):
        return None
    if ((wave.run_dir(run) / f"{tid}.{CEILING_RESUMED}").exists()
            or not ended_on_output_ceiling(log)):
        return None
    calls = len(res.get("tool_calls") or [])
    return _resume_once(
        run, tid, CEILING_RESUMED, "ceiling_resume",
        _CEILING_NOTE.format(calls=calls), "ceiling resume queued",
        "resumed: output ceiling",
        f"ended budget on the output ceiling after {calls} tool call(s) with "
        "no commit on its branch", tool_calls=calls)


def engine_stop_resume(run: str, tid: str, res: dict) -> dict | None:
    """Resume ONCE a member whose 'error' ending was a clean engine stop --
    the context window full, a no-progress loop, the identical-errors abort
    (``turn_outcome.RESUMABLE_ENGINE_STOPS``, named at the head of the
    result's ``error``); None otherwise. The shape of :func:`ceiling_resume`
    (marker ``<tid>.engine_stop_resumed``, event ``engine_stop_resume``); a
    later ending finds the marker and the caller holds it, now with the
    reason. A report-only member is resumed too: the note asks for its
    report, and the stop says nothing about its task."""
    from ..turn_outcome import engine_stop_of
    err = str(res.get("error") or "")
    stop = engine_stop_of(err)
    if not stop or (wave.run_dir(run) / f"{tid}.{ENGINE_STOP_RESUMED}").exists():
        return None
    return _resume_once(
        run, tid, ENGINE_STOP_RESUMED, "engine_stop_resume",
        _ENGINE_STOP_NOTE.format(error=err[:160]), "engine stop resume queued",
        f"resumed: engine stop {stop}", f"ended error on the engine's {stop}",
        stop=stop)


def _resume_once(run: str, tid: str, marker: str, event: str, note: str,
                 queued: str, did: str, why: str, **fields) -> dict:
    """Write ``<tid>.<marker>``, record ``event`` and resume ``tid`` with
    ``note``: the one-resume-then-hold step the ceiling and engine-stop
    paths share."""
    d = wave.run_dir(run)
    (d / f"{tid}.{marker}").write_text(note + "\n")
    wave.record(run, event, tid, **fields)
    from . import stages  # lazy: stages imports this module
    try:
        got = wave.resume(run, tid, note, wait_max_s=stages._stage_wait_s())
    except wave.WaitTimeout:
        # The note never reached the member: undo the marker so the next
        # pass asks again instead of holding on an ask nobody made.
        (d / f"{tid}.{marker}").unlink(missing_ok=True)
        raise
    if isinstance(got, dict) and not got.get("resumed"):
        # Queued for room (or declined): the marker stays, as on the claim
        # path, so the queue's single-entry rule holds and a declined resume
        # is held at the next ending instead of asked for every tick.
        return {"id": tid, "did": queued, "why": str(got.get("why") or "")}
    return {"id": tid, "did": did, "why": why}


def branch_commits(run: str, task: dict, a: dict) -> int | None:
    """How many commits ``a``'s branch is ahead of its base, or None when git
    cannot answer. None means UNKNOWN, and the caller reads it as "may have
    delivered": the hold refuses a member it can PROVE left nothing, and a
    git that cannot answer proves nothing.

    The read runs in the member's WORKTREE -- where the branch it counts
    actually lives -- falling back to the run state's ``repo``. Measured: a
    run state with no ``repo`` key made the old read run from the cwd, fail
    (exit 128), answer None, and -- fail-closed -- hold a member whose real
    branch had commits, shadowing the builder proof's hold at the same door.
    """
    try:
        state = wave.load_state(run)
    except wave.WaveError:
        return None
    wt = str(a.get("worktree") or "")
    repo = wt or str(state.get("repo") or ".")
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


def arm_commits(run: str, task: dict, state: dict | None = None, *,
                git_error: int | None = None) -> list[dict]:
    """The integrator's arms (its ``collect`` refs) with how many commits
    each branch is ahead of its base -- the ONE read of the arms, used by
    this door and by ``stages._arm_commits``. Refs of other runs are
    skipped: their worktrees are not this run's to read.

    ``state`` is the run state the caller already holds (loaded here when
    None). A git error counts as ``git_error``: None for the door, which
    reads it as UNKNOWN and fails closed; ``stages._integrator_empty``
    passes 0, its long-standing reading."""
    from . import gitrefs
    if state is None:
        try:
            state = wave.load_state(run)
        except wave.WaveError:
            return []
    repo = Path(state.get("repo") or ".")
    out = []
    for ref in task.get("collect") or []:
        orun, _, otid = str(ref).partition("/")
        if orun != run:
            continue
        a = (state.get("agents") or {}).get(otid)
        if not a:
            continue
        base = str((a.get("task") or {}).get("base") or gitrefs.DEFAULT_BASE)
        try:
            n = gitrefs.count_ahead(wave._git, repo, base, a["branch"])
        except gitrefs.GIT_ERRORS:
            n = git_error
        out.append({"id": otid, "branch": a["branch"], "commits": n})
    return out


#: The one line an integrator may write to merge nothing. The reason must be
#: NON-empty: ``nothing to merge because`` with nothing after it names no
#: reason, and the empty-branch final F1 measured carried exactly that shape.
NO_MERGE_LINE = "nothing to merge because"


def _no_merge_reason(wt: str) -> str | None:
    """The reason in the member's ``scratch/PR.md``, read through
    ``member_files`` (no link is followed: the file is the member's to
    write), or None when no line names a reason. A line
    ``nothing to merge because <non-empty reason>`` is the documented way an
    integrator says its empty branch is intentional."""
    from . import member_files
    if not wt:
        return None
    try:
        text = member_files.read_text(wt, "scratch/PR.md")
    except OSError:
        return None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(NO_MERGE_LINE):
            reason = line[len(NO_MERGE_LINE):].strip()
            if reason:
                return reason
            return None
    return None


def final_guard(run: str, tid: str) -> dict | None:
    """Why ``tid`` may NOT be marked final at its current ending; None when
    the ending may close it.

      * ``stop_reason`` 'error' -- the endpoint or model refused it. The
        error text is named in the hold; a person or the mass-failure alarm
        decides.
      * 'budget'/'timeout' with ZERO commits on its branch -- the run spent
        its allowance and left nothing measurable. A report-only member
        (:func:`is_report_only`) whose report is on disk
        (:func:`report_delivered`) did deliver and is not held.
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
    # No final on a LIVE member (the F1 race, t-tui-p0 2026-12-27): the pass
    # that called ``_mark_final`` may hold a state snapshot taken before a
    # resume brought the member back -- ``stages.advance`` skips members by
    # the snapshot's liveness and never re-examines a ``.final``. ``a`` is
    # read FRESH above, and the check comes FIRST: every hold below has side
    # effects (``undelivered`` writes ``<tid>.undelivered``, a
    # ``wave.HOLD_MARKERS`` member; ``ceiling_resume`` and
    # ``claim_gate.integrator_end`` RESUME the member), and none of them may
    # act on a running session. A DEFERRAL, not a hold: a plain row, so the
    # caller retries when the session ends.
    if wave.member_alive(a):
        return {"id": tid, "did": "final deferred", "why": "member is live"}
    res = wave._last_result(Path(a["log"]))
    stop = str(res.get("stop_reason") or "")
    task = a.get("task") or {}
    if stop in ENDED_WITHOUT_ANSWER:
        # A report-only member delivers its report, not a commit: a budget or
        # timeout ending with the report on disk closes like a commit does.
        delivered = stop != "error" and (
            (branch_commits(run, task, a) or 0) > 0
            or (is_report_only(run, task)
                and report_delivered(str(a.get("worktree") or ""))))
        if not delivered:
            if not wave.never_started(Path(a["log"])):
                if stop in ("budget", "error"):
                    resumed = (ceiling_resume(run, tid, res, Path(a["log"]), task)
                               if stop == "budget"
                               else engine_stop_resume(run, tid, res))
                    if resumed:
                        return resumed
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
    # No empty-integrator final (F1: ``pkg-int`` final, 0 commits, arms
    # ahead). The git read is the INTEGRATOR's: a non-integrator's branch
    # count decides nothing here, so it pays no git call per final (review
    # point 4). ``branch_commits`` answers None when git cannot -- and an
    # unknown branch FAILS CLOSED for an integrator: a guard that cannot
    # answer refuses, never passes (the arms
    # read above follows the same rule). The member's own ``scratch/PR.md``
    # reason does not pass the door: a person decides.
    if claim_gate.is_integrator(tid):
        n = branch_commits(run, a.get("task") or {}, a)
        arms = arm_commits(run, a.get("task") or {})
        ahead = [x for x in arms if x["commits"]]
        unknown = any(x["commits"] is None for x in arms)

        # The stage's own hand-on (``stages._integrator_empty``: resumed
        # once, then recorded with ``<tid>.integrator_empty`` and the best arm
        # named for the lander) is the answer to this very shape; its final
        # passes. The refusal is for every other path to a final.
        handed_on = (wave.run_dir(run) / f"{tid}.integrator_empty").exists()
        if n == 0 and ahead and not handed_on:
            reason = _no_merge_reason(wt)
            msg = "needs manager: empty integrator branch while arms have commits"
            if reason:
                msg += "; the member says: " + reason[:80]
            return undelivered(run, tid, msg)
        elif n is None or unknown:
            return undelivered(run, tid, "needs manager: cannot read the branch or the arms")
