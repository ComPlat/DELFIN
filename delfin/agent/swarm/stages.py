"""The stage after a member ends: its real runs, the resume that reads them,
and the mark that it is final.

For each member of a run whose session has ended and that is not final:

  0. a member that ended on an endpoint error without writing PR.md is
     resumed after a pause, up to three times (``<tid>.error_resumes``);
  1. a reviewer (``no_realrun``) is final at once;
  2. a member that already had its real runs read (``<tid>.realrun``) is
     final ("after its real run");
  3. a member that wrote ``scratch/realrun.json`` gets them
     (``swarm/realrun.py``, outside its cage) and is resumed with a note
     pointing at ``scratch/realrun/summary.md``;
  4. a member that ended without asking is resumed once with a note asking
     for them (``<tid>.asked``); ending a second time without asking makes
     it final, and says so;
  5. a member whose session ended ``empty`` or ``max_tokens`` -- a stop
     reason that submitted nothing -- while its role's deliverable file is
     missing is resumed ONCE with a note naming it (``<tid>.deliverable_asked``);
     a second such ending holds it as ``no-deliverable``
     (``<tid>.no_deliverable``), visible in ``wave status``, never counted done.

Each step leaves a marker next to the member's log, so a stage that was
restarted continues where it stopped and never repeats a step. A later
task's ``after: ["run/tid.final"]`` waits for the third marker.
"""
from __future__ import annotations

import json
import math
import os
import re
import subprocess
import threading
import time
from pathlib import Path

from . import realrun, wave

MAX_PARALLEL_RUNS = 6
#: A member whose session ended on an endpoint error (a 503, a quota, a
#: timeout the retries did not outlast) and wrote no PR.md is resumed after
#: this pause, at most ``MAX_ERROR_RESUMES`` times: a provider outage is not
#: the member's result (2026-11-24: Blablador answered 503 for two models).
ERROR_RESUME_AFTER_S = 900
MAX_ERROR_RESUMES = 3
#: The stage's own beat (``serve``'s default ``every_s``, the tick's
#: interval). A resume the stage performs waits for room at most this long,
#: then gives up with a WaitTimeout the tick or serve answers with: a stage
#: that could not get room used to wait forever inside one tick, so the run
#: stopped being anyone's business (the field case, 2026-12-01).
STAGE_RESUME_WAIT_S = 60.0


def _stage_wait_s() -> float:
    """The room-wait budget for a resume the stage performs, capped by
    ``agent.swarm.wait_max_s``. A ceiling of ``<= 0`` is the documented
    "ceiling off" (the wave._DEFAULTS note, review S4): the stage then keeps
    its own beat instead of giving every wait up at once."""
    ceiling = float(wave.settings().get("wait_max_s", 3600.0))
    if ceiling <= 0.0:
        return STAGE_RESUME_WAIT_S
    return min(STAGE_RESUME_WAIT_S, ceiling)

#: The error-text marker a member's stage writes when its error resumes are
#: spent: the member is held as ``endpoint-failed``, never final -- a member
#: that never answered is not its task's result (2026-12-01: every member on
#: one model died at its first request with the same HTTP 400 and 24 members
#: were marked FINAL with zero work; their packages landed empty).


#: The furthest reset the stage will wait for on a quota error's own word:
#: the quotas that state a reset are hourly or daily, so a reset further
#: out than a day and an hour is a clock skew or a stale proxy answer and
#: is not trusted -- the flat ``ERROR_RESUME_AFTER_S`` applies instead
#: (the same clamp rule ``api_client._quota_429_reset`` uses for hourly).
_QUOTA_RESET_WAIT_MAX_S = 25 * 3600.0

_QUOTA_RESET_ABS_RE = re.compile(
    r"quota.{0,80}?resets at\s+(\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}(?::\d{2})?)"
    r"(?:\s*utc)?", re.IGNORECASE)
_QUOTA_RESET_REL_RE = re.compile(r"quota.{0,80}?resets in\s+(\d+)\s*s",
                                 re.IGNORECASE)


def _quota_reset_wait_s(error: str, log_age_s: float) -> float | None:
    """Seconds to stay quiet for a quota error that names its own reset
    (``429 ... quota ... resets at 2026-12-03 08:00 UTC`` / ``resets in
    1800 s``), or None when the error states none. The flat 15 min was the
    field finding (2026-12-03 review, S2): a daily quota that resets in six
    hours was retried every 15 minutes, burning all three error resumes
    inside the outage and holding the member as endpoint-failed for a
    capacity the endpoint had promised to return. Relative seconds count
    from the member's ending (the error answered then); an absolute stamp
    is read as UTC. A stated reset beyond a day and an hour is not trusted.
    """
    t = (error or "")
    m = _QUOTA_RESET_ABS_RE.search(t)
    if m:
        import datetime
        stamp = m.group(1)
        fmt = ("%Y-%m-%d %H:%M" if len(stamp) == 16 else "%Y-%m-%d %H:%M:%S")
        try:
            dt = datetime.datetime.strptime(stamp, fmt).replace(
                tzinfo=datetime.timezone.utc)
        except ValueError:
            return None
        wait = dt.timestamp() - time.time()
    else:
        m = _QUOTA_RESET_REL_RE.search(t)
        if not m:
            return None
        wait = int(m.group(1)) - log_age_s
    if wait > _QUOTA_RESET_WAIT_MAX_S:
        return None
    return max(0.0, wait)


#: What a member owes as its deliverable, decided by its role mechanically
#: from its task id (hf1, w100 field case: a reviewer ran 3.8 h, 102 tool
#: calls, ended ``[empty turn]`` with no report, and was marked final).
#: A reviewer (compose's ``zz-rev-*``, which commits nothing by design) has
#: its report ``scratch/REVIEW.md``; the lander, fixer, integrators, arms
#: and any plain member all end with ``scratch/PR.md`` -- the same file the
#: endpoint-error path already checks for every member. The check is
#: mechanical: the file exists as a regular file in the member's worktree.
_REVIEWER_ID = re.compile(r"^zz-rev(-|$)")


def _deliverable(tid: str) -> str:
    """The report path the member's role owes it (relative to its worktree)."""
    return "scratch/REVIEW.md" if _REVIEWER_ID.match(tid) else "scratch/PR.md"


#: The stop reasons that submitted nothing: PR #977 folds the engine's
#: ``empty_turn`` to ``"empty"`` and a backend cut-off to ``"max_tokens"``
#: (turn_outcome._ENGINE_STOP). A member ending with one of these wrote its
#: answer nowhere; whether the work itself is on disk is what the deliverable
#: check asks.
_UNANSWERED_STOPS = ("empty", "max_tokens")


#: The directory a member's reports live in. It is never counted as work
#: left uncommitted: ``scratch/PR.md`` is what the stage reads from there,
#: and a report on disk is not a commit anybody could take.
_SCRATCH_DIR = "scratch"


def uncommitted(wt) -> list[str]:
    """The tracked changes and untracked files in a member's worktree that
    git would commit, ``scratch/`` and everything git ignores excluded.

    Read with the harness's own git (``wave._git`` -> ``safe_git``), never
    by running anything of the branch's: a member's worktree is the member's
    to write, and a program its configuration names would otherwise run
    here, outside its cage. ``git status --porcelain`` lists a tracked
    modification, a deletion, a rename and an untracked path, and leaves out
    everything ``.gitignore`` covers, so one call answers both exclusions.
    A rename names its destination (``R  old -> new``): the destination is
    the path the commit would carry.

    The two-letter status code is sliced off only where it IS a code: a
    caller that strips git's output drops the leading space of an ordinary
    `` M path`` line, and slicing three characters from the stripped line
    turned ``delfin/x`` into ``elfin/x`` (a path nobody could find, measured
    on this repository). So the code is read as ``XY`` and the path starts
    after it, whatever whitespace the transport left.

    Empty on a git that fails, the same way ``wave.status`` reads a failed
    ``git status`` as no answer rather than as "dirty": a check that cannot
    read the worktree must not hold a member on the strength of its own
    error.
    """
    try:
        out = wave._git(Path(wt), "status", "--porcelain", cwd=Path(wt))
    except (subprocess.CalledProcessError, OSError):
        return []
    paths: list[str] = []
    for line in out.splitlines():
        if len(line) < 3:
            continue
        rest = line[2:]
        if " -> " in rest:                      # a rename: the new name counts
            rest = rest.split(" -> ", 1)[1]
        path = rest.strip().strip('"')
        if not path:
            continue
        if path == _SCRATCH_DIR or path.startswith(_SCRATCH_DIR + "/"):
            continue
        paths.append(path)
    return sorted(dict.fromkeys(paths))


#: How many paths a note or a marker names before it says "and N more". A
#: member's resume note is text a model reads, and a thousand-path list is
#: not: the count and the first names say what is there.
_DIRTY_SHOWN = 20


def _listing(paths: list[str]) -> str:
    """The first ``_DIRTY_SHOWN`` paths, comma-separated, plus a count when
    more were left out; a sentence when none can be named."""
    if not paths:
        return "(no file name could be read)"
    shown = ", ".join(paths[:_DIRTY_SHOWN])
    return shown + (f" and {len(paths) - _DIRTY_SHOWN} more"
                    if len(paths) > _DIRTY_SHOWN else "")


#: The note a member is started again with after its first start failed. It
#: never reached a turn, so there is nothing of its own to read back.
_START_AGAIN = ("Your first start ended before your first turn (a start-up "
                "failure on the host, not anything you did). This is a fresh "
                "start of the same task.")


def _no_deliverable(run: str, tid: str, deliv: str) -> dict:
    """Hold a member that ended unanswered a second time without its report.

    Writes ``<tid>.no_deliverable`` carrying the missing path, records one
    ``member_no_deliverable`` event, and returns the stage action. Nothing
    here marks the member final: ``wave.status`` shows the state
    ``no-deliverable`` so a person sees the held member, and only a resume
    (which clears the marker, the way it clears ``endpoint_failed``) goes on
    from it."""
    _mark(run, tid, "no_deliverable", f"ended without {deliv}\n")
    wave.record(run, "member_no_deliverable", tid, deliverable=deliv)
    return {"id": tid, "did": "held as no-deliverable",
            "why": f"ended empty/max_tokens twice without {deliv}"}


#: The note a member is resumed with when its worktree still carries work it
#: never committed. Fixed text, one note: the field cases (w122, w140) were
#: members that ended with the work on disk and the branch 0 commits ahead,
#: every one of them having been marked final -- so the note says what to do
#: rather than asking how it went.
_COMMIT_YOUR_WORK = """
Your worktree has uncommitted changes in {files}. Commit the work that
belongs to your task (git add the files, git commit with a message that says
what it does), or discard what does not belong (git checkout / rm), then end.
Nothing of it survives otherwise: a member whose worktree is dirty when its
session ends is held, and its files are named to the integrator instead of
being handed on as work.
"""


def _dirty_note(paths: list[str]) -> str:
    return _COMMIT_YOUR_WORK.format(files=_listing(paths))


def _dirty(run: str, tid: str, paths: list[str], wt: Path) -> dict:
    """Hold a member that ended with its worktree dirty a SECOND time.

    Writes ``<tid>.dirty`` carrying the paths, records one ``member_dirty``
    event, writes ``scratch/UNCOMMITTED.md`` into the member's own worktree
    (so the existing ``collect`` path -- ``wave._copy_in`` reads
    ``scratch/`` -- carries the names into the integrator's
    ``scratch/arms/<tid>/``), and returns the stage action. Nothing here
    marks the member final: ``stages.advance`` skips a member carrying this
    marker the way it skips a stopped one, ``wave.status`` reports it as
    ``dirty``, and only a resume goes on from it. The worktree itself is
    never touched beyond that file: the work stays where the member left it.
    """
    _mark(run, tid, "dirty", "\n".join(paths) + "\n")
    wave.record(run, "member_dirty", tid, files=paths[:50], n=len(paths))
    body = ("# Uncommitted work\n\n"
            f"This member ended twice with work its worktree still carried and its\n"
            f"branch did not: {_listing(paths)}\n\n"
            "The files are in the member's worktree, uncommitted. Nothing here\n"
            "lands unless someone takes them.\n\n"
            + "".join(f"- {p}\n" for p in paths[:_DIRTY_SHOWN]) + "\n")
    try:
        from . import member_files
        member_files.write_text(wt, "scratch/UNCOMMITTED.md", body, make_dirs=True)
    except OSError:
        # A worktree the harness will not write (a link in the way, a read-only
        # tree) does not change the hold: the marker and the event are what
        # ``wave status`` and the briefs read.
        pass
    return {"id": tid, "did": "held as dirty",
            "why": f"ended twice with uncommitted work: {_listing(paths)}"}


def _endpoint_failed(run: str, tid: str, why: str) -> dict:
    """Hold a member that ended on an endpoint error with its resumes spent.

    Writes ``<tid>.endpoint_failed`` carrying the error text, records one
    event, and returns the stage action. Nothing here marks the member
    final: ``stages.advance`` skips a member with this marker the way it
    skips a stopped one, and ``wave.status`` reports it as
    ``endpoint-failed`` -- a person sees the held member and its error
    instead of a final row that looks like finished work."""
    _mark(run, tid, "endpoint_failed", why + "\n")
    wave.record(run, "member_endpoint_failed", tid, error=why[:200])
    return {"id": tid, "did": "held as endpoint-failed", "why": why[:120]}

_READ_YOUR_RUNS = """
Your real runs are done: scratch/realrun/summary.md, and one log per probe
and side in scratch/realrun/. They were made outside your cage, on your
base and on your branch HEAD, same prompt and model, a fresh HOME each.

Judge them against the prediction you wrote before they ran. If the
branch is not better than the base where your task says it must be, say
so in the first line of scratch/PR.md -- that is a result, not a failure
to hide. If a run shows a defect, fix it, commit, and say that the fix has
not had a real run of its own. Then finish scratch/PR.md with the real
runs table, what it shows, and every suite you ran with its numbers. Do
not write scratch/realrun.json again.
"""

_ASK_FOR_RUNS = """
You ended without scratch/realrun.json. Nothing lands without a real run.
Write it now: up to three probes, each a prompt a person would type that
shows your change working ({"probes": [{"name": "...", "prompt": "...",
"workspace": "" or "repo", "turns": 20}]}). Write your prediction for each
probe into scratch/PR.md first, then end your turn: the runs are made for
you, and you are resumed to read them.
"""


def _in_flight(run: str, tid: str) -> bool:
    """A real run another process started and that still runs: a tick from
    a timer is a process of its own, and its in-memory ``busy`` is gone by
    the next one. The marker holds the starter's pid, and only a process
    that began before the marker was written can be that starter: a pid
    handed out again later is not a run in flight."""
    p = wave.run_dir(run) / f"{tid}.realrun_running"
    try:
        who = int(p.read_text().strip())
        return wave.alive(who) and wave.began_by(who, p.stat().st_mtime)
    except (OSError, ValueError):
        return False


def _mark(run: str, tid: str, kind: str, text: str = "") -> None:
    (wave.run_dir(run) / f"{tid}.{kind}").write_text(text)


#: compose names every integrator ``<pkg>-int``; inspect.py classifies the
#: same suffix. A member ending with commits is accepted as done whatever
#: its name; only an integrator gets the empty check, because it is the one
#: member whose whole product is the branch it leaves behind.
def _is_integrator(tid: str) -> bool:
    return tid.endswith("-int")


def _arm_commits(run: str, task: dict, state: dict) -> list[dict]:
    """The integrator's arms (its ``collect`` refs) with how many commits
    each branch is ahead of its base. Refs of other runs are skipped: their
    worktrees are not this run's to read."""
    repo = Path(state.get("repo") or ".")
    out = []
    for ref in task.get("collect") or []:
        orun, _, otid = str(ref).partition("/")
        if orun != run:
            continue
        a = (state.get("agents") or {}).get(otid)
        if not a:
            continue
        base = str((a.get("task") or {}).get("base") or "origin/main")
        try:
            n = int(wave._git(repo, "rev-list", "--count", f"{base}..{a['branch']}") or 0)
        except (subprocess.CalledProcessError, OSError, ValueError):
            n = 0
        out.append({"id": otid, "branch": a["branch"], "commits": n})
    return out


def _best_arm(run: str, task: dict, wt: Path, arms: list[dict]) -> dict | None:
    """The arm to hand on when the integrator ends empty: the one whose own
    measured report says it should land (its first line), then the one with
    the most commits. The arms' scratch/ sits collected in the integrator's
    worktree (``scratch/arms/<tid>/``), read through member_files, never by
    a bare open."""
    from . import member_files
    best = None
    for arm in arms:
        if not arm["commits"]:
            continue
        report = ""
        try:
            report = member_files.read_text(wt, f"scratch/arms/{arm['id']}/PR.md",
                                            limit=2000)
        except Exception:
            pass
        row = {**arm, "lands": report.lstrip("# \n").lower().startswith(("yes", "land"))
               or "should land" in report[:400].lower()}
        key = (row["lands"], row["commits"])
        if best is None or key > (best["lands"], best["commits"]):
            best = row
    if best is None:
        return None
    # The tests the arm brings, from its branch's diff against its base.
    repo = Path((wave.load_state(run).get("repo")) or ".")
    try:
        files = wave._git(repo, "diff", "--name-only",
                          f"{task.get('base') or 'origin/main'}..{best['branch']}").split()
    except (subprocess.CalledProcessError, OSError):
        files = []
    best["tests"] = [f for f in files if f.startswith("tests/")]
    return best


def _integrator_empty(run: str, task: dict, a: dict, wt: Path) -> dict | None:
    """An integrator whose branch is 0 commits ahead while an arm's branch
    is ahead is not done (w85, 2026-11-30: 9 of 10 integrators ended empty
    and the lander landed 1 package of 10; the work of 36 arms was lost).
    Returns the action the stage took, or None when the ending is accepted.

    First such ending: the integrator is resumed ONCE with a note naming
    the arms that have commits and where their reports are. Second: the
    wave records ``integrator-empty`` -- an event, a ``<tid>.integrator_empty``
    marker, and ``scratch/integrator-empty.md`` in the integrator's
    worktree, which the lander collects with its ``collect`` -- naming the
    best arm by its own measured report so the lander can take that arm's
    branch, with the arm's tests. Never silently."""
    if not _is_integrator(task["id"]):
        return None
    state = wave.load_state(run)
    repo = Path(state.get("repo") or ".")
    try:
        own = int(wave._git(repo, "rev-list", "--count",
                            f"{task.get('base') or 'origin/main'}..{a['branch']}") or 0)
    except (subprocess.CalledProcessError, OSError, ValueError):
        own = 0
    arms = _arm_commits(run, task, state)
    ahead = [x for x in arms if x["commits"]]
    if own or not ahead:
        return None
    d = wave.run_dir(run)
    tid = task["id"]
    listing = ", ".join(f"{x['id']} ({x['commits']} commit(s), {x['branch']})" for x in ahead)
    if not (d / f"{tid}.empty_resumed").exists():
        _mark(run, tid, "empty_resumed", listing + "\n")
        wave.record(run, "integrator_empty_resume", tid, arms=listing)
        try:
            wave.resume(run, tid,
                        "Your branch is 0 commits ahead of its base, but the arms you "
                        f"integrate have commits: {listing}. Their reports and scratch/ "
                        "are in your scratch/arms/. Turn their work into commits on your "
                        "branch, or finish scratch/PR.md saying what you kept and why "
                        "nothing should land.", wait_max_s=_stage_wait_s())
        except wave.WaitTimeout:
            # The room did not come: undo the marker so the next pass tries
            # again, and let the bounded wait's answer reach the caller.
            (d / f"{tid}.empty_resumed").unlink(missing_ok=True)
            raise
        return {"id": tid, "did": "resumed with empty branch",
                "why": f"0 commits while its arms have commits: {listing}"}
    best = _best_arm(run, task, wt, arms)
    lines = [f"# integrator-empty: {tid}", "",
             f"The integrator ended twice with 0 commits ahead of its base while "
             f"its arms had commits: {listing}.",
             "",
             "The lander should take the best arm's branch as this package:"]
    if best:
        tests = ", ".join(best["tests"]) or "(none named)"
        lines += ["",
                  f"- branch: {best['branch']} ({best['commits']} commit(s))",
                  f"- report: scratch/arms/{best['id']}/PR.md"
                  + (" (its first line says it should land)" if best["lands"] else ""),
                  f"- real runs: scratch/arms/{best['id']}/realrun/summary.md",
                  f"- tests: {tests}"]
    else:
        lines += ["", "No arm branch could be read; take none of this package."]
    from . import member_files
    member_files.write_text(wt, "scratch/integrator-empty.md", "\n".join(lines) + "\n",
                            make_dirs=True)
    _mark(run, tid, "integrator_empty", (best or {}).get("branch", "") + "\n")
    _mark(run, tid, "final", "ended twice with an empty branch while its arms had "
                             "commits; recorded as integrator-empty\n")
    wave.record(run, "integrator_empty", tid,
                arms=listing, best_arm=(best or {}).get("id", ""))
    return {"id": tid, "did": "integrator-empty", "why": f"arms with commits: {listing}"}


def advance(run: str, busy: set | None = None, *, start_real_run=None) -> list[dict]:
    """One pass over the run; returns what it did. ``start_real_run(run,
    tid)`` starts the real runs and the resume after them (default: a
    thread); ``busy`` holds the members whose real runs are in flight."""
    busy = busy if busy is not None else set()
    d = wave.run_dir(run)
    st = wave.load_state(run)
    try:
        import json
        tasks = json.loads((d / "tasks.json").read_text())
    except (OSError, ValueError):
        tasks = [a["task"] for a in st["agents"].values()]
    done = []
    for task in tasks:
        tid = task["id"]
        if (d / f"{tid}.final").exists():
            continue
        a = st["agents"].get(tid)
        if a is None or wave.member_alive(a) or tid in busy or _in_flight(run, tid):
            continue
        # A member held as endpoint-failed is not a stage matter any more:
        # its ending is said (see _endpoint_failed) and only a person's
        # clear (removing the marker, `wave resume`) goes on from it.
        if (d / f"{tid}.endpoint_failed").exists():
            row = {"id": tid, "did": "held as endpoint-failed",
                   "why": "ended on an endpoint error with its resumes spent"}
            if wave.resume_queued(run, tid):
                # Say it where a person reads: the way out is already asked
                # for and waits on the caps (review B2).
                row["why"] += "; a resume is queued for room"
            done.append(row)
            continue
        # A member held as no-deliverable (ended empty/max_tokens twice
        # without its report, see below) is likewise not a stage matter
        # until a person resumes it -- and its event was recorded once.
        if (d / f"{tid}.no_deliverable").exists():
            row = {"id": tid, "did": "held as no-deliverable",
                   "why": "ended without its report twice; resume it to go on"}
            if wave.resume_queued(run, tid):
                row["why"] += "; a resume is queued for room"
            done.append(row)
            continue
        # A member held as dirty (ended twice with work its worktree still
        # carried and its branch did not) is not a stage matter either until
        # a person resumes it. The work is still there; only the hold says
        # nobody has taken it (package dty).
        if (d / f"{tid}.dirty").exists():
            row = {"id": tid, "did": "held as dirty",
                   "why": "ended twice with uncommitted work; resume it to go on"}
            if wave.resume_queued(run, tid):
                row["why"] += "; a resume is queued for room"
            done.append(row)
            continue
        # A person stopped this member: hold it, and say so. Every step below
        # is a restart or a mark that a later stage's `after` reads as an
        # ending, and a stop is neither.
        if wave.stopped_by_a_person(run, tid):
            done.append({"id": tid, "did": "held",
                         "why": "stopped by a person: not resumed and not marked final"})
            continue
        wt = Path(a["worktree"])
        res = wave._last_result(Path(a["log"]))
        # A member that died before its first turn never ran anything: its
        # start failed (an import that hung and was interrupted, a Python that
        # could not start). That is infrastructure, not the member's failure,
        # and it must not spend one of the three error resumes -- measured
        # 2026-12-04: a start that hung in `import numpy` was resumed, held as
        # endpoint-failed after three of them, and reported as if the member
        # had answered badly. Classified here, where the tick's stage step
        # decides what an ending means, and named with the start's own reason.
        start_why = wave.never_started(Path(a["log"]))
        if start_why and not (d / f"{tid}.start_retried").exists():
            # The first start failure is the host's, not the member's: start
            # it again, fresh (it never had a session to continue), once. The
            # marker goes first so a second failure is held, and it is undone
            # when the start could not be made, as the other one-shot asks do.
            _mark(run, tid, "start_retried", start_why + "\n")
            wave.record(run, "member_start_retry", tid, why=start_why[:200])
            try:
                got = wave.resume(run, tid, _START_AGAIN, fresh=True,
                                  wait_max_s=_stage_wait_s())
            except wave.WaitTimeout:
                (d / f"{tid}.start_retried").unlink(missing_ok=True)
                raise
            if isinstance(got, dict) and not got.get("resumed"):
                (d / f"{tid}.start_retried").unlink(missing_ok=True)
                done.append({"id": tid, "did": "start retry queued",
                             "why": str(got.get("why") or "")})
                continue
            done.append({"id": tid, "did": "started again",
                         "why": f"its first start failed before a turn: {start_why}"})
            continue
        if start_why:
            # Failed twice before its first turn: held, visible in wave status
            # with the reason, until a person resumes it (which clears it).
            if not (d / f"{tid}.start_failed").exists():
                (d / f"{tid}.start_failed").write_text(start_why + "\n")
                wave.record(run, "member_start_failed", tid, why=start_why[:200])
            done.append({"id": tid, "did": "start failed",
                         "why": f"ended before its first turn, so it never ran: {start_why}"})
            continue
        # No result line at all: the session was killed (a stopped slice, an
        # OOM kill, a reboot), not finished. That is an outage like an
        # endpoint error; counted as an ending, ten killed integrators were
        # asked for real runs, killed again and marked final (2026-11-24).
        # A PR.md says nothing here: the brief has it begun before any
        # measurement, so a killed member usually has one.
        killed = not res.get("stop_reason")
        if killed or (res.get("stop_reason") == "error"
                      and not wave._member_file(wt, "scratch/PR.md")):
            counter = d / f"{tid}.error_resumes"
            n = int(counter.read_text() or 0) if counter.exists() else 0
            try:
                quiet_s = time.time() - Path(a["log"]).stat().st_mtime
            except OSError:
                quiet_s = 0.0
            if n < MAX_ERROR_RESUMES:
                if not killed:
                    # The tick holds this member's model (mass failure or
                    # unhealthy): an error resume now would meet the same
                    # endpoint that just refused, and it would spend one of
                    # three error resumes on the outage, not the member
                    # (2026-12-03 review, S2 / probe D). Skip WITHOUT
                    # touching the counter; the hold expires on its own.
                    from . import guard            # lazy: guard imports stages
                    kind = guard.held(str((task.get("model") or "")))
                    if kind:
                        done.append({"id": tid, "did": "held",
                                     "why": f"model is under the {kind} hold: "
                                            "error resume not attempted"})
                        continue
                # A quota error that names its own reset (review S2): the
                # reset seconds remaining, or None when the error states
                # none. Until the endpoint's stated reset has passed, the
                # resume holds -- the flat 15 min used to fire retries every
                # quarter-hour into a quota the endpoint promised to return
                # only hours later, spending all three error resumes inside
                # the outage.
                q = _quota_reset_wait_s(str(res.get("error") or ""), quiet_s)
                if quiet_s >= ERROR_RESUME_AFTER_S and (q is None or q <= 0.0):
                    counter.write_text(str(n + 1))
                    why = ("was ended from outside (no result line)" if killed else
                           f"ended on an endpoint error ({(res.get('error') or '')[:200]})")
                    try:
                        got = wave.resume(run, tid, f"Your session {why}; nothing you did caused it. "
                                    "Continue where you stopped.", wait_max_s=_stage_wait_s())
                    except wave.WaitTimeout:
                        counter.write_text(str(n))     # the resume did not happen
                        raise
                    if isinstance(got, dict) and not got.get("resumed"):
                        # A resume the caps queued (or that was declined) did
                        # not happen either: the counter would spend one of
                        # three error resumes on a place the queue holds, and
                        # the tick's drain launches the queued resume without
                        # it (2026-12-03 review, S5 -- the ask path already
                        # checks this, the error path did not). The ask
                        # path's isinstance guard carries over: a resume that
                        # answers without a dict performed.
                        counter.write_text(str(n))
                        done.append({"id": tid, "did": "error resume queued",
                                     "why": str(got.get("why") or "")})
                        continue
                    done.append({"id": tid, "did": "resumed after an endpoint error"
                                 if not killed else "resumed after being ended from outside",
                                 "n": n + 1})
                    continue
                if q is not None and q > 0.0:
                    # The endpoint named its own reset: wait until then
                    # (review S2) instead of burning retries every 15 min.
                    done.append({"id": tid, "did": "held for the quota reset",
                                 "why": f"the error names its reset; next resume "
                                        f"in {q:.0f}s"})
                continue
            if not killed:
                # The error resumes are spent. An endpoint error is held,
                # never final (see _endpoint_failed) -- but only the field
                # case: a member that never received a single answer (no
                # tool call was made; the first request died). A member
                # that worked and then lost the endpoint is a stage matter
                # still (the ask/realrun/final flow below owns it), and a
                # member killed from outside never comes here at all.
                if not res.get("tool_calls"):
                    if wave.resume_queued(run, tid):
                        # A resume is already asked for and waits on the
                        # caps: do NOT write the hold marker behind it. The
                        # request cleared it, and re-writing it here survived
                        # the drain's launch only because the launch-side
                        # unlink did not exist yet -- with it, the marker
                        # would still flicker for one tick per drain. The
                        # member is on its way; say so and leave it (review
                        # B2).
                        done.append({"id": tid, "did": "error resume queued",
                                     "why": "its endpoint-error resumes are spent; "
                                            "a resume waits on the caps"})
                        continue
                    why = (f"ended on an endpoint error "
                           f"({(res.get('error') or '')[:200]})")
                    done.append(_endpoint_failed(run, tid, why))
                    continue
        # An integrator that ended while its branch is empty is not done
        # (w85): resumed once, then recorded as integrator-empty and handed
        # on to the lander with the best arm named. An ending accepted here
        # is checked for commits, so a real-run flow a later tick takes for
        # an integrator that came back with commits is untouched.
        empty = _integrator_empty(run, task, a, wt)
        if empty:
            done.append(empty)
            continue
        # A member that ends with work its worktree still carries and its
        # branch does not is not done, whatever its stop reason: measured
        # twice (2026-12-04), an integrator wrote ~280 lines and reported LAND
        # with no commit, and both w140 arms ended with 350 and 1,084
        # uncommitted lines while every branch was 0 commits ahead -- the
        # stage read the ending as final, the integrator and the lander saw
        # nothing, and a whole wave delivered nothing although the work
        # existed (salvaged by hand as 278660f2d, 7b5f4a7ce, 7818661ee).
        # First such ending: resume ONCE with a note naming the files. Second:
        # hold it as ``dirty``, visible in wave status, its files named to the
        # integrator through scratch/UNCOMMITTED.md (which ``collect`` copies),
        # never discarded. ``scratch/`` is excluded (the reports live there)
        # and so is everything .gitignore covers -- both by the one
        # ``git status`` in ``uncommitted``.
        # An ending that submitted NOTHING (``empty``/``max_tokens``) and left
        # no report is the deliverable path's below, not this one's: its note
        # says "commit your work after each step" and names the report the
        # role owes, and that note must reach the member first. Measured:
        # running this block ahead of it took the w100 reviewer's own resume
        # away (its stand-in writes a file outside scratch/, as a member that
        # answered nothing could). A member that ends unanswered WITH its
        # report is a plain ending and is checked here like any other.
        deferred = (res.get("stop_reason") in _UNANSWERED_STOPS
                    and not wave._member_file(wt, _deliverable(tid)))
        loose = [] if deferred else uncommitted(wt)
        if loose:
            if not (d / f"{tid}.dirty_resumed").exists():
                _mark(run, tid, "dirty_resumed", "\n".join(loose) + "\n")
                wave.record(run, "dirty_resume", tid, files=loose[:50], n=len(loose))
                try:
                    got = wave.resume(run, tid, _dirty_note(loose),
                                      wait_max_s=_stage_wait_s())
                except wave.WaitTimeout:
                    # Without the resume the note never reached the member;
                    # undo the mark so the next pass asks again instead of
                    # holding it on the strength of an ask nobody made.
                    (d / f"{tid}.dirty_resumed").unlink(missing_ok=True)
                    raise
                if isinstance(got, dict) and not got.get("resumed"):
                    # Queued for room (or declined): the drain launches it, and
                    # the marker would have told the next pass the member was
                    # told. Undo it, as the deliverable ask does.
                    (d / f"{tid}.dirty_resumed").unlink(missing_ok=True)
                    done.append({"id": tid, "did": "dirty resume queued",
                                 "why": str(got.get("why") or "")})
                    continue
                done.append({"id": tid, "did": "resumed: uncommitted work",
                             "why": f"{len(loose)} uncommitted path(s)"})
                continue
            done.append(_dirty(run, tid, loose, wt))
            continue
        # A session that ended ``empty``/``max_tokens`` answered nothing.
        # If the member's deliverable (the report its role owes, mechanical
        # per _deliverable) is not on disk, nothing it did survives: the
        # w100 reviewer ran 3.8 h / 102 tool calls, ended ``[empty turn]``,
        # committed nothing and was marked final. First such ending: resume
        # ONCE with a note naming the missing file. Second: hold it as
        # no-deliverable (wave status shows it), never final. An ending
        # WITH the deliverable, or any other stop reason, is untouched.
        # It sits after _integrator_empty on purpose: an integrator whose
        # arms have commits has its own, better-informed note (w85).
        if res.get("stop_reason") in _UNANSWERED_STOPS:
            deliv = _deliverable(tid)
            if not wave._member_file(wt, deliv):
                if not (d / f"{tid}.deliverable_asked").exists():
                    _mark(run, tid, "deliverable_asked", deliv + "\n")
                    wave.record(run, "deliverable_resume", tid,
                                deliverable=deliv,
                                stop_reason=res.get("stop_reason"))
                    try:
                        got = wave.resume(
                            run, tid,
                            f"Your session ended ({res.get('stop_reason')}) without a "
                            f"final answer, and your report ({deliv}) is not in your "
                            "worktree: as things stand, nothing of your work survives. "
                            "Commit your work after each step, then write "
                            f"{deliv} and end your turn.",
                            wait_max_s=_stage_wait_s())
                    except wave.WaitTimeout:
                        # Without the resume the ask never happened; undo the
                        # mark so the next pass asks again instead of holding
                        # the member on the strength of an ask nobody made
                        # (the .asked path's rule, carried over).
                        (d / f"{tid}.deliverable_asked").unlink(missing_ok=True)
                        raise
                    if isinstance(got, dict) and not got.get("resumed"):
                        # Queued for room: the drain launches it and the launch
                        # clears the marker; do not hold on an ask that has
                        # only been requested (S5's rule for every resume).
                        (d / f"{tid}.deliverable_asked").unlink(missing_ok=True)
                        done.append({"id": tid, "did": "deliverable resume queued",
                                     "why": str(got.get("why") or "")})
                        continue
                    done.append({"id": tid, "did": "resumed: deliverable missing",
                                 "why": f"ended {res.get('stop_reason')} without {deliv}"})
                    continue
                done.append(_no_deliverable(run, tid, deliv))
                continue
        if task.get("no_realrun"):
            _mark(run, tid, "final", "ended; no real run asked of it\n")
            done.append({"id": tid, "did": "final", "why": "no real run asked of it"})
        elif (d / f"{tid}.realrun").exists():
            _mark(run, tid, "final", "after its real run\n")
            done.append({"id": tid, "did": "final", "why": "after its real run"})
        elif (d / f"{tid}.realrun_read_pending").exists():
            # The probes ran, but the resume that lets the member READ them
            # had no room when it was asked (review B3). Delivery is retried
            # here: either this resume carries the note, or the queue's
            # drain already launched it (the member's resume count grew past
            # the pending record). Once the note reached a session the
            # realrun marker stands again and the normal flow (step 2)
            # marks final at that session's ending -- never on the strength
            # of the run alone while the member never saw it.
            pending: dict = {}
            try:
                pending = json.loads((d / f"{tid}.realrun_read_pending").read_text())
            except (OSError, ValueError):
                pass
            delivered = int(a.get("resumes") or 0) > int(pending.get("resumes") or 0)
            if not delivered:
                try:
                    got = wave.resume(run, tid, _READ_YOUR_RUNS,
                                      wait_max_s=_stage_wait_s())
                except wave.WaitTimeout:
                    done.append({"id": tid, "did": "real run read wait",
                                 "why": "no room for the read-resume; final deferred"})
                    continue
                if not got.get("resumed"):
                    done.append({"id": tid, "did": "real run read queued",
                                 "why": str(got.get("why") or "")})
                    continue
            (d / f"{tid}.realrun_read_pending").unlink(missing_ok=True)
            _mark(run, tid, "realrun", str(pending.get("rc", "0")))
            done.append({"id": tid, "did": "real run read delivered",
                         "why": "the note reached the member; final at its ending"})
        elif wave._member_file(wt, "scratch/realrun.json"):
            busy.add(tid)
            # Written before the run starts, so no other tick can start it twice.
            (d / f"{tid}.realrun_running").write_text(str(os.getpid()))
            (start_real_run or _start_real_run)(run, tid, busy)
            done.append({"id": tid, "did": "real run"})
        elif not (d / f"{tid}.asked").exists():
            _mark(run, tid, "asked")
            try:
                got = wave.resume(run, tid, _ASK_FOR_RUNS, wait_max_s=_stage_wait_s())
            except wave.WaitTimeout:
                # Without the resume the ask never happened; undo the mark so
                # the next pass asks again instead of finalizing unasked.
                (d / f"{tid}.asked").unlink(missing_ok=True)
                raise
            if isinstance(got, dict) and not got.get("resumed"):
                # A resume queued for room did not happen either: the marker
                # would have told the next pass the member was asked, and it
                # would have marked final a member nobody asked. Undo it and
                # say so -- the tick's drain launches the queued resume.
                (d / f"{tid}.asked").unlink(missing_ok=True)
                done.append({"id": tid, "did": "ask queued for room",
                             "why": str(got.get("why") or "")})
                continue
            done.append({"id": tid, "did": "asked for a real run"})
        else:
            _mark(run, tid, "final", "ended twice without asking for a real run\n")
            done.append({"id": tid, "did": "final", "why": "ended twice without asking"})
    return done


_gate = threading.Semaphore(MAX_PARALLEL_RUNS)


def _real_run_then_resume(run: str, tid: str, busy: set) -> None:
    running = wave.run_dir(run) / f"{tid}.realrun_running"
    try:
        with _gate:
            try:
                res = realrun.run(run, tid)
                note = _READ_YOUR_RUNS
                rc = "0"
            except Exception as exc:          # a refused request is the member's to fix
                # Redacted of every key the harness holds: a refusal is the
                # member's to read, and its text was made outside the run.
                note = (f"Your scratch/realrun.json could not be run: "
                        f"{realrun.redact_note(exc)}. Fix it and end "
                        "your turn; the runs are made for you.")
                rc = "1"
                res = None
        if res is not None:
            _mark(run, tid, "realrun", rc)
        else:
            # A request that cannot be run is the member's to fix -- twice.
            failed = wave.run_dir(run) / f"{tid}.realrun_refused"
            n = int(failed.read_text() or 0) + 1 if failed.exists() else 1
            failed.write_text(str(n))
            if n >= 2:
                _mark(run, tid, "final", "its real-run request could not be run twice\n")
                return
        try:
            got = wave.resume(run, tid, note, wait_max_s=_stage_wait_s())
        except wave.WaitTimeout:
            got = {"resumed": False, "why": "wait_max_s"}
        if isinstance(got, dict) and not got.get("resumed"):
            # The member's real runs are done, but the resume that would let
            # it READ them never happened (no room: a WaitTimeout, or the
            # caps queued it and the drain may still launch it). Keep the
            # real-run result (rerunning the probes would cost another real
            # run), remove the ``<tid>.realrun`` marker that makes it final,
            # and record what is owed: the next advance retries the delivery
            # and the member only goes final once the note reached a
            # session. Before the fix the marker stayed and the next
            # advance marked the member final "after its real run" --
            # without its verdict ever reaching the model that ran the
            # probes (2026-12-03 review, B3).
            (wave.run_dir(run) / f"{tid}.realrun").unlink(missing_ok=True)
            try:
                n_res = int(wave.load_state(run)["agents"].get(tid, {})
                            .get("resumes", 0))
            except (wave.WaveError, ValueError):
                n_res = 0
            (wave.run_dir(run) / f"{tid}.realrun_read_pending").write_text(
                json.dumps({"rc": rc, "resumes": n_res}))
            wave.record(run, "realrun_read_wait", tid,
                        why=f"read-resume did not happen ({str(got.get('why') or '')[:160]}); "
                            "final deferred")
    finally:
        running.unlink(missing_ok=True)
        busy.discard(tid)


def _start_real_run(run: str, tid: str, busy: set) -> None:
    threading.Thread(target=_real_run_then_resume, args=(run, tid, busy), daemon=False).start()


def serve(run: str, *, every_s: float = 60.0, until_final: bool = True,
          max_s: float | None = None) -> int:
    """Advance the run every ``every_s`` until every task is final.

    The serving itself is bounded by ``agent.swarm.wait_max_s`` (override
    with ``max_s``): a member stuck in a chain that never reaches final
    used to keep this loop alive forever. At the deadline it says so and
    returns 1 -- a stopped server, not a silent one (the field case,
    2026-12-01)."""
    busy: set = set()
    budget = (float(wave.settings().get("wait_max_s", 3600.0))
              if max_s is None else float(max_s))
    if budget <= 0.0:                     # documented "ceiling off" (S4)
        budget = math.inf
    deadline = time.monotonic() + budget
    while True:
        try:
            advance(run, busy)
        except wave.WaveError:
            pass
        st = wave.status(run)
        if until_final and st["members"] and all("final" in m["marks"] for m in st["members"]) \
                and not busy:
            return 0
        if time.monotonic() >= deadline:
            print(f"serve {run}: not every member is final after {budget:.0f}s "
                  f"(agent.swarm.wait_max_s); giving up", flush=True)
            return 1
        time.sleep(min(every_s, max(0.0, deadline - time.monotonic())))
