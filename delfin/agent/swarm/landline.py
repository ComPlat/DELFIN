"""The land line of a wave run: which head the landing is measured on.

Measured on 2026-12-17 (three bundles: d-rework-gate, night-hold-deadline,
d-move-renders-identical): each passed its land check and was judged FIX
FIRST a second time, because the fixer's commits (``wave/<run>/zz-fix``,
composed on ``wave/<run>/zz-land``) never reached the head the land check
measured (``wave/<run>/zz-land``). The check served a result for old code.

The rule this module keeps, in one place: **the landing head of a run is the
head of the LAST finished stage of the land line** -- if ``zz-fix`` has its
``.final``, that is the head to measure and to land (it is based on
``zz-land``, so it contains it); otherwise ``zz-land``. A head that does not
contain every finished stage of the line is refused, never measured and
never served: a record for a head missing a finished stage is stale by
construction, and serving it is what judged the three bundles twice.

The three tools:

* :func:`landing` -- ``(worktree, head, stage, why)`` for a member's run;
  ``why`` is the refusal, and the head is empty when there is nothing to
  measure. A refusal is a reason, never an empty answer: the caller that
  cannot name a head must not serve a record for one.
* :func:`contains` -- ``git merge-base --is-ancestor`` over the run's own
  repository (through ``land.git``, i.e. ``safe_git``: the worktrees are the
  members' to write). Fails closed: a git that cannot answer says False.
* :func:`annotate_members` + :func:`member_notes` -- the agent attribution
  that used to ride in the commit message as an ``Agent:`` trailer (public
  text on a pushed branch, refused by CI's ``pr_hygiene.py``, which forced a
  history rewrite before every push) now rides in a git note under
  ``refs/notes/agents``, written by the push route without touching history.

This module is the ONE place that names the run's landing head. The land
test gate and the final hold (``stages.py``) ask it; the land verb
(``land.py``) and the ``land-test`` CLI (``cli_swarm.py``) do not yet.
"""

from __future__ import annotations

from pathlib import Path

#: The land line, in landing order. The last one a run HAS and has FINISHED
#: is the landing stage; an earlier one is a stage its successor must contain.
STAGES: tuple[str, ...] = ("zz-land", "zz-fix")

#: The ref the agent attribution lives in. A note is keyed by commit and
#: lives outside history: pushing the branch needs no rewrite, and
#: ``pr_hygiene.py`` keeps refusing an ``Agent:`` line in a message.
NOTES_REF = "refs/notes/agents"


def _git(args, wt, timeout: int = 120):
    """git in a member's worktree, through ``land.git`` (``safe_git``).

    Indirected through the module attribute so a caller that must observe
    the git verbs (a test of what the attribution writes) sees them here;
    the execution is the product's own read-guarded path.
    """
    from . import land
    return land.git(list(args), Path(wt), timeout=timeout)


def head_of(wt) -> str:
    """The commit ``wt`` points at, or "" when git cannot answer."""
    try:
        return (_git(["rev-parse", "HEAD"], wt).stdout or "").strip()
    except Exception:
        return ""


def contains(wt, ancestor: str, descendant: str) -> bool:
    """Whether ``ancestor`` is an ancestor of ``descendant`` (both commits).

    ``git merge-base --is-ancestor`` answers with the exit code alone. Any
    answer other than 0 is "does not contain", including a git that failed:
    a containment the harness cannot prove is a refusal, never a pass.
    """
    if not ancestor or not descendant:
        return False
    try:
        return _git(["merge-base", "--is-ancestor", ancestor, descendant],
                    wt).returncode == 0
    except Exception:
        return False


def _final_exists(d: Path, stage: str) -> bool:
    """Whether the stage's ``.final`` mark stands in the run directory ``d``.

    Only the exact name counts: the parked copies of a resume
    (``<tid>.final.pre-resume-<n>``, :func:`park_final`) are not finished --
    a parked member is exactly the one that has to be measured again.
    """
    return (d / f"{stage}.final").is_file()


def line_stages(run: str, *, d=None) -> list[str]:
    """The FINISHED stages of the run's land line, in landing order.

    Read from the run's own task list (``state.json``, the launched members'
    tasks) and the stage marks on disk -- not from one member's ``after``:
    the lander's task never names ``zz-fix`` (the fixer comes after it), so a
    line derived from the lander's own references could never see the fixer
    finalled. That is how the 2026-12-17 bundles went stale.
    """
    from . import wave
    d = Path(d) if d is not None else wave.run_dir(run)
    try:
        agents = wave.load_state(run).get("agents") or {}
        ids = {str((a.get("task") or {}).get("id") or tid)
               for tid, a in agents.items()}
    except Exception:
        ids = set()
    try:
        import json
        for t in json.loads((Path(d) / "tasks.json").read_text()):
            ids.add(str(t.get("id") or ""))
    except (OSError, ValueError):
        pass
    return [s for s in STAGES if s in ids and _final_exists(Path(d), s)]


def _sibling_worktree(run: str, stage: str) -> "Path | None":
    """The worktree of ``stage`` in the run, or None (no member record)."""
    from . import wave
    try:
        st = wave.load_state(run)
    except Exception:
        return None
    a = (st.get("agents") or {}).get(stage) or {}
    wt = str(a.get("worktree") or "")
    return Path(wt) if wt else None


def landing(wt, *, run: str = "", tid: str = "", d=None) -> tuple[Path, str, str, str]:
    """``(worktree, head, stage, why)``: the head the landing is measured on.

    Input: the asking member's worktree, its run and id. Output: the worktree
    and commit every measurement and every ``head``-comparison of the run's
    land test gate must use, plus the line stage it names ("" when it is the
    asking member's own head) and ``why`` -- the refusal, with an empty head,
    when no head may be served.

    The last FINISHED stage of the line wins (:func:`line_stages`): a run
    with a finalled ``zz-fix`` lands on the fixer's head, because its branch
    is based on ``zz-land`` and so carries it. "So it carries it" is checked,
    not assumed (:func:`contains`): a head missing an earlier finished stage
    is refused with the reason, and the caller fails closed -- the stale
    record for the old head is never served.
    """
    stages = line_stages(run, d=d) if run else []
    if stages:
        stage = stages[-1]
        if stage == tid:
            cand = Path(wt)
        else:
            cand = _sibling_worktree(run, stage)
            if cand is None:
                return (Path(wt), "", stage,
                        f"the line's landing stage {stage} has no member "
                        "record in the run's state")
        head = head_of(cand)
        if not head:
            return (Path(wt), "", stage,
                    f"the landing stage {stage} has no readable HEAD")
        for earlier in stages[:-1]:
            ewt = (Path(wt) if earlier == tid
                   else _sibling_worktree(run, earlier))
            ehead = head_of(ewt) if ewt is not None else ""
            if not ehead:
                return (Path(wt), "", stage,
                        f"the finished stage {earlier} has no readable HEAD")
            if not contains(cand, ehead, head):
                return (Path(wt), "", stage,
                        f"the landing head of {stage} ({head[:12]}) does not "
                        f"contain the finished {earlier} ({ehead[:12]}): the "
                        "line's branches diverged, nothing is served")
        if stage != tid:
            # The asker's own HEAD is a head too: a resumed lander whose
            # .final is parked commits past what the landing stage carries,
            # and a record for that stage must not stand for its new commits.
            own = head_of(wt)
            if not own or not contains(cand, own, head):
                return (Path(wt), "", stage,
                        f"the landing head of {stage} ({head[:12]}) does not "
                        f"contain the asking member's HEAD ({own[:12]}): "
                        "nothing is served")
        return (cand, head, ("" if stage == tid else stage), "")
    head = head_of(wt)
    if not head:
        return (Path(wt), "", "", "the worktree has no readable HEAD")
    return (Path(wt), head, "", "")


def note_text(label: str) -> str:
    """The note body for one commit, from the member label, or ""."""
    lab = str(label or "").strip()
    return f"agent: {lab}" if lab else ""


def annotate_members(wt, base: str, run: str, tid: str) -> dict:
    """Attribute every commit a member branch pushes, WITHOUT rewriting it.

    The member's own bash turn carried ``DELFIN_AGENT_LABEL=<run>/<member>``
    (``wave._launch``) and the commit trailer mounted the value as an
    ``Agent:`` line -- public text on the pushed branch, refused by CI
    (``.github/ci/pr_hygiene.py``), which could only be cleared by rewriting
    history before the push. The note is the same fact in a place that is
    not the message: keyed by commit, invisible to a checkout, its own ref.

    Input: the member's worktree, the base the branch starts from, and the
    run/member the commits belong to (the caller -- the land route -- holds
    both from the run's state; the author name does not, and a harness
    commit's author is a tool's, not a member's). Output: ``{"annotated":
    [sha, ...], "why": str}`` -- and it fails closed: commits whose
    authorship cannot be recorded answer with the reason and an empty list,
    never a silent "nothing to attribute" (an ``except: return []`` here
    would let a branch whose authorship is unknown reach main clean).

    The model behind the commits is the caller's to add from
    ``land.trailer_models`` (the ONE Co-Authored-By reader): the executor
    still names it in the agent account's line, and the land route records
    both facts -- the note per commit, the models in the run's event log.
    """
    out: dict = {"annotated": [], "why": ""}
    rng = f"{base}..HEAD"
    try:
        body = _git(["rev-list", rng], wt).stdout or ""
    except Exception as exc:
        out["why"] = (f"the commits of {rng} could not be read "
                      f"({type(exc).__name__}); authorship is not recorded")
        return out
    shas = [ln.strip() for ln in body.splitlines() if ln.strip()]
    if not shas:
        out["why"] = f"{rng} names no commit to attribute"
        return out
    text = note_text(f"{run}/{tid}")
    for sha in shas:
        try:
            rc = _git(["notes", "--ref", NOTES_REF, "append", "-m", text,
                       sha], wt).returncode
        except Exception as exc:
            rc = -1
            out["why"] = (f"the note for {sha[:12]} could not be written "
                          f"({type(exc).__name__})")
        if rc != 0:
            if not out["why"]:
                out["why"] = f"the note for {sha[:12]} was refused (exit {rc})"
            return out
        out["annotated"].append(sha)
    return out


def member_notes(wt, sha: str) -> list[str]:
    """The attribution lines recorded for ``sha`` ([] only when git says
    there is no note and answered cleanly; a failed read is an exception)."""
    got = _git(["notes", "--ref", NOTES_REF, "show", sha], wt)
    if got.returncode != 0:
        return []
    return [ln.strip() for ln in (got.stdout or "").splitlines() if ln.strip()]


def park_final(run: str, tid: str, *, d=None) -> str:
    """Rename ``<tid>.final`` out of the way so the tick sees the member again.

    A person's ``wave resume`` of a finalled member is the decision that the
    member has work to go on with -- and until the mark moves, the next tick
    skips the member (``advance`` starts ``if (d / f"{tid}.final").exists():
    continue``) and the stage whose ``after`` waits on ``run/tid.final``
    reads it as finished. Operators renamed the mark by hand for exactly
    this; the rename is the resume's, not theirs.

    Output: the parked name (``<tid>.final.pre-resume-<n>``), or "" when
    there was no mark. A mark that cannot be renamed raises: a resume that
    proceeds while the tick will still skip the member is the lie this
    function exists to stop, so the caller must hear about it.
    """
    from . import wave
    d = Path(d) if d is not None else wave.run_dir(run)
    mark = d / f"{tid}.final"
    if not mark.exists():
        return ""
    n = 0
    for p in d.glob(f"{tid}.final.pre-resume-*"):
        tail = p.name.rsplit(".pre-resume-", 1)[-1]
        if tail.isdigit():
            n = max(n, int(tail))
    parked = d / f"{tid}.final.pre-resume-{n + 1}"
    try:
        mark.rename(parked)
    except OSError as exc:
        raise wave.WaveError(
            f"{run}/{tid}: its .final could not be parked for the resume "
            f"({exc}); the tick would skip the member, so the resume is "
            "refused rather than half-applied") from exc
    return parked.name
