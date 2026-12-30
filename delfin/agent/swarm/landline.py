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

The tools:

* :func:`landing` -- ``(worktree, head, stage, why)`` for a member's run;
  ``why`` is the refusal, and the head is empty when there is nothing to
  measure. A refusal is a reason, never an empty answer: the caller that
  cannot name a head must not serve a record for one.
* :func:`contains` -- ``git merge-base --is-ancestor`` over the run's own
  repository (through ``land.git``, i.e. ``safe_git``: the worktrees are the
  members' to write). Fails closed: a git that cannot answer says False.
* :func:`park_final` -- a resume moves a finalled member's mark aside.

* :func:`cut` -- the head a run's pull request may be cut from, or why not
  yet: every stage of the line the run HAS must have finished first.
* :func:`blocks_landing` -- the land verb's question: is this member a stage
  that is not its run's cut (yet)?

Measured on 2026-12-29 (final-tier triage of 7 jammed runs): in 4 of them
(v5-script-hygiene, r-dedup-headless-engine-factory, r-split-cli-leaves,
b5-trajectory-export-data) the pull request was cut from ``zz-land`` when
``zz-land.final`` appeared -- before ``zz-fix`` (composed to start after the
reviewers, i.e. hours later) had begun. The fixer's commits stayed on
``wave/<run>/zz-fix``; each PR shipped without its own review fixes, failed
final review and sat in the jam. :func:`cut` refuses while any stage of the
line is unfinished (a resumed stage's parked ``.final`` counts as
unfinished, so a fixer resumed after the cut blocks the next cut until it
finishes again, and the next cut carries its new commits).

This module is the ONE place that names the run's landing head. The land
test gate and the final hold (``stages.py``) ask :func:`landing`; the land
verb (``land.py``, through :func:`blocks_landing`) and ``python -m
delfin.agent.swarm.landline RUN`` (the operator's PR cut) ask :func:`cut`. The ``land-test`` CLI (``cli_swarm.py``)
does not yet.
"""

from __future__ import annotations

from pathlib import Path

#: The land line, in landing order. The last one a run HAS and has FINISHED
#: is the landing stage; an earlier one is a stage its successor must contain.
STAGES: tuple[str, ...] = ("zz-land", "zz-fix")

def _git(args, wt, timeout: int = 120):
    """git in a member's worktree, through ``land.git`` (``safe_git``).

    Indirected through the module attribute so a caller that must observe
    the git verbs (a test that injects a failing git) sees them here;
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
    return [s for s in line_ids(run, d=d) if _final_exists(Path(d), s)]


def line_ids(run: str, *, d=None) -> list[str]:
    """The stages of the land line the run HAS (finished or not), in order.

    Read from the launched members (``state.json``) and the composed task
    list (``tasks.json``): a ``zz-fix`` that has not started yet is in the
    task list only, and it is exactly the stage a cut must wait for.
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
    return [s for s in STAGES if s in ids]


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
            if own and own != head and contains(Path(wt), head, own):
                # The asker carries the landing stage (it merged the
                # finished stage's head and went on): its own HEAD is the
                # newest head of the line, so it is what is measured. The
                # stage's record names the older head and is not served.
                return (Path(wt), own, "", "")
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


def cut(run: str, *, d=None) -> dict:
    """What the run's pull request may be cut from: ``{"stage", "branch",
    "worktree", "head", "why"}``.

    ``why`` is empty when the cut may happen; then ``stage`` is the LAST
    stage of the run's land line and ``head`` its commit, checked to contain
    every earlier stage's head (:func:`landing`). Otherwise ``why`` names
    what blocks it and ``head`` is empty:

    * a stage of the line the run has (``state.json`` or ``tasks.json``) has
      no ``.final`` -- not started, running, or resumed after its final
      (its mark parked by :func:`park_final`). Cutting then is the measured
      2026-12-29 defect: the stage's commits never reach the PR;
    * the line diverged (the last stage misses an earlier one's head) --
      nothing is merged here: the conflict is a person's or a rework's.

    A run with no land line yields ``stage`` "" and an empty ``why``: there
    is nothing of the line to wait for.
    """
    out = {"stage": "", "branch": "", "worktree": "", "head": "", "why": ""}
    from . import wave
    d = Path(d) if d is not None else wave.run_dir(run)
    ids = line_ids(run, d=d)
    if not ids:
        return out
    last = ids[-1]
    out["stage"] = last
    for s in ids:
        if _final_exists(d, s):
            continue
        parked = any(d.glob(f"{s}.final.pre-resume-*"))
        out["why"] = (
            f"{s} of {run} has not finished"
            + (" (resumed after its final; the mark is parked)" if parked else "")
            + f": the pull request is cut from {last} once every stage of "
            "the land line has finished, so no stage's commits are left "
            "behind")
        return out
    wt = _sibling_worktree(run, last)
    if wt is None:
        out["why"] = f"{last} has no member record in the run's state"
        return out
    cand, head, _stage, why = landing(wt, run=run, tid=last, d=d)
    if why or not head:
        out["why"] = why or f"{last} has no readable HEAD"
        return out
    try:
        branch = str(((wave.load_state(run).get("agents") or {})
                      .get(last) or {}).get("branch") or "")
    except Exception:
        branch = ""
    out.update(branch=branch, worktree=str(cand), head=head)
    return out


def blocks_landing(run: str, tid: str, results: list, log=print) -> bool:
    """Whether the land verb (``land.land``) must pass over member ``tid`` now.

    In a run whose land line has more than one stage (zz-land, then zz-fix),
    a stage is opened only as the run's cut (:func:`cut`): the LAST stage,
    once every stage has finished. Measured 2026-12-29: 4 of 7 jammed runs
    had their PR cut from zz-land before zz-fix ran, and shipped without
    their own review fixes. A run with zz-land alone, and a member that is
    no stage of the line, is landed as before (False).

    When it blocks, the member is reported ``skipped`` in ``results`` with
    the reason, a ``land_blocked`` event goes to the run's log, and the
    member is seen again next pass.
    """
    if tid not in STAGES or len(line_ids(run)) <= 1:
        return False
    c = cut(run)
    why = c["why"] or ("" if c["stage"] == tid else
                       f"the run lands from {c['stage']}, which carries {tid}")
    if not why:
        return False
    from . import land
    log(f"{run}/{tid}: blocked -- {why}")
    results.append({"run": run, "id": tid, "outcome": "skipped", "why": why})
    land._record(run, "land_blocked", tid, why=why[:300])
    return True


def main(argv=None) -> int:
    """``python -m delfin.agent.swarm.landline RUN``: the run's cut, as JSON.

    Exit 0 when the PR may be cut (``head`` is what to cut from), 3 when it
    is blocked (``why``; a ``land_blocked`` event is written to the run's
    log), 2 on a usage error. The operator's PR script asks this instead of
    keying on ``zz-land.final`` and cutting from ``wave/<run>/zz-land``.
    """
    import json
    import sys
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        print("usage: python -m delfin.agent.swarm.landline RUN", file=sys.stderr)
        return 2
    run = args[0]
    try:
        got = cut(run)
    except Exception as exc:
        got = {"stage": "", "branch": "", "worktree": "", "head": "",
               "why": f"the cut could not be read ({type(exc).__name__})"}
    print(json.dumps(got))
    if got["why"]:
        from . import land
        land._record(run, "land_blocked", got["stage"] or "zz-land",
                     why=got["why"][:300])
        return 3
    return 0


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


if __name__ == "__main__":
    raise SystemExit(main())
