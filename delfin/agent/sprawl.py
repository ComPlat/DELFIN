"""``delfin-dev sprawl``: the worktrees and branches one checkout leaves behind.

Input: a repository path (the main checkout's first worktree). Output: two
lists -- the worktrees and the branches that repository owns -- each row
carrying the facts a person needs to decide whether it can go, and a plan
naming what is safe to remove and what is not, with the reason.

WHY IT EXISTS. 3,881 worktrees and 4,195 branches were measured on one
development host on 2026-12-05. None of them was on a screen anywhere: the
dashboard's Clean up view lists the worktrees of the ONE repository it was
opened on, and nothing listed the rest. A number nobody can see is a number
nobody clears, so the report is per repository and it names the path.

REPORT ONLY BY DEFAULT, AND THAT IS THE WHOLE OF ITS SAFETY. ``--apply`` is
refused unless every condition that made a row removable still holds at the
moment of removal: the same commit, still clean, still not locked, still no
process using it, still merged into the base. A row that changed between the
report and the apply is refused with what changed, not removed. The apply
path is offline: it never pushes, never touches a remote-tracking ref, and
never deletes a branch the base does not contain.

THE CONDITIONS, each from a way work gets lost:

* merged into the base -- a branch with commits the base does not contain is
  somebody's work, and squash merges leave exactly that;
* clean -- an uncommitted or untracked file is work no commit records;
* unlocked -- ``git worktree lock`` is a person saying "not this one"; a
  lock whose reason starts ``swarm member `` is the swarm harness holding a
  member's worktree (``swarm.wtlock``), kept too but named as the harness's
  (``branch_cleanup.lock_reason``), never as a person's;
* no live process -- a shell, an editor or an agent standing in the tree is
  using it, asked of the processes (``dashboard.worktree_use``) rather than
  of a registry that a plain ``cd`` never writes to;
* older than *stale_days* -- a fresh checkout may be a session that just
  started, and its sidecar may not be written yet.

A worktree's branch is removed with it only when the branch is merged; the
two are separate rows so that a person can keep the branch and drop the
tree, which is the common case after a merge.

REUSE, not a fourth implementation. The git reads are
``dashboard.branch_list``'s (``_out``, ``base_ref``, ``merged_local_branches``);
the process question is ``dashboard.worktree_use.in_use``; the porcelain
parse and the merged/clean/locked rules are ``dashboard.branch_cleanup``'s
(``worktrees``, ``_changes``, ``_last_activity``), which the dashboard's own
Clean up view uses. What is new here is only the per-repository frame, the
age column, the plan file and the apply re-check.

TESTING. Everything is exercised against a repository planted in a temporary
directory: ``tests/test_the_sprawl_report_removes_nothing_it_did_not_plan.py``.
It never runs against a real checkout and never removes anything outside
that directory.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Any, Optional

from delfin.dashboard import branch_cleanup as BC
from delfin.dashboard import branch_list as BL

__all__ = [
    "Row",
    "Plan",
    "DEFAULT_STALE_DAYS",
    "report",
    "render",
    "write_plan",
    "read_plan",
    "apply_plan",
]

#: A worktree or branch younger than this is not offered, whatever else it
#: holds. Fourteen days is the dashboard Clean up view's own default, so the
#: two screens answer the same question the same way.
DEFAULT_STALE_DAYS = BC.DEFAULT_STALE_DAYS


class Row:
    """One worktree or one branch, and what is known about it."""

    __slots__ = ("kind", "name", "path", "branch", "sha", "head_date",
                 "age_days", "dirty", "locked", "in_use", "merged",
                 "has_remote", "upstream_gone", "removable", "why",
                 # The facts `--apply` needs to rebuild the row as the
                 # Candidate `branch_cleanup.delete` re-checks. They are not
                 # a second re-check: they are what the plan promised.
                 "after", "unmerged", "upstream", "prunable")

    def __init__(self, kind: str, name: str, **fields: Any) -> None:
        self.kind = kind
        self.name = name
        self.path = str(fields.get("path") or "")
        self.branch = str(fields.get("branch") or "")
        self.sha = str(fields.get("sha") or "")
        self.head_date = str(fields.get("head_date") or "")
        self.age_days = float(fields.get("age_days") or 0.0)
        self.dirty = bool(fields.get("dirty"))
        self.locked = bool(fields.get("locked"))
        self.in_use = str(fields.get("in_use") or "")
        self.merged = bool(fields.get("merged"))
        self.has_remote = bool(fields.get("has_remote"))
        self.upstream_gone = bool(fields.get("upstream_gone"))
        self.removable = bool(fields.get("removable"))
        self.why = str(fields.get("why") or "")
        self.after = str(fields.get("after") or "")
        self.unmerged = int(fields.get("unmerged") or 0)
        self.upstream = str(fields.get("upstream") or "")
        self.prunable = bool(fields.get("prunable"))

    def as_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in self.__slots__}

    def ident(self) -> str:
        """What a plan row names: a path is stable, a branch name is not."""
        return self.path if self.kind == "worktree" else self.name


class Plan:
    """The report, and the list of what may be removed."""

    __slots__ = ("repo", "base", "stale_days", "generated", "worktrees",
                 "branches", "removable", "kept", "listed")

    def __init__(self, repo: str, base: str, stale_days: float,
                 generated: float) -> None:
        self.repo = repo
        self.base = base
        self.stale_days = stale_days
        self.generated = generated
        self.worktrees: list[Row] = []
        self.branches: list[Row] = []
        self.removable: list[Row] = []
        self.kept: list[Row] = []
        #: The shape of ``removable`` when it was written: a row added to
        #: ``removable`` by hand does not appear here, and `apply_plan`
        #: refuses that row. Dropping rows (applying a subset) is allowed.
        self.listed: list[str] = []

    def as_dict(self) -> dict[str, Any]:
        return {
            "repo": self.repo,
            "base": self.base,
            "stale_days": self.stale_days,
            "generated": self.generated,
            "worktrees": [r.as_dict() for r in self.worktrees],
            "branches": [r.as_dict() for r in self.branches],
            "removable": [r.as_dict() for r in self.removable],
            "kept": [r.as_dict() for r in self.kept],
            "listed": list(self.listed),
        }


def _age_days(stamp: float, now: float) -> float:
    if not stamp:
        return 0.0
    return max(0.0, (now - stamp) / 86400.0)


def _inside_window(age: float, stale_days: float) -> bool:
    """Is a row aged *age* days too fresh to offer under *stale_days*?

    Inclusive: the report's header says "older than N days counts as
    abandoned", and ``branch_cleanup``'s idle rule offers only
    ``idle > stale_days`` -- a row aged exactly N is inside the window on
    both screens.
    """
    return age <= float(stale_days)


def _head_date(path: str) -> str:
    return BL._out(path, "log", "-1", "--format=%cs", "HEAD")


def _head_age_days(path: str, now: float) -> float:
    """Days since the worktree's own last commit.

    The commit date, not the newest file in the worktree: ``branch_cleanup``
    ages a worktree by its index mtime, which is a fresh timestamp for a tree
    somebody just looked at and says nothing about whether the work is
    abandoned. A worktree checked out moments ago from an old branch must
    read as old, and one written to by an editor must read as old too -- its
    uncommitted work is the reason it is kept, not its age.
    """
    raw = BL._out(path, "log", "-1", "--format=%ct", "HEAD")
    try:
        return _age_days(float(raw), now)
    except ValueError:
        return 0.0


def _branch_remote(repo, name: str) -> tuple[bool, bool]:
    """``(has a remote-tracking ref, its upstream is gone)``.

    :func:`delfin.dashboard.branch_cleanup._upstream` already answers the
    upstream half, so it is read from there rather than a second time here.
    """
    up, gone = BC._upstream(repo, name)
    has_remote = bool(up) or bool(BL._out(
        repo, "for-each-ref", "--format=%(refname:short)",
        f"refs/remotes/origin/{name}"))
    return has_remote, gone


def _candidate_index(repo, now: float,
                     stale_days: float) -> tuple[dict, dict, dict]:
    """``({path: Candidate}, {branch: Candidate}, {name: why kept})``.

    The removability decision is not made here. ``branch_cleanup.candidates``
    owns it (merged / PR merged or closed / upstream gone / detached at a
    commit the base contains / directory gone, then dirty, locked, in use,
    session-held, job-held, ignored files), and the dashboard's Clean up view
    asks the same function -- so the two screens cannot disagree about what
    is safe.

    The reasons it kept a row are ``branch_cleanup``'s too. This module does
    not re-derive them: the first draft did, and told a dirty worktree "not
    saved by a merge" -- a reason it did not use.

    ``gh=None`` keeps this command offline: the report promises that it never
    reaches a network, so a pull request's state is not consulted here.
    """
    cands, kept = BC.candidates(repo, gh=None, stale_days=stale_days, now=now)
    worktrees = {c.path: c for c in cands if c.kind == "worktree"}
    branches = {c.name: c for c in cands if c.kind == "branch"}
    why_kept = {k.name: k.why for k in kept}
    return worktrees, branches, why_kept


def _offerable(repo, base: str, branch: str, sha: str, exists: bool, cand,
               age: float, stale_days: float,
               merged: set[str]) -> tuple[bool, str]:
    """``(may this be offered, the reason to print)``.

    ``branch_cleanup`` decides whether the row is *safe*; this decides whether
    this command offers it, on two rules of its own:

    * the row must be ``stale_days`` old by the report's age column -- a sweep
      over hundreds of repositories leaves the last two weeks alone, where the
      one-repository Clean up view does not wait;
    * it must be saved by a merge (or, being detached, sit on a commit the
      base contains), unless its directory is already gone. "Nothing touched
      it in a fortnight" makes an abandoned tree and an idle one look alike.

    A row whose directory is gone reaches this function as a candidate only
    when ``branch_cleanup.vanished_refusal`` let it through: its commit is on
    a ref and its entry is older than the window, because a tree moved with
    ``mv`` or on an unmounted drive is "gone" too.
    """
    if not exists:
        return (cand is not None, "its directory is gone" if cand else "")
    if cand is None:
        return False, ""
    if branch:
        saves_it = branch in merged
    else:
        saves_it = BC._base_contains(repo, sha, base)
    if not saves_it:
        # ``branch_cleanup`` reaches this row through its idle rule, so its
        # reason says "no change for N days". That is exactly the reading this
        # command refuses to act on, so it says the real one: nothing merged
        # it, and only the age column or the dashboard's own view would.
        return False, ("it is not saved by a merge, so only idle time would "
                       "offer it")
    if _inside_window(age, stale_days):
        return False, (f"its last commit is {age:.1f} days old, inside the "
                       f"{float(stale_days):g}-day window")
    return True, cand.reason



def _worktree_rows(repo, base: str, merged: set[str], now: float,
                   stale_days: float, top: str, cands: dict,
                   why_kept: dict) -> list[Row]:
    rows = BC.worktrees(repo)
    if not rows:
        return []
    from delfin.dashboard.worktree_use import in_use

    base_rows = [r for i, r in enumerate(rows)
                 if i and not BC._same(r["worktree"], top)
                 and os.path.isdir(r["worktree"])]
    used = in_use([r["worktree"] for r in base_rows]) if base_rows else {}
    out: list[Row] = []
    for i, row in enumerate(rows):
        path = str(row["worktree"])
        # The main checkout is not sprawl: it is the repository.
        if i == 0 or BC._same(path, top):
            continue
        branch = str(row.get("branch") or "")
        sha = str(row.get("HEAD") or "")
        exists = os.path.isdir(path)
        dirty = bool(BC._changes(path)) if exists else False
        locked = bool(row.get("locked"))
        busy = str(used.get(path) or "")
        if exists and not busy:
            busy = BC._session_hold(path) or ""
        if exists and not busy:
            busy = BC._jobs_hold(path) or ""
        age = _head_age_days(path, now) if exists else 0.0
        # The COLUMN: "is it in the base?". A detached worktree has no branch
        # to compare, so the commit is asked -- ``merge-base --is-ancestor``,
        # the same question ``candidates`` asks. Reading this off the branch
        # name alone told a detached row "does not contain" about a commit the
        # base does contain.
        if branch:
            in_base = branch in merged
        else:
            in_base = BC._base_contains(repo, sha, base)
        candidate = cands.get(path)
        offer, why = _offerable(repo, base, branch, sha, exists, candidate,
                                age, stale_days, merged)
        if not why:
            # Not a candidate at all: branch_cleanup already said why it
            # stays. Its idle rule reads the file mtimes, so a row that is
            # 40 days old by its commit date can still be "recent" to it --
            # and "recent and not merged" then says nothing about the merge.
            # Only the generic "recent and not merged" is re-worded; every
            # more specific reason (commits on no branch, an ignored file, a
            # vanished tree that may have been moved) is the one printed.
            why = why_kept.get(path, "")
            if not exists:
                why = why or "its directory is gone"
            elif not in_base and (not why or why == BC.RECENT_UNMERGED):
                why = ("it is not saved by a merge, so only idle time would "
                       "offer it")
            if not why:
                why = "no rule this report uses offers it"
        row = Row(
            "worktree", path, path=path, branch=branch, sha=sha,
            head_date=_head_date(path) if exists else "",
            age_days=age, dirty=dirty, locked=locked, in_use=busy,
            merged=in_base, removable=offer,
            prunable=bool(candidate is not None and candidate.prunable),
            why=why)
        out.append(row)
    return out


def _branch_rows(repo, base: str, merged: set[str], now: float,
                 stale_days: float, top: str, cands: dict,
                 why_kept: dict) -> list[Row]:
    out: list[Row] = []
    current = BL.current_branch(repo)
    raw = BL._out(repo, "for-each-ref",
                  "--format=%(refname:short)%00%(objectname)"
                  "%00%(committerdate:unix)", "refs/heads")
    for line in raw.splitlines():
        parts = line.split("\0")
        if len(parts) != 3:
            continue
        name, sha, stamp = parts
        name = name.strip()
        if not name or name in ("main", "master") or name == current:
            continue
        try:
            committed = float(stamp)
        except ValueError:
            committed = 0.0
        age = _age_days(committed, now)
        has_remote, gone = _branch_remote(repo, name)
        candidate = cands.get(name)
        offer = False
        why = ""
        if candidate is not None:
            if _inside_window(age, stale_days):
                why = (f"its newest commit is {age:.1f} days old, inside the "
                       f"{float(stale_days):g}-day window")
            else:
                offer, why = True, candidate.reason
        if not why:
            why = why_kept.get(name, "")
        if not why:
            # ``candidates`` reports why it kept a WORKTREE; a branch it never
            # offered is only absent from its answer. The reason is read from
            # the facts it used, so a row is never printed without one.
            why = _branch_hold_why(repo, name, base, merged)
        out.append(Row(
            "branch", name, sha=sha, branch=name, age_days=age,
            # The COLUMN only; whether it may go is the candidate's answer.
            merged=name in merged, has_remote=has_remote, upstream_gone=gone,
            removable=offer,
            after=(candidate.after if candidate is not None else ""),
            unmerged=(candidate.unmerged if candidate is not None else 0),
            upstream=(candidate.upstream if candidate is not None else ""),
            why=why))
    return out


def _branch_hold_why(repo, name: str, base: str, merged: set[str]) -> str:
    """Why a branch ``candidates`` never offered must stay.

    Read from the facts ``candidates`` used -- and the holder question from
    ``branch_cleanup.delete_refusals``, which owns it -- so a printed reason
    cannot disagree with the verdict next to it.
    """
    refusal = BC.delete_refusals(repo, [name]).get(name, "")
    if refusal:
        return refusal
    if name not in merged:
        return f"it has commits {base} does not contain"
    return "no rule this report uses offers it"


def report(repo, *, stale_days: float = DEFAULT_STALE_DAYS,
           now: Optional[float] = None) -> Plan:
    """Every worktree and branch of *repo*, and which of them can go.

    Read-only: the only git subcommands it runs are reads. ``repo`` may be
    any one worktree of the repository; the report covers the repository
    they all share, which is what ``git worktree list`` answers from.

    THE DECISION IS ``branch_cleanup``'s, not this module's: every row's
    verdict is a candidate it returned, and the reasons are its reasons.

    THE OFFER RULE, and it is this command's own: a candidate is offered only
    when a merge saves it (merged, merged/closed pull request, upstream gone,
    detached at a commit the base contains) or its directory is already gone.
    A row offered because nothing was written in it for ``stale_days`` is kept
    here, with that said. A sweep over hundreds of repositories is held to a
    stronger reason than the one-repository Clean up view: idle and abandoned
    look alike to a clock.

    ``branch_cleanup`` offers a branch whose only holder is an offered
    worktree with ``after=<that path>``; such a branch stays offered only if
    the worktree is offered here too, and the plan records ``after`` so
    ``--apply`` removes the tree first.
    """
    now = time.time() if now is None else float(now)
    base = BL.base_ref(repo)
    top = BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)
    merged = set(BL.merged_local_branches(repo, base))
    plan = Plan(repo=str(top), base=base, stale_days=float(stale_days),
                generated=now)
    wt_cands, br_cands, why_kept = _candidate_index(
        repo, now, float(stale_days))
    plan.worktrees = _worktree_rows(repo, base, merged, now,
                                    float(stale_days), top, wt_cands,
                                    why_kept)
    offered_wts = {r.path for r in plan.worktrees if r.removable}
    offered: dict[str, Any] = {}
    for name, cand in br_cands.items():
        if cand.after and cand.after not in offered_wts:
            continue        # its worktree stays, so the branch stays with it
        offered[name] = cand
    plan.branches = _branch_rows(repo, base, merged, now,
                                 float(stale_days), top, offered, why_kept)
    # Worktrees first: ``delete`` removes a branch only after the tree its
    # ``after`` names.
    plan.removable = [r for r in plan.worktrees if r.removable] + [
        r for r in plan.branches if r.removable]
    planned = {r.ident() for r in plan.removable}
    plan.kept = [r for r in plan.worktrees + plan.branches
                 if r.ident() not in planned]
    plan.listed = [r.ident() for r in plan.removable]
    return plan


def render(plan: Plan) -> str:
    """The report as the text ``delfin-dev sprawl`` prints."""
    lines = [
        f"repository {plan.repo}",
        f"base       {plan.base}",
        f"stale      older than {plan.stale_days:g} days counts as abandoned",
        f"worktrees  {len(plan.worktrees)}",
        f"branches   {len(plan.branches)}",
        f"removable  {len(plan.removable)}",
        "",
    ]
    for row in plan.worktrees:
        lines.append(_row_line(row))
    for row in plan.branches:
        lines.append(_row_line(row))
    return "\n".join(lines) + "\n"


def _row_line(row: Row) -> str:
    mark = "REMOVE" if row.removable else "keep  "
    where = row.path if row.kind == "worktree" else row.name
    age = f"{row.age_days:6.1f}d"
    return f"{mark} {row.kind:8s} {age} {where}  -- {row.why}"


def write_plan(plan: Plan, path) -> str:
    """Write *plan* as JSON; return the path written."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(plan.as_dict(), indent=1, sort_keys=True) + "\n",
                 encoding="utf-8")
    return str(p)


def read_plan(path) -> dict[str, Any]:
    """A plan file back as the dict :func:`apply_plan` checks.

    Refuses rather than guessing: a plan that cannot be read is not an empty
    plan, and applying an empty plan quietly would teach a person that the
    command works when it did nothing.
    """
    text = Path(path).read_text(encoding="utf-8")
    data = json.loads(text)
    for key in ("repo", "base", "removable"):
        if key not in data:
            raise ValueError(f"{path}: not a sprawl plan (no {key!r} key)")
    return data


def apply_plan(plan: dict[str, Any]) -> dict[str, list]:
    """Remove what the plan names, refusing anything that changed.

    Every condition is read AGAIN here, from the repository as it is now,
    and a row that no longer holds is refused with what changed. The rules
    are the dashboard Clean up view's (:mod:`delfin.dashboard.branch_cleanup`),
    asked of the same functions, so the two screens cannot disagree about
    what is safe.
    """
    repo = plan["repo"]
    result: dict[str, list] = {"removed": [], "refused": []}
    selected: list = []
    # The file is text a person can edit, so the plan carries its own
    # record: ``listed`` is what the report offered. A person may apply a
    # SUBSET of the listed rows -- that is their own selection (measured:
    # the item-2 apply picks one prunable row out of the report and the
    # unplanned entry survives it). A row ADDED to ``removable`` is
    # refused: "is it saved by a merge, and old enough?" is this report's
    # rule. This is a consistency check on a file the person owns, not a
    # security boundary (both lists are editable); the safety of each
    # removal stays with ``BC.delete``'s re-check below, which is asked the
    # merge half too (``require_merged``).
    listed = plan.get("listed")
    listed = ({str(x) for x in listed} if isinstance(listed, list)
              else None)
    for entry in plan["removable"]:
        if not isinstance(entry, dict):
            result["refused"].append((str(entry), "not a plan row"))
            continue
        if listed is None:
            result["refused"].append((
                str(entry.get("path") or entry.get("name") or ""),
                "the plan carries no record of what the report listed, so no "
                "row of it can be trusted"))
            continue
        kind = str(entry.get("kind") or "")
        ident = str((entry.get("path") if kind == "worktree"
                     else entry.get("name")) or "")
        if ident and ident not in listed:
            result["refused"].append((ident, "the report did not offer it"))
            continue
        if kind == "worktree":
            path = str(entry.get("path") or "")
            if not path:
                result["refused"].append(("", "the plan row names no path"))
                continue
            selected.append(BC.Candidate(
                "worktree", path, str(entry.get("sha") or ""),
                "named by the plan", path=path,
                branch=str(entry.get("branch") or ""),
                prunable=bool(entry.get("prunable"))))
        elif kind == "branch":
            name = str(entry.get("name") or "")
            if not name:
                result["refused"].append(("", "the plan row names no branch"))
                continue
            selected.append(BC.Candidate(
                "branch", name, str(entry.get("sha") or ""),
                "named by the plan", after=str(entry.get("after") or ""),
                unmerged=int(entry.get("unmerged") or 0),
                upstream=str(entry.get("upstream") or "")))
        else:
            result["refused"].append((str(entry), "not a plan row"))

    # ONE REMOVAL PATH. `branch_cleanup.delete` re-asks every rule at the
    # moment of removal -- the sha for EVERY worktree row, cleanliness, the
    # ignored files, the lock, `in_use`, the session and job holds, commits
    # on no ref, the base (``require_merged``: this report's "saved by a
    # merge"), a vanished tree's ref and window, and `after` -- and writes
    # the undo line for each removal. A second re-check here is how the two
    # screens drifted apart: the copy asked the sha only for detached rows.
    # What is left in this function is the plan's own framing.
    stale = plan.get("stale_days")
    try:
        stale_days = (float(DEFAULT_STALE_DAYS) if stale is None
                      else float(stale))
    except (TypeError, ValueError):
        stale_days = float(DEFAULT_STALE_DAYS)
    report = BC.delete(repo, selected, stale_days=stale_days,
                       require_merged=True)
    for entry in report.deleted:
        result["removed"].append((entry["kind"], entry["name"]))
    for name, why in report.skipped:
        result["refused"].append((name, why))
    return result


def _parser():
    import argparse

    p = argparse.ArgumentParser(
        prog="delfin-dev sprawl",
        description=("Report this repository's worktrees and branches, and "
                     "the ones safe to remove. Reads only; removes nothing "
                     "unless --apply names a plan it just re-checked."),
    )
    p.add_argument("--repo", default=".",
                   help="any worktree of the repository (default: here)")
    p.add_argument("--stale-days", type=float, default=DEFAULT_STALE_DAYS,
                   help="age below which nothing is offered (default: %(default)s)")
    p.add_argument("--plan", default="",
                   help="write the report and the plan to this JSON file")
    p.add_argument("--apply", default="", metavar="PLAN",
                   help="remove what PLAN names, refusing anything that "
                        "changed since the report. Off unless given.")
    p.add_argument("--json", action="store_true",
                   help="print the report as JSON instead of as lines")
    return p


def main(argv=None) -> int:
    """``delfin-dev sprawl``: report, write a plan, and optionally apply it."""
    import sys

    args = _parser().parse_args(argv)
    if args.apply:
        try:
            plan = read_plan(args.apply)
        except (OSError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        result = apply_plan(plan)
        for kind, name in result["removed"]:
            print(f"removed {kind} {name}")
        for name, why in result["refused"]:
            print(f"refused {name}: {why}")
        return 0 if not result["refused"] else 1
    try:
        plan = report(args.repo, stale_days=args.stale_days)
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if not plan.worktrees and not plan.branches:
        # A repository with no other worktree and no other branch is a
        # measured zero, not a failure -- say which, so an empty answer is
        # never read as a scan that did not run.
        print(f"repository {plan.repo}: no worktrees and no branches "
              "besides the checkout itself")
        return 0
    if args.json:
        print(json.dumps(plan.as_dict(), indent=1, sort_keys=True))
    else:
        print(render(plan), end="")
    if args.plan:
        print(f"plan written to {write_plan(plan, args.plan)}")
    return 0
