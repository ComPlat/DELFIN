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

REPORT ONLY BY DEFAULT, AND THAT IS THE WHOLE OF ITS SAFETY. ``--apply``
removes through ``dashboard.branch_cleanup.delete``, which re-reads every
condition at the moment of deletion: the sha the plan recorded, a clean tree,
no lock, no live process, still merged into the base. A row that changed
between the report and the apply is refused with what changed, not removed.
Nothing repo-wide runs: ``git worktree prune --expire=now`` used to, and it
took the admin entries of worktrees no plan named. The apply path is offline:
it never pushes, never touches a remote-tracking ref, and never deletes a
branch the base does not contain.

THE CONDITIONS, each from a way work gets lost:

* merged into the base -- a branch with commits the base does not contain is
  somebody's work, and squash merges leave exactly that;
* clean -- an uncommitted or untracked file is work no commit records;
* unlocked -- ``git worktree lock`` is a person saying "not this one";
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
                 "has_remote", "upstream_gone", "removable", "why")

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

    def as_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in self.__slots__}

    def ident(self) -> str:
        """What a plan row names: a path is stable, a branch name is not."""
        return self.path if self.kind == "worktree" else self.name


class Plan:
    """The report, and the list of what may be removed."""

    __slots__ = ("repo", "base", "stale_days", "generated", "worktrees",
                 "branches", "removable", "kept")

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
        }


def _age_days(stamp: float, now: float) -> float:
    if not stamp:
        return 0.0
    return max(0.0, (now - stamp) / 86400.0)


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


def _base_has(repo, ref: str, base: str) -> bool:
    """Does *base* contain branch *ref*? ``branch_cleanup``'s ancestry rule."""
    sha = BL._out(repo, "rev-parse", f"refs/heads/{ref}") if ref else ""
    return BC._base_contains(repo, sha, base)


def _joined(repo, cands, keeps, base: str, now: float, top: str,
            stale_days: float = DEFAULT_STALE_DAYS) -> list[Row]:
    """Every worktree and branch, with the verdict ``branch_cleanup`` reached.

    The rules are not re-derived here. A row is removable when
    ``BC.candidates`` named it, and its reason is that candidate's own
    reason; a row it kept carries the keep's reason. What this adds is the
    per-repository frame, the age column and the shape a plan file holds.
    """
    current = BL.current_branch(repo)
    cand_wt = {c.path: c for c in cands if c.kind == "worktree"}
    cand_br = {c.name: c for c in cands if c.kind == "branch"}
    kept_wt = {k.name: k.why for k in keeps if k.kind == "worktree"}
    kept_br = {k.name: k.why for k in keeps if k.kind == "branch"}
    rows = BC.worktrees(repo)
    out: list[Row] = []
    for i, row in enumerate(rows):
        path = str(row["worktree"])
        # The main checkout is not sprawl: it is the repository.
        if i == 0 or BC._same(path, top):
            continue
        exists = os.path.isdir(path)
        branch = str(row.get("branch") or "")
        sha = str(row.get("HEAD") or "")
        c = cand_wt.get(path)
        if c is not None:
            removable, why = True, c.reason
        else:
            removable = False
            why = kept_wt.get(path) or "recent and not merged"
        if branch:
            merged = branch in cand_br or branch in kept_br
        else:
            merged = BC._base_contains(repo, sha, base)
        age = _head_age_days(path, now) if exists else 0.0
        # The window is this report's rule (``BC`` has none for a merged
        # worktree), applied to the offering half only: a tree whose last
        # commit is inside the window is kept even when it is clean, merged
        # and unused, because a fresh checkout may be a session that has not
        # written its sidecar yet.
        if removable and exists and age < float(stale_days):
            removable = False
            why = f"its newest commit is {age:.1f} days old"
        if not removable and c is None and not branch:
            why = (f"it is detached at a commit {base} does not contain"
                   if not merged else why)
        if not removable and c is None and branch and branch not in cand_br:
            # ``BC`` kept it, so the fact a person needs is which condition:
            # an unmerged branch is the one that holds work no commit on the
            # base records, and it must not read as "recent".
            if not merged:
                why = f"its branch is not in {base}"
            elif exists and age < float(stale_days):
                why = f"its newest commit is {age:.1f} days old"
        out.append(Row(
            "worktree", path, path=path, branch=branch, sha=sha,
            head_date=_head_date(path) if exists else "",
            age_days=age,
            dirty=bool(BC._changes(path)) if exists else False,
            locked=bool(row.get("locked")),
            in_use="" if c is not None else why,
            merged=bool(merged), removable=removable, why=why))
    raw = BL._out(repo, "for-each-ref",
                  "--format=%(refname:short)%00%(objectname)"
                  "%00%(committerdate:unix)", "refs/heads")
    for line in raw.splitlines():
        parts = line.split("\0")
        if len(parts) != 3:
            continue
        name, sha, stamp = (p.strip() for p in parts)
        c = cand_br.get(name)
        if not name or name in ("main", "master") or name == current:
            # Not a row of this report: the base, and the branch this
            # checkout is on. Every other branch is a row, offered or kept.
            continue
        try:
            committed = float(stamp)
        except ValueError:
            committed = 0.0
        has_remote, gone = _branch_remote(repo, name)
        age = _age_days(committed, now)
        merged = _base_has(repo, name, base)
        # The report keeps a branch that changed inside the window. That is
        # this report's rule and not ``BC``'s -- ``BC`` lists a merged branch
        # of any age -- so it is applied here, to the offering half only: a
        # merge verdict (`merged`) stays whatever the ancestry said.
        young = age < float(stale_days)
        offer = c is not None and not young
        if c is not None:
            why = c.reason
        elif name in kept_br:
            why = kept_br[name]
        elif not merged:
            # ``BC`` only LISTS a branch it already judged removable, so an
            # unmerged one never reaches it. The report covers every branch,
            # so it says why this one is kept.
            why = f"it has commits {base} does not contain"
        else:
            why = "recent and not merged"
        if c is not None and young:
            why = f"its newest commit is {age:.1f} days old"
        out.append(Row(
            "branch", name, sha=sha, branch=name, age_days=age,
            merged=merged,
            has_remote=has_remote, upstream_gone=gone,
            removable=offer, why=why))
    return out


def report(repo, *, stale_days: float = DEFAULT_STALE_DAYS,
           now: Optional[float] = None) -> Plan:
    """Every worktree and branch of *repo*, and which of them can go.

    Read-only: the only git subcommands it runs are reads. ``repo`` may be
    any one worktree of the repository; the report covers the repository
    they all share, which is what ``git worktree list`` answers from.

    The verdict is ``branch_cleanup.candidates``'s, called with the report's
    own ``stale_days`` so the two screens cannot disagree about the same
    tree. ``BC`` ages a worktree by its index mtime; the age column here is
    the last COMMIT's date, which is the fact a person reads.
    """
    now = time.time() if now is None else float(now)
    base = BL.base_ref(repo)
    top = BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)
    cands, keeps = BC.candidates(repo, gh=None, stale_days=float(stale_days),
                                 now=now)
    plan = Plan(repo=str(top), base=base, stale_days=float(stale_days),
                generated=now)
    rows = _joined(repo, cands, keeps, base, now, top, stale_days)
    plan.worktrees = [r for r in rows if r.kind == "worktree"]
    plan.branches = [r for r in rows if r.kind == "branch"]
    # Worktrees first, so a branch whose only holder is offered above is
    # offered after it -- the order ``BC.delete`` itself applies.
    plan.removable = ([r for r in plan.worktrees if r.removable]
                      + [r for r in plan.branches if r.removable])
    planned = {r.ident() for r in plan.removable}
    plan.kept = [r for r in rows if r.ident() not in planned]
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


def _now() -> float:
    return time.time()


def apply_plan(plan: dict[str, Any], *,
               now: Optional[float] = None) -> dict[str, list]:
    """Remove what the plan names, refusing anything that changed.

    The removal IS ``branch_cleanup.delete``: the same re-check (the listed
    sha, a clean tree, no live process, no lock), the same one-entry worktree
    removal, and the same undo log under ``~/.delfin/branch_cleanup.jsonl``.
    This function answers only the plan-shaped questions on top of it:

    * the plan's rows are turned back into :class:`BC.Candidate` objects,
      keyed by the sha the plan recorded, so ``delete`` compares the sha the
      plan saw and not the one it reads now;
    * a row that is not in the plan is not passed, and nothing repo-wide runs
      (``git worktree prune`` used to, and took entries no plan named);
    * a refusal comes back with what changed, in the plan's own words.
    """
    now = _now() if now is None else float(now)
    repo = plan["repo"]
    # `or DEFAULT` would turn the plan's 0 back into the default: 0.0 is
    # falsy, and "older than 0 days" is a stale_days a person can ask for.
    stale_days = plan.get("stale_days")
    stale_days = DEFAULT_STALE_DAYS if stale_days is None else float(stale_days)
    result: dict[str, list] = {"removed": [], "refused": []}
    top = BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)
    try:
        cands, _keeps = BC.candidates(repo, gh=None, stale_days=stale_days,
                                      now=now)
    except OSError as exc:
        return {"removed": [], "refused": [("", f"the repository could not be "
                                            f"read: {exc}")]}
    live = {("worktree", c.path): c for c in cands if c.kind == "worktree"}
    live.update({("branch", c.name): c for c in cands if c.kind == "branch"})
    wanted: list = []
    for entry in plan["removable"]:
        if not isinstance(entry, dict):
            result["refused"].append((str(entry), "not a plan row"))
            continue
        kind = str(entry.get("kind") or "")
        name = str(entry.get("path") if kind == "worktree"
                   else entry.get("name") or "")
        if kind not in ("worktree", "branch") or not name:
            result["refused"].append((name or str(entry),
                                      "the plan row names no worktree or branch"))
            continue
        if kind == "worktree" and BC._same(name, top):
            result["refused"].append((name, "it is the main checkout"))
            continue
        c = live.get((kind, name))
        if c is None:
            # Say which condition failed, not only that it did: a refusal a
            # person cannot act on is the same as no answer.
            why = _why_not_offered(repo, kind, name, stale_days, now, top)
            result["refused"].append((name, why))
            continue
        # The plan's sha, not the one just read: `delete` refuses a row whose
        # sha differs from the one it was given, which is the guard against a
        # tree that moved between the report and now.
        planned_sha = str(entry.get("sha") or "")
        wanted.append(BC.Candidate(
            kind, c.name, planned_sha or c.sha, c.reason,
            unmerged=c.unmerged, path=c.path, branch=c.branch,
            after=c.after, upstream=c.upstream, prunable=c.prunable))
    if not wanted:
        return result
    report = BC.delete(repo, wanted)
    deleted = {(e.get("kind"), e.get("path") if e.get("kind") == "worktree"
                else e.get("name")) for e in report.deleted}
    for e in report.deleted:
        result["removed"].append((e.get("kind"), e.get("name")))
    for name, why in report.skipped:
        result["refused"].append((name, why))
    # A branch the plan named whose worktree was refused must say so, or the
    # branch silently stays with no row explaining it.
    for c in wanted:
        key = (c.kind, c.path if c.kind == "worktree" else c.name)
        if key in deleted:
            continue
        if any(name == (c.path if c.kind == "worktree" else c.name)
               for name, _why in report.skipped):
            continue
        result["refused"].append((key[1], "it was not removed"))
    return result


def _why_not_offered(repo, kind: str, name: str, stale_days: float,
                     now: float, top: str) -> str:
    """Why a planned row is not offered any more, in the report's own words.

    Re-read separately from the candidate list, because the interesting part
    is the row that is no longer IN it: a tree that gained uncommitted work,
    gained ignored files, moved to another commit, or was locked since.
    """
    if kind == "worktree":
        if BC._same(name, top):
            return "it is the main checkout"
        row = next((r for r in BC.worktrees(repo)
                    if BC._same(str(r["worktree"]), name)), None)
        if row is None:
            return "it is no longer a worktree of this repository"
        if row.get("locked"):
            return "it is locked now"
        if not os.path.isdir(name):
            return "its directory is gone now"
        if BC._changes(name):
            return "it has uncommitted or untracked changes now"
        ignored = BC.ignored_work(name)
        if ignored:
            return ("it holds ignored files no commit records now: "
                    + ", ".join(ignored[:4]))
        busy = BC._session_hold(name) or BC._jobs_hold(name)
        if busy:
            return busy
        sha = str(row.get("HEAD") or "")
        base = BL.base_ref(repo)
        branch = str(row.get("branch") or "")
        merged = (BC._base_contains(repo, sha, base) if not branch
                  else BC._base_contains(
                      repo, BL._out(repo, "rev-parse", f"refs/heads/{branch}"),
                      base))
        if not merged:
            return f"it is no longer merged into {base}"
        age = _head_age_days(name, now)
        return (f"it moved since the report, or its last change is {age:.1f} "
                f"days old")
    if BL._git(repo, "show-ref", "--verify", "--quiet",
               f"refs/heads/{name}").returncode != 0:
        return "it is no longer a local branch"
    refusal = BC._branch_refusal(repo, name)
    if refusal:
        return refusal
    return "it moved since the report"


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
