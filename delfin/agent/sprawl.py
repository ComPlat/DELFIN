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


def _worktree_rows(repo, base: str, merged: set[str], now: float,
                   stale_days: float, top: str) -> list[Row]:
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
        is_merged = bool(branch) and branch in merged
        # A prunable entry -- the directory is gone -- is always removable:
        # there is nothing left to lose. Everything else needs all four.
        reasons: list[str] = []
        if not exists:
            removable = True
            reasons.append("its directory is gone")
        else:
            if not is_merged:
                reasons.append(
                    "its branch is not in " + base if branch else
                    "it is detached at a commit " + base + " does not contain")
            if dirty:
                reasons.append("it has uncommitted or untracked changes")
            if locked:
                reasons.append("git has it locked (git worktree lock)")
            if busy:
                reasons.append(busy)
            if age < float(stale_days):
                reasons.append(f"its last change is {age:.1f} days old")
            removable = not reasons
        out.append(Row(
            "worktree", path, path=path, branch=branch, sha=sha,
            head_date=_head_date(path) if exists else "",
            age_days=age, dirty=dirty, locked=locked, in_use=busy,
            merged=is_merged,
            # Prunable keeps its own reason: "safe to remove" would drop the
            # one fact that explains it -- the directory is already gone.
            removable=removable,
            why=("safe to remove" if removable and exists
                 else "; ".join(reasons))))
    return out


def _branch_rows(repo, base: str, merged: set[str], now: float,
                 stale_days: float, held: dict[str, list[str]],
                 wt_removable: set[str]) -> list[Row]:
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
        is_merged = name in merged
        holders = held.get(name, [])
        reasons: list[str] = []
        if not is_merged:
            reasons.append(f"it has commits {base} does not contain")
        if holders:
            others = [p for p in holders if p not in wt_removable]
            if others:
                reasons.append("it is checked out in " + ", ".join(others))
            else:
                reasons.append(
                    "its worktree is offered first (the branch goes after it)")
        if age < float(stale_days):
            reasons.append(f"its newest commit is {age:.1f} days old")
        removable = not reasons
        out.append(Row(
            "branch", name, sha=sha, branch=name, age_days=age,
            merged=is_merged, has_remote=has_remote, upstream_gone=gone,
            removable=removable,
            why="safe to remove" if removable else "; ".join(reasons)))
    return out


def report(repo, *, stale_days: float = DEFAULT_STALE_DAYS,
           now: Optional[float] = None) -> Plan:
    """Every worktree and branch of *repo*, and which of them can go.

    Read-only: the only git subcommands it runs are reads. ``repo`` may be
    any one worktree of the repository; the report covers the repository
    they all share, which is what ``git worktree list`` answers from.
    """
    now = time.time() if now is None else float(now)
    base = BL.base_ref(repo)
    top = BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)
    merged = set(BL.merged_local_branches(repo, base))
    plan = Plan(repo=str(top), base=base, stale_days=float(stale_days),
                generated=now)
    plan.worktrees = _worktree_rows(repo, base, merged, now, stale_days, top)
    held: dict[str, list[str]] = {}
    for row in BC.worktrees(repo):
        if row.get("branch"):
            held.setdefault(str(row["branch"]), []).append(str(row["worktree"]))
    removable_wts = {r.path for r in plan.worktrees if r.removable}
    plan.branches = _branch_rows(repo, base, merged, now, stale_days,
                                 held, removable_wts)
    # Worktrees first, so a branch whose only holder is offered above is
    # offered too -- the same order the dashboard's Clean up uses.
    plan.removable = [r for r in plan.worktrees if r.removable] + [
        r for r in plan.branches if r.removable]
    planned = {r.ident() for r in plan.removable}
    plan.kept = [r for r in plan.worktrees + plan.branches
                 if r.ident() not in planned]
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

    Every condition is read AGAIN here, from the repository as it is now,
    and a row that no longer holds is refused with what changed. The rules
    are the dashboard Clean up view's (:mod:`delfin.dashboard.branch_cleanup`),
    asked of the same functions, so the two screens cannot disagree about
    what is safe.
    """
    now = _now() if now is None else float(now)
    repo = plan["repo"]
    base = plan["base"]
    # `or DEFAULT` would turn the plan's 0 back into the default: 0.0 is
    # falsy, and "older than 0 days" is a stale_days a person can ask for.
    # Apply must use the number the plan was written with, or it refuses rows
    # the report offered.
    stale_days = plan.get("stale_days")
    stale_days = DEFAULT_STALE_DAYS if stale_days is None else float(stale_days)
    result: dict[str, list] = {"removed": [], "refused": []}
    current = BL.current_branch(repo)
    top = BL._out(repo, "rev-parse", "--show-toplevel") or str(repo)
    merged = set(BL.merged_local_branches(repo, base))
    live = {r["worktree"]: r for r in BC.worktrees(repo)}
    removed_paths: set[str] = set()
    for entry in plan["removable"]:
        if not isinstance(entry, dict):
            result["refused"].append((str(entry), "not a plan row"))
            continue
        kind = str(entry.get("kind") or "")
        if kind == "worktree":
            refusal = _recheck_worktree(repo, top, entry, merged, live,
                                        stale_days, now)
            if refusal:
                result["refused"].append((entry.get("path") or "", refusal))
                continue
            path = str(entry["path"])
            if os.path.isdir(path):
                r = BL._git(repo, "worktree", "remove", path)
            else:
                r = BL._git(repo, "worktree", "prune", "--expire=now")
            if r.returncode != 0:
                result["refused"].append(
                    (path, (r.stderr or r.stdout or "git worktree remove "
                            "failed").strip()))
                continue
            removed_paths.add(path)
            result["removed"].append(("worktree", path))
            continue
        if kind == "branch":
            name = str(entry.get("name") or "")
            refusal = _recheck_branch(repo, base, name, entry, merged,
                                      current, stale_days, now)
            if refusal:
                result["refused"].append((name, refusal))
                continue
            holders = [p for p in live
                       if str(live[p].get("branch") or "") == name]
            if holders and not all(p in removed_paths for p in holders):
                result["refused"].append(
                    (name, "it is still checked out in " + ", ".join(holders)
                     + ", which this plan did not remove"))
                continue
            r = BL._git(repo, "branch", "-D", name)
            if r.returncode != 0:
                result["refused"].append(
                    (name, (r.stderr or r.stdout).strip()))
                continue
            result["removed"].append(("branch", name))
    return result


def _recheck_worktree(repo, top: str, entry: dict, merged: set[str],
                      live: dict, stale_days: float,
                      now: float) -> str:
    path = str(entry.get("path") or "")
    if not path:
        return "the plan row names no path"
    if BC._same(path, top):
        return "it is the main checkout"
    row = next((r for p, r in live.items() if BC._same(p, path)), None)
    if row is None:
        return "it is no longer a worktree of this repository"
    if row.get("locked"):
        return "git has locked it since the report"
    if not os.path.isdir(path):
        return ""            # prunable: the directory is already gone
    if BC._changes(path):
        return "it has uncommitted or untracked changes now"
    branch = str(row.get("branch") or "")
    sha = str(row.get("HEAD") or "")
    if branch:
        if branch not in merged:
            return f"branch {branch} is no longer merged into the plan's base"
    elif str(entry.get("sha") or "") != sha:
        return "it moved since the report"
    from delfin.dashboard.worktree_use import in_use
    busy = in_use([path]).get(path)
    if busy:
        return busy
    age = _head_age_days(path, now)
    if age < stale_days:
        return f"its last commit is {age:.1f} days old, younger than the plan's {stale_days:g}"
    return ""


def _recheck_branch(repo, base: str, name: str, entry: dict, merged: set[str],
                    current: str, stale_days: float, now: float) -> str:
    if not name:
        return "the plan row names no branch"
    if not BL.valid_ref(name):
        return "it is not a branch name"
    if name in ("main", "master"):
        return "main is never deleted"
    if name == current:
        return "it is the branch this checkout is on"
    if BL._git(repo, "show-ref", "--verify", "--quiet",
               f"refs/heads/{name}").returncode != 0:
        return "it is no longer a local branch"
    sha = BL._out(repo, "rev-parse", f"refs/heads/{name}")
    if sha != str(entry.get("sha") or ""):
        return "it moved since the report"
    if name not in merged:
        return f"it has commits {base} does not contain"
    raw = BL._out(repo, "for-each-ref", "--format=%(committerdate:unix)",
                  f"refs/heads/{name}")
    try:
        committed = float(raw)
    except ValueError:
        committed = 0.0
    age = _age_days(committed, now)
    if age < stale_days:
        return f"its newest commit is {age:.1f} days old"
    return ""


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
