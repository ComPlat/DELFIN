"""The stage after a member ends: its real runs, the resume that reads them,
and the mark that it is final.

For each member of a run whose session has ended and that is not final:

  0. a member that ended on an endpoint error without writing PR.md is
     resumed after a pause, up to three times (``<tid>.error_resumes``);
  1. a reviewer (``no_realrun``) is final at once;
  2. a member that already had its real runs read (``<tid>.realrun``) is
     final ("after its real run");
  2b. a member that wrote ``scratch/landtest.json`` gets the lander's
     self-check (``swarm/landcheck.py``) run HERE, outside its sandbox and
     caged: the member cannot build the cage itself (a nested unprivileged
     namespace refuses ``--unshare-net``), so the duty is the stage's, and its
     result lands in the member's worktree (``scratch/landtest/result.json``)
     and the member is resumed with it. Blocking findings resume it with the
     list; the same blocking result ``MAX_RESUMES`` times holds it instead;
  3. a member that wrote ``scratch/realrun.json`` gets them
     (``swarm/realrun.py``, outside its cage) and is resumed with a note
     pointing at ``scratch/realrun/summary.md``;
  4. a member that ended without asking is resumed once with a note asking
     for them (``<tid>.asked``); ending a second time without asking makes
     it final, and says so;
  4b. a member whose worktree carries a COPY OF THE TREE beside its own (a
     ``.green-*/`` or ``.redbase-*/`` made for a red/green comparison) is not
     counted dirty for it: the copy is moved, never deleted, under
     ``scratch/moved-out-of-the-tree/``, one ``tree_copy_moved`` event is
     recorded and ``scratch/MOVED.md`` says where it went. A member whose only
     loose paths were copies then finishes normally, and one that also carries
     real work is resumed with the note below about what is left;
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

import hashlib
import json
import math
import os
import re
import subprocess
import threading
import time
from pathlib import Path
from pathlib import PurePosixPath

from . import landcheck, realrun, wave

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


#: How many directories the nested-repository scan below visits in one tick
#: before it stops. A DEPTH cap was wrong in both directions: 4 missed the
#: ordinary ``mkdir work && git clone ... work/inner`` when a member nested a
#: level deeper, and no cap at all would let a pathological tree turn a stage
#: tick into a walk of the disk. A budget on the WORK is the honest bound --
#: a member's tree is a checkout, tens of directories, so 4,000 is far above
#: any real tree and still finite.
#:
#: When the budget runs out the scan is NOT truncated silently: it reports
#: ``_NESTED_BUDGET_MARK`` as well as what it found, and the stage reads that
#: mark as "a second repository may be there", so the member is held instead
#: of being called clean on a tree nobody finished reading (fail closed).
_NESTED_BUDGET = 4_000
_NESTED_LIMIT = 50

#: What the scan reports when it could not finish within ``_NESTED_BUDGET``.
#: Never a path: a path would be a lie about which directory it is, and the
#: stage holds on "the tree was not fully read" rather than on a name.
_NESTED_BUDGET_MARK = "\x00nested-scan-incomplete"

#: What the scan reports when a directory in the tree could not be READ, or
#: when the walk itself failed for a reason nobody classified. Separate from
#: the budget mark because the two ask a member for different things -- reduce
#: the tree, versus a directory whose mode keeps the harness out -- and both
#: are a reason to hold, never a name to hand a model.
#:
#: Measured 2026-12-07 (rework round 2 of #1074): a clone under a parent
#: ``chmod 000`` or ``chmod 100`` was called clean, because ``list_entries``
#: answered ``[]`` for a directory it was not allowed to open.
_NESTED_UNREADABLE_MARK = "\x00nested-scan-unreadable"

#: Every mark the scan may carry. One tuple, so a reader that has to know
#: "is this a mark or a path" asks one place.
_SCAN_MARKS = (_NESTED_BUDGET_MARK, _NESTED_UNREADABLE_MARK)


def nested_repo_roots(wt, base: str | None = None) -> list[str]:
    """The directories BELOW the root of ``wt`` that are themselves a git
    repository: another worktree, a clone, a nested repository, a bare
    repository, a git directory ``GIT_DIR=`` pointed somewhere.

    *base* is the commit the harness cut the member's branch from
    (``task["base"]``). Given, it is the only thing the submodule exemption
    reads; omitted, :func:`_base_commit` falls back to the branch reflog and
    the walk holds every gitlink (see :func:`_committed_gitlinks`).

    The member's own ``.git`` is the root and is not one of these; a link is
    never followed (``member_files``' rule for every harness read of a member
    tree).

    Every SHAPE git accepts is read, because a shape that was not read is a
    tree that was not found:

    * ``<dir>/.git`` of any type -- a real directory (a clone, ``git init``),
      the ``gitdir:`` FILE a linked worktree and a submodule write, or a
      SYMLINK. The first cut asked ``is_regular`` (the file) and
      ``list_dirs`` (the real directory), so a ``.git`` symlink -- what
      ``GIT_DIR=meta git init`` leaves -- and a bare repository, which has
      no ``.git`` at all, were both invisible;
    * the BARE shape, which has no ``.git`` entry: a directory that IS the
      repository (``HEAD`` + ``objects/`` + ``refs/``), which ``git init
      --bare`` and ``git clone --bare`` write. ``objects`` and ``refs`` may
      be LINKS: ``git clone --separate-git-dir`` and a repository assembled
      by hand both reach an object store through one, and git accepts it.
      Asking ``== "dir"`` read that shape as a plain directory and the
      second repository was invisible (rework round 2, measured 2026-12-07).

    A repository found here is not walked into (it is another tree).

    FAIL CLOSED. A directory the harness may not read, and any other failure
    inside the walk, is reported as a MARK in the answer (never raised into
    the caller): a clone under a ``chmod 000`` parent is on disk, and a walk
    that could not look must not answer "nothing nested". ``uncommitted``
    carries the mark, ``advance`` holds on it, and the note says why.

    Why this is not ``git status``'s job: ``git status --porcelain`` reports a
    nested worktree as ``?? .worktree-a1/`` only while nothing ignores that
    name. Measured on a throwaway repository (2026-12-06): with the tree
    ignored, ``git status`` is EMPTY while the worktree is on disk and
    registered. The w166 leftovers were that shape in exactly that kind of
    repository, so the trees left behind by accident were invisible to the
    check meant to catch them. The file is the evidence, not the status line.

    ``scratch/`` is not walked: it is where a member's own reports and its
    copies of other members' scratch live, and ``wave._copy_in`` copies a
    ``scratch/<d>/.git`` of another tree in there. ``uncommitted`` already
    excludes ``scratch/`` from what it reports; excluding it from the disk
    walk as well is what keeps the two answers about the same set (measured
    2026-12-07 on twelve real member trees: three carried ``scratch/base`` or
    ``scratch/wt-base`` and would have been held for it).

    The one exception is a gitlink the worktree COMMITS under ``scratch/``.
    That is not a report being copied in, it is a repository the member
    added, and because the walk skips the directory nothing else would see
    it (measured 2026-12-08: a submodule committed under ``scratch/inner``
    answered ``uncommitted() == []``). It is held like any other gitlink.

    A COMMITTED submodule the BASE already declares is not held: its ``.git``
    file and its gitlink (mode 160000 in the base, with a ``.gitmodules``
    entry there) are the task's own dependency, not a tree the member
    smuggled in. A submodule the MEMBER declares in its own commit is not
    exempt -- that is the repository this check exists to catch. The gitlink
    lookup is the harness's own git (``wave._git``), never the branch's.
    """
    from . import member_files

    out: list[str] = []
    tried = 0
    exhausted = False
    blind = False

    def bare(rel: str) -> bool:
        """Whether ``rel`` holds a repository with no ``.git`` entry.

        Two shapes git accepts, and the first cut read only the first:

        * ``HEAD`` + ``objects/`` + ``refs/`` -- what ``git init --bare`` and
          ``git clone --bare`` write. ``objects`` and ``refs`` may be LINKS.
        * ``HEAD`` + ``commondir`` -- a git directory that keeps its object
          store elsewhere, which git accepts and which reads a repository in
          its own right (``git --git-dir=<that dir> ls-tree HEAD`` answers the
          other tree's files). Nothing else is required: the objects and the
          refs are behind the ``commondir`` file.

        ``HEAD`` itself may be a SYMLINK: ``git --git-dir`` accepts a ``HEAD``
        that links to ``refs/heads/master``, and the first cut asked
        ``== "file"``, so that repository was invisible and the member was
        called clean inside an ignored folder (measured 2026-12-08 with git
        2.43: ``rev-parse --verify HEAD`` and ``log`` both answer it).

        Asked of a directory that has no ``.git``, so a plain directory of
        files does not answer yes by name alone: it needs a ``HEAD`` AND
        either the object store or the ``commondir`` that stands in for it.
        """
        if member_files.entry_kind(wt, f"{rel}/HEAD") not in ("file", "link"):
            return False
        if member_files.entry_kind(wt, f"{rel}/commondir") in ("file", "link"):
            return True
        return (member_files.entry_kind(wt, f"{rel}/objects") in ("dir", "link")
                and member_files.entry_kind(wt, f"{rel}/refs") in ("dir", "link"))

    try:
        committed = _committed_gitlinks(wt, base)

        # A gitlink the worktree COMMITS under ``scratch/`` is not a report: it
        # is a repository the member added, and the walk below skips
        # ``scratch/`` so nothing else would ever see it. Measured 2026-12-08:
        # ``git submodule add`` (or a clone and ``git add -f``) into
        # ``scratch/inner``, committed, answered ``uncommitted() == []``. The
        # base exemption still applies -- a gitlink the BASE declares under
        # ``scratch/`` is the task's own -- and so does the ``.gitmodules``
        # half: a gitlink with no entry is held either way.
        committed_all = _gitlinks(wt, "HEAD")
        for rel in sorted(committed_all - committed):
            if _is_scratch(rel):
                out.append(rel)

        # The member's OWN ``.git`` is the root of the walk, not a tree below
        # it -- and it has exactly the bare shape (HEAD + objects/ + refs/), so
        # it must be skipped before the tests run or every member looks nested.
        frontier = [rel for rel, kind in member_files.list_entries(wt, ".")
                    if kind in ("dir", "link") and rel != ".git"
                    and not _is_scratch(rel)]
        # A link listed here is a directory link the walk must NOT follow: it
        # is dropped at the check below rather than followed.
        while frontier and len(out) < _NESTED_LIMIT:
            rel = frontier.pop(0)
            if rel == ".git":
                continue                       # the member's own repository
            if member_files.entry_kind(wt, rel) != "dir":
                continue                       # a link: never followed
            tried += 1
            if tried > _NESTED_BUDGET:
                exhausted = True
                break
            git = f"{rel}/.git"
            # lstat, whatever the type: a clone (dir), a linked worktree or
            # submodule (file), and a ``.git`` symlink are all a repository to
            # git, and only the first two were asked about before.
            if member_files.entry_kind(wt, git) in ("file", "dir", "link"):
                if rel not in committed:
                    out.append(rel)
                continue                   # not walked into: it is another tree
            if bare(rel):
                if rel not in committed:
                    out.append(rel)
                continue
            # No scratch filter here: `scratch/` at the ROOT is already out of
            # the frontier above, so no descendant of it can reach this line.
            # The filter this replaces joined the folder name twice
            # (`f"{rel}/{child}"` for a `child` that already carried `rel`),
            # so it never matched anything -- dead code that read as a check.
            frontier += [child for child, kind in member_files.list_entries(wt, rel)
                         if kind == "dir"]
    except Exception:                      # noqa: BLE001 -- see below
        # Fail closed, for the same reason the budget mark exists: a walk
        # that raised read LESS than the tree, so "nothing nested" would be a
        # claim nobody checked. The tick already holds this member on the
        # mark; letting the exception through instead would turn a hold into
        # a crashed stage, and the member would end on no verdict at all.
        blind = True

    result = sorted(dict.fromkeys(out))
    if exhausted:
        result.append(_NESTED_BUDGET_MARK)
    if blind:
        result.append(_NESTED_UNREADABLE_MARK)
    return result


def _is_scratch(rel: str) -> bool:
    """Whether ``rel`` (relative to the worktree) is ``scratch`` or below
    it. ``uncommitted`` excludes the same set from git's answer, so the two
    halves of the check name one set of paths."""
    return rel == _SCRATCH_DIR or rel.startswith(_SCRATCH_DIR + "/")


def _base_commit(wt) -> str:
    """The commit the member's branch was cut from, or "" when git did not
    record it -- the base the hold compares a gitlink against.

    ``wave._launch`` makes the worktree with ``git worktree add -b
    wave/<run>/<tid> <wt> <task["base"]>``, so the base ref is not recorded
    on the branch (no upstream), and ``merge-base HEAD <ref>`` would need the
    ref's name. What git DOES record at creation is the branch reflog's
    ``branch: Created from <ref>`` entry, whose commit is that base: measured
    2026-12-08 on a throwaway repository, the entry held the base commit and
    still held it after the member had committed on top.

    "" when git recorded nothing, and the caller treats that as "the base
    declares nothing", so every gitlink the worktree carries is HELD.

    There is deliberately NO ``HEAD~1`` guess here. It was tried and measured
    against this rule and is wrong in both directions: it hides the content of
    the newest commit, so a submodule the BASE added in its last commit was
    held as if the member had smuggled it in, and it still exempts nothing a
    member added. A wrong base is worse than no base, because "no base" fails
    closed and a wrong one fails open.
    """
    def git(*args: str) -> str:
        """The harness's own git, run in the member's worktree.

        A nested function, not a lambda: a one-line lambda here needed a
        ``# noqa: E731`` to silence ruff, and a blanket suppression next to
        a git call would also have hidden any other warning ruff raises on
        that line -- including the ones this module cares about.
        """
        return wave._git(Path(wt), *args, cwd=Path(wt))

    try:
        branch = git("rev-parse", "--abbrev-ref", "HEAD")
        if not branch or branch == "HEAD":
            return ""
        log = git("reflog", "show", "--format=%H %gs", branch)
    except (subprocess.CalledProcessError, OSError):
        return ""
    for line in log.splitlines():
        sha, _, subject = line.partition(" ")
        if subject.startswith("branch: Created from") and sha:
            # "Created from HEAD" names NO base: it is what `git checkout -b`
            # writes, and the commit it carries is the member's own tip. Answer
            # nothing rather than that commit -- a base equal to the tree the
            # exemption is asked about exempts anything the member commits.
            # Measured 2026-12-10: a member that committed its own submodule
            # and then renamed its branch answered `uncommitted() == []`.
            # `wave._launch` records the real ref ("Created from main", "from
            # <sha>"), so only a base that was never recorded is lost here.
            if subject.split()[-1] == "HEAD":
                return ""
            return sha
    return ""


def _committed_gitlinks(wt, base: str | None = None) -> set[str]:
    """The paths the BASE commit already declares as submodules: a gitlink
    (mode 160000) in it **and** a ``path =`` entry for it in its
    ``.gitmodules``.

    BASE, not ``HEAD``, and that word is the fix of rework round 3. Read at
    ``HEAD`` the exemption was MEMBER-CONTROLLED: a member ran
    ``git clone u inner``, wrote ``.gitmodules``, committed both, and its own
    commit then made ``inner`` a "committed submodule" -- exempt from the
    hold that exists to catch exactly that. Measured 2026-12-08 on a
    throwaway repository: ``_committed_gitlinks`` answered ``{'inner'}`` and
    ``uncommitted() == []`` with the clone the member made on disk.

    The question the hold asks is "did this member ADD a repository", so the
    comparison has to be against the tree it started from. A submodule the
    base already carries is the task's own dependency and stays exempt
    (holding it holds every task that legitimately uses one); a gitlink the
    member's own commits introduced is held.

    *base* is the harness's own answer (``task["base"]``, resolved and
    validated by ``_harness_base``), and it is what the product passes. The
    reflog fallback is for a tree nobody launched, and it is NOT equally
    trustworthy: the entry it reads is a ref the member can move.
    ``git checkout -b`` writes a fresh reflog whose first line is ``branch:
    Created from HEAD``, and ``_base_commit`` then answers the member's own
    ``HEAD``. Measured 2026-12-10 on a throwaway repository: a member that
    committed a submodule of its own and renamed its branch answered
    ``uncommitted() == ['inner/']`` without the rename and ``[]`` with it --
    the exemption comparing the member's tree with itself.

    So the fallback does not grant an exemption at all: a base this function
    read for itself is used only when it is an ANCESTOR of ``HEAD`` that is
    not ``HEAD``. Anything else -- ``HEAD`` itself, a commit that is not an
    ancestor (a member pointing its branch at another tree) -- answers the
    empty set, and the caller holds. Failing closed here costs a member with
    a legitimately declared submodule a second look; failing open ships a
    repository nobody asked for.

    ``.gitmodules`` is read from the SAME commit as the gitlinks, and both
    halves are required: a gitlink with no entry there is a nested
    repository ``git add`` swallowed.

    Read with the harness's own git. A failure answers the empty set -- the
    caller then holds such a tree, which is the direction that costs a member
    a second look rather than passing a repository nobody asked for.
    """
    if base is not None:
        # The harness's own base: resolved and validated by `_harness_base`
        # before it arrives here, so it is used as given.
        trusted = base
    else:
        trusted = _base_commit(wt)
        if trusted and not _is_strict_ancestor(wt, trusted):
            trusted = ""             # a ref the member moved: no exemption
    gitlinks = _gitlinks(wt, trusted)
    if not gitlinks:
        return set()
    return gitlinks & _gitmodules_paths(wt, trusted)


def _is_strict_ancestor(wt, commit: str) -> bool:
    """Whether *commit* is an ancestor of ``HEAD`` (``HEAD`` itself included).

    The question :func:`_committed_gitlinks` asks before it trusts a base it
    read from the branch reflog: a commit that is not an ancestor means the
    branch was pointed at another tree, which is not a starting point.

    ``HEAD`` itself is allowed here, because the ordinary case needs it -- a
    member that has not committed yet has ``HEAD == base``, and the exemption
    for a submodule the base declares must still hold there. The case that
    must NOT be trusted is a different one, and it is caught where it belongs:
    ``_base_commit`` answers "" when the reflog says the branch was created
    from ``HEAD``, which is what ``git checkout -b`` writes.

    A git that will not answer reads as "not an ancestor", the fail-closed
    direction: no exemption is granted on a question nobody answered.
    """
    if not commit:
        return False
    try:
        head = wave._git(Path(wt), "rev-parse", "HEAD", cwd=Path(wt)).strip()
        if not head:
            return False
        if head == commit:
            return True              # no commit yet: the base IS the tip
        wave._git(Path(wt), "merge-base", "--is-ancestor", commit, head,
                  cwd=Path(wt))
    except (subprocess.CalledProcessError, OSError):
        return False
    # `merge-base --is-ancestor` says it with the EXIT CODE and prints nothing;
    # a call that returned at all answered yes (a no raises above).
    return True



def _gitlinks(wt, rev: str) -> set[str]:
    """The paths ``rev`` records as gitlinks (mode 160000); empty for an
    empty *rev* or a git that will not answer.

    Both readers of a gitlink need the same listing -- the base exemption
    (:func:`_committed_gitlinks`) and the committed-under-``scratch/`` check
    in :func:`nested_repo_roots` -- so the ``ls-tree`` lives here once.
    """
    if not rev:
        return set()
    try:
        listed = wave._git(Path(wt), "ls-tree", "-r", rev, cwd=Path(wt))
    except (subprocess.CalledProcessError, OSError):
        return set()
    gitlinks: set[str] = set()
    for line in listed.splitlines():
        # "<mode> <type> <sha>\t<path>"
        head, _, path = line.partition("\t")
        if head.split()[:1] == ["160000"] and path:
            gitlinks.add(path.rstrip("/"))
    return gitlinks


def _gitmodules_paths(wt, rev: str) -> set[str]:
    """Every ``path =`` value ``rev``'s ``.gitmodules`` declares; empty when
    the commit has no such file.

    Asked of the BLOB at *rev* (``git config --blob``), never of the file on
    disk: the question is which submodules the BASE declares, and a worktree
    copy the member has edited or added is not that -- which is the whole
    point of reading the base rather than ``HEAD`` (a member that writes
    ``.gitmodules`` and commits it declares its own submodule otherwise).
    A failure -- no ``.gitmodules`` in the commit is the ordinary one, and an
    empty *rev* is the no-base case -- answers the empty set, which makes
    every gitlink held rather than exempted.
    """
    if not rev:
        return set()
    try:
        out = wave._git(Path(wt), "config", "--blob", f"{rev}:.gitmodules",
                        "--get-regexp", r"\.path$", cwd=Path(wt))
    except (subprocess.CalledProcessError, OSError):
        return set()
    paths: set[str] = set()
    for line in out.splitlines():
        # "<key> <value>": the value is the path, and may carry spaces.
        _, _, value = line.partition(" ")
        if value.strip():
            paths.add(value.strip().rstrip("/"))
    return paths


def uncommitted(wt, base: str | None = None) -> list[str]:
    """The tracked changes and untracked files in a member's worktree that
    git would commit, ``scratch/`` and everything git ignores excluded, PLUS
    any repository nested inside the tree (``nested_repo_roots``).

    Read with the harness's own git (``wave._git`` -> ``safe_git``), never
    by running anything of the branch's: a member's worktree is the member's
    to write, and a program its configuration names would otherwise run
    here, outside its cage. ``git status --porcelain`` lists a tracked
    modification, a deletion, a rename and an untracked path, and leaves out
    everything ``.gitignore`` covers, so one call answers both exclusions.
    A rename names its destination (``R  old -> new``): the destination is
    the path the commit would carry.

    The ignore that makes the first call cheap is also what hides a nested
    worktree whose name the repository ignores, so the trees are named from
    the disk as well. That is not a second copy of git's answer: git is not
    asked, and the one thing it cannot see is what this adds.

    The two-letter status code is sliced off only where it IS a code: a
    caller that strips git's output drops the leading space of an ordinary
    `` M path`` line, and slicing three characters from the stripped line
    turned ``delfin/x`` into ``elfin/x`` (a path nobody could find, measured
    on this repository). So the code is read as ``XY`` and the path starts
    after it, whatever whitespace the transport left.

    A nested tree is reported even when the git call fails: it is read from
    the disk, and a member must not be held as clean because git could not be
    asked. Empty only when both find nothing, and ``wave.status``'s reading of
    a failed ``git status`` as no answer rather than "dirty" is unchanged for
    the paths git alone would have listed.

    The scanner's "could not finish" and "could not read" marks are carried in
    the answer, so an unfinished or blind scan is never clean -- but neither is
    a PATH, so they are filtered out wherever paths are named (``_listing``)
    and read as their own reasons to hold. A member is never told to ``git
    add`` a name that does not exist, and is also never called clean on a tree
    nobody finished reading.
    """
    roots = nested_repo_roots(wt, base)
    marks = [r for r in roots if r in _SCAN_MARKS]
    nested = [f"{rel}/" for rel in roots if rel not in _SCAN_MARKS]
    try:
        out = wave._git(Path(wt), "status", "--porcelain", cwd=Path(wt))
    except (subprocess.CalledProcessError, OSError):
        return sorted(dict.fromkeys(nested + marks))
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
    return sorted(dict.fromkeys(paths + nested + marks))


#: How many paths a note or a marker names before it says "and N more". A
#: member's resume note is text a model reads, and a thousand-path list is
#: not: the count and the first names say what is there.
_DIRTY_SHOWN = 20


def _listing(paths: list[str]) -> str:
    """The first ``_DIRTY_SHOWN`` paths, comma-separated, plus a count when
    more were left out; a sentence when none can be named.

    The scanner's marks are filtered out first: they are reasons to hold,
    never names to hand a model."""
    paths = [p for p in paths if p not in _SCAN_MARKS]
    if not paths:
        return "(no file name could be read)"
    shown = ", ".join(paths[:_DIRTY_SHOWN])
    return shown + (f" and {len(paths) - _DIRTY_SHOWN} more"
                    if len(paths) > _DIRTY_SHOWN else "")


#: Where a copy of the tree found in a member's worktree is put. Under
#: ``scratch/`` because that is the one directory the stage never counts as
#: uncommitted work (``uncommitted``) and that ``collect`` already carries to
#: the integrator -- so a copy the stage moves out of the way stays readable
#: by every member who inherits the package, and stops holding the member.
_MOVED_DIR = "scratch/moved-out-of-the-tree"


def _is_a_copy_of_the_tree(wt: Path, rel: str) -> bool:
    """Whether the directory ``rel`` below the member's worktree carries the
    repository's top-level names: the names ``git ls-tree`` lists for the
    worktree's own HEAD.

    The field case (backlog 31, 2026-12-06): a member made ``.green-1/`` and
    ``.redbase-1/`` -- copies of the tree to run one suite on the fixed and on
    the base code -- inside its own worktree, ended, and was then held as
    dirty for hours with nobody told. The stage cannot read a member's mind
    about what is "work", but it CAN recognise the one shape that is not: a
    directory that carries the same top-level entries the repository itself
    has.

    Two names have to match, not one, so a directory holding a single
    coincidentally-named file (``README``) is not mistaken for a tree: a
    member's real work is not moved, and the cost of missing a copy is the
    old behaviour (the resume note now says where such copies belong)
    whereas the cost of moving real work would be a silently disarmed hold.

    Answers False when git cannot list the tree: a check that cannot run must
    not move anything.
    """
    try:
        listing = wave._git(wt, "ls-tree", "--name-only", "HEAD", cwd=wt)
    except (subprocess.CalledProcessError, OSError):
        return False
    top = {n for n in listing.splitlines() if n.strip() and "/" not in n}
    if len(top) < 2:
        # No HEAD (a repository whose first commit never happened), or a tree
        # with nothing to compare against: nothing to recognise a copy BY.
        return False
    from . import member_files
    entries = {PurePosixPath(p).name for p in member_files.list_dirs(wt, rel)}
    entries |= {PurePosixPath(p).name for p in member_files.list_files(wt, rel)}
    return len(top & entries) >= 2


def _move_tree_copies(run: str, tid: str, wt: Path, paths: list[str],
                      base: str | None = None) -> tuple[list[str], list[str]]:
    """Move every top-level copy of the tree in ``paths`` under
    ``scratch/moved-out-of-the-tree/``, and return ``(kept, moved)``: the
    paths still counted as work, and the paths that were moved.

    Never deletes: a copy is a whole tree, and a member that made it may still
    need it. The move keeps every file, records one ``tree_copy_moved`` event
    naming what moved and where to, and leaves a note in
    ``scratch/MOVED.md`` so the member reads where its copy went rather than
    finding it gone. A copy that cannot be moved (a destination already
    taken, a link, a cross-device rename) stays where it is and stays counted
    as work: the hold then says what it always said, and nothing is lost.

    Only a TOP-LEVEL directory that is a copy is moved -- ``.green-1/x`` is
    not a candidate of its own, because its parent already answers for it.
    ``git status --porcelain`` names an untracked directory with a trailing
    slash (``?? .green-1/``, measured), so that slash is stripped before the
    path is asked about, and the marker that carried it is accepted as well.
    """
    candidates = []
    for p in paths:
        rel = p[:-1] if p.endswith("/") else p
        if "/" in rel:
            continue
        # A path the scan half confirms a REPOSITORY is never a copy: it is
        # the second repository the hold exists for, and moving it would
        # disarm the hold and mark the member final with the tree still
        # nested (measured on this fix: a linked worktree matches >= 2 of the
        # repository's own top-level names, so the copy test alone said yes).
        if rel in nested_repo_roots(wt, base):
            continue
        if _is_a_copy_of_the_tree(wt, rel):
            candidates.append((p, rel))
    if not candidates:
        return paths, []
    from . import member_files
    moved: list[str] = []
    moved_markers: set[str] = set()
    for marker, rel in candidates:
        dest = f"{_MOVED_DIR}/{rel}"
        try:
            member_files.mkdir(wt, _MOVED_DIR)
            member_files.rename_dir(wt, rel, dest)
        except (OSError, member_files.MemberPathRefused):
            # Left where it is, and still counted: the caller's hold covers it.
            continue
        moved.append(rel)
        moved_markers.add(marker)
    if not moved:
        return paths, []
    wave.record(run, "tree_copy_moved", tid, moved=moved[:50], n=len(moved),
                to=_MOVED_DIR)
    body = ("# Copies of the tree moved out of the way\n\n"
            "These directories were copies of this repository, not work to commit,\n"
            "so the stage moved them under scratch/ instead of holding you for them:\n\n"
            + "".join(f"- {m} -> {_MOVED_DIR}/{m}\n" for m in moved) + "\n"
            "Nothing was deleted; every file is still there. Keep such copies under\n"
            "`scratch/` next time, where they are ignored and cost you no hold.\n")
    try:
        member_files.write_text(wt, "scratch/MOVED.md", body, make_dirs=True)
    except OSError:
        # The move stands; only the note about it did not land. The event says
        # the same thing where a person reads it.
        pass
    return [p for p in paths if p not in moved_markers], moved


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
session ends is held, its files are named to the integrator instead of being
handed on as work, and a person is told it is waiting.

Keep anything that is NOT your task's work out of the tracked tree, because a
copy of the tree counts as uncommitted work and holds you:
- working notes, logs and throwaway scripts go under `scratch/`, which is
  ignored here and never counted;
- a copy of the tree for a red/green or base comparison does NOT belong in
  this worktree at all -- put it OUTSIDE it: `enter_worktree(base_ref="<the
  base commit>")` gives you one, or `mkdir -p /tmp/<name>-base && git archive
  <base commit> | tar -x -C /tmp/<name>-base` makes a plain copy there. Either
  way it is outside the tree, so nothing you leave in it is your branch's
  business.
"""

#: The note for the trees that are a SECOND REPOSITORY, not work. The note
#: above cannot be followed for one: ``rm`` is refused to a member by its own
#: policy, and ``git add`` of a ``.git`` that is a gitlink (mode 160000)
#: commits a submodule rather than removing the tree -- so a member told to
#: "git add or rm" a nested root had no route that both worked and was
#: allowed, and the hold could not be cleared (review 2026-12-07). The route
#: it does have is to move the tree OUT of the worktree, which no rule
#: refuses, and to leave it uncommitted: a committed second repository is the
#: thing being refused.
_MOVE_THE_TREE_OUT = """
Your worktree holds a SECOND REPOSITORY in {files}. That is not work to
commit: move each one out of the worktree (mv it to $TMPDIR or your
scratch/, which are not part of the tree), and do not `git add` it -- a
second repository added to this one is the thing being refused.
Nothing of it survives otherwise: a member whose worktree holds another
repository when its session ends is held, and the trees are named to the
integrator instead of being handed on as work.
"""


#: The note for a scan that could not finish. It is the fail-closed half: a
#: tree too large to read in one tick is held, and the member is told to
#: reduce it rather than left with a silent pass.
_SCAN_INCOMPLETE = """
Your worktree is too large for the harness to finish checking it for a second
repository. Reduce it -- remove build output and any copy of another tree --
and end again; a worktree that cannot be checked is held, not passed.
"""

#: The note for a scan that could not LOOK: a directory the harness may not
#: read (a mode that keeps it out), or a walk that failed. Also fail-closed,
#: and a different act from the one above -- the tree is not too large, one
#: directory in it is closed -- so it is said separately. A member cannot
#: always fix a mode, so the note also says the honest alternative: the
#: directory it cannot have the harness read has to leave the worktree.
_SCAN_UNREADABLE = """
The harness could not read a directory in your worktree, so it cannot tell
whether a second repository is inside it. Make the directory readable (or move
a directory you copied in out of the worktree -- mv it to $TMPDIR or your
scratch/) and end again; a worktree the harness could not read is held, not
passed.
"""


def _scan_marks(paths: list[str]) -> list[str]:
    """The scanner's marks among ``paths``, in ``_SCAN_MARKS`` order.

    One reader, so no caller has to know the set: ``_listing`` drops them,
    ``_dirty_note`` turns each into the paragraph that asks for the act it
    needs, and ``_dirty`` keeps them out of the file list it writes.
    """
    present = {p for p in paths if p in _SCAN_MARKS}
    return [m for m in _SCAN_MARKS if m in present]


def _paths_git_names_as_trees(paths: list[str], wt,
                              base: str | None = None) -> list[str]:
    """The paths among ``paths`` that are BOTH named as a directory by git (a
    trailing ``/``) and confirmed a repository by :func:`nested_repo_roots`.

    Both halves are required, and the first cut had only the first. ``git
    status --porcelain`` writes an untracked folder of ordinary files as
    ``?? newdir/``, exactly as it writes a nested repository -- so a trailing
    slash alone is evidence of a DIRECTORY, never of a tree. Measured
    2026-12-08 on a throwaway repository: ``mkdir newdir; echo y >
    newdir/work.py`` made the note say "Your worktree holds a SECOND
    REPOSITORY in newdir/ ... do not `git add` it" and made
    ``scratch/UNCOMMITTED.md`` list ``- nested: newdir/``. A member told that
    would throw real work away, which is worse than the hold the note is for.

    The scan is the only thing that can say "a repository is AT this name",
    so it is asked here rather than guessed from git's spelling. A path the
    scan did not confirm gets the commit advice, which is always safe.

    ``wt`` is the worktree the paths are relative to. Without it nothing is
    confirmed and nothing is called a tree -- the direction that costs a
    commit rather than a deleted directory.
    """
    if wt is None:
        return []
    found = {r for r in nested_repo_roots(wt, base)
             if r not in _SCAN_MARKS}
    return [p for p in paths
            if p.endswith("/") and p.rstrip("/") in found]


def _dirty_note(paths: list[str], wt=None, base: str | None = None) -> str:
    """The note a member is resumed with, one paragraph per kind of path in
    it: a second repository is moved out, anything else is committed, and a
    scan that could not finish (or could not look) says which.

    One note carrying only the commit advice is what made the hold
    unclearable for a nested tree, so the two are said separately, in the
    same resume. The two scanner marks are separate paragraphs for the same
    reason: "reduce the tree" does not help a member whose tree is small and
    whose one directory is unreadable.

    ``wt`` is what lets the move-out paragraph be said about a path that IS a
    repository (see :func:`_paths_git_names_as_trees`); it is required for
    that paragraph and for nothing else.
    """
    trees = _paths_git_names_as_trees(paths, wt, base)
    rest = [p for p in paths if p not in trees]
    marks = _scan_marks(paths)
    rest = [p for p in rest if p not in _SCAN_MARKS]
    parts = []
    if trees:
        parts.append(_MOVE_THE_TREE_OUT.format(files=_listing(trees)))
    if rest:
        parts.append(_COMMIT_YOUR_WORK.format(files=_listing(rest)))
    if _NESTED_BUDGET_MARK in marks:
        parts.append(_SCAN_INCOMPLETE)
    if _NESTED_UNREADABLE_MARK in marks:
        parts.append(_SCAN_UNREADABLE)
    return "".join(parts)


def _dirty(run: str, tid: str, paths: list[str], wt: Path,
           base: str | None = None) -> dict:
    """Hold a member that ended with its worktree dirty a SECOND time.

    Writes ``<tid>.dirty`` carrying the paths, records one ``member_dirty``
    event, writes ``scratch/UNCOMMITTED.md`` into the member's own worktree
    (so the existing ``collect`` path -- ``wave._copy_in`` reads
    ``scratch/`` -- carries the names into the integrator's
    ``scratch/arms/<tid>/``), files ONE attention item naming the run, the
    member and the paths, and returns the stage action. Nothing here marks the
    member final: ``stages.advance`` skips a member carrying this marker the
    way it skips a stopped one, ``wave.status`` reports it as ``dirty``, and
    only a resume goes on from it. The worktree itself is never touched beyond
    that file: the work stays where the member left it.

    Why the attention item (backlog 31, 2026-12-06): the hold was visible in
    ``wave status`` and in the run's event log, and nobody reads either on a
    schedule -- a member held from 2026-12-06 stayed held for hours across two
    waves and no person was told. The item goes through
    ``guard._attention``, the one seam every other swarm alert of this tick
    uses, and it is filed ONCE per hold: the caller has already tried the
    resume, and this is the ending after it.

    A filing that fails is not swallowed: it is recorded as
    ``attention_undelivered`` in the run's own log, so a person reading the
    run sees that the alert about this hold never went out. Silence would be
    the defect the item exists to fix.
    """
    _mark(run, tid, "dirty", "\n".join(paths) + "\n")
    wave.record(run, "member_dirty", tid, files=paths[:50], n=len(paths))
    # The worktree, so only a path the scan confirms is labelled `nested:`.
    # Without it an untracked folder of ordinary files was labelled a second
    # repository here as well as in the note (measured 2026-12-08).
    trees = _paths_git_names_as_trees(paths, wt, base)
    rest = [p for p in paths if p not in trees and p not in _SCAN_MARKS]
    marks = _scan_marks(paths)
    # Each mark is its own line here, and only its own line: the file is what
    # the integrator reads, and a mark written among the files reads as a
    # path. Measured 2026-12-07 (rework round 2): with this line removed, no
    # test failed -- the label was untested, so the mark's own wording is
    # pinned by a test that names it.
    mark_lines = {
        _NESTED_BUDGET_MARK: "- scan: the tree was too large for the harness "
                             "to finish checking it\n",
        _NESTED_UNREADABLE_MARK: "- scan: a directory in the tree could not be "
        "read\n",
    }
    title = f"Swarm {run}/{tid}: held as dirty ({len(paths)} path(s))"
    detail = (f"{run}/{tid} ended twice with work its worktree still carried and "
              f"its branch did not: {_listing(paths)}. It is held, not final; "
              "nothing of it lands until a person resumes it. The work is in "
              f"{wt}.")
    try:
        from . import guard                        # lazy: guard imports stages
        guard._attention("session_state", title, detail)
    except Exception as exc:                       # noqa: BLE001 - reported, not hidden
        wave.record(run, "attention_undelivered", tid,
                    what="dirty hold", error=f"{type(exc).__name__}: {str(exc)[:160]}")
    body = ("# Uncommitted work\n\n"
            f"This member ended twice with work its worktree still carried and its\n"
            f"branch did not: {_listing(paths)}\n\n"
            "The files are in the member's worktree, uncommitted. Nothing here\n"
            "lands unless someone takes them.\n\n"
            + "".join(f"- {p}\n" for p in rest[:_DIRTY_SHOWN])
            # A nested tree is labelled apart from the files that can be
            # committed: it is not work, and the integrator must not try to
            # `git add` it into the bundle.
            + "".join(f"- nested: {p}\n" for p in trees[:_DIRTY_SHOWN])
            + "".join(mark_lines[m] for m in marks) + "\n")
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


def _mark_final(run: str, tid: str, text: str, wt: Path | None = None) -> dict | None:
    """Mark ``tid`` final -- unless the self-check holds it; the hold row then.

    The ONE writer of a ``final`` mark: every path to final passes the
    lander's hold here, so a new path cannot forget it. Measured 2026-12-06:
    the "real-run request could not be run twice" path called ``_mark``
    directly and a lander whose HEAD carried blocking findings reached final
    on a red bundle; the ``no_realrun`` path had the same shape. For a member
    that is not a lander ``_self_check_hold`` answers None and this is the
    plain mark.

    ``wt`` defaults to the member's worktree from the run's state (the
    real-run thread has none in hand).
    """
    if _is_lander(tid):
        if wt is None:
            try:
                wt = Path(wave.load_state(run)["agents"][tid]["worktree"])
            except (KeyError, TypeError, wave.WaveError):
                wt = None
        if wt is None:
            # No worktree to measure: no clean result can exist, so no final.
            return {"id": tid, "did": "held: no clean self-check result",
                    "why": "the lander's worktree is not in the run's state"}
        held = _self_check_hold(run, tid, wt)
        if held:
            return held
    # Reaching final is the other way a hold ends: a lander that was held on a
    # FAILED duty, or on never asking, is held by a site that is not
    # ``_self_check_hold`` -- so the release has to sit where every final mark
    # passes, not only on the clean branch of one function.
    _land_hold_release(run, tid, "the lander reached its final mark")
    _mark(run, tid, "final", text)
    return None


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
    held = _mark_final(run, tid, "ended twice with an empty branch while its arms "
                                 "had commits; recorded as integrator-empty\n", wt)
    if held:
        return held
    wave.record(run, "integrator_empty", tid,
                arms=listing, best_arm=(best or {}).get("id", ""))
    return {"id": tid, "did": "integrator-empty", "why": f"arms with commits: {listing}"}


def advance(run: str, busy: set | None = None, *, start_real_run=None,
            start_land_test=None) -> list[dict]:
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
        # The harness's own base, not a ref the member could move
        # (``_committed_gitlinks``): a submodule the run's base declares stays
        # exempt, one the member committed is held -- and a member that
        # renamed its branch cannot exempt its own tree by doing it.
        base = _harness_base(task, wt)
        deferred = (res.get("stop_reason") in _UNANSWERED_STOPS
                    and not wave._member_file(wt, _deliverable(tid)))
        loose = [] if deferred else uncommitted(wt, base)
        if loose:
            # A copy of the whole tree beside the member's own is not work to
            # commit, and holding the member for one is the field case of
            # backlog 31 (2026-12-06: `.green-*`/`.redbase-*` copies held a
            # member for hours with nobody told). It is moved under scratch/
            # -- never deleted -- before anything is decided about the ending,
            # so a member whose only loose paths were copies finishes normally:
            # the move empties ``loose`` and the block below is skipped for it.
            loose, moved = _move_tree_copies(run, tid, wt, loose, base)
            if moved:
                done.append({"id": tid, "did": "tree copies moved",
                             "why": f"{len(moved)} copy(ies) of the tree moved to "
                                    f"{_MOVED_DIR}"})
        if loose:
            if not (d / f"{tid}.dirty_resumed").exists():
                _mark(run, tid, "dirty_resumed", "\n".join(loose) + "\n")
                wave.record(run, "dirty_resume", tid, files=loose[:50], n=len(loose))
                try:
                    got = wave.resume(run, tid, _dirty_note(loose, wt, base),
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
            done.append(_dirty(run, tid, loose, wt, base))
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
            held = _mark_final(run, tid, "ended; no real run asked of it\n", wt)
            done.append(held or {"id": tid, "did": "final",
                                 "why": "no real run asked of it"})
        elif (d / f"{tid}.realrun").exists():
            # P4: a lander's HEAD that nobody measured is measured HERE, before
            # any final mark -- the real-run marker says its probes were read,
            # not that the branch it now leaves was. (The base ran this branch
            # first and never compared the record's HEAD, so a commit after a
            # clean result was marked final on the old verdict.)
            if _is_lander(tid) and _land_test_wanted(run, tid, wt):
                row = _land_test_gate(run, tid, wt, task,
                                      start=start_land_test or _start_land_test)
                if row is not None:
                    done.append(row)
                    continue
            held = _mark_final(run, tid, "after its real run\n", wt)
            done.append(held or {"id": tid, "did": "final", "why": "after its real run"})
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
        elif _land_test_step_due(run, tid, wt):
            row = _land_test_gate(run, tid, wt, task,
                                  start=start_land_test or _start_land_test)
            if row is not None:
                done.append(row)
        elif wave._member_file(wt, "scratch/realrun.json"):
            busy.add(tid)
            # Written before the run starts, so no other tick can start it twice.
            (d / f"{tid}.realrun_running").write_text(str(os.getpid()))
            (start_real_run or _start_real_run)(run, tid, busy)
            done.append({"id": tid, "did": "real run"})
        elif not (d / f"{tid}.asked").exists():
            if _is_lander(tid) and not wave._member_file(wt, landcheck.REQUEST_REL):
                done.append(_ask_for_self_check(run, tid))
                continue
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
            # P5: EVERY lander final mark goes through the hold. Before this,
            # "land-test findings" -> "asked for a real run" -> "final: ended
            # twice without asking" reached final with no clean result at all:
            # the else branch had no hold and the ask marker was enough.
            held = _mark_final(run, tid, "ended twice without asking for a real run\n", wt)
            done.append(held or {"id": tid, "did": "final",
                                 "why": "ended twice without asking"})
    return done


_gate = threading.Semaphore(MAX_PARALLEL_RUNS)


#: What a lander is sent with a self-check result. The list is the result's
#: blocking findings, one per line: the member fixes them, or says in PR.md why
#: one is not a defect -- and the stage measures again, so a reason that is
#: wrong shows up as the same finding a second time.
_YOUR_SELF_CHECK = """
The land stage ran the lander's self-check on your bundle, outside your cage.
The result is in scratch/landtest/result.json; here is what blocks a landing:

{findings}

Fix these, or say in scratch/PR.md why one of them is not a defect (a note on
a "not red on the base" id, a reason next to a surviving mutant that is not on a
security-relevant line). Then end your turn: the duty runs again on what you
leave, and it is the stage's run, not yours, that a person reads.

Do not run the duty yourself -- your sandbox cannot build the cage, and a
hand-picked selection is what missed the failures of 2026-12-03.
"""


def _harness_base(task: dict, wt: Path) -> str:
    """The base the HARNESS measures on (P1b), never the member's.

    ``task["base"]`` is the run's own base, resolved by the harness. The
    member's ``scratch/landtest.json`` is a REQUEST for the check, not a vote on
    what to compare with: a member that could name ``bundle~1`` made the
    selection empty and went final on "land-test clean". The ref is validated
    because it reaches a git argv (``check_base``).
    """
    raw = str(task.get("base") or "origin/main")
    try:
        return landcheck.check_base(raw)
    except ValueError as exc:
        raise wave.WaveError(f"the run's base is not usable: {exc}")


def _start_land_test(run: str, tid: str, wt: Path, base: str) -> dict:
    """Start the duty as a DETACHED, TRACKED process (P8), never in the tick.

    Measured: the duty ran synchronously inside ``stages.advance`` from
    ``guard.py``'s tick, so load/memory caps and stall detection stopped for the
    15+ minutes a real selection takes -- the guard's whole job, suspended by the
    code it is guarding. The pid goes in ``<tid>.landtest_running`` (the next
    tick polls it the way ``_in_flight`` polls a real run), the log beside it.

    Returns the row for this tick: the duty is STARTED, its verdict arrives as
    the record under the run's directory.
    """
    import subprocess
    import sys
    d = wave.run_dir(run)
    log = d / f"{tid}.landtest.log"
    argv = [sys.executable, "-P", "-W", "ignore", "-m", "delfin.agent.cli",
            "swarm", "wave", "land-check", run, "--tid", tid,
            "--worktree", str(wt), "--base", base]
    env = dict(os.environ)
    harness = str(wave.settings().get("harness") or "")
    if harness:
        env["PYTHONPATH"] = str(Path(harness).expanduser())
    with open(log, "ab") as fh:
        proc = subprocess.Popen(argv, cwd=str(wave.root()), env=env,
                                stdin=subprocess.DEVNULL, stdout=fh,
                                stderr=subprocess.STDOUT, start_new_session=True)
    (d / f"{tid}.landtest_running").write_text(str(proc.pid))
    wave.record(run, "land_selfcheck_started", tid, pid=proc.pid, base=base,
                head=_head_of(wt))
    return {"id": tid, "did": "land-test started",
            "why": f"detached pid {proc.pid}, base {base}; the tick polls its result"}


def _land_test_step_due(run: str, tid: str, wt: Path) -> bool:
    """Whether this tick has any land-test business for ``tid``.

    True when the duty is IN FLIGHT (the tick then polls it) or when the
    lander's current HEAD has no clean record (P3/P4). Both are needed in one
    predicate: the tick that polls a running duty must reach the gate, and the
    tick after a breaking commit must start a new one.
    """
    if not _is_lander(tid):
        return False
    running = wave.run_dir(run) / f"{tid}.landtest_running"
    if running.exists() and _in_flight_pid(running):
        return True
    return _land_test_wanted(run, tid, wt)


def _land_test_gate(run: str, tid: str, wt: Path, task: dict, *,
                    start=None) -> dict | None:
    """One tick of a lander's self-check: poll a running duty, or start one.

    The decision order is the whole P3/P4/P8 fix in one place:

    1. a duty IN FLIGHT (``<tid>.landtest_running`` names a live pid) -> poll;
       a process that is gone without a record is a FAILED duty, never a pass;
    2. a record for THIS HEAD exists -> serve it (resume with findings, or
       report clean);
    3. otherwise -> start the duty detached (``_start_land_test``).

    Nothing here returns None as a verdict: None means "nothing to say this
    tick" (a duty still running), which the caller reports as no row.
    """
    d = wave.run_dir(run)
    running = d / f"{tid}.landtest_running"
    if running.exists():
        if _in_flight_pid(running):
            return {"id": tid, "did": "land-test running",
                    "why": f"detached pid {running.read_text().strip()}; the tick only polls"}
        running.unlink(missing_ok=True)
        if _measured(run, tid) is None:
            wave.record(run, "land_selfcheck_failed", tid,
                        error="the duty process ended without writing a result")
            n = _bump(d / f"{tid}.landtest_failed")
            if n > MAX_RESUMES:
                _land_hold(run, tid, "duty_failing", f"attempts={n}",
                           result=str(d / f"{tid}.landtest.log"))
                return {"id": tid, "did": "held: the duty keeps failing",
                        "why": f"{n} duty runs without a result; a person decides "
                               f"({d / f'{tid}.landtest.log'})"}
            return {"id": tid, "did": "land-test failed",
                    "why": "the duty process ended without a result; it runs again"}
    got = _measured(run, tid)
    if got is not None and str(got.get("head") or "") == _head_of(wt):
        # Measured for THIS head: serve it ONCE. Serving the same record every
        # tick would resume the lander for ever on one unchanged result. An
        # unserved record is served even when main has moved since: the
        # lander hears every result before a new one is measured.
        row = _serve_once(run, tid, wt, got)
        if row is not None:
            return row
        if not _remeasure_due(run, tid, wt, got):
            return None
        # Re-measured on the new main; counted per HEAD.
        log = d / f"{tid}.landtest_remeasured"
        done = log.read_text().split() if log.exists() else []
        log.write_text(" ".join(done[-20:] + [str(got.get("head") or "")]) + "\n")
    # A request that IS there and cannot be read is a person's problem: refuse
    # loudly (fail closed) instead of measuring a bundle whose request nobody
    # could parse. An absent request is NOT an error -- P3: for a lander the
    # duty is due on its current HEAD "request or not", so the gate starts the
    # duty and the ask below is the separate, once-per-ending nudge at :627.
    # (Before: an unconditional ``read_request`` refused EVERY request-less
    # lander with "cannot be read" and started no duty -- measured by running
    # the gate on a lander worktree that holds no scratch/landtest.json.)
    if wave._member_file(wt, landcheck.REQUEST_REL):
        try:
            landcheck.read_request(wt)
        except Exception as exc:
            return {"id": tid, "did": "land-test refused",
                    "why": f"{landcheck.REQUEST_REL} cannot be read: {exc}"}
    try:
        base = _harness_base(task, wt)
    except wave.WaveError as exc:
        return {"id": tid, "did": "land-test refused", "why": str(exc)}
    row = (start or _start_land_test)(run, tid, wt, base)
    # The starter may have finished inside this call (a test's inline starter, or
    # a duty that ends before the tick returns): serve that record now instead of
    # making the lander wait a whole tick for a result already on disk.
    got = _measured(run, tid)
    if got is not None and str(got.get("head") or "") == _head_of(wt):
        served_row = _serve_once(run, tid, wt, got)
        if served_row is not None:
            return served_row
    return row


def _bump(path: Path) -> int:
    """Increment a counter file and return the new value."""
    n = int(path.read_text().strip() or 0) + 1 if path.exists() else 1
    path.write_text(str(n) + "\n")
    return n


#: How often the stage re-runs a lander's self-check on the same blocking result
#: before it holds the member for a person. Taken from the landcheck module so
#: the two caps cannot drift apart.
MAX_RESUMES = landcheck.MAX_RESUMES


#: How long a held lander stays silent before a person is told (hours).
#: ``agent.swarm.land_hold_deadline_h``; 0 turns the telling off.
LAND_HOLD_DEADLINE_H = 6.0


def _now() -> float:
    """The wall clock the hold's deadline is measured on.

    One function, so a test can move time without patching the ``time`` module
    for everything else in this module (the scheduler's sleeps and the
    backend's timeouts are not a lander's hold).
    """
    return time.time()


def _land_hold_deadline_h() -> float:
    """``agent.swarm.land_hold_deadline_h``, read like the stage's other settings.

    ``land._swarm_settings()`` is the one reader of that section (the same call
    ``_land_test_slot`` makes for ``land_check_max_parallel``), so the setting
    behaves like its neighbours. A value that is not a number, or a negative
    one, is the default: a typo must not turn the telling into "never".
    """
    from . import land
    try:
        raw = land._swarm_settings().get("land_hold_deadline_h")
        h = float(raw) if raw is not None and raw != "" else LAND_HOLD_DEADLINE_H
    except (TypeError, ValueError):
        return LAND_HOLD_DEADLINE_H
    return h if h >= 0 else LAND_HOLD_DEADLINE_H


def _land_hold_tell(run: str, tid: str, held: dict, result: str) -> str:
    """Tell a person about ONE held lander, once per hold. Returns how.

    Two routes, and which one runs is decided here rather than by a caller:
    PR #1178's decision inbox (``proposal.py``) when it is on this tree, and
    else ``attention.emit_attention`` -- the very path ``guard._attention``
    uses, so a held run and a stopped run reach a person the same way.

    The count of findings comes from ``held["findings"]``, which the hold
    helper wrote when it recorded the event; nothing here re-reads the record.
    """
    n = int(held.get("findings") or 0)
    hours = _land_hold_deadline_h()
    title = f"Swarm {run}/{tid}: held on its self-check, silent {hours:g}h"
    detail = (f"{tid} in run {run} has been held for more than {hours:g}h. "
              f"{n} blocking finding(s); the harness's record is {result}. "
              "A person decides: release after a waiver, rework, or close.")
    options = ["release after a person's waiver", "rework", "close"]
    try:
        from . import proposal as _proposal
    except ImportError:
        _proposal = None
    if _proposal is not None and hasattr(_proposal, "proposal"):
        try:
            _proposal.proposal(run, tid, kind="land_hold",
                               question=detail, options=options)
            return "proposal"
        except Exception as exc:      # the inbox is worth a retry, not the telling
            wave.record(run, "land_hold_proposal_failed", tid,
                        error=f"{type(exc).__name__}: {exc}"[:200])
    try:
        from delfin.agent.attention import emit_attention
        emit_attention("session_state", title=title, detail=detail[:400],
                       options=options, workspace=str(wave.root()))
        return "attention"
    except Exception as exc:          # fail CLOSED: the hold stays escalated=0
        wave.record(run, "land_hold_tell_failed", tid,
                    error=f"{type(exc).__name__}: {exc}"[:200])
        return ""


def _land_hold_release(run: str, tid: str, why: str) -> None:
    """End a hold: drop ``<tid>.held``, recorded once.

    Called when the result is clean, or when the hold's key no longer describes
    what the lander is being held for -- a different findings set, a different
    HEAD, a different attempt count. Recording the release ONCE (rather than on
    every pass) is the other half of the same defect: a released hold that is
    reported every 2 minutes is the noise the hold itself used to make.
    """
    marker = wave.run_dir(run) / f"{tid}.held"
    if not marker.exists():
        return
    marker.unlink(missing_ok=True)
    wave.record(run, "land_selfcheck_released", tid, why=why[:200])


def _land_hold(run: str, tid: str, kind: str, key: str, *,
               findings: int = 0, result: str = "") -> dict:
    """The one holder for a lander: record its hold ONCE, and tell a person later.

    THE DEFECT this replaces (measured 2026-12 on nine runs): four sites in this
    module each called ``wave.record(run, "land_selfcheck_held", ...)`` on every
    pass, and the tick runs every ~2 minutes. w252 carried 2,283 held events and
    w275 1,228 over 36-64 h. Nothing read them, and no person was ever told: a
    log nobody reads is not a person being told.

    So the hold lives in a marker, ``<tid>.held``, and an event is recorded only
    when the marker's ``(kind, key)`` CHANGES. ``key`` is what the site is
    holding on -- the findings hash, the attempt count, the reason text -- so a
    lander that gets a different result is a new hold and says so.

    The deadline is the second half: once the marker's ``since`` is older than
    ``land_hold_deadline_h`` and ``escalated`` is not set, a person is told, and
    ``escalated`` is stamped so the telling happens exactly once per hold.

    Returns the row the tick shows, unchanged in shape from what the four sites
    returned before -- the caller adds its own ``why`` sentence.
    """
    from ..state_file import read_json, write_json_atomic
    marker = wave.run_dir(run) / f"{tid}.held"
    now = _now()
    try:
        held = read_json(marker, default=None) or None
    except Exception:                 # a damaged marker is a NEW hold, not a crash
        held = None
    if held is not None and str(held.get("kind")) != kind:
        _land_hold_release(run, tid, f"the hold changed from {held.get('kind')} to {kind}")
        held = None
    if held is not None and str(held.get("key")) != key:
        # Same kind, a different ground: a new result is a new hold, and the one
        # it replaces ends here rather than lingering with a stale deadline.
        _land_hold_release(run, tid, "the result this hold was on changed")
        held = None
    if held is None:
        held = {"since": now, "kind": kind, "key": key,
                "findings": int(findings), "result": result, "escalated": None}
        write_json_atomic(marker, held, mode=0o644, indent=1)
        wave.record(run, "land_selfcheck_held", tid, hold=kind, key=key,
                    findings=int(findings), since=round(now, 1))
        return held
    hours = _land_hold_deadline_h()
    age_h = max(0.0, now - float(held.get("since") or now)) / 3600.0
    if hours and not held.get("escalated") and age_h >= hours:
        how = _land_hold_tell(run, tid, held, str(held.get("result") or result))
        if how:
            held["escalated"] = {"at": round(now, 1), "by": how, "after_h": round(age_h, 2)}
            write_json_atomic(marker, held, mode=0o644, indent=1)
            wave.record(run, "land_hold_escalated", tid, by=how,
                        after_h=round(age_h, 2), findings=int(held.get("findings") or 0))
    return held


def _land_test_served(run: str, tid: str, wt: Path) -> dict | None:
    """Serve a finished record: resume the lander with its findings, or say clean.

    Reads the HARNESS's record only (P1). The member's
    ``scratch/landtest/result.json`` is (re)written here so it can read what was
    measured -- that copy is output, never input.
    """
    got = _measured(run, tid)
    if got is None:
        return None
    head = _head_of(wt)
    try:
        landcheck.write_result(wt, got)
    except Exception:
        pass
    findings = list(got.get("findings") or [])
    # Kept for a person reading the run dir (and for the stage's own history):
    # the marker holds the HEAD the harness measured. The VERDICT is read from
    # the record, never from this file.
    if str(got.get("head") or "") == head:
        (wave.run_dir(run) / f"{tid}.landtest_done").write_text((head or "no-head") + "\n")
    if not findings:
        return {"id": tid, "did": "land-test clean",
                "why": f"{got.get('seconds')} s; no finding on {str(got.get('head') or '')[:12]}"}
    try:
        res = wave.resume(run, tid, _YOUR_SELF_CHECK.format(
            findings="\n".join(f"- {f}" for f in findings)),
            wait_max_s=_stage_wait_s())
    except wave.WaitTimeout:
        return {"id": tid, "did": "land-test resume wait",
                "why": "no room for the resume; the record stands, served next pass"}
    if isinstance(res, dict) and not res.get("resumed"):
        return {"id": tid, "did": "land-test resume queued",
                "why": str(res.get("why") or "")}
    wave.record(run, "land_selfcheck_resume", tid, findings=len(findings))
    return {"id": tid, "did": "land-test findings",
            "why": f"{len(findings)} blocking finding(s); the lander was resumed"}

#: compose names the lander of a run ``zz-land``. Its whole product is one
#: branch that has to be green, so its self-check decides whether it may be
#: marked final.
def _is_lander(tid: str) -> bool:
    return tid.endswith("zz-land")


_ASK_FOR_SELF_CHECK = """
You ended without scratch/landtest.json. Nothing lands on your word alone: the
stage runs the lander's self-check on your bundle -- current origin/main merged
into it, the tests you add run on main, one mutation at a time of the decisive
lines you changed, and one blank line inserted at the top of every file you
touched. Write the request now:

    {"base": "origin/main"}

into scratch/landtest.json (that one key is all it takes; the selection is the
stage's), then end your turn. The duty runs in the stage's process, outside your
cage, caged itself; you are resumed with the result. Do not run the tests
yourself: your sandbox cannot build the cage, and a hand-picked selection is
what missed the failures of 2026-12-03.
"""


def _ask_for_self_check(run: str, tid: str) -> dict:
    """Resume a lander that ended without asking for the self-check.

    The ask is in the product, not in the brief alone: a lander that skims its
    brief ends without the request, and a final mark for it would be a landing
    nobody measured. One ask per ending (``<tid>.landtest_asked``), so a member
    that ends twice without asking is reported, never looped on.
    """
    d = wave.run_dir(run)
    # Item 13: the ask has a CAP. ``landtest_asked`` was written but never read,
    # so a lander that kept ending without the request was resumed for ever.
    # MAX_RESUMES asks, then a person decides -- the stage's own convention.
    asked = d / f"{tid}.landtest_asked"
    n = int(asked.read_text().strip() or 0) if asked.exists() else 0
    if n >= MAX_RESUMES:
        _land_hold(run, tid, "not_asked", f"asked={n}",
                   result=landcheck.REQUEST_REL)
        return {"id": tid, "did": "held: no self-check requested",
                "why": (f"asked {n}x and the lander still wrote no "
                        f"{landcheck.REQUEST_REL}; a person decides")}
    try:
        got = wave.resume(run, tid, _ASK_FOR_SELF_CHECK, wait_max_s=_stage_wait_s())
    except wave.WaitTimeout:
        return {"id": tid, "did": "self-check ask wait",
                "why": "no room for the ask; asked again next pass"}
    if isinstance(got, dict) and not got.get("resumed"):
        return {"id": tid, "did": "self-check ask queued",
                "why": str(got.get("why") or "")}
    asked.write_text(f"{n + 1}\n")
    wave.record(run, "land_selfcheck_asked", tid, attempt=n + 1)
    return {"id": tid, "did": "asked for the self-check",
            "why": f"a lander's branch is not final unmeasured (ask {n + 1})"}


def _head_of(wt: Path) -> str:
    try:
        from . import land
        return (land.git(["rev-parse", "HEAD"], Path(wt)).stdout or "").strip()
    except Exception:
        return ""


def _measured(run: str, tid: str) -> dict | None:
    """The HARNESS's result for ``tid`` in ``run``, or None (P1/P2).

    Read from ``landcheck.read_record``: the record the stage wrote under the
    RUN's directory, keyed by the HEAD it measured. Never from the member's
    worktree -- the member can write that, and did, in the measured exploit
    (``{"findings": []}`` over "2 blocking findings").
    """
    return landcheck.read_record(run, tid)


def _clean_for_head(run: str, tid: str, wt: Path) -> tuple[bool, str]:
    """``(clean, why)``: whether the harness measured THIS HEAD and found nothing.

    Three things make it not clean, and each of them used to reach ``final``:

    * no record at all (P3: a lander that asked for a real run and never for the
      self-check) -- "missing clean result means HOLD, never None";
    * a record for another HEAD (P4: a later breaking commit was never measured
      again);
    * a record with findings (P5: the ``else`` final mark had no hold at all).
    """
    head = _head_of(wt)
    if not head:
        return False, "the worktree has no readable HEAD"
    got = _measured(run, tid)
    if got is None:
        return False, f"no self-check result for {head[:12]} (the harness has not measured it)"
    measured = str(got.get("head") or "")
    if measured != head:
        return False, (f"the self-check measured {measured[:12] or 'no head'}, "
                       f"the branch is at {head[:12]}")
    findings = list(got.get("findings") or [])
    if findings:
        return False, f"{len(findings)} blocking finding(s) on {head[:12]}"
    return True, f"clean on {head[:12]}"


def _land_test_wanted(run: str, tid: str, wt: Path) -> bool:
    """Whether the self-check has to run: a lander's HEAD is unmeasured.

    P3: not keyed on the member's request any more. A lander that wrote only
    ``scratch/realrun.json`` used to skip the duty entirely (``_self_check_hold``
    returned None when ``<tid>.landtest_done`` was missing) and went final
    "after its real run". For a lander the duty is due until its CURRENT HEAD
    has a clean record -- request or not.

    P4: the record's own ``head`` is compared, so a commit AFTER a clean result
    is measured again instead of inheriting the old verdict.
    """
    if not _is_lander(tid):
        return False
    head = _head_of(wt)
    if not head:
        return False
    got = _measured(run, tid)
    if got is None:
        return True
    # P4: a commit AFTER a clean result is a HEAD nobody measured. Deliberately
    # NOT "when the result has findings": a measured refusal was already served
    # to the lander, and re-running the duty on the same HEAD would just report
    # the same findings again (the hold counts identical results instead) --
    # UNLESS main moved since: then the same HEAD meets another main.
    return str(got.get("head") or "") != head or _remeasure_due(run, tid, wt, got)


def _served_key(got: dict) -> str:
    """The identity of one served result: its HEAD and its findings.

    Not its base: the same findings measured again on a newer main tell the
    lander nothing new, and with the base in the key a held lander was
    resumed again on every merge with the findings it was held on (review
    of #1107)."""
    return hashlib.sha256(
        (str(got.get("head") or "") + "\n"
         + "\n".join(map(str, got.get("findings") or []))).encode()
    ).hexdigest()[:16]


def _serve_once(run: str, tid: str, wt: Path, got: dict) -> dict | None:
    """Serve ``got`` if the lander has not heard it; ``None`` when it has.

    Recorded as served only once it REACHED the lander: a resume that found
    no room is served again next tick, not counted as heard and then
    re-measured over (review of #1107)."""
    served = wave.run_dir(run) / f"{tid}.landtest_served"
    if _served_key(got) in (served.read_text().split() if served.exists() else []):
        return None
    row = _land_test_served(run, tid, wt)
    if not (row and row.get("did") == "land-test resume wait"):
        _note_served(run, tid, got)
    return row or {"id": tid, "did": "land-test served", "why": "nothing to resume"}


def _note_served(run: str, tid: str, got: dict) -> bool:
    """Record that the lander heard ``got``; False when it already had.

    The one record of "served" for both paths a result reaches a lander by
    (the gate's serve and the hold's resume with findings): a re-measure on a
    new main waits until the current result was served by either.
    """
    served = wave.run_dir(run) / f"{tid}.landtest_served"
    seen = served.read_text().split() if served.exists() else []
    key = _served_key(got)
    if key in seen:
        return False
    served.write_text(" ".join(seen[-10:] + [key]) + "\n")
    return True


def _main_can_change(got: dict) -> bool:
    """Whether a new main could change this held result.

    A failure only the merge shows, a conflict, a stale base or a run that
    gave no verdict for a reason other than its budget: each is about (this
    HEAD, that main). What the bundle's
    own diff decides -- shipped test configuration, a removed invariant suite,
    a branch that changes nothing, a run that ran out of budget -- a new main
    cannot clear, and re-running it would spend a duty of up to hours on
    every merge (review of #1107).
    """
    if got.get("config_files") or got.get("removed_invariants"):
        return False
    if got.get("truncated") or got.get("skipped_steps"):
        return False               # out of budget: a new main will not fix it
    merged = got.get("merged") or {}
    if merged and (not merged.get("ok") or merged.get("conflicts")):
        return True
    if (merged.get("refreshed") or {}).get("ok") is False:
        return True
    # A failure only the merge shows is about main. A test that is green on
    # the base ("not red") rarely turns red on a newer main, so it is not
    # re-measured: an hour of duty per merge for a near-certain repeat.
    if got.get("own"):
        return True
    said = str(got.get("not_measured") or "")
    return bool(said) and "did not finish within" not in said \
        and "changes nothing beyond its base" not in said


def _duties_in_flight(run: str) -> int:
    """Land duties running now, in every run of this swarm."""
    root = wave.run_dir(run).parent
    return sum(1 for f in root.glob("*/*.landtest_running") if _in_flight_pid(f))


def _remeasure_due(run: str, tid: str, wt: Path, got: dict) -> bool:
    """Whether a SERVED, held result is measured again because main moved.

    A result with findings is a verdict on this HEAD against that main; after
    #1093 fixed the self-check, 29 landers stayed held on their old records
    until an operator moved them aside (2026-12-07). The gate asks this only
    after the result was served (:func:`_note_served` comes first there): a
    record finished while main moved on is heard before anything is measured
    again, or a new duty starts on every tick (review of #1107: 6 ticks, 6
    duties, 0 resumes). Re-measured when ALL of:

    * a new main could change it (:func:`_main_can_change`);
    * the operator repository's base is no longer the record's ``base_sha``
      (as of the last fetch: every duty's ``refresh_base`` fetches; with no
      duty running a move is not seen, which is the safe direction);
    * this HEAD was re-measured fewer than ``MAX_RESUMES`` times;
    * fewer than ``land_check_max_parallel`` duties run in the swarm (8), so
      one merge does not start a duty for every held lander at once.
    """
    if not got.get("findings") or not _main_can_change(got):
        return False
    d = wave.run_dir(run)
    was = str(got.get("base_sha") or "")
    try:
        base = landcheck.check_base(str(got.get("base") or "origin/main"))
        now = landcheck.base_commit(landcheck.operator_repo(run, wt), base)
    except (ValueError, RuntimeError, OSError):
        return False
    if not (was and now and now != was):
        return False
    head = str(got.get("head") or "")
    log = d / f"{tid}.landtest_remeasured"
    if (log.read_text().split() if log.exists() else []).count(head) >= MAX_RESUMES:
        return False
    from . import land
    try:
        cap = int(land._swarm_settings().get("land_check_max_parallel") or 8)
    except (TypeError, ValueError):
        cap = 8
    return _duties_in_flight(run) < max(1, cap)


def _self_check_hold(run: str, tid: str, wt: Path) -> dict | None:
    """The row that HOLDS a lander whose current HEAD has no clean result, or None.

    EVERY path to a lander's ``final`` passes through here (P5: the ``else``
    branch of "ended twice without asking" had no hold at all, and neither had
    the real-run path when a record was missing). The answer comes from
    ``_clean_for_head``: the harness's own record, for this HEAD.

    A blocking result still resumes the lander with its findings -- up to
    ``MAX_RESUMES`` identical results, after which a person decides. A run that
    keeps FAILING to produce a result at all is held on its failure count
    (P7: a pytest timeout used to raise into "land-test failed" with no done
    marker and re-run every tick, forever).
    """
    if not _is_lander(tid):
        return None
    d = wave.run_dir(run)
    clean, why = _clean_for_head(run, tid, wt)
    if clean:
        # A clean result for THIS HEAD ends any hold the lander was under, and
        # says so once: the marker is what made the hold silent, and a release
        # recorded per pass would be the same noise in the other direction.
        _land_hold_release(run, tid, why)
        return None
    got = _measured(run, tid)
    findings = list((got or {}).get("findings") or [])
    if not findings:
        # No usable result for this HEAD: a failure, not a finding to argue
        # with. Count it, and hold the lander once the count stops moving.
        failed = d / f"{tid}.landtest_failed"
        n = int(failed.read_text().strip() or 0) + 1 if failed.exists() else 1
        failed.write_text(str(n) + "\n")
        wave.record(run, "land_selfcheck_missing", tid, attempt=n, why=why[:200])
        if n > MAX_RESUMES:
            _land_hold(run, tid, "no_result", f"attempts={n}",
                       result="scratch/landtest/result.json")
            return {"id": tid, "did": "held: no clean self-check result",
                    "why": f"{why}; {n} attempts. A person decides "
                           f"(scratch/landtest/result.json holds the last report)"}
        try:
            wave.resume(run, tid,
                        _YOUR_SELF_CHECK.format(findings=f"- {why}\n"
                                                "- nothing measured this HEAD yet"),
                        wait_max_s=_stage_wait_s())
        except wave.WaitTimeout:
            return {"id": tid, "did": "self-check resume wait",
                    "why": "no room; the find held next pass"}
        return {"id": tid, "did": "self-check missing", "why": why}
    seen_p = d / f"{tid}.landtest_seen"
    seen = seen_p.read_text().split() if seen_p.exists() else []
    # Findings only, not the base: identical findings on a main that moved
    # still count toward the hold (with the base in the key, every merge reset
    # it -- 16 resumes in 16 ticks, review of #1107).
    key = hashlib.sha256("\n".join(findings).encode()).hexdigest()[:16]
    seen.append(key)
    seen_p.write_text(" ".join(seen[-10:]) + "\n")
    n = seen.count(key)
    if n > MAX_RESUMES:
        _note_served(run, tid, got or {})
        _land_hold(run, tid, "findings", key, findings=len(findings),
                   result="scratch/landtest/result.json")
        return {"id": tid, "did": "held on its self-check",
                "why": (f"the same {len(findings)} finding(s) {n}x; a person "
                        f"decides (scratch/landtest/result.json)")}
    try:
        wave.resume(run, tid, _YOUR_SELF_CHECK.format(
            findings="\n".join(f"- {x}" for x in findings)),
            wait_max_s=_stage_wait_s())
    except wave.WaitTimeout:
        return {"id": tid, "did": "self-check resume wait",
                "why": "no room; the find held next pass"}
    _note_served(run, tid, got or {})
    return {"id": tid, "did": "self-check again",
            "why": f"{len(findings)} finding(s) on the branch it leaves, "
                   f"resumed (attempt {n} of {MAX_RESUMES + 1})"}


def _in_flight_pid(path: Path) -> bool:
    """Whether the process that wrote ``path`` is still alive."""
    try:
        return wave.alive(int(path.read_text().strip()))
    except (OSError, ValueError):
        return False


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
                # Through the hold like every final (P5): a lander whose HEAD
                # carries blocking findings is resumed with them or held for a
                # person, never finalized because its request was refused.
                held = _mark_final(run, tid,
                                   "its real-run request could not be run twice\n")
                if held:
                    wave.record(run, "land_final_held", tid,
                                did=held.get("did", ""), why=str(held.get("why", ""))[:200])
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
