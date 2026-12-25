"""When a held land result is stale: main moved, or the report it read changed.

Two ways a result the stage holds a lander on stops being an answer about
what the lander now has, beside a new HEAD (``stages._land_test_wanted``):

* :func:`main_can_change` -- the base moved, and the finding is one a new main
  could clear (moved here from ``stages``, which keeps its name);
* :func:`report_moved` -- ``scratch/PR.md`` changed after the duty read it.
  The report is NOT committed (``scratch/`` is ignored): the duty reads it from
  the worktree, and the prior-art, claim, not-red-reason and waiver findings
  are judged on that text. A record keyed by HEAD alone stayed "the same N
  findings" after the lander had answered them in PR.md, and the hold counted
  that stale result toward a person's decision (cd-w5, 2026-12-21: answered at
  13:18, held "the same 6 finding(s) 4x" on a result measured at 12:15).
"""

from __future__ import annotations

import hashlib

REPORT_REL = "scratch/PR.md"


def report_digest(wt) -> str:
    """The digest of the worktree's ``scratch/PR.md`` as the duty reads it
    (``member_files``: no link followed, 1 MiB bound); ``absent`` without one."""
    from . import member_files
    try:
        text = member_files.read_text(wt, REPORT_REL, limit=1 << 20)
    except OSError:
        return "absent"
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def report_moved(wt, got: dict) -> bool:
    """Whether the report changed since ``got`` was measured. A record that
    carries no digest (an older duty, or one that stopped before it read the
    report) answers False: nothing is known to have moved."""
    was = str(got.get("report_sha") or "")
    return bool(was) and report_digest(wt) != was


def main_can_change(got: dict) -> bool:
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
