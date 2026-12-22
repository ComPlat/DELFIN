"""What a benchmark run may say about the checkout it ran in.

Input: the checkout root, the audit-log window of the run and of each of
its attempts, and the paths the size/mtime fingerprint found changed.
Output: which changed paths the run's own trace wrote, which it did not,
and the sentence that says so (:func:`format_checkout_change_report`).

Split out of ``benchmark_runner`` with the attempt-level collection: an
attempt writes its audit records into its own scratch home, which its guard
removes on the way out, so the suite's closing read of the account log
found none of them and called every changed file "unknown". Each attempt
now hands its paths over inside its guard (:func:`_note_attempt_writes`),
and the suite merges them (:func:`_run_writes`).
"""

from __future__ import annotations

import contextvars
import os
from pathlib import Path
from typing import Optional


def paths_this_run_wrote(root: Path | str, *,
                         since_ts: str) -> Optional[set[str]]:
    """Paths under ``root`` that this run's own tool trace recorded, or
    ``None`` when there was no way to look.

    Same source as ``benchmark_runner._denials_during`` -- the audit
    log -- and the same distinction: an empty window means nobody
    looked, and reporting an empty SET there would relabel every changed
    file as somebody else's writing. Returned relative to ``root``,
    because that is how the fingerprint is keyed; comparing absolute
    against relative would match nothing and quietly attribute the whole
    diff elsewhere.
    """
    try:
        from delfin.agent import audit_log as _audit
        base = Path(root).resolve()
        report = _audit.build_changes_report(
            since_ts=since_ts or None, workspace=str(base))
        window = report.get("window") or {}
        written = report.get("files_written") or []
        if not window.get("records") and not written:
            return None
        out: set[str] = set()
        for entry in written:
            raw = str((entry or {}).get("path", "") or "")
            if not raw:
                continue
            try:
                out.add(str(Path(raw).resolve().relative_to(base)))
            except (ValueError, OSError):
                continue        # written outside the checkout
        return out
    except Exception:
        return None


#: The paths the running suite's attempts wrote, one set per attempt whose
#: trace could be read. An attempt writes its audit records into its own
#: scratch home, which the guard removes on the way out, so the suite's
#: closing read of the account log no longer sees them; each attempt
#: therefore hands its paths over while its guard is still up. ``None``
#: outside a suite (a single ``run_task`` keeps nothing).
_ATTEMPT_WRITES: "contextvars.ContextVar[Optional[list[set[str]]]]" = (
    contextvars.ContextVar("bench_attempt_writes", default=None))


def _note_attempt_writes(*, since_ts: str) -> None:
    """Hand this attempt's own writes under the checkout to the suite.

    Called inside the guard, beside ``benchmark_runner._denials_during``,
    from the same source (:func:`paths_this_run_wrote`, the attempt's own
    audit log). A trace that could not be read adds nothing, so it stays
    "nobody looked" rather than becoming an empty set.
    """
    sink = _ATTEMPT_WRITES.get()
    if sink is None:
        return
    got = paths_this_run_wrote(Path(os.getcwd()), since_ts=since_ts)
    if got is not None:
        sink.append(got)


def _run_writes(account: Optional[set[str]],
                attempts: list[set[str]]) -> Optional[set[str]]:
    """The run's own writes: the account log's window plus every attempt's.
    ``None`` only when neither could be read."""
    if account is None and not attempts:
        return None
    out: set[str] = set(account or ())
    for got in attempts:
        out |= got
    return out


def attributed_changes(
    changed: list[str],
    written: Optional[set[str]],
) -> tuple[Optional[list[str]], Optional[list[str]]]:
    """Split a fingerprint diff into (this run wrote it, nobody here did).

    ``(None, None)`` when ``written`` is ``None``: with no trace to check
    against, neither column can be filled in honestly.
    """
    if written is None:
        return None, None
    mine = [p for p in changed if p in written]
    other = [p for p in changed if p not in written]
    return mine, other


_CHANGE_LIST_CAP = 20


def _capped(paths: list[str]) -> list[str]:
    lines = [f"     {p}" for p in paths[:_CHANGE_LIST_CAP]]
    if len(paths) > _CHANGE_LIST_CAP:
        lines.append(f"     … and {len(paths) - _CHANGE_LIST_CAP} more")
    return lines


def format_checkout_change_report(changed: list[str],
                                  written: Optional[set[str]]) -> str:
    """What the run may say about a checkout that is not as it was found.

    The diff is a fact about the TREE. Turning it into a sentence about
    the RUN was the defect: a suite writing into the same checkout put
    569 files into a warning that named this run as their cause. The two
    groups are printed apart, and the group the run cannot vouch for says
    so instead of being counted as its own.
    """
    if not changed:
        return ""
    mine, other = attributed_changes(changed, written)
    if mine is None:
        return "\n".join([
            f"\n⚠️  {len(changed)} file(s) OUTSIDE the fixture workspaces "
            f"changed while this run was going — the checkout is not as it "
            f"was found. This run's own write trace could not be read, so "
            f"which of them it caused is unknown:",
            *_capped(changed),
            "     review with `git status` before trusting the next run.",
        ])
    lines: list[str] = []
    if mine:
        lines.append(f"\n⚠️  {len(mine)} file(s) this run wrote OUTSIDE the "
                     f"fixture workspaces — the checkout is not as it was "
                     f"found:")
        lines.extend(_capped(mine))
    if other:
        lines.append(f"\nℹ️  {len(other)} file(s) changed during this run "
                     f"that nothing in this run's trace wrote. Another "
                     f"process writing into the same checkout is "
                     f"indistinguishable from this run in a size/mtime "
                     f"diff, so these are not counted against it:")
        lines.extend(_capped(other))
    lines.append("     review with `git status` before trusting the next run.")
    return "\n".join(lines)
