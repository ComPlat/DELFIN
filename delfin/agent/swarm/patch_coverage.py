"""Patch coverage: the lines a branch ADDS or CHANGES that no test runs.

A review signal for the land stage, never a verdict. The lander runs its
test duty; this module adds one question: of the lines the branch touched,
which did no test execute? The answer is a hint for the reviewer — places
to look FIRST — and deliberately NOT a pass/fail threshold: a threshold
would make members write tests for the number instead of for the code.

Mechanics, inside the land stage's existing cage discipline:

1. Suite selection is the lander's own ``consuming_tests`` — the branch's
   test files, tests whose text names a changed module, and the invariant
   suites. Nothing is selected here that the duty does not already run.
2. One ``coverage run`` (branch coverage) over those suites, through
   ``run_branch_code`` — the one way the stage executes member code — with
   the data file in the gate's report directory, outside the member's tree;
   a second ``coverage json`` step renders it machine-readable.
3. The changed lines come from ``git diff -U0 base...HEAD`` through this
   module's own parser — under 150 lines, no diff-cover dependency, one
   licence and one pin less (the hunk headers carry the line numbers
   directly).
4. ``scratch/PATCH_COVERAGE.md`` holds the result: "Lines this branch adds
   that no test runs", grouped by repo-relative file, capped at
   ``MAX_RANGES`` ranges — no home paths, no user names, no host names;
   the PR body is public.
5. Every failure mode — cage unavailable, coverage missing, timeout, an
   unreadable report — is an abstention: the block says "coverage not
   measured" with the reason, the landing continues, and nothing reads as
   "all covered". ``review_gate`` passes the block to the reviewer, which
   looks there first.
"""

from __future__ import annotations

import json
import re
import tempfile
from pathlib import Path
from typing import Callable, Optional

#: The report's name beside the lander's other evidence (scratch/ is the
#: member's own notes; the land gate already tolerates it as dirty).
REPORT_PATH = "scratch/PATCH_COVERAGE.md"

#: The display cap. A count shown to a person needs a test with more rows
#: than this cap; the report names the cap and the cut honestly.
MAX_RANGES = 40

#: The abstention, one wording for every failure mode.
NOT_MEASURED = "coverage not measured"

_HUNK = re.compile(r"@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@")


def changed_line_ranges(diff_text: str) -> dict[str, list[tuple[int, int]]]:
    """The lines ``git diff -U0 base...HEAD`` shows as added or changed.

    Input: the diff text. Output: ``{path: [ranges]}`` from the PLUS side
    only — the lines the branch ADDS or CHANGES, never the ones it deletes
    (a deleted line cannot be executed; naming it would send the reviewer
    where the code no longer is). Ranges are merged where they touch and
    sorted; paths are repo-relative with git's ``b/`` prefix stripped — the
    block is published in a public PR body.
    """
    per_file: dict[str, set[int]] = {}
    cur_file: Optional[str] = None
    new_line = 0
    for line in diff_text.splitlines():
        if line.startswith("+++ b/"):
            cur_file = line[6:]
            per_file.setdefault(cur_file, set())
        elif line.startswith("---"):
            cur_file = None
        elif line.startswith("@@"):
            m = _HUNK.search(line)
            if m:
                new_line = int(m.group(1))
        elif cur_file and line.startswith("+"):
            per_file[cur_file].add(new_line)
            new_line += 1
        elif cur_file and line.startswith(" ") and not line.startswith("***"):
            new_line += 1
    out: dict[str, list[tuple[int, int]]] = {}
    for path, lines in per_file.items():
        ranges: list[tuple[int, int]] = []
        for ln in sorted(lines):
            if ranges and ranges[-1][1] + 1 == ln:
                ranges[-1] = (ranges[-1][0], ln)
            else:
                ranges.append((ln, ln))
        out[path] = ranges
    return out


def merge_ranges(ranges: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge touching or overlapping ``[lo, hi]`` ranges, sorted."""
    out: list[tuple[int, int]] = []
    for lo, hi in sorted(ranges):
        if out and lo <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


def uncovered_changed_lines(
    changed: dict[str, list[tuple[int, int]]],
    cov_json: dict,
) -> dict[str, list[tuple[int, int]]]:
    """The changed ranges coverage's ``missing_lines`` also names.

    Input: ``changed`` from :func:`changed_line_ranges` and the parsed
    ``coverage json`` report. Output: per file, the uncovered part of each
    changed range — a changed line no test executed is the reviewer's
    place to look; a changed line the tests ran is not.
    """
    files = cov_json.get("files") or {}
    out: dict[str, list[tuple[int, int]]] = {}
    for path, ranges in changed.items():
        entry = files.get(path) or {}
        missing = set(entry.get("missing_lines") or [])
        if not missing:
            continue
        hits: list[tuple[int, int]] = []
        for lo, hi in ranges:
            run_start = None
            for n in range(lo, hi + 1):
                if n in missing:
                    if run_start is None:
                        run_start = n
                elif run_start is not None:
                    hits.append((run_start, n - 1))
                    run_start = None
            if run_start is not None:
                hits.append((run_start, hi))
        if hits:
            out[path] = merge_ranges(hits)
    return out


def coverage_report(tree: Path, tests: list[str], *, report_dir: Path,
                    timeout: int, run_branch_code: Callable,
                    python: str) -> tuple[Optional[dict], str]:
    """Run ``tests`` under ``coverage`` in ``tree``, caged; read the JSON.

    Two caged runs, both the gate's own ``run_branch_code``: ``coverage
    run --branch -m pytest`` over the suites ``consuming_tests`` selected
    (the data file lands in the gate's report directory, outside the
    member's tree, bound into the cage for writing), then ``coverage
    json`` to render it. A failing test does not stop the measurement —
    the JUnit verdict stays ``test_duty``'s own; this run measures, it
    does not decide, and half-coverage of a red suite is still a hint.

    Output: ``(report_dict, "")`` or ``(None, why)``; ``why`` carries
    ``NOT_MEASURED`` and the reason — the abstention, never a green light
    and never a block.
    """
    data_file = report_dir / "patch.coverage"
    report = report_dir / "coverage-patch.json"
    run_cmd = ["-m", "coverage", "run", "--branch",
               f"--data-file={data_file}", "--parallel-mode",
               "-m", "pytest", "-q", "-p", "no:cacheprovider", *tests]
    json_cmd = ["-m", "coverage", "json", f"--data-file={data_file}",
                "-o", str(report)]
    for cmd in (run_cmd, json_cmd):
        try:
            run_branch_code([python, *cmd], tree, timeout=timeout,
                            write=[report_dir])
        except Exception as exc:  # CageUnavailable, TimeoutExpired, OSError
            return None, f"{NOT_MEASURED} (the coverage run could not run: {type(exc).__name__})"
    if not report.is_file():
        return None, f"{NOT_MEASURED} (coverage wrote no JSON report)"
    try:
        parsed = json.loads(report.read_text(encoding="utf-8", errors="replace"))
    except (OSError, ValueError) as exc:
        return None, f"{NOT_MEASURED} (the coverage report cannot be read: {type(exc).__name__})"
    if not isinstance(parsed, dict) or not parsed.get("files"):
        return None, f"{NOT_MEASURED} (the coverage report names no files)"
    return parsed, ""


def report_block(uncovered: dict[str, list[tuple[int, int]]],
                 base: str, measured: bool, why: str = "") -> str:
    """The reviewer's markdown block: capped ranges, repo-relative, no threshold.

    ``measured=False`` is the abstention — it must never read as "all
    covered", so it names what happened and why. An empty uncovered set on
    a measured run is a hint too: every changed line was executed by some
    consuming test.
    """
    if not measured:
        reason = why or "the run produced no report"
        return (f"## Patch coverage — {NOT_MEASURED}\n\n{reason}\n\n"
                "A hint stage, not a verdict: nothing was measured, so "
                "nothing is claimed about coverage.\n")
    if not uncovered:
        return ("## Patch coverage\n\nNo uncovered changed lines: every "
                "line this branch adds or changes against " + base +
                " was executed by at least one consuming test.\n")
    total = sum(len(v) for v in uncovered.values())
    lines = ["## Lines this branch adds that no test runs",
             "Changed against " + base + ", executed by no consuming test "
             "— look here first. A hint, not a verdict: "
             f"{total} range(s), capped at {MAX_RANGES}."]
    for path in sorted(uncovered):
        ranges = uncovered[path]
        shown = ", ".join(f"{lo}-{hi}" if lo != hi else str(lo)
                          for lo, hi in ranges[:MAX_RANGES])
        cut = "" if len(ranges) <= MAX_RANGES else f" (first {MAX_RANGES} of {len(ranges)})"
        lines.append(f"- {path}: {shown}{cut}")
    return "\n".join(lines) + "\n"


def measure(wt: Path, base: str, *, run: str, tid: str,
            timeout: int = 3600, write=()) -> tuple[bool, str]:
    """The land stage's patch-coverage step: measure, write, abstain.

    Input: the member's worktree and its base, the run and member ids, a
    timeout and the gate's ``write`` directories. Output: ``(ok, why)`` in
    ``test_duty``'s shape. ``ok`` is True whenever the block is written —
    including an abstention, because a hint that cannot be produced must
    never block a landing. ``ok=False`` only where the diff itself cannot
    be read, which leaves the reviewer no block: the honest state is an
    abstention, never "all covered".
    """
    diff = git_diff(wt, base)
    if diff is None:
        return False, f"{NOT_MEASURED} (the diff cannot be read)"
    if not diff.strip():
        return True, f"{NOT_MEASURED} (no diff against {base})"
    changed = changed_line_ranges(diff)
    if not changed:
        # Deletions only, or empty hunks: no added or changed line the
        # report could name. An empty hint, not an abstention.
        return _write_block(wt, report_block({}, base, measured=True), "")
    from . import land as _land
    tests, sel_why = _land.consuming_tests(wt, base)
    if sel_why or not tests:
        block = report_block({}, base, measured=False,
                             why=f"{NOT_MEASURED}: no consuming suite to measure"
                                 f" ({sel_why or 'none selected'})")
        return _write_block(wt, block, NOT_MEASURED)
    report_dir = Path(tempfile.mkdtemp(prefix="delfin-pcov-"))
    cov, why = coverage_report(wt, tests, report_dir=report_dir,
                               timeout=timeout,
                               run_branch_code=_land.run_branch_code,
                               python=_land.PYCI)
    if cov is None:
        return _write_block(wt, report_block({}, base, measured=False, why=why), why)
    uncovered = uncovered_changed_lines(changed, cov)
    return _write_block(wt, report_block(uncovered, base, measured=True), "")


def _write_block(wt: Path, block: str, why: str) -> tuple[bool, str]:
    """Write the block into the member's ``scratch/``, through member_files."""
    from . import member_files
    try:
        member_files.write_text(wt, REPORT_PATH, block)
    except OSError as exc:
        return True, f"{NOT_MEASURED} (scratch cannot be written: {type(exc).__name__})"
    return True, why


def git_diff(wt: Path, base: str) -> Optional[str]:
    """``git diff -U0 base...HEAD`` on the member's tree, through ``safe_git``.

    Output: the diff text, or None where git could not run — the abstention
    path, not an exception: the stage reads the reason from the block, not
    from a traceback."""
    from delfin.agent import safe_git
    try:
        res = safe_git.run(["diff", "-U0", f"{base}...HEAD"], str(wt), timeout=300)
    except Exception:
        return None
    return res.stdout if res.returncode == 0 else None


def read_block(wt: Path) -> str:
    """The written block for the reviewer, or "" where there is none.

    The reviewer gate calls this; a missing block (the step never ran, or
    could not write) means the prompt is exactly what it was without the
    package — never an empty section that reads as "nothing uncovered"."""
    from . import member_files
    try:
        if not member_files.is_regular(wt, REPORT_PATH):
            return ""
        return member_files.read_text(wt, REPORT_PATH, limit=64 * 1024)
    except OSError:
        return ""
