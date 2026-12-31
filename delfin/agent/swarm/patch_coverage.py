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
4. The block is RETURNED to the land stage in memory — "Lines this branch
   adds that no test runs", grouped by repo-relative file, capped at
   ``MAX_RANGES`` ranges overall — no home paths, no user names, no host
   names; the PR body is public. It is never written into the member's
   worktree and never read back from it: ``scratch/`` is the member's to
   write, so a block found there is the AUTHOR's text, not a measurement
   (security review 2026-12-04: a planted ``scratch/PATCH_COVERAGE.md``
   reached both reviewer calls verbatim and the record said "measured").
5. Every failure mode — cage unavailable, coverage missing, timeout, an
   unreadable report — is an abstention: the block says "coverage not
   measured" with the reason, the landing continues, and nothing reads as
   "all covered". ``review_gate`` passes the block the stage produced in
   THIS call to the reviewer, which looks there first.
"""

from __future__ import annotations

import errno
import functools
import json
import os
import re
import stat
import tempfile
from pathlib import Path
from typing import Callable, Optional

#: The display cap, OVERALL: the ranges shown across every file together.
#: A count shown to a person needs a test with more rows than this cap; the
#: report names the cap and the cut honestly. It caps each file on its own
#: only in the sense that a file's own ranges are shown in order — the total
#: shown never exceeds this number (it used to cap per file while the
#: docstring said the report was capped, so a branch touching twenty files
#: showed twenty times the stated number).
MAX_RANGES = 40

#: A ``coverage json`` report above this is not one: the caged run writes it,
#: so its size is the run's to choose, and a report read without a cap is a
#: file of the run's loading itself into the lander.
MAX_REPORT_BYTES = 64 * 1024 * 1024

#: The abstention, one wording for every failure mode.
NOT_MEASURED = "coverage not measured"

_HUNK = re.compile(r"@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@")
_FILE_HEADER = re.compile(r"^diff --git ")


def _header_path(raw: str) -> str:
    """The path of a ``+++`` header, as git wrote it.

    Git appends a TAB to a name with a space in it and writes a name with a
    special or non-ASCII character C-quoted (``"b/a\\303\\244.py"``). Kept
    as written, such a name no longer ended in ``.py`` and an untested module
    counted as covered (measured). The ``a/``/``b/`` prefix is optional
    (``diff.noprefix``) and sits inside the quotes when there are any.
    """
    name = raw.rstrip("\n").rstrip("\t")
    if len(name) >= 2 and name.startswith('"') and name.endswith('"'):
        try:
            name = (name[1:-1].encode("latin-1").decode("unicode_escape")
                    .encode("latin-1").decode("utf-8"))
        except (UnicodeError, ValueError):
            name = name[1:-1]
    if name.startswith(("a/", "b/")):
        name = name[2:]
    return name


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
    # ``---``/``+++`` are FILE HEADERS only between a ``diff --git`` line and
    # that file's first ``@@`` hunk — never inside a hunk, where a line
    # beginning with ``-`` is a REMOVED line whatever its text. Read as
    # prefixes anywhere (which is what this parser used to do), a removed line
    # whose content starts with ``--`` renders as ``---``, cleared
    # ``cur_file``, and every later added line of that file was dropped
    # (measured: ``{'m.py': []}`` instead of ``[(3, 4), (12, 12)]``). The
    # prefixes themselves are optional, because ``diff.noprefix=true`` in a
    # git config drops them (measured: the parse was ``{}`` and the block then
    # claimed every line covered).
    in_header = False
    after_minus = False
    for line in diff_text.splitlines():
        if _FILE_HEADER.match(line):
            cur_file, in_header, after_minus, new_line = None, True, False, 0
            continue
        if line.startswith("@@"):
            # The first hunk ENDS the header: from here on every line is
            # hunk content until the next ``diff --git``.
            in_header = after_minus = False
            m = _HUNK.search(line)
            if m:
                new_line = int(m.group(1))
            continue
        if in_header and line.startswith("+++ "):
            name = _header_path(line[4:])
            if name and name != "/dev/null":
                # ``/dev/null`` is the plus side of a DELETION: the file is
                # gone, so there is no changed line of it to name.
                cur_file = name
                per_file.setdefault(cur_file, set())
            after_minus = False
            continue
        if in_header and line.startswith("--- "):
            continue
        if line.startswith("\\"):
            continue                     # "\ No newline at end of file"
        if cur_file is None and not in_header and (
                line.startswith("--- ") or line.startswith("*** ")):
            # A plain unified diff (no ``diff --git``): the header pair is
            # still a header, and the ``+++`` that follows names the file.
            # Only while NO file is known yet -- inside a hunk a line
            # beginning with ``-`` is a removed line, whatever its text.
            after_minus = True
            continue
        if not in_header and after_minus and line.startswith("+++ "):
            name = _header_path(line[4:])
            if name and name != "/dev/null":
                cur_file = name
                per_file.setdefault(cur_file, set())
            after_minus = False
            continue
        after_minus = False
        if cur_file is None:
            continue
        if line.startswith("+"):
            per_file[cur_file].add(new_line)
            new_line += 1
        elif line.startswith("-"):
            continue                     # removed: it cannot be executed
        else:
            new_line += 1                # a context line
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
        entry = files.get(path)
        if entry is None:
            # A changed file the report never mentions. For Python that is
            # not "nothing missing": a module no test IMPORTS is never
            # imported by the coverage run either, so it cannot appear in a
            # report at all. Skipping it reported a branch that adds a module
            # nothing tests as fully covered -- measured on a fixture adding
            # ``pkg/untested.py``: the block read "every line ... was
            # executed". It is wholly uncovered, and the reviewer's place to
            # look first.
            if str(path).endswith(".py"):
                out[path] = merge_ranges(list(ranges))
            continue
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
    # The harness's own, empty coverage configuration: the branch's
    # .coveragerc, setup.cfg, tox.ini or [tool.coverage] would otherwise
    # shape the report (a planted ``[report] exclude_also = .`` made it
    # claim every line executed -- measured). Written again before the
    # report step, because the measured run executes the branch's code and
    # could rewrite anything in this directory.
    rcfile = report_dir / "harness.coveragerc"
    run_cmd = ["-m", "coverage", "run", "--branch", f"--rcfile={rcfile}",
               f"--data-file={data_file}",
               "-m", "pytest", "-q", "-p", "no:cacheprovider", *tests]
    # -I: the report step imports coverage from the interpreter, never a
    # ``coverage`` package the branch put in its tree.
    json_cmd = ["-I", "-m", "coverage", "json", f"--rcfile={rcfile}",
                f"--data-file={data_file}", "-o", str(report)]
    for cmd in (run_cmd, json_cmd):
        rcfile.unlink(missing_ok=True)
        rcfile.write_text("# DELFIN patch coverage: no project configuration\n")
        try:
            run_branch_code([python, *cmd], tree, timeout=timeout,
                            write=[report_dir])
        except Exception as exc:  # CageUnavailable, TimeoutExpired, OSError
            return None, f"{NOT_MEASURED} (the coverage run could not run: {type(exc).__name__})"
    # The report is the RUN's file, in a directory the cage let it write:
    # opened O_NOFOLLOW and checked on the descriptor, and read only below a
    # size cap -- the pattern ``land._junit_counts`` uses for the very same
    # reason. ``Path.read_text`` followed a link (a link planted at the
    # report's name read any file the person can read into the lander) and
    # had no size cap at all.
    try:
        fd = os.open(str(report), os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
    except FileNotFoundError:
        return None, f"{NOT_MEASURED} (coverage wrote no JSON report)"
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            return None, (f"{NOT_MEASURED} (the coverage report is a symbolic "
                          "link, not a file the run wrote)")
        return None, (f"{NOT_MEASURED} (the coverage report cannot be opened: "
                      f"{type(exc).__name__})")
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            return None, f"{NOT_MEASURED} (the coverage report is not a regular file)"
        if st.st_size > MAX_REPORT_BYTES:
            return None, f"{NOT_MEASURED} (the coverage report is too large to be one)"
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            parsed = json.loads(fh.read().decode("utf-8", "replace"))
    except (OSError, ValueError) as exc:
        return None, f"{NOT_MEASURED} (the coverage report cannot be read: {type(exc).__name__})"
    finally:
        if fd >= 0:
            os.close(fd)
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

    ``MAX_RANGES`` is a cap on what a PERSON is shown, so it is spent
    ACROSS the files: a branch touching twenty modules shows at most
    ``MAX_RANGES`` ranges in total and says how many it left out.
    (It used to be applied per file while this docstring called the report
    capped, so such a branch showed twenty times the stated number.)
    """
    if not measured:
        reason = why or "the run produced no report"
        return (f"## Patch coverage — {NOT_MEASURED}\n\n{reason}\n\n"
                "A hint stage, not a verdict: nothing was measured, so "
                "nothing is claimed about coverage.\n")
    if not uncovered:
        return ("## Patch coverage\n\nNo uncovered changed lines: every "
                "Python line this branch adds or changes against " + base +
                " was executed by at least one consuming test (measured by "
                "running the branch's own tests).\n")
    total = sum(len(v) for v in uncovered.values())
    lines = ["## Lines this branch adds that no test runs",
             "Changed against " + base + ", executed by no consuming test "
             "— look here first. A hint, not a verdict: "
             f"{total} range(s) in {len(uncovered)} file(s), at most "
             f"{MAX_RANGES} shown."]
    left = MAX_RANGES
    omitted = 0
    for path in sorted(uncovered):
        if left <= 0:
            omitted += len(uncovered[path])
            continue
        ranges = uncovered[path]
        take = ranges[:left]
        shown = ", ".join(f"{lo}-{hi}" if lo != hi else str(lo) for lo, hi in take)
        rest = len(ranges) - len(take)
        if rest:
            omitted += rest
            shown += f" (first {len(take)} of {len(ranges)} in this file)"
        left -= len(take)
        lines.append(f"- {path}: {shown}")
    if omitted:
        lines.append(f"{omitted} more range(s) not shown: the block is capped "
                     f"at {MAX_RANGES} to stay readable, and the cap is spent "
                     "across files.")
    return "\n".join(lines) + "\n"


def measure(wt: Path, base: str, *, run: str, timeout: int = 3600) -> tuple[str, str]:
    """The land stage's patch-coverage step: measure and RETURN the block.

    Input: the member's worktree and its base, the run and member ids, a
    timeout and the gate's ``write`` directories. Output ``(block, why)``:
    the markdown for the reviewer, held IN MEMORY by the caller, and why
    there is no measurement where there is none.

    Nothing is written into the member's worktree. ``scratch/`` is the
    member's to write, so a block read back from it is the AUTHOR's text
    wearing a measurement's label — a planted ``scratch/PATCH_COVERAGE.md``
    reached both reviewer calls verbatim and the record said "measured"
    (security review 2026-12-04). The block therefore only ever comes from
    this call, and a file of that name in the member's tree is ignored.

    An abstention returns a block saying so and is never an empty "all
    covered". ``why`` carries ``NOT_MEASURED`` for an abstention and "" for
    a measurement, which is how the caller knows what to record.
    """
    diff = git_diff(wt, base)
    if diff is None:
        return report_block({}, base, measured=False,
                            why=f"{NOT_MEASURED} (the diff cannot be read)"), \
            f"{NOT_MEASURED} (the diff cannot be read)"
    if not diff.strip():
        why = f"{NOT_MEASURED} (no diff against {base})"
        return report_block({}, base, measured=False, why=why), why
    # Coverage measures Python only: a README, shell or YAML line is never
    # "executed", so it is neither covered nor uncovered here.
    changed = {p: r for p, r in changed_line_ranges(diff).items()
               if p.endswith(".py") and r}
    if not changed:
        # Deletions only, or no Python line added: nothing to measure, and
        # saying so is an abstention, not a claim that lines were executed.
        why = f"{NOT_MEASURED} (no added or changed Python line against {base})"
        return report_block({}, base, measured=False, why=why), why
    from . import land as _land
    from . import gate_python
    tests, sel_why = _land.consuming_tests(wt, base)
    if sel_why or not tests:
        why = (f"{NOT_MEASURED}: no consuming suite to measure"
               f" ({sel_why or 'none selected'})")
        return report_block({}, base, measured=False, why=why), why
    report_dir = Path(tempfile.mkdtemp(prefix="delfin-pcov-"))
    try:
        cov, why = coverage_report(wt, tests, report_dir=report_dir,
                                   timeout=timeout,
                                   run_branch_code=functools.partial(
                                       _land.run_branch_code, **_land.test_cage(wt, run)),
                                   python=gate_python.require(run, wt))
        parsed = (None if cov is None
                  else report_block(uncovered_changed_lines(changed, cov),
                                    base, measured=True))
    finally:
        # The report directory is the gate's, outside the member's tree, and
        # the caged run could write anything into it (a tree nested thousands
        # deep): removed without recursion, the way test_duty removes its own.
        from .branch_cage import remove_tree
        remove_tree(report_dir)
    if parsed is None:
        return report_block({}, base, measured=False, why=why), why
    return parsed, ""


def git_diff(wt: Path, base: str) -> Optional[str]:
    """``git diff -U0 base...HEAD`` on the member's tree, through ``safe_git``.

    The prefix flags are passed EXPLICITLY. ``diff.noprefix=true`` in the
    repository or the person's global config drops the ``a/``/``b/`` prefixes
    from what git prints, and a parser that then looks for ``+++ b/`` finds
    nothing, parses an EMPTY change set, and lets the block claim every line
    covered (measured). ``--no-ext-diff``/``--no-color`` keep a configured
    diff driver or a colour setting out of the text this reads; ``--src-prefix``
    and ``--dst-prefix`` put the prefixes back whether or not they are wanted.

    Output: the diff text, or None where git could not run — the abstention
    path, not an exception: the stage reads the reason from the block, not
    from a traceback."""
    from delfin.agent import safe_git
    from .worktree_config import git_env
    try:
        res = safe_git.run(["diff", "-U0", "--no-ext-diff", "--no-color",
                            "--src-prefix=a/", "--dst-prefix=b/",
                            f"{base}...HEAD"], str(wt), timeout=300, env=git_env(wt))
    except Exception:
        return None
    return res.stdout if res.returncode == 0 else None


#: Where the land stage keeps the block it produced for one gate pass, so the
#: stage's own record and the reviewer it feeds cannot disagree. Beside the
#: run's state (``wave.root()/RUN``), never below the member's worktree.
SNAPSHOT_DIR = "patch-coverage"


def snapshot_path(run: str, tid: str):
    """The harness-owned path of one pass's block: ``<run dir>/patch-coverage/<tid>.md``.

    Keyed by run and member so two gates cannot read each other's block, and
    under the run directory rather than the worktree so the member's code
    cannot reach it with a link, a rename or a write of its own.
    """
    from . import wave
    run_dir = wave.root() / str(run)
    if not re.fullmatch(r"[A-Za-z0-9._-]+", str(tid or "")):
        raise ValueError(f"not a member id: {tid!r}")
    return run_dir / SNAPSHOT_DIR / f"{tid}.md"


def write_snapshot(run: str, tid: str, block: str) -> str:
    """Record a MEASURED block for the gate's record; "" when it cannot be kept.

    Only called with a block ``measure`` produced in the same gate pass, so
    what a person later reads here is what the stage measured, not what an
    author wrote. Never raises: a record that cannot be kept must not stop a
    landing (the in-memory block still reaches the reviewer).
    """
    try:
        p = snapshot_path(run, tid)
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".md.tmp")
        tmp.write_text(block, encoding="utf-8")
        os.replace(tmp, p)
        return str(p)
    except (OSError, ValueError):
        return ""
