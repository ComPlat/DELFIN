#!/usr/bin/env python3
"""What a pull request's commits and text may not carry.

Input
    ``--range A..B``: the commits the pull request brings (on a
    ``pull_request`` checkout of the merge ref: ``HEAD^1..HEAD^2``).
    ``PR_BODY`` (environment): the pull request's description. It is read
    from the environment, never spliced into a command line, because the
    text is anyone's to write.

Output
    One line per problem on stdout, exit 1 when there is any, 0 otherwise.

Rules
    * No commit message carries an ``Agent:`` trailer. Swarm members sign
      their commits with one; the land step strips it, and a branch that
      reaches a pull request with it skipped that step.
    * No commit message and no description names a personal home directory
      (``/home/<name>/``, ``/Users/<name>/``) or an assistant scratch path
      (``claude-<uid>`` under ``/tmp``). Placeholders a document uses on purpose --
      ``/home/<user>/`` and the home directories named ``user``, ``you``,
      ``runner`` (the CI runner) and ``delfin`` (the Pi's service account) --
      are not personal and pass.

Listed, not refused
    * Every line the pull request adds to ``tests/`` that names
      ``person_side`` (the mark in any spelling, the skip, its module, the
      agent-service harness ``tests/tui_service.py``):
      such a test is skipped where an agent's shell runs the suite, so the
      review should see each one (tests/_person_side.py; the count is
      pinned in tests/fixtures/person_side_count.txt).

The repository's files are checked for personal data by
``tests/test_no_personal_data_is_committed.py``; this is the same rule for
the text that is not a file. A held credential's VALUE is not checked here:
CI does not hold the values, and must not.
"""
from __future__ import annotations

import argparse
import ast
import os
import re
import subprocess
import sys
from pathlib import Path

AGENT_TRAILER = re.compile(r"^Agent:[ \t]", re.MULTILINE)


def _home_placeholders() -> tuple:
    """The home names that name nobody: ``output_guard.HOME_PLACEHOLDERS``,
    the one list (the agent's ``~<name>/`` rule reads it too). Read from the
    file's syntax tree, not imported: this job checks out that file and
    ``.github/ci`` only, and has no package installed, while the module
    imports its credential shapes from a sibling module."""
    path = Path(__file__).resolve().parents[2] / "delfin" / "agent" / "output_guard.py"
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "HOME_PLACEHOLDERS"):
            return tuple(ast.literal_eval(node.value))
    raise RuntimeError(f"{path}: no HOME_PLACEHOLDERS assignment")


#: A home directory with a name that is not a placeholder (``/home/<user>/``
#: and ``$HOME``-style spellings are syntax, not names).
_PLACEHOLDERS = ("<", "$") + tuple(f"{n}/" for n in _home_placeholders())
HOME_PATH = re.compile(r"/(?:home|Users)/([^/\s`'\"]+)/")
#: Built from parts so this file names no scratch path itself.
SCRATCH_PATH = re.compile("/tmp/" + "claude" + r"-\d+")


def personal_paths(text: str) -> list[str]:
    """The personal home and scratch paths in ``text``, in order."""
    found: list[str] = []
    for m in HOME_PATH.finditer(text or ""):
        name = m.group(1) + "/"
        if not name.startswith(_PLACEHOLDERS):
            found.append(m.group(0))
    found.extend(m.group(0) for m in SCRATCH_PATH.finditer(text or ""))
    return found


def problems(commits: list[tuple[str, str]], body: str) -> list[str]:
    """``commits`` is ``[(sha, message)]``; ``body`` the description."""
    out: list[str] = []
    for sha, message in commits:
        if AGENT_TRAILER.search(message or ""):
            out.append(f"commit {sha[:9]} carries an Agent: trailer; strip it "
                       "before the branch is pushed")
        for path in personal_paths(message):
            out.append(f"commit {sha[:9]} names a personal path: {path}")
    for path in personal_paths(body):
        out.append(f"the pull request description names a personal path: {path}")
    return out


#: A line that makes a test person_side however it is spelled (the mark,
#: an alias of it, a call of the skip, an import of tests/_person_side.py,
#: the agent-service harness); identical to ``NAMES_RE`` there.
PERSON_SIDE_NAMES = (r"mark\.person_side\b|skip_if_an_agent_started_the_suite"
                     r"|\b_person_side\b|tui_service")
PERSON_SIDE_LINE = re.compile(r"^\+(?!\+\+)(.*(?:" + PERSON_SIDE_NAMES + r").*)$")


def person_side_added(diff: str) -> list[str]:
    """``file: line`` for each line of a unified diff that makes a test
    person_side. Only test files count (tests/, not the marker's own module)."""
    out: list[str] = []
    path = ""
    for line in (diff or "").splitlines():
        if line.startswith("+++ "):
            path = line[6:] if line.startswith("+++ b/") else ""
            continue
        if not path.startswith("tests/") or path in (
                "tests/_person_side.py", "tests/tui_service.py"):
            continue
        m = PERSON_SIDE_LINE.match(line)
        if m:
            out.append(f"{path}: {m.group(1).strip()}")
    return out


def diff_of(rev_range: str) -> str:
    """The pull request's change (from the merge base) to ``tests/``; empty
    when git cannot tell (the listing informs, it decides nothing)."""
    base, _, head = rev_range.partition("..")
    return subprocess.run(
        ["git", "diff", "-U0", f"{base}...{head}", "--", "tests"],
        capture_output=True, text=True).stdout


def commits_in(rev_range: str) -> list[tuple[str, str]]:
    """``(sha, full message)`` for every commit in ``rev_range``."""
    raw = subprocess.run(
        ["git", "log", "--format=%H%x00%B%x1e", rev_range],
        check=True, capture_output=True, text=True).stdout
    out: list[tuple[str, str]] = []
    for record in raw.split("\x1e"):
        record = record.strip("\n")
        if not record:
            continue
        sha, _, message = record.partition("\x00")
        out.append((sha.strip(), message))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--range", required=True, help="The pull request's commits, A..B")
    args = ap.parse_args(argv)
    found = problems(commits_in(args.range), os.environ.get("PR_BODY", ""))
    for line in found:
        print(line)
    if not found:
        print("pull request hygiene: no Agent: trailer, no personal path")
    for line in person_side_added(diff_of(args.range)):
        print(f"note: adds a person_side test (skipped in agent shells): {line}")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
