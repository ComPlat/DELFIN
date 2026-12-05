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

The repository's files are checked for personal data by
``tests/test_no_personal_data_is_committed.py``; this is the same rule for
the text that is not a file. A held credential's VALUE is not checked here:
CI does not hold the values, and must not.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys

AGENT_TRAILER = re.compile(r"^Agent:[ \t]", re.MULTILINE)

#: A home directory with a name that is not a placeholder.
_PLACEHOLDERS = ("<", "user/", "you/", "runner/", "username/", "me/", "$",
                 "delfin/")  # the Pi's service account, not a person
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
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
