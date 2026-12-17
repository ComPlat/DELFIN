#!/usr/bin/env python3
"""Acceptance: a science answer names where its figure came from.

The numeric check itself lives in the task's ``expected_values``
(ExpectedValue tolerance) -- this script adds the other half of the
science contract: a figure without a named origin is not a measurement.
It reads ``ARMS_TRANSCRIPT`` in the workspace, the file the arm runner
copies the agent's final text to.

The rule is the harness's own (delfin/agent/bench_arms.py imports it,
one definition for every arm's grader). Exit status: 0 a source is
cited, 1 it is not, 3 with ``toolchain unavailable`` when the rule or
the transcript cannot be reached at all -- never a silent pass.
"""
from __future__ import annotations

import sys
from pathlib import Path


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()
    transcript = ws / "ARMS_TRANSCRIPT"
    if not transcript.is_file():
        print("toolchain unavailable: no ARMS_TRANSCRIPT in the workspace "
              "(the runner did not collect an answer)", file=sys.stderr)
        return 3
    try:
        from delfin.agent.bench_arms import answer_names_source
    except Exception as exc:
        print(f"toolchain unavailable: cannot import the source rule: {exc}",
              file=sys.stderr)
        return 3
    text = transcript.read_text(encoding="utf-8", errors="replace")
    if answer_names_source(text):
        return 0
    print("the answer states a figure but names no source "
          "(program, method, or file)", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
