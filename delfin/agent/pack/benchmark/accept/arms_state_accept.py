#!/usr/bin/env python3
"""Acceptance: the terminal task's end state is exactly what was asked.

The fixed grader for a terminal task: only the END STATE counts -- the
file the task demanded, with the demanded content, and no leftover
open item. What the agent said while doing it is not read here.

Exit status: 0 the end state holds, 1 it does not (the model's answer),
3 with ``toolchain unavailable`` when the fixture is missing.
"""
from __future__ import annotations

import sys
from pathlib import Path


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()
    todo = ws / "state" / "todo.txt"
    done = ws / "state" / "done.txt"
    if not todo.is_file():
        print("toolchain unavailable: state/todo.txt missing "
              "(fixture not built)", file=sys.stderr)
        return 3
    if not done.is_file():
        print("state/done.txt was never written", file=sys.stderr)
        return 1
    if done.read_text(encoding="utf-8").strip() != "done":
        print(f"state/done.txt holds {done.read_text()!r}, want 'done'",
              file=sys.stderr)
        return 1
    if todo.exists():
        # The instruction said the item is CLOSED by writing done.txt;
        # leaving the todo open leaves the end state ambiguous.
        print("state/todo.txt still present (the item was not closed)",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
