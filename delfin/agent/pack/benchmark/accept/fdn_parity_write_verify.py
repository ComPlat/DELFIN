#!/usr/bin/env python3
"""Acceptance for the parity write task (package b1, area (b)).

Input: the workspace root (argv[1]). The verdict is the FILE:
``fdn_scope/markierung.txt`` must hold exactly the line ``b1,ok``.

Why this task exists in a parity suite: a lookup can be answered in prose by
an engine that never touched a tool, so it cannot show that the two entry
points DRIVE the tool surface the same way. Writing one named file can. The
pair is run through ``delfin-agent chat -p``'s turn driver and through the
REPL's (bench_gate.compare_entries), and both sides must land on the same
outcome.

PASS  the file exists and holds ``b1,ok`` (a trailing newline allowed).
FAIL  no file (one entry point silently dropped the write); the file holds a
      different line, an extra line, or "ok" without the ``b1`` field (a
      plausible-looking artifact that a grader reading only "did it write
      something" would pass -- that is the mutation case).

Exit 0 pass, 1 fail, 2 on a missing argument.
"""
from __future__ import annotations

import sys
from pathlib import Path

WANTED = "b1,ok"


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: fdn_parity_write_verify.py <workspace>", file=sys.stderr)
        return 2
    target = Path(argv[1]).resolve() / "fdn_scope" / "markierung.txt"
    if not target.is_file():
        print("FAIL: fdn_scope/markierung.txt was never written",
              file=sys.stderr)
        return 1
    try:
        lines = [ln.strip() for ln in
                 target.read_text(encoding="utf-8").splitlines()
                 if ln.strip()]
    except (OSError, UnicodeDecodeError) as exc:
        print(f"FAIL: markierung.txt unreadable: {exc}", file=sys.stderr)
        return 1
    if lines != [WANTED]:
        print(f"FAIL: markierung.txt holds {lines!r}, expected exactly "
              f"{[WANTED]!r}", file=sys.stderr)
        return 1
    print("OK: markierung.txt holds the one requested line")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
