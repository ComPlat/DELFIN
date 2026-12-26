#!/usr/bin/env python3
"""Mutation runner: flip each decisive line, run the kill suite, restore.

The land gate measures this outside the cage; this script is the same
proof run locally so the numbers in PR.md are reproducible. One mutant at
a time, restored before the next (never two mutants live at once).
"""
import subprocess
import sys
from pathlib import Path

MODULE = Path("delfin/agent/longhorizon/handoff_replay.py")
SUITE = ["python", "-m", "pytest", "-q",
         "tests/test_a_replayed_handoff_mutants_are_killed.py"]

# (line no, old exact line, new mutant line)
MUTANTS = [
    (112, "            return False", "            return True"),
    (140, "        raise AssertionError(", "        return None  # mutant"),
    (184, '        raise ConnectionError("transport down")',
          "        return None  # mutant"),
    (250, '        raise ChainError("/compact was not dispatched by repl_commands")',
          "        pass  # mutant"),
    (399, '        raise ValueError(f"fixture dir already exists: {fixture_dir}")',
          "        pass  # mutant"),
    (556, "    if opts.json:", "    if False:  # mutant"),
    (566, '    if summary["chain_errors"]:', "    if False:  # mutant"),
]


def run_one(line_no, old, new, original):
    """Flip line ``line_no`` to ``new``, run the suite, restore ``original``."""
    lines = original.splitlines(keepends=True)
    mutated = list(lines)
    mutated[line_no - 1] = new + "\n"
    MODULE.write_text("".join(mutated), "utf-8")
    try:
        r = subprocess.run(SUITE, capture_output=True, text=True, timeout=300)
        return r.returncode != 0  # killed = suite failed
    finally:
        MODULE.write_text(original, "utf-8")


def main():
    original = MODULE.read_text("utf-8")
    killed = 0
    for line_no, old, new in MUTANTS:
        ok = run_one(line_no, old, new, original)
        killed += ok
        print(f"line {line_no}: {'KILLED' if ok else 'SURVIVED'}")
    MODULE.write_text(original, "utf-8")
    print(f"RESULT: {killed}/{len(MUTANTS)} mutants killed")
    return 0 if killed == len(MUTANTS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
