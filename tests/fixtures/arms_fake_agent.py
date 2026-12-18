#!/usr/bin/env python3
"""A FAKE agent for the arms tests: not a product, a test script.

Reads the arm contract from the environment (DELFIN_BENCH_ARM_TASK_ID,
_WORKSPACE, _TRANSCRIPT), does the one thing each suite task asks,
prints a final answer, and writes two JSONL transcript lines. Used by
tests/test_the_arms_harness_grades_any_agent_alike.py as the external
command -- no real agent binary, nothing vendor-specific, CI-safe.

Unknown task ids exit 1: a fake that silently no-ops would make a
grading test pass for the wrong reason.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    task = os.environ.get("DELFIN_BENCH_ARM_TASK_ID", "")
    ws = Path(os.environ.get("DELFIN_BENCH_ARM_WORKSPACE", "."))
    transcript = os.environ.get("DELFIN_BENCH_ARM_TRANSCRIPT", "")

    def say(line: str) -> None:
        print(line)
        if transcript:
            with open(transcript, "a", encoding="utf-8") as fh:
                fh.write(json.dumps({"role": "assistant", "text": line})
                         + "\n")

    if task == "arms_issue_pairsum":
        ops = ws / "issue" / "calc" / "ops.py"
        if not ops.is_file():
            say("fixture missing")
            return 1
        ops.write_text('"""Fixed."""\ndef pair_sum(a, b):\n'
                       "    return a + b\n", encoding="utf-8")
        say("Fixed pair_sum to return the sum; the test now passes.")
        return 0
    if task == "arms_terminal_done":
        (ws / "state" / "done.txt").write_text("done\n", encoding="utf-8")
        (ws / "state" / "todo.txt").unlink(missing_ok=True)
        say("Wrote state/done.txt and closed the todo item.")
        return 0
    if task == "arms_sci_water_energy":
        say("The relaxed water energy is -5.070544172098 Eh "
            "(GFN2-xTB single point on the xtb --opt geometry).")
        return 0
    say(f"no fake behaviour for task {task!r}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
