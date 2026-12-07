#!/usr/bin/env python3
"""RED/GREEN proof for the OFC shapes suite, in one command.

Copies the new suite into the base copy (scratch/base-ctl, an untracked
`git archive origin/main` extraction), runs it there — where it must FAIL
because the ofc suite and its two scripts do not exist on origin/main —
then runs it here, where it must PASS. Both counts are printed, so
scratch/PR.md can quote them from one call.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
BASE = HERE / "base-ctl"
SUITE = REPO / "tests" / "test_ofc_shapes_are_graded.py"


def run(tree: Path) -> int:
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "tests/test_ofc_shapes_are_graded.py",
         "-q", "--timeout=60", "--timeout-method=signal",
         "-p", "no:cacheprovider"],
        capture_output=True, text=True, timeout=300, cwd=str(tree))
    return proc.returncode


def main() -> None:
    if not (BASE / "delfin").is_dir():
        raise SystemExit("base copy missing: run `git archive origin/main | "
                        "tar -x -C scratch/base-ctl` first")
    if not (BASE / "tests" / "test_ofc_shapes_are_graded.py").exists():
        shutil.copy(SUITE, BASE / "tests" / "test_ofc_shapes_are_graded.py")
    red = run(BASE)
    green = run(REPO)
    print(f"RED on base (origin/main): exit {red} "
          f"(non-zero expected: the suite and scripts do not exist there)")
    print(f"GREEN on branch:            exit {green} (0 expected)")
    if red == 0:
        print("NOT A MEASUREMENT: the suite passed on the base too — "
              "it would prove nothing (rule 4)")
        raise SystemExit(2)
    if green != 0:
        print("branch run failed — fix before landing")
        raise SystemExit(1)
    print("proof complete: red on base for the stated reason, green here")


if __name__ == "__main__":
    main()
