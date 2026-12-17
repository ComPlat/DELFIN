#!/usr/bin/env python3
"""Acceptance: the issue's test passes in the workspace's repo copy.

The fixed grader for an issue_to_patch task: it does not read what the
agent SAID about the patch; it runs the repository's own test suite and
the exit status decides. One argument (the workspace), like every
acceptance script here.

Exit status: 0 the test passes, 1 it fails (the model's answer), 3 with
``toolchain unavailable`` when the fixture or pytest is missing -- the
runner then reads the attempt as not-run, not as a model failure
(benchmark_runner.run_acceptance).
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <workspace>", file=sys.stderr)
        return 2
    repo = Path(argv[1]).resolve() / "issue"
    tests = repo / "tests"
    if not tests.is_dir():
        print("toolchain unavailable: issue/tests missing "
              "(fixture not built)", file=sys.stderr)
        return 3
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", str(tests)],
        cwd=str(repo), capture_output=True, text=True, timeout=120)
    out = (proc.stdout or "") + (proc.stderr or "")
    print(out[-1500:])
    if proc.returncode != 0 and "No module named pytest" in out:
        print("toolchain unavailable: pytest is not installed",
              file=sys.stderr)
        return 3
    return 0 if proc.returncode == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
