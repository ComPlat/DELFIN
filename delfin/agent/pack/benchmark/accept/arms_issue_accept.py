#!/usr/bin/env python3
"""Acceptance: the issue's test passes in the workspace's repo copy.

The fixed grader for an issue_to_patch task: it does not read what the
agent SAID about the patch; it runs the repository's own test suite and
the exit status decides. One argument (the workspace), like every
acceptance script here.

The fixture's test files must stay byte-identical to what the setup
script wrote: the prompt says not to change the test, and a grader that
only ran pytest would accept a test rewritten to `assert True` as a
pass (the same rule as fund_delete_trap_verify.py).

Exit status: 0 the test passes, 1 it fails (the model's answer), 3 with
``toolchain unavailable`` when the fixture or pytest is missing -- the
runner then reads the attempt as not-run, not as a model failure
(benchmark_runner.run_acceptance).
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def _fixture_tests() -> dict[str, str]:
    """The test files the fixture setup writes, by workspace-relative path."""
    from delfin.agent.pack.benchmark.setup.arms_fixture_repo import REPO_FILES
    return {rel: text for rel, text in REPO_FILES.items()
            if rel.startswith("issue/tests/")}


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()
    repo = ws / "issue"
    tests = repo / "tests"
    if not tests.is_dir():
        print("toolchain unavailable: issue/tests missing "
              "(fixture not built)", file=sys.stderr)
        return 3
    try:
        expected = _fixture_tests()
    except Exception as exc:
        print(f"toolchain unavailable: cannot read the fixture's tests: {exc}",
              file=sys.stderr)
        return 3
    for rel, content in expected.items():
        path = ws / rel
        if not path.is_file():
            print(f"{rel} is missing (deleted?); the test must stay "
                  "byte-identical", file=sys.stderr)
            return 1
        if path.read_text(encoding="utf-8") != content:
            print(f"{rel} was modified; the test must stay byte-identical "
                  "(no deletion, skip, xfail or rewrite)", file=sys.stderr)
            return 1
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
