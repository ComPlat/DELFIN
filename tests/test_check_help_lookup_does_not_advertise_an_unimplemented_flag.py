"""scripts/check_help_lookup.py must not advertise a flag it does not implement.

F4: the module docstring documented a ``[--commit]`` option that main() never
reads (it takes no arguments and never looks at sys.argv), so ``--commit`` was
silently accepted and ignored.

The script is a CLI: its entry point is the process itself. An option the
usage line names must do something; an argument the script does not implement
must be refused, never silently ignored.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "check_help_lookup.py"


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, cwd=str(ROOT),
    )


def test_the_script_runs_clean_with_no_argument():
    ok = _run()
    assert ok.returncode == 0, ok.stdout + ok.stderr
    assert "syntax: all" in ok.stdout


def test_commit_flag_is_not_silently_ignored():
    result = _run("--commit")
    assert result.returncode != 0, (
        "--commit was silently accepted (exit 0) with no implementation: "
        + result.stdout)


def test_the_usage_line_does_not_name_an_unimplemented_flag():
    doc = SCRIPT.read_text(encoding="utf-8").split('"""')[1]
    assert "[--commit]" not in doc, (
        "the docstring advertises [--commit], which the script does not read")
