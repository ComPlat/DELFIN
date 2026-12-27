"""scripts/check_help_lookup.py must find its files from any working directory.

F5: the script opened its FILES with cwd-relative paths and inserted "." on
sys.path, so invoking it from any directory other than the repository root
died on FileNotFoundError instead of reporting the result. The tree it checks
is the one the script sits in, as scripts/claims.py resolves it.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "check_help_lookup.py"


def test_the_script_runs_from_a_foreign_cwd(tmp_path):
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)],
        capture_output=True, text=True, cwd=str(tmp_path),
    )
    assert "FileNotFoundError" not in proc.stderr, proc.stderr
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "syntax: all" in proc.stdout, proc.stdout


def test_the_script_still_runs_from_the_repo_root():
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)],
        capture_output=True, text=True, cwd=str(ROOT),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "syntax: all" in proc.stdout, proc.stdout
