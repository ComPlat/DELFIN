"""scripts/check_help_lookup.py must find its files from any working directory.

F5: the script opened its FILES with cwd-relative paths and inserted "." on
sys.path, so invoking it from any directory other than the repository root
died on FileNotFoundError instead of reporting the result. The tree it checks
is the one the script sits in, as scripts/claims.py resolves it.
"""
from __future__ import annotations

import os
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


def test_the_script_imports_delfin_from_its_own_tree_not_the_cwd(tmp_path):
    """A shadowing ``delfin`` beside the cwd must not be imported.

    scripts/check_help_lookup.py adds the repository root it sits in to
    sys.path ahead of the cwd, so the checker measures its own tree. A cwd
    carrying a broken ``delfin/__init__.py`` must not be what it imports.
    """
    (tmp_path / "delfin").mkdir()
    (tmp_path / "delfin" / "__init__.py").write_text(
        "raise ImportError('the cwd delfin shadowed the repository tree')\n")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)],
        capture_output=True, text=True, cwd=str(tmp_path),
        env={**os.environ, "PYTHONPATH": str(tmp_path)},
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "syntax: all" in proc.stdout, proc.stdout


def test_the_script_still_runs_from_the_repo_root():
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)],
        capture_output=True, text=True, cwd=str(ROOT),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "syntax: all" in proc.stdout, proc.stdout
