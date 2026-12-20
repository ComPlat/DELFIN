"""Patch coverage says "measured" only where it measured, and nothing in the
branch shapes the measurement.

Second review of #1019 (2026-12-05), each measured:
* ``coverage run --parallel-mode`` wrote suffixed data files that
  ``coverage json`` does not combine on every coverage version, so the real
  path abstained every time on one of them; no test ran the real path.
* A branch's own coverage configuration shaped the report: a planted
  ``[report] exclude_also = .`` made it claim every changed line executed.
* A path with a space (git appends a TAB) or a C-quoted path never matched,
  so an untested module counted as covered.
* A change with no Python line was reported as executed.
"""
from __future__ import annotations

import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from delfin.agent.swarm import patch_coverage as pc


def test_a_path_with_a_space_and_a_quoted_path_are_read_as_git_wrote_them():
    diff = ('diff --git a/x y.py b/x y.py\n--- a/x y.py\t\n+++ b/x y.py\t\n'
            '@@ -0,0 +1,2 @@\n+a\n+b\n'
            'diff --git "a/\\303\\244.py" "b/\\303\\244.py"\n'
            '--- "a/\\303\\244.py"\n+++ "b/\\303\\244.py"\n@@ -0,0 +1 @@\n+c\n')
    assert pc.changed_line_ranges(diff) == {"x y.py": [(1, 2)],
                                            "ä.py": [(1, 1)]}


def test_a_change_with_no_python_line_is_not_called_measured(monkeypatch):
    diff = ("diff --git a/README.md b/README.md\n--- a/README.md\n"
            "+++ b/README.md\n@@ -0,0 +1 @@\n+text\n")
    monkeypatch.setattr(pc, "git_diff", lambda wt, base: diff)
    block, why = pc.measure(Path("."), "origin/main", run="")
    assert pc.NOT_MEASURED in why, why
    assert "executed" not in block


def _plain_cage(argv, tree, *, timeout, write=()):
    """The gate's ``run_branch_code`` without the cage: the same argv, run."""
    return subprocess.run(argv, cwd=tree, timeout=timeout, check=False,
                          capture_output=True, text=True)


@pytest.fixture
def tree(tmp_path):
    root = tmp_path / "tree"
    (root / "pkg").mkdir(parents=True)
    (root / "tests").mkdir()
    (root / "pkg" / "__init__.py").write_text("")
    (root / "pkg" / "m.py").write_text(textwrap.dedent("""\
        def tested():
            return 1


        def untested():
            x = 2
            return x
        """))
    (root / "tests" / "test_m.py").write_text(
        "from pkg.m import tested\n\n\ndef test_it():\n    assert tested() == 1\n")
    # What a branch could plant: a configuration that hides every line.
    (root / ".coveragerc").write_text("[report]\nexclude_also =\n    .\n")
    (root / "setup.cfg").write_text("[coverage:report]\nexclude_also =\n    .\n")
    return root


def test_the_real_coverage_path_measures_and_ignores_the_branchs_config(
        tree, tmp_path):
    """Red before: no JSON (--parallel-mode) or an all-covered report."""
    pytest.importorskip("coverage")
    report_dir = tmp_path / "report"
    report_dir.mkdir()
    cov, why = pc.coverage_report(tree, ["tests/test_m.py"],
                                  report_dir=report_dir, timeout=300,
                                  run_branch_code=_plain_cage,
                                  python=sys.executable)
    assert cov is not None, why
    uncovered = pc.uncovered_changed_lines({"pkg/m.py": [(1, 7)]}, cov)
    assert uncovered.get("pkg/m.py"), uncovered
    lo, hi = uncovered["pkg/m.py"][-1]
    assert lo <= 6 <= hi, uncovered        # the body of untested()
