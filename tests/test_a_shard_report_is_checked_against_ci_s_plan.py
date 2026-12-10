"""One shard's report is checked with the question ONE report can answer.

``delfin-dev precheck --shard N`` runs CI's fast-suite shard and then checks
the report the plugin wrote. Until this test existed that check was
``ci_shards.verify`` -- the ACROSS-shard aggregator CI runs after downloading
all N report directories. It answers "expected N shard reports, found 0" for
the single directory a local run writes, so a shard that passed, selected
CI's files and finished every one of them was reported as a FAILURE (measured
2026-12-08: `pytest exit: 0`, all five report files present, and
``_run_ci_shard`` answered ``False`` with ``['shard 2 report']``).

The check is now the per-shard contract: CI's own reading of the report
(``ci_shards._read_report``) and CI's own plan (``ci_shards.plan`` /
``plan_digest``) over the universe the run itself collected.

RED on the base, for that reason: the base's ``_run_ci_shard`` calls
``verify`` and answers ``False`` for the report this test hands it. Every
other case here is a control that passes on both trees, or a tampered report
whose refusal does not depend on the aggregator.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import delfin.dev_precheck as dev_precheck


def _shard_report(tmp_path: Path, shard: int) -> tuple[Path, int]:
    """A report written by CI's own plugin, through the precheck's own env.

    The split is read from ``ci.yml`` by the product's own
    ``ci_shard_count`` -- a made-up count would test a tree no run has.
    """
    shards = dev_precheck.ci_shard_count()
    tree = tmp_path / "suite"
    tree.mkdir()
    (tree / "conftest.py").write_text("")
    for i in range(4):
        (tree / f"test_f{i}.py").write_text("def test_a():\n    pass\n")
    report = tmp_path / f"tests-shard-{shard}"
    env = {**os.environ,
           **dev_precheck.ci_shard_environment(shard, shards, report)}
    done = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         "-m", "not slow"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=180)
    assert done.returncode == 0, done.stdout + done.stderr
    assert (report / "meta.json").is_file(), sorted(p.name for p in
                                                    report.iterdir())
    return report, shards


def _already_ran(monkeypatch) -> None:
    """Replace only the pytest subprocess of ``_run_ci_shard``.

    The report is CI's own, produced by :func:`_shard_report`; re-running the
    shard would measure the same files twice. The replacement answers exit 0
    and writes nothing, exactly as a shard whose report is already on disk
    would.
    """
    class _Done:
        returncode = 0

    monkeypatch.setattr(dev_precheck.subprocess, "run",
                        lambda argv, **kwargs: _Done())


def test_a_complete_shard_report_is_a_pass(tmp_path, monkeypatch):
    report, _shards = _shard_report(tmp_path, 2)
    _already_ran(monkeypatch)
    failures: list[str] = []
    passed = dev_precheck._run_ci_shard(2, sys.executable, report, failures)
    assert passed is True, failures


def test_the_report_is_checked_against_ci_s_own_plan(tmp_path):
    report, shards = _shard_report(tmp_path, 2)
    problems = dev_precheck._single_shard_report_problems(2, shards, report)
    assert problems == [], problems
    # The plan the check computed is CI's plan, not a selection of ours: the
    # same call the plugin made (ci_shards.plan over the collected universe)
    # answers the same digest.
    module = dev_precheck._ci_shards_module()
    files = {module.file_of(n) for n in
             (report / "universe.txt").read_text().split()}
    assignment = module.plan(files, dev_precheck._ci_durations(module), shards)
    assert module.plan_digest(assignment) == (
        json.loads((report / "meta.json").read_text())["plan_digest"])


def test_a_report_for_another_shard_is_refused(tmp_path):
    report, shards = _shard_report(tmp_path, 2)
    problems = dev_precheck._single_shard_report_problems(3, shards, report)
    assert problems and "expected 3" in problems[0], problems


def test_a_report_of_a_run_that_failed_is_refused(tmp_path):
    report, shards = _shard_report(tmp_path, 2)
    meta = json.loads((report / "meta.json").read_text())
    meta["exitstatus"] = 1
    (report / "meta.json").write_text(json.dumps(meta))
    problems = dev_precheck._single_shard_report_problems(2, shards, report)
    assert problems and "exit status 1" in problems[0], problems


def test_a_selected_test_that_did_not_finish_is_refused(tmp_path):
    report, shards = _shard_report(tmp_path, 2)
    ran = [n for n in (report / "ran.txt").read_text().split() if n]
    assert ran, "the run finished no test, so this case would measure nothing"
    (report / "ran.txt").write_text("\n".join(ran[1:]) + "\n")
    problems = dev_precheck._single_shard_report_problems(2, shards, report)
    assert problems and "did not finish" in problems[0], problems


def test_a_report_that_cannot_be_read_is_a_problem_not_a_pass(tmp_path):
    """Fail closed: an unreadable report is a finding, never "[]".

    An empty answer here would read as "checked and correct" -- the
    silent-empty-answer failure this whole check exists to prevent.
    """
    empty = tmp_path / "tests-shard-1"
    empty.mkdir()
    problems = dev_precheck._single_shard_report_problems(1, 6, empty)
    assert problems, "an empty report directory was reported as correct"


def test_the_runner_refuses_a_shard_whose_report_is_missing(tmp_path,
                                                            monkeypatch):
    """The refusal is the runner's answer, not a helper's alone."""
    _already_ran(monkeypatch)
    failures: list[str] = []
    passed = dev_precheck._run_ci_shard(1, sys.executable,
                                       tmp_path / "nothing-here", failures)
    assert passed is False
    assert failures == ["shard 1 report"], failures
