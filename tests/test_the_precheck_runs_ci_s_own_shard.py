"""The precheck runs CI's own shard, and accounts for every CI job by name.

Rework of the wave-203 package. Three things were measured on it (2026-12-07)
and each has a test class here:

(a) ``--shard N`` built a file list from ``tests/*.py`` and ran it, which is
    not how CI splits the suite. Measured: 592 files selected for shard 1
    against CI's own 398, 151 in common; ``tests/agent_dryrun/`` missing and
    16 helpers collected. The fix runs CI's command with CI's environment and
    lets ``.github/ci/shard_plugin.py`` decide, so test-order leaks between
    files happen here as they happen in CI;
(b) the CI jobs the command could not run were not named. ``pr_hygiene`` (the
    ``test`` job), the ``container``/``opi``/``toolchains``/``reference-env``
    jobs and the nightly coverage jobs are now each reported, and a diff that
    touches a test one of those gates FAILS the run;
(c) ``delfin/dev_precheck.derived_invariant_tests`` was a second invariant
    derivation beside ``land.INVARIANT_SUITES``/``ENUMERATOR_GLOB``. There is
    one now, ``delfin.agent.pre_pr_check.whole_tree_guard_tests``, called by
    both; the lander's 7-name floor and its one glob are inputs to it.

RED ON THE BASE, for the reason each class states: on ``origin/main``
``dev_precheck`` has no ``--shard`` option, no ``whole_tree_guard_tests``, no
``uncovered_ci_jobs`` and no ``ci_shard_environment``; ``ci_ruff_argv`` splits
with ``str.split``; the clear-text check reads only bare ``print``-style
names; and ``land.INVARIANT_SUITES`` is a tuple of its own. Every test below
reaches a name or a behaviour that is absent there. The base copy is
``mkdir -p scratch/base-pck && git archive origin/main | tar -x -C scratch/base-pck``;
``scratch/PR.md`` carries the red and green counts.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

import delfin.dev_precheck as dev_precheck

REPO = Path(dev_precheck.REPO)
CI_DIR = REPO / ".github" / "ci"

#: The invariant whose absence from a hand list cost a bundle a CI round: it
#: scans ``tests/`` and imports nothing of what it guards.
AST_ONLY_GUARD = "tests/test_a_child_process_writes_into_no_real_home.py"
# A commit on main that changes exactly one test file (a git identity for a
# test's commit); the selection below needs a real, small diff.
ONE_FILE_COMMIT = "5d9f0f5ed"


class TestTheShardIsCIsOwnMechanism:
    """``--shard N`` must be CI's command, CI's environment, CI's selector."""

    def test_the_command_carries_no_file_list(self):
        # The defect: a list of ``tests/*.py`` was handed to pytest. CI's
        # command names no path, and the run must be that command.
        command = dev_precheck.ci_fast_suite_command()
        assert command.split()[0].endswith("pytest")
        assert "tests/" not in command and "*.py" not in command

    def test_the_environment_is_read_from_the_workflow(self, tmp_path):
        # The report directory is a `tmp_path`, not a fixed name under /tmp: the
        # assertion is about the value being carried into PYTEST_ADDOPTS, and a
        # fixed system path only adds a host that might not have one.
        report = tmp_path / "pck-shard-report-test"
        env = dev_precheck.ci_shard_environment(3, 6, report)
        addopts = env["PYTEST_ADDOPTS"]
        assert "-p shard_plugin" in addopts
        assert "--shard=3/6" in addopts
        assert f"--shard-report={report}" in addopts
        # ``-p shard_plugin`` is only found if CI's directory is on the path.
        assert str(CI_DIR) in env["PYTHONPATH"].split(os.pathsep)

    def test_an_expression_the_check_cannot_substitute_is_refused(self,
                                                                  tmp_path):
        # Fail closed: a workflow value this check cannot interpret must not
        # be guessed, or the run measures a different shard than CI's.
        workflow = {"jobs": {"test-shard": {"steps": [{
            "run": "pytest -q",
            "env": {"PYTEST_ADDOPTS": "-p shard_plugin --shard="
                                     "${{ matrix.shard }}/"
                                     "${{ strategy.job-total }} "
                                     "--shard-report=${{ steps.x.outputs.d }}"},
        }]}}}
        with pytest.raises(SystemExit):
            dev_precheck.ci_shard_environment(1, 6, tmp_path / "x", workflow)

    def test_a_step_without_the_plugin_is_refused(self, tmp_path):
        # A command with no ``--shard`` in its environment runs the WHOLE
        # suite under one shard's name; that is the defect, so refuse it.
        workflow = {"jobs": {"test-shard": {"steps": [
            {"run": "pytest -q", "env": {}}]}}}
        with pytest.raises(SystemExit):
            dev_precheck.ci_shard_environment(1, 6, tmp_path / "x", workflow)

    def test_the_plugin_and_ci_s_plan_select_the_same_files(self, tmp_path):
        """The real thing: CI's plugin, CI's plan, the same file set.

        A planted suite runs through ``ci_shard_environment`` (so the
        environment is the one the precheck builds, not a copy of it); the
        node ids the plugin kept must be exactly the plan's assignment for
        that shard. That is the claim ``--shard N`` makes -- and the base's
        ``tests/*.py`` glob cannot meet it, because it selects by filename
        and never asks the plan.
        """
        tree = tmp_path / "suite"
        tree.mkdir()
        (tree / "conftest.py").write_text("")
        for i in range(4):
            (tree / f"test_f{i}.py").write_text(
                "def test_a():\n    pass\n")
        report = tmp_path / "report"
        env = {**os.environ,
               **dev_precheck.ci_shard_environment(2, 3, report)}
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             "-m", "not slow"],
            cwd=tree, env=env, capture_output=True, text=True, timeout=180)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        selected = {n.split("::")[0]
                    for n in (report / "selected.txt").read_text().split()}
        files = {f"test_f{i}.py" for i in range(4)}
        module = dev_precheck._ci_shards_module()
        assignment = module.plan(files, module.load_durations(), 3)
        assert selected == {f for f in files if assignment[f] == 2}, (
            selected, assignment)

    def test_a_report_that_does_not_verify_is_a_failure(self, tmp_path):
        """A shard whose report is missing must fail, never pass quietly.

        The plugin writes ``meta.json`` only at session end, so a killed run
        leaves a directory that has no report; ``ci_shards.verify`` names it.
        """
        module = dev_precheck._ci_shards_module()
        problems, _summary = module.verify(tmp_path, 6)
        assert problems, "an empty report directory verified clean"


class TestEveryCiJobIsRunOrRefused:
    """No CI job may be passed over in silence."""

    def test_every_job_is_accounted_for(self):
        jobs = set((dev_precheck._ci_workflow().get("jobs") or {}))
        named = set(dev_precheck.COVERED_CI_JOBS)
        reported = {line.split(" ")[0]
                    for line in dev_precheck._ci_jobs_not_run_here()}
        assert jobs <= named | reported, sorted(jobs - named - reported)

    def test_a_diff_into_a_job_this_cannot_run_is_refused(self):
        # The ``opi`` job runs the ``test_opi_*`` family on Python 3.12; a
        # local green run says nothing about it, so the run must fail.
        lines = dev_precheck.uncovered_ci_jobs(
            ["tests/test_opi_chain_builder.py"])
        assert lines and lines[0].startswith("opi "), lines

    def test_a_diff_that_touches_no_gated_test_is_not_refused(self):
        # Control case, passing on both trees: an ordinary product change is
        # not refused, so the refusal above is about the job it names.
        assert dev_precheck.uncovered_ci_jobs(["delfin/dev_precheck.py"]) == []

    def test_a_nightly_job_is_reported_but_never_refused(self):
        # The coverage jobs only run on schedule/dispatch, so no pull request
        # has to pass them; they are reported and not treated as a gap.
        for line in dev_precheck._ci_jobs_not_run_here():
            if line.startswith("coverage"):
                assert "nightly" in line, line
        assert dev_precheck.uncovered_ci_jobs(
            ["tests/test_fast_suite_is_split_without_losing_a_test.py"]) == []

    def test_the_interpreter_is_ci_s(self):
        # CI's required check runs the version the test-shard job sets up.
        assert dev_precheck.interpreter_refusal(version=(3, 11)) == ""
        refusal = dev_precheck.interpreter_refusal(version=(3, 12))
        assert "3.11" in refusal and "3.12" in refusal, refusal

    def test_pr_hygiene_is_cis_own_script(self, tmp_path):
        """The ``test`` job's hygiene step is CI's file, run, not re-done.

        Driven through ``_run_pr_hygiene`` on a diff with no commits: the
        script must run and report clean, and a failing verdict must land in
        ``failures`` when the script itself fails.
        """
        failures: list[str] = []
        dev_precheck._run_pr_hygiene("HEAD..HEAD", failures)
        assert failures == [], failures

    def test_ci_s_hygiene_script_refuses_a_range_it_cannot_read(self):
        """CONTROL case, green on both trees: the two exit codes of CI's file.

        It is the script's own answer the precheck reads, so the control is
        that the script says 0 for an empty range and non-zero for a range git
        cannot resolve. This passes on the base as well -- it is what makes
        the refusal below a decision of the precheck, not of this test.
        """
        repro = Path(dev_precheck.REPO)
        clean = subprocess.run(
            [sys.executable, str(repro / ".github" / "ci" / "pr_hygiene.py"),
             "--range", "HEAD..HEAD"], capture_output=True, text=True,
            cwd=repro)
        assert clean.returncode == 0, clean.stdout + clean.stderr
        broken = subprocess.run(
            [sys.executable, str(repro / ".github" / "ci" / "pr_hygiene.py"),
             "--range", "no-such-rev..also-missing"], capture_output=True,
            text=True, cwd=repro)
        assert broken.returncode != 0, broken.stdout + broken.stderr

    def test_a_hygiene_range_git_cannot_read_fails_the_precheck(self):
        # Fail closed: the precheck reads the script's exit status, so a range
        # it cannot resolve is a FAILURE, never "no problems found".
        failures: list[str] = []
        dev_precheck._run_pr_hygiene("no-such-rev..also-missing", failures)
        assert failures == ["pull request hygiene (CI's pr_hygiene.py)"], (
            failures)


class TestOneDerivationForTheWholeTreeGuards:
    """One derivation, called by the precheck and by the lander."""

    def test_the_lander_s_floor_is_the_same_tuple(self):
        from delfin.agent import pre_pr_check
        from delfin.agent.swarm import land

        assert land.INVARIANT_SUITES is pre_pr_check.INVARIANT_SUITES, (
            "the lander carries a second copy of the invariant floor")

    def test_the_guard_no_hand_list_had_is_selected_by_both(self):
        from delfin.agent import pre_pr_check
        from delfin.agent.swarm import land

        derived = dev_precheck.derived_invariant_tests()
        assert AST_ONLY_GUARD in derived
        guards = pre_pr_check.whole_tree_guard_tests(str(REPO))
        assert AST_ONLY_GUARD in guards
        # ... and the lander's own selection reaches it too.  The diff is a
        # fixed one-file commit on main, not HEAD~1: on a pull request's CI
        # merge commit HEAD~1 is the whole PR, and the needle scan then took
        # longer than the per-test timeout for a large PR (#1128, 490 s).
        selected, why = land.consuming_tests(
            REPO, f"{ONE_FILE_COMMIT}^", rev=ONE_FILE_COMMIT)
        assert why == ""
        assert AST_ONLY_GUARD in selected

    def test_the_lander_selects_more_than_its_old_floor_and_glob(self):
        """The measured difference: 208 scanners the old union left out.

        The floor plus ``test_every_*.py`` is 44 files here; the derivation
        is 255. The count is read from CI's own file list rather than a
        constant, and the assertion is about the ORDER of the difference, not
        its exact size (a suite that grows must not turn this red).
        """
        derived = dev_precheck.derived_invariant_tests()
        from delfin.agent import pre_pr_check

        floor = set(pre_pr_check.INVARIANT_SUITES)
        assert len(derived) > len(floor) + 40, len(derived)
        assert set(derived) >= floor

    def test_the_three_suites_neither_rule_sees_are_in_the_derivation(self):
        # Measured: the AST rule returns nothing for these three, so only the
        # floor puts them in; dropping the floor from the derivation was a
        # surviving mutant before this test.
        from delfin.agent.pre_pr_check import (_scan_areas, INVARIANT_SUITES,
                                               INVARIANT_NAME_PATTERNS)

        derived = set(dev_precheck.derived_invariant_tests())
        for rel in INVARIANT_SUITES:
            source = (REPO / rel).read_text(encoding="utf-8")
            ast_only = (not _scan_areas(source, rel)
                        and not any(pat in Path(rel).name
                                    for pat in INVARIANT_NAME_PATTERNS))
            if ast_only:
                assert rel in derived, rel

    def test_a_tree_with_no_tests_is_an_error_not_a_clean_scan(self, tmp_path):
        from delfin.agent import pre_pr_check

        with pytest.raises(RuntimeError):
            pre_pr_check.whole_tree_guard_tests(str(tmp_path))

    def test_both_callers_select_the_same_files(self):
        """The equality the one derivation exists for.

        The lander reads a member's worktree through ``member_files`` and the
        precheck reads the checkout directly; over the same tree the two must
        name the same invariant files. Only the lander's diff-driven part may
        differ, so the comparison is on the derivation's output.
        """
        from delfin.agent import pre_pr_check
        from delfin.agent.swarm import member_files

        listing = subprocess.run(["git", "ls-files", "tests/"], cwd=REPO,
                                 capture_output=True, text=True).stdout.split()
        via_lander = pre_pr_check.whole_tree_guard_tests(
            str(REPO), listing=listing,
            read=lambda rel: member_files.read_text(REPO, rel, limit=1 << 22))
        direct = pre_pr_check.whole_tree_guard_tests(str(REPO))
        assert via_lander == direct


class TestTheRuffSelectionSplitsLikeTheShell:
    def test_a_quoted_value_stays_one_argument(self):
        # CI's lint line has no quoted value today; the split must be the
        # shell's anyway, or the day it grows one the local selection silently
        # differs from CI's.
        workflow = {"jobs": {"lint": {"steps": [{
            "run": "ruff check delfin/ tests/ --select 'F821,F811'",
        }]}}}
        assert dev_precheck.ci_ruff_argv(workflow) == [
            "ruff", "check", "delfin/", "tests/", "--select", "F821,F811"]

    def test_the_real_selection_is_read_out_of_the_workflow(self):
        argv = dev_precheck.ci_ruff_argv()
        select = argv[argv.index("--select") + 1]
        assert "F821" in select and "F823" in select
        assert "--output-format" in argv


class TestTheClearTextCheckCoversAttributeCalls:
    def _scan(self, tmp_path, source: str) -> list[str]:
        (tmp_path / "delfin").mkdir(exist_ok=True)
        (tmp_path / "delfin" / "mod.py").write_text(source)
        return dev_precheck.clear_text_logging_warnings(tmp_path)

    def test_a_logger_method_is_a_sink(self, tmp_path):
        # The gap: ``log.info(get_token())`` was never flagged, because only
        # a bare function name counted as a sink.
        warnings = self._scan(tmp_path,
                              "import logging\n"
                              "log = logging.getLogger()\n"
                              "def get_token():\n"
                              "    return 'x'\n"
                              "log.info(get_token())\n")
        assert len(warnings) == 1, warnings
        assert "info()" in warnings[0] and "get_token" in warnings[0]

    def test_one_site_is_one_warning_not_two(self, tmp_path):
        # ``print(json.dumps(read_token()))``: the value leaves at ``dumps``,
        # so the site is reported once. Reporting it from both passes said one
        # site was two warnings (measured while covering attribute calls).
        warnings = self._scan(tmp_path,
                              "import json\n"
                              "def read_token():\n"
                              "    return 'x'\n"
                              "print(json.dumps({'t': read_token()}))\n")
        assert len(warnings) == 1, warnings
        assert "dumps()" in warnings[0]

    def test_a_plain_print_of_a_secret_is_still_found(self, tmp_path):
        # Control case, passing on both trees: the coverage added above did
        # not cost the shape the check already caught.
        warnings = self._scan(tmp_path,
                              "def get_api_secret():\n"
                              "    return 'x'\n"
                              "print(get_api_secret())\n")
        assert len(warnings) == 1, warnings

    def test_a_copy_of_a_tree_is_not_scanned(self, tmp_path):
        # ``scratch/`` and dot-directories hold review copies of other trees;
        # a copy is reported against the file it copies.
        for rel in ("scratch/base-pck/delfin", ".delfin-trash/undo/delfin"):
            (tmp_path / rel).mkdir(parents=True)
            (tmp_path / rel / "mod.py").write_text(
                "def get_token():\n    return 'x'\nprint(get_token())\n")
        (tmp_path / "delfin").mkdir()
        (tmp_path / "delfin" / "real.py").write_text(
            "def get_token():\n    return 'x'\nprint(get_token())\n")
        # The real tree's file is reported; the copies are not, so "not
        # scanned" above is a decision about the copy, not an empty scan.
        warnings = self._scan(tmp_path, "x = 1\n")
        assert warnings == ["delfin/real.py:3: print() carries the result of "
                            "get_token() in clear text"], warnings


class TestTheHelpTextNamesTheMeasuredNumber:
    def test_the_help_gives_the_measured_count(self):
        """The old help said "~60 files"; the derivation selects a couple of
        hundred. The number in the help is a MEASUREMENT with its date, not a
        live count: a suite added later must not turn this red, so the
        assertion is a floor (the order of magnitude the number is for) and
        the absence of the old guess -- not an equality with today's count.
        """
        import re

        help_text = dev_precheck._precheck_parser().format_help()
        numbers = [int(n) for n in re.findall(r"(\d+) files", help_text)]
        assert numbers, help_text
        assert min(numbers) >= 200, help_text
        assert "~60" not in help_text
        assert "measured" in help_text, help_text


class TestAShardThatPassedVerifiesAsOneShard:
    """``--shard N`` must be able to PASS, and still fail what did not verify.

    Defect (measured 2026-12-10 against this worktree): ``_run_ci_shard``
    verified the run with CI's ``verify(report_dir, shards)``, which answers
    for the whole matrix -- it wants one directory per shard under a root and
    said "expected 6 shard reports, found 0" for the ONE flat report
    ``shard_plugin`` writes into ``--shard-report``'s directory. Every
    ``--shard N`` precheck therefore failed while CI passed, which is a false
    red and an invitation to stop reading the result.

    None of the tests above could catch it: the only test that reaches
    ``_run_ci_shard`` at all replaces it with a recorder
    (``test_a_shard_run_reaches_the_end_of_the_precheck``), so the function
    that verified the report was never run. These drive it for real.
    """

    @staticmethod
    def _suite(tmp_path: Path) -> Path:
        """A two-file suite, small enough to be collected in a second."""
        tree = tmp_path / "suite"
        tree.mkdir()
        (tree / "conftest.py").write_text("")
        for i in range(2):
            (tree / f"test_f{i}.py").write_text("def test_a():\n    pass\n")
        return tree

    def test_a_passing_shard_verifies_and_is_not_a_failure(
            self, tmp_path, monkeypatch):
        """The whole function, with only the process boundary replaced.

        ``_run_ci_shard`` runs CI's command with ``cwd=REPO``, so the tree it
        collects is the repository's 3,700 files. The one thing replaced here
        is that process launch: instead of pytest over ``REPO``, pytest runs
        the SAME command and the SAME environment (the ones
        ``_run_ci_shard`` built, unpatched) over a two-file suite. CI's real
        plugin then writes its real report, and everything under test --
        reading that report and deciding the shard's verdict -- runs for real.
        """
        tree = self._suite(tmp_path)
        report_dir = tmp_path / "report" / "shard-1"
        failures: list[str] = []
        real_run = subprocess.run

        def planted_run(argv, cwd=None, env=None, **kw):
            assert cwd == REPO, cwd          # CI's tree, as the product does
            done = real_run([sys.executable, "-m", "pytest", "-q",
                             "-p", "no:cacheprovider"],
                            cwd=tree, env=env, capture_output=True, text=True)
            return SimpleNamespace(returncode=done.returncode)

        monkeypatch.setattr(dev_precheck, "ci_fast_suite_command",
                            lambda workflow=None: "pytest -q")
        monkeypatch.setattr(dev_precheck.subprocess, "run", planted_run)

        ok = dev_precheck._run_ci_shard(1, sys.executable, report_dir, failures)

        assert ok is True, failures
        assert failures == [], failures
        # The plugin's own flat layout, which is what CI's aggregate verify
        # cannot read: this is the report the base was handed and refused.
        assert (report_dir / "meta.json").is_file()
        assert (report_dir / "selected.txt").read_text().strip()

    def test_a_shard_that_selected_nothing_is_refused(self, tmp_path):
        """Fail closed: no test selected is not a pass."""
        module = dev_precheck._ci_shards_module()
        report_dir = self._suite(tmp_path) / "report"
        report_dir.mkdir()
        (report_dir / "meta.json").write_text(
            '{"shard": 1, "shards": 6, "sha": "x", "exitstatus": 0, '
            '"plan_digest": "d"}')
        for name in ("universe.txt", "selected.txt", "ran.txt"):
            (report_dir / name).write_text("")

        problems = dev_precheck._single_shard_problems(module, report_dir, 1)

        assert any("selected no test" in p for p in problems), problems

    def test_a_report_for_another_shard_is_refused(self, tmp_path):
        """A shard's report identified as another shard proves nothing."""
        module = dev_precheck._ci_shards_module()
        report_dir = self._suite(tmp_path) / "report"
        report_dir.mkdir()
        (report_dir / "meta.json").write_text(
            '{"shard": 1, "shards": 6, "sha": "x", "exitstatus": 0, '
            '"plan_digest": "d"}')
        (report_dir / "universe.txt").write_text("tests/test_f0.py::test_a\n")
        (report_dir / "selected.txt").write_text("tests/test_f0.py::test_a\n")
        (report_dir / "ran.txt").write_text("tests/test_f0.py::test_a\n")

        problems = dev_precheck._single_shard_problems(module, report_dir, 2)

        assert any("shard 1, not shard 2" in p for p in problems), problems

    def test_a_killed_run_writes_no_report_and_is_refused(self, tmp_path):
        """The plugin writes ``meta.json`` only at session end.

        A killed run leaves a directory (or none) with no report; that must be
        a refusal with a reason, never a pass bought by reading nothing.
        """
        module = dev_precheck._ci_shards_module()
        empty = tmp_path / "killed"
        empty.mkdir()

        problems = dev_precheck._single_shard_problems(module, empty, 1)

        assert problems, "an empty report directory verified clean"
        assert any("missing" in p for p in problems), problems
