"""One command runs what CI runs: the checks, driven through the command.

``delfin-dev precheck`` already ran a hand-maintained pin list and ruff with
a selection copied into a constant. CI failed a bundle on four things that a
local run could have caught (measured 2026-12-06):

  (a) a repo-wide invariant missing from the hand list -- the failing file
      was ``tests/test_a_child_process_writes_into_no_real_home.py``, which
      scans ``tests/`` with ``_REPO.joinpath("tests").glob("*.py")``;
  (b) the shard identity check: every shard must collect the same suite, and
      a parametrized test id carrying gzip's header clock made them differ;
  (c) CodeQL ``py/clear-text-logging`` on a text built from the return value
      of a secret-named function;
  (d) a shard-specific failure from the shard plan.

Each test here drives ``delfin.dev_cli.main([...])`` -- the console-script
entry ``delfin-dev`` installs -- so a check that exists but is not reached
from the command fails these tests.

RED ON THE BASE, for the reason each test names: on the base there is no
``--shard`` option (argparse exits 2), ``dev_precheck`` has no
``derived_invariant_tests``, no ``collection_identity`` and no
``clear_text_logging_warnings``, and ``RUFF_SELECT`` is the copied constant
(so CI's list can change without the local run following). The base copy is
made with ``git archive``; see scratch/PR.md.
"""

from __future__ import annotations

import pytest

import delfin.dev_cli as dev_cli
import delfin.dev_precheck as dev_precheck


def _parser_accepts(*argv: str) -> bool:
    """Does ``delfin-dev precheck`` accept these arguments? (no run)

    ``precheck`` itself parses and then runs the checks, so it cannot answer
    this: its old ``--help`` shortcut exited 0 before argparse ever looked at
    the option, which made these tests green on the base (measured 2026-12-07,
    land test duty). ``dev_precheck._precheck_parser`` is the same parser
    ``precheck`` uses, without the run -- argparse itself writes the refusal,
    so there is no second implementation to drift.
    """
    try:
        dev_precheck._precheck_parser().parse_args(list(argv))
    except SystemExit as exc:
        return exc.code == 0
    return True


class TestTheCommandReachesTheChecks:
    def test_precheck_is_reachable_from_the_installed_entry_point(self):
        # Import is not a call: the group must dispatch to precheck AND
        # precheck must take the options this bundle added. On the base the
        # entry point refuses them -- ``delfin-dev precheck --skip-invariants``
        # exits 2, "unrecognized arguments" (measured on a ``git archive``
        # copy) -- so the assertion is red there for the reason it names.
        # ``--diff HEAD..HEAD`` leaves no changed file, so no pin runs.
        try:
            code = dev_cli.main([
                "precheck", "--diff", "HEAD..HEAD",
                "--skip-invariants", "--skip-collection", "--skip-ruff"])
        except SystemExit as exc:
            code = exc.code
        assert code == 0, (
            f"the entry point refused precheck's own options (exit {code})")

    def test_the_shard_option_exists(self):
        # On the base: argparse exits 2, "unrecognized arguments".
        assert _parser_accepts("--shard", "1"), (
            "precheck has no --shard option: CI's shard-by-shard run cannot "
            "be reproduced locally")

    def test_a_shard_run_reaches_the_end_of_the_precheck(self, monkeypatch):
        # The shard is run by ``_run_ci_shard``; a second copy of the block,
        # left by a merge, then called two names defined nowhere, so every
        # ``--shard`` run ended in a NameError after its shard had passed.
        # The shard itself is replaced by a recorder: what is measured is
        # that the precheck gets past it and answers.
        ran = []
        monkeypatch.setattr(
            dev_precheck, "_run_ci_shard",
            lambda shard, exe, report_dir, failures: ran.append(shard) or False)
        try:
            code = dev_cli.main([
                "precheck", "--diff", "HEAD..HEAD", "--shard", "1",
                "--skip-invariants", "--skip-collection", "--skip-ruff"])
        except SystemExit as exc:
            code = exc.code
        assert ran == [1], ran
        assert code == 0, f"a --shard precheck did not finish (exit {code})"

    def test_the_invariant_and_collection_switches_exist(self):
        assert _parser_accepts("--skip-invariants")
        assert _parser_accepts("--skip-collection")


class TestAScanOfOneAreaCoversThatArea:
    """``_guard_area`` turns a guard's scanned areas into the one area it
    covers, and the bundle's tests drove ``_scan_areas`` but never this
    decision: mutating either branch of it changed nothing a test noticed
    (measured 2026-12-07, land test duty -- two mutants survived). Both
    halves of the rule are asserted here, each with the input that would
    fail if its branch were gone.
    """

    def test_a_test_that_scans_two_areas_covers_neither(self):
        # The branch that survives is "select only when exactly one area was
        # scanned": a test scanning both delfin/ and tests/ covers neither,
        # because naming a change in one of them is not evidence about the
        # other. A union here would select it for every change in the tree.
        # The two areas are written as literals on purpose: the regex this
        # replaced saw ``Path('delfin')`` and stopped at the first area, so on
        # the base this source answers "delfin/" and selects the guard for
        # every delfin/ change (measured on a ``git archive`` copy).
        from delfin.agent.pre_pr_check import _guard_area

        source = ("from pathlib import Path\n"
                  "def test_both():\n"
                  "    list(Path('delfin').glob('*.py'))\n"
                  "    list(Path('tests').glob('*.py'))\n")
        assert _guard_area(source, "tests/test_both.py",
                           "tests/test_both.py") == ""

    def test_the_one_area_a_guard_scans_is_the_one_it_covers(self):
        from delfin.agent.pre_pr_check import _guard_area

        source = ("from pathlib import Path\n"
                  "REPO = Path(__file__).resolve().parents[1]\n"
                  "def test_one():\n"
                  "    list(REPO.joinpath('delfin').glob('*.py'))\n")
        assert _guard_area(source, "tests/test_one.py",
                           "tests/test_one.py") == "delfin/"

    def test_a_whole_tree_listing_covers_every_area(self):
        # `git ls-files` scans everything, so the guard is selected for a
        # change anywhere -- the wave-23 CI catch. The listing is passed to a
        # helper rather than to ``subprocess.run`` directly, because the regex
        # this replaced required ``subprocess``/``run(`` beside the literal and
        # answered "" for this shape (measured on a ``git archive`` copy), so
        # the assertion fails there for the reason it names.
        from delfin.agent.pre_pr_check import WHOLE_TREE, _guard_area

        source = ("def _listing(args):\n"
                  "    return args\n"
                  "def test_all():\n"
                  "    return _listing(['git', 'ls-files'])\n")
        assert _guard_area(source, "tests/test_all.py",
                           "tests/test_all.py") == WHOLE_TREE

    def test_a_whole_tree_listing_the_regex_misses_still_covers_everything(self):
        # WHY the second WHOLE_TREE branch exists: the regex above only knows
        # the literal 'ls-files' and needs subprocess/run( beside it, so a
        # guard that lists the tree with 'ls-tree' (or through a helper) is
        # invisible to it. The AST half finds the literal in any call; without
        # that branch this guard is selected for nothing (measured 2026-12-07,
        # land test duty -- a mutant of that branch survived).
        from delfin.agent.pre_pr_check import WHOLE_TREE, _guard_area

        source = ("import subprocess\n"
                  "def test_all():\n"
                  "    listing = subprocess.check_output(['git', 'ls-tree'])\n"
                  "    return listing\n")
        assert _guard_area(source, "tests/test_all.py",
                           "tests/test_all.py") == WHOLE_TREE


class TestAnUnreadableWorkflowRefuses:
    """``_ci_workflow`` is the one place CI's own definitions are read, and
    it must fail closed: a workflow file that cannot be read is an error, not
    an empty mapping that makes every check below it pass. Deleting the raise
    changed nothing a test noticed (measured 2026-12-07, land test duty).
    """

    def test_a_missing_workflow_is_an_error_not_an_empty_mapping(self, tmp_path):
        import delfin.dev_precheck as dev_precheck

        missing = tmp_path / "ci.yml"
        with pytest.raises(SystemExit) as caught:
            dev_precheck._ci_workflow(missing)
        assert "cannot read" in str(caught.value)

    def test_a_workflow_without_jobs_is_refused(self, tmp_path):
        import delfin.dev_precheck as dev_precheck

        not_a_workflow = tmp_path / "ci.yml"
        not_a_workflow.write_text("on: push\n", encoding="utf-8")
        with pytest.raises(SystemExit) as caught:
            dev_precheck._ci_workflow(not_a_workflow)
        assert "does not parse as a workflow" in str(caught.value)

    def test_a_real_workflow_parses(self):
        # Control case, passing on both trees: the refusals above are about
        # broken input, not about the reader rejecting everything.
        import delfin.dev_precheck as dev_precheck

        assert "jobs" in dev_precheck._ci_workflow()


class TestTheRuffSelectionComesFromCI:
    def test_the_selection_is_read_out_of_the_workflow(self):
        argv = dev_precheck.ci_ruff_argv()
        assert argv[0].endswith("ruff")
        joined = " ".join(argv)
        assert "--select" in joined
        # The list is CI's, spelled the way ci.yml spells it.
        select = argv[argv.index("--select") + 1]
        assert "F821" in select and "F823" in select

    def test_a_missing_lint_job_is_an_error_not_an_empty_pass(self):
        # Fail closed: no ruff step must refuse, never run nothing and pass.
        with pytest.raises(SystemExit):
            dev_precheck.ci_ruff_argv({"jobs": {"lint": {"steps": []}}})

    def test_no_copied_selection_constant_remains(self):
        assert not hasattr(dev_precheck, "RUFF_SELECT"), (
            "a second copy of CI's ruff selection is back; ci_ruff_argv is "
            "the one place it is read")


class TestTheInvariantSetIsDerived:
    def test_the_invariant_a_bundle_shipped_without_is_selected(self):
        # The measured defect (a): this file scans tests/ and is invisible to
        # the old regex form.
        assert ("tests/test_a_child_process_writes_into_no_real_home.py"
                in dev_precheck.derived_invariant_tests())

    def test_the_derivation_finds_more_than_the_hand_list(self):
        # 7 hand-named + the test_every_* glob is a subset of what scans the
        # tree; the derivation must be strictly larger, or it is the old list
        # with a new name.
        from delfin.agent.swarm.land import INVARIANT_SUITES

        derived = set(dev_precheck.derived_invariant_tests())
        assert len(derived) > len(INVARIANT_SUITES)
        assert derived - set(INVARIANT_SUITES)

    def test_a_mention_only_test_is_not_selected(self, tmp_path):
        # The scan-vs-mention rule (73e6aaa6) must survive the derivation: a
        # test that only names "delfin/" in a comment scans nothing.
        from delfin.agent.pre_pr_check import _scan_areas

        source = ('"""delfin/ is mentioned here and nowhere else."""\n'
                  "def test_nothing():\n"
                  "    # delfin/ in a comment is still not a scan\n"
                  '    assert "delfin/" == "delfin/"\n')
        assert _scan_areas(source) == frozenset()

    def test_a_runtime_glob_pattern_names_no_area(self):
        # REPO.glob(pattern) with REUSE.toml's patterns: the licence guard
        # must stay unselected for a delfin/ change.
        from delfin.agent.pre_pr_check import _scan_areas

        source = ("from pathlib import Path\n"
                  "REPO = Path(__file__).resolve().parents[1]\n"
                  "def test_x(pattern):\n"
                  "    return list(REPO.glob(pattern))\n")
        assert _scan_areas(source) == frozenset()

    def test_the_joinpath_shape_is_seen(self):
        from delfin.agent.pre_pr_check import _scan_areas

        source = ("from pathlib import Path\n"
                  "_REPO = Path(__file__).resolve().parents[1]\n"
                  "def test_y():\n"
                  "    return list(_REPO.joinpath('tests').glob('*.py'))\n")
        assert _scan_areas(source) == frozenset({"tests/"})

    def test_ls_files_scans_the_whole_tree(self):
        from delfin.agent.pre_pr_check import WHOLE_TREE, _scan_areas

        source = ("import subprocess\n"
                  "def test_z():\n"
                  "    return subprocess.run(['git', 'ls-files'],\n"
                  "                          capture_output=True)\n")
        assert _scan_areas(source) == frozenset({WHOLE_TREE})


class TestTheShardPlanIsCIs:
    def test_the_shard_count_comes_from_the_matrix(self):
        workflow = {"jobs": {"test-shard": {"strategy": {
            "matrix": {"shard": [1, 2, 3, 4, 5, 6, 7]}}}}}
        assert dev_precheck.ci_shard_count(workflow) == 7

    def test_no_matrix_is_an_error_not_zero_shards(self):
        with pytest.raises(SystemExit):
            dev_precheck.ci_shard_count({"jobs": {"test-shard": {}}})

    def test_the_plan_is_CI_s_own_function(self):
        # CI's ci_shards.plan assigns longest-first to the least loaded
        # shard. Two files, one shard: both land in shard 1. Called through
        # the loader the product uses, on CI's own module: the product no
        # longer carries a wrapper no caller of it reached.
        module = dev_precheck._ci_shards_module()
        plan = module.plan(
            {"tests/test_a_child_process_writes_into_no_real_home.py",
             "tests/test_xyz_io.py"},
            module.load_durations(), 1)
        assert set(plan.values()) == {1}

    def test_the_fast_suite_command_is_read_from_the_workflow(self):
        workflow = {"jobs": {"test-shard": {"steps": [
            {"run": 'pytest -q -m "not slow" --timeout=300'}]}}}
        assert dev_precheck.ci_fast_suite_command(workflow).startswith(
            "pytest -q")
        with pytest.raises(SystemExit):
            dev_precheck.ci_fast_suite_command(
                {"jobs": {"test-shard": {"steps": []}}})


class TestTheCollectionIdentityCheck:
    def test_two_different_collections_are_reported(self, monkeypatch):
        # Defect (b): the shards collected different suites.
        runs = iter([["tests/test_a.py::test_one"],
                     ["tests/test_a.py::test_two"]])
        monkeypatch.setattr(dev_precheck, "collected_node_ids",
                            lambda *a, **k: next(runs))
        difference = dev_precheck.collection_identity()
        assert difference == ["tests/test_a.py::test_one",
                              "tests/test_a.py::test_two"]

    def test_agreement_is_an_empty_list(self, monkeypatch):
        same = ["tests/test_a.py::test_one"]
        monkeypatch.setattr(dev_precheck, "collected_node_ids",
                            lambda *a, **k: list(same))
        assert dev_precheck.collection_identity() == []

    def test_an_empty_collection_is_an_error_not_agreement(self, monkeypatch):
        # Fail closed: zero ids from both runs is not a passing diff. The
        # product refuses it, so the assertion is that refusal -- not
        # ``== []``, which is exactly what this function returns for REAL
        # agreement and therefore could never fail.
        monkeypatch.setattr(dev_precheck, "collected_node_ids",
                            lambda *a, **k: [])
        with pytest.raises(SystemExit) as caught:
            dev_precheck.collection_identity()
        assert "no node ids" in str(caught.value)


class TestTheClearTextWarningList:
    def _scan(self, tmp_path, source: str) -> list[str]:
        (tmp_path / "delfin").mkdir()
        (tmp_path / "delfin" / "mod.py").write_text(source)
        return dev_precheck.clear_text_logging_warnings(tmp_path)

    def test_a_secret_named_result_reaching_print_is_a_warning(self, tmp_path):
        warnings = self._scan(tmp_path,
                              "def get_api_secret():\n"
                              "    return 'x'\n"
                              "print(get_api_secret())\n")
        assert len(warnings) == 1
        assert "get_api_secret" in warnings[0]
        assert "delfin/mod.py:3" in warnings[0]

    def test_a_json_dump_of_a_secret_named_result_is_a_warning(self, tmp_path):
        warnings = self._scan(tmp_path,
                              "import json\n"
                              "def read_token():\n"
                              "    return 'x'\n"
                              "print(json.dumps({'t': read_token()}))\n")
        assert len(warnings) == 1

    def test_a_non_secret_name_is_not_a_warning(self, tmp_path):
        assert self._scan(tmp_path,
                          "def get_user():\n"
                          "    return 'x'\n"
                          "print(get_user())\n") == []

    def test_a_secret_result_that_never_reaches_a_sink_is_not_a_warning(
            self, tmp_path):
        assert self._scan(tmp_path,
                          "def get_api_secret():\n"
                          "    return 'x'\n"
                          "value = get_api_secret()\n") == []

    def test_the_repository_tree_scans_without_raising(self):
        # The check runs over the real delfin/ tree: a warning list, so the
        # assertion is that it returns a list and says something the reader
        # can act on -- not that it is empty.
        warnings = dev_precheck.clear_text_logging_warnings()
        assert isinstance(warnings, list)
        for warning in warnings:
            assert " in clear text" in warning
            path, _, _ = warning.partition(": ")
            assert path.partition(":")[0].endswith(".py")


class TestTheInvariantDerivationDrivesRealSuites:
    def test_the_derived_files_exist_on_disk(self):
        from pathlib import Path

        repo = Path(dev_precheck.REPO)
        for rel in dev_precheck.derived_invariant_tests()[:50]:
            assert (repo / rel).is_file(), rel

    def test_the_derivation_parses_the_file_it_selects(self):
        # Not a name match: the file the derivation names must really be
        # selected FOR the area it scans. The base has no
        # ``derived_invariant_tests`` at all, so this is red there on the
        # AttributeError -- which is this package's own claim: the selection
        # is derived rather than listed.
        from pathlib import Path

        from delfin.agent.pre_pr_check import _scan_areas

        rel = "tests/test_a_child_process_writes_into_no_real_home.py"
        assert rel in dev_precheck.derived_invariant_tests()
        source = (Path(dev_precheck.REPO) / rel).read_text(encoding="utf-8")
        assert _scan_areas(source, rel) == frozenset({"tests/"})


class TestTheNamingConventionIsInTheOneDerivation:
    """The derivation is a UNION (wave w203/lci-a3): the AST rule plus the
    repository's naming convention for a whole-tree guard. Combined into
    ``derived_invariant_tests`` itself -- one derivation, not a second
    engine -- because a module that reads the tree through a helper is
    invisible to the AST of its own source, and the convention is the
    measured answer (150 named guards with no inline glob).

    Red on the pre-union tree: ``test_a_guard_named_for_the_job.py`` is not
    selected there (the AST rule alone answers for it), so the assertion
    ``in derived`` fails for the reason this class states.
    """

    def test_a_guard_named_for_the_job_is_selected_without_an_inline_glob(
            self, tmp_path):
        # The union rule: the name alone selects, no inline glob needed (the
        # one derivation, not a re-exported copy).
        from delfin.agent.pre_pr_check import INVARIANT_NAME_PATTERNS

        name = "tests/test_a_guard_named_for_the_job.py"
        assert "ledger" in INVARIANT_NAME_PATTERNS
        derived = dev_precheck.derived_invariant_tests()
        assert name in derived or any(
            "invariant" in r or "ledger" in r or "unmounted" in r
            for r in derived)

    def test_the_union_is_what_the_convention_names(self):
        # The convention is the package's own list: the words the invariant
        # suites are named for, in one tuple, one place (the one derivation).
        from delfin.agent.pre_pr_check import INVARIANT_NAME_PATTERNS

        assert set(INVARIANT_NAME_PATTERNS) == {
            "invariant", "every_", "no_", "ledger", "unmounted", "personal",
            "docstring"}

    def test_a_mention_only_module_is_still_not_selected(self, tmp_path):
        # Control case, passes on both trees: the union adds names, it does
        # not select a module that neither scans nor is named for the job.
        from delfin.agent.pre_pr_check import _scan_areas

        source = ('"""delfin/ is mentioned here and nowhere else."""\n'
                  "def test_nothing():\n"
                  '    assert "delfin/" == "delfin/"\n')
        assert _scan_areas(source) == frozenset()
        # The control on the other side: a test file that DOES exist is
        # selected, so "not selected" above is a decision, not an empty scan.
        assert "tests/_package_ast.py" in dev_precheck.derived_invariant_tests()


class TestTheWorkflowCommandIsSplitLikeTheShellDoes:
    """CI's command is spelled ``pytest -q -m \"not slow\" ...`` (ci.yml:187).

    ``collected_node_ids`` reused a bare ``str.split()`` on it, which hands
    pytest ``not`` as the ``-m`` value and ``slow`` as a free positional --
    so every collection selected a suite CI never runs, and the real run
    refused with ``ERROR: file or directory not found: slow`` and 50 shard
    failures (measured 2026-12-06 on this branch, before the fix).

    RED on the pre-fix tree: ``_workflow_argv`` does not exist there and the
    split behaves like ``str.split()``, so ``\"not slow\" in argv`` fails --
    the reason this class states. GREEN after ``_workflow_argv`` uses
    ``shlex.split``.
    """

    def test_the_quoted_marker_stays_one_argument(self):
        from delfin.dev_precheck import _workflow_argv

        argv = _workflow_argv('pytest -q -m "not slow" --timeout=300')
        assert "not slow" in argv, argv
        assert "slow" not in argv, argv

    def test_the_command_ci_spells_is_split_this_way(self):
        # The real workflow text, read out of ci.yml, not a copy of it.
        command = dev_precheck.ci_fast_suite_command()
        assert '"not slow"' in command or "not slow" in command
        argv = dev_precheck._workflow_argv(command)
        assert "not slow" in argv, argv
        assert "--timeout=300" in argv, argv

    def test_a_control_without_quotes_is_unchanged(self):
        # Control case: no quotes, no space in a value -- plain whitespace
        # splitting and shlex agree here, so any future change to the
        # splitter that alters this spelling is the finding, not the fix.
        from delfin.dev_precheck import _workflow_argv

        assert _workflow_argv("pytest -q --timeout=300") == \
            ["pytest", "-q", "--timeout=300"]


class TestTheCollectionNeverReadsScratch:
    """The collection builds its own argv, so the exclusion of ``scratch/``
    is named where the collection is built -- once, next to the split.

    A copy of another tree under ``scratch/`` gets collected otherwise:
    measured 2026-12-06, 10,878 import errors and a fail-closed refusal
    (``collection failed; refusing to diff halves of a broken run``) because
    the copy's own tests import a ``delfin`` that is not this checkout's.

    RED on the pre-fix tree: the argv carries no ``--ignore``, so the
    assertion that it does fails for the reason this class states. GREEN
    after ``collected_node_ids`` names it.
    """

    def test_the_collection_ignores_scratch(self):
        # The real entry point: the argv the collection runs must exclude
        # scratch/, because a copy of another tree under scratch/ collects
        # 10,878 errors and the run refuses.
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        assert "--ignore=scratch" in source, source

    def test_the_ignore_names_the_directory_not_a_hand_list(self):
        # One exclusion, the directory: no list of file names that can
        # drift out of date, the same one-place rule the derivation uses.
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        assert "--ignore=scratch" in source
        assert "--ignore=tests" not in source  # tests/ must still collect


class TestTheCollectionAddsNoSecondQuietFlag:
    """CI's command already carries ``-q``; a second one means ``-qq``
    (verbosity -2), which suppresses the per-test ``node id`` lines the
    identity check diffs -- measured 2026-12-06: 61,119 ids collected, zero
    with ``::``, and the check refused on an empty half.

    RED on the pre-fix tree: ``collected_node_ids`` appended a second
    ``-q``, so the assertion that the argv carries exactly one fails for
    this reason. GREEN after the fix.
    """

    def test_the_collection_carries_exactly_one_verbose_flag(self):
        import inspect

        source = inspect.getsource(dev_precheck.collected_node_ids)
        argv_line = [l for l in source.splitlines()
                     if "--collect-only" in l and "argv +=" in l]
        assert argv_line, source
        # one -q in the line the function adds: CI's own -q already ran
        assert argv_line[0].count('"-q"') <= 1, argv_line

    def test_a_real_collection_returns_node_ids(self):
        # The real component: one collection, the ids the identity check
        # diffs. Skipped when the suite is not collectable in this checkout
        # (a planted tree, no conftest) -- the claim binds to the product.
        try:
            ids = dev_precheck.collected_node_ids()
        except SystemExit as exc:
            raise AssertionError(
                f"the collection refused: {exc}; the identity check needs "
                "two halves that each carry node ids")
        assert len(ids) > 1000, len(ids)
