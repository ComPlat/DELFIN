"""The base tree of the land gate's step 3 runs the base's helpers.

Step 3 asks of every test a bundle adds: is it red on the base? It builds a
tree of the base and carries the bundle's test files into it. Every changed
``tests/*.py`` used to be carried over, helpers and ``conftest.py`` included,
so the base side ran the bundle's FIXED instrument:

* night-sec-deny (2026-12-10): the whole change was in ``tests/_deny_cost.py``.
  Copied into the base tree, it made all three added tests pass there, and the
  gate reported "not red on the base" for tests that fail against main's own
  helper.
* w258: the bundle's ``conftest.py`` in the base tree produced 20 of 57 held
  findings and hid 6 real reds.

Failing input (base): the helper and the conftest in the base tree are the
bundle's bytes. After: they are the base's, while the added test file and a
helper the base does not have are still carried over.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env
from test_the_harness_runs_the_landers_self_check import Repo, _git  # noqa: F401

from delfin.agent.swarm import landcheck


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


#: The base's measuring helper: it reads the cheapest run.
BASE_HELPER = "def reading(runs):\n    return min(runs)\n"
#: The bundle's fixed helper: it reads the median.
FIXED_HELPER = ("import statistics\n\n\n"
                "def reading(runs):\n    return statistics.median(runs)\n")
#: The bundle's added test: red against the base's helper, green against its own.
ADDED_TEST = ("from _helper import reading\n\n\n"
              "def test_one_lucky_run_is_not_the_reading():\n"
              "    assert reading([0.05, 0.05, 0.0, 0.05, 0.05]) == 0.05\n")
BASE_CONFTEST = "import sys, os\nsys.path.insert(0, os.path.dirname(__file__))\n"
#: A conftest that would turn every failure into a pass on the base side.
BUNDLE_CONFTEST = BASE_CONFTEST + "# the bundle's own fixture lines\nMARK = 1\n"


def _with_base_tests(repo) -> None:
    """Give main the helper, the conftest and an old test, and take them in."""
    repo.advance_main("tests/_helper.py", BASE_HELPER)
    repo.advance_main("tests/conftest.py", BASE_CONFTEST)
    repo.advance_main("tests/test_untouched.py",
                      "def test_untouched():\n    assert True\n")
    _git("merge", "-q", "--no-edit", "main", cwd=repo.wt)


def _mix(repo) -> tuple[Path, list[str]]:
    dirs: list[str] = []
    return Path(landcheck._base_with_branch_tests(repo.wt, repo.base, dirs)), dirs


def _drop(repo, dirs) -> None:
    for d in dirs:
        landcheck.drop_worktree(repo.wt, Path(d) / "wt")


def test_a_changed_helper_keeps_the_bases_bytes(repo):
    _with_base_tests(repo)
    repo.change("tests/_helper.py", FIXED_HELPER)
    repo.change("tests/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        assert (mix / "tests" / "_helper.py").read_text() == BASE_HELPER, (
            "the base tree ran the bundle's fixed helper: every added test "
            "passes there and the gate calls it not red on the base")
        assert (mix / "tests" / "test_lucky.py").read_text() == ADDED_TEST
    finally:
        _drop(repo, dirs)


def test_the_added_test_is_red_in_the_base_tree(repo, tmp_path):
    """The measurement the gate makes, made here: red against main's helper."""
    _with_base_tests(repo)
    repo.change("tests/_helper.py", FIXED_HELPER)
    repo.change("tests/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        got = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             "tests/test_lucky.py"], cwd=mix, capture_output=True, text=True,
            timeout=120, env=child_env(tmp_path))
        assert got.returncode == 1, got.stdout[-800:] + got.stderr[-800:]
        assert "1 failed" in got.stdout
    finally:
        _drop(repo, dirs)


def test_a_changed_conftest_stays_the_bases(repo):
    _with_base_tests(repo)
    repo.change("tests/conftest.py", BUNDLE_CONFTEST)
    repo.change("tests/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        assert (mix / "tests" / "conftest.py").read_text() == BASE_CONFTEST
    finally:
        _drop(repo, dirs)


def test_a_new_conftest_is_not_carried_over(repo):
    _with_base_tests(repo)
    repo.change("tests/sub/conftest.py", "MARK = 1\n")
    repo.change("tests/sub/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        assert not (mix / "tests" / "sub" / "conftest.py").exists()
        assert (mix / "tests" / "sub" / "test_lucky.py").is_file()
    finally:
        _drop(repo, dirs)


def test_a_helper_the_base_lacks_is_carried_over(repo):
    """An added test that imports a new helper still has it on the base side.

    CONTROL: green on the base as well. It pins what the fix must keep, not
    what it changes.
    """
    _with_base_tests(repo)
    repo.change("tests/_new_helper.py", "VALUE = 2\n")
    repo.change("tests/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        assert (mix / "tests" / "_new_helper.py").read_text() == "VALUE = 2\n"
    finally:
        _drop(repo, dirs)


def test_a_changed_test_file_without_an_added_test_stays_the_bases(repo):
    """A file whose change adds no test function is a helper for this step."""
    _with_base_tests(repo)
    repo.change("tests/test_untouched.py",
                "def test_untouched():\n    assert True\n\n\nHELPER = 3\n")
    repo.change("tests/test_lucky.py", ADDED_TEST)
    repo.commit()
    mix, dirs = _mix(repo)
    try:
        assert "HELPER" not in (mix / "tests" / "test_untouched.py").read_text()
    finally:
        _drop(repo, dirs)
