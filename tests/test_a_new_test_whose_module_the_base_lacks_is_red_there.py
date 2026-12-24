"""A new test file that cannot be collected on the base because the module it
imports is the bundle's own is RED on the base, not unmeasured.

Field case cd-w1 (2026-12-21): the bundle added ``delfin/chemdarwin/
morphing.py`` and a new test file importing it. On the base that file cannot
be imported, pytest exits 4 (collection error), and the duty recorded the file
as "not measured" -- a blocking finding, and every "measured" in the report
counted as unbacked. The tested code not existing on the base is exactly what
"red on the base" asks for; any OTHER collection error stays a broken run.

The duties below go through the product's own runner (``landcheck.run_caged``:
the report, its exit code and its collection failures), with only the cage
replaced by an unshared subprocess, on a planted repository.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    Repo,
)

from delfin.agent.swarm import land, landcheck  # noqa: E402

REASON_MODULE = "collection: module absent on base"
REASON_NAME = "collection: name absent on base"

NEW_MODULE = "def ceiling(n):\n    if n > 3:\n        return 3\n    return n\n"


@pytest.fixture
def repo(tmp_path, monkeypatch):
    r = Repo(tmp_path, monkeypatch)

    def uncaged(cmd, tree, *, env=None, timeout=1800, write=(), read=(), setenv=None):
        return subprocess.run(list(cmd), cwd=str(tree), capture_output=True, text=True,
                              timeout=timeout, env={**os.environ, **(env or {})})
    monkeypatch.setattr(land, "run_branch_code", uncaged)
    return r


def _duty(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, cage=(True, ""))


def _test(import_line: str, use: str = "ceiling") -> str:
    return (f"{import_line}\n\n\n"
            f"def test_the_ceiling_cuts():\n    assert {use}(9) == 3\n\n\n"
            f"def test_the_ceiling_keeps():\n    assert {use}(2) == 2\n")


def _not_red_errors(result) -> list:
    return [n for n in result["not_red"] if n.get("state") == "error"]


@pytest.mark.parametrize("import_line,use", [
    ("from delfin.ceiling import ceiling", "ceiling"),          # No module named
    ("from delfin import ceiling as c", "c.ceiling"),           # cannot import name
    ("import delfin.ceiling", "delfin.ceiling.ceiling"),
])
def test_a_new_module_makes_its_new_test_file_red_on_the_base(repo, import_line, use):
    """Red on main: the file was 'not measured' (state error) and the duty
    carried a 'gave no verdict' finding."""
    repo.change("delfin/ceiling.py", NEW_MODULE)
    repo.change("tests/test_the_ceiling.py", _test(import_line, use))
    repo.commit()
    result = _duty(repo)
    assert _not_red_errors(result) == [], result["not_red"]
    assert not result.get("not_measured"), result.get("not_measured")
    [red] = result["red_by_collection"]
    assert red["test"] == "tests/test_the_ceiling.py"
    assert red["reason"] == REASON_MODULE
    assert red["target"] == "delfin.ceiling"
    assert result["red_on_base"] == "measured"
    assert not [f for f in result["findings"] if "no verdict" in f or "not red" in f], \
        result["findings"]


def test_a_name_lifted_into_an_existing_module_is_red_on_the_base(repo):
    repo.change("delfin/safe.py", "LIMIT = 1\n\n\n" + NEW_MODULE)
    repo.change("tests/test_the_ceiling.py", _test("from delfin.safe import ceiling"))
    repo.commit()
    result = _duty(repo)
    assert _not_red_errors(result) == [], result["not_red"]
    [red] = result["red_by_collection"]
    assert (red["reason"], red["target"]) == (REASON_NAME, "delfin.safe:ceiling")
    assert result["red_on_base"] == "measured"


@pytest.mark.parametrize("case", ["third_party", "unused_import", "not_in_the_bundle", "name_nobody_defines"])
def test_any_other_collection_error_stays_unmeasured(repo, case):
    """A third-party module nobody has, an import of the new module that no
    test reads (it would make any test 'red on the base' for free), a
    repository module the bundle does not add either, and a name the bundle
    does not define either: no verdict, as before."""
    repo.change("delfin/ceiling.py", NEW_MODULE)
    if case == "third_party":
        body = _test("from nosuchpackage_zz import ceiling")
    elif case == "unused_import":
        body = ("from delfin.ceiling import ceiling  # noqa: F401\n\n\n"
                "def test_trivial():\n    assert 1 + 1 == 2\n")
    elif case == "not_in_the_bundle":
        body = _test("from delfin.ceilings import ceiling", "ceiling")
    else:
        body = _test("from delfin.safe import ceilings", "ceilings")
    repo.change("tests/test_the_ceiling.py", body)
    repo.commit()
    result = _duty(repo)
    assert not result.get("red_by_collection"), result.get("red_by_collection")
    assert _not_red_errors(result) or result.get("not_measured"), result


def test_a_changed_test_file_is_not_judged_by_this_rule(repo):
    """Only a file the bundle ADDS: an existing file that gains the import of
    a new module keeps its old verdict path."""
    repo.change("delfin/ceiling.py", NEW_MODULE)
    old = (repo.wt / "tests" / "test_old.py").read_text()
    repo.change("tests/test_old.py", "from delfin.ceiling import ceiling\n" + old +
                "\n\ndef test_the_ceiling_cuts():\n    assert ceiling(9) == 3\n")
    repo.commit()
    result = _duty(repo)
    assert not result.get("red_by_collection"), result.get("red_by_collection")
