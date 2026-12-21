"""The land check's proof rules fit what a bundle changes, without a way round.

Measured in a triage of 19 stalled waves (2026-12-21):

* a bundle that changes only test code (a fixture, a test helper) has no
  product line a mutant could be drawn on. It was held with "0 mutant(s)
  applied, at least 3 needed" and ``red_on_base: missing`` for good. The
  proof is now ``not_applicable`` for it -- its added tests must still be
  green on the head -- while product logic moved into ``tests/`` and
  imported by ``delfin/`` still counts as product and is still held;
* "the bundle ships test-run configuration (pyproject.toml)" fired on a
  dependency bump, which no test run reads. Only a change beyond the inert
  keys (``addopts``, ``testpaths``, ``filterwarnings``, coverage, an entry
  point, ...) is held now; a ``conftest.py`` is held as before.

The bundles run through ``landcheck.run`` with real pytest on a planted
repository, the seam the self-check suite uses.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    Repo,
    _git,
    _real_pytest,
)

from delfin.agent.swarm import landcheck  # noqa: E402


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _run(repo) -> dict:
    return landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest, cage=(True, ""))


def _not_red(result) -> list[str]:
    return [f for f in result["findings"] if f.startswith("not red on the base")]


def _on_main(repo, files: dict[str, str]) -> None:
    for rel, text in files.items():
        repo.advance_main(rel, text)
    _git("merge", "-q", "--no-edit", "origin/main", cwd=repo.wt)


#: A test helper and a test of the product that uses it: green on the base,
#: because the product already behaves this way.
HELPER = "def one():\n    return 1\n"
USES_HELPER = ("from delfin.mod import decide\n"
               "from tests.helper_values import one\n\n\n"
               "def test_decide_keeps_one():\n"
               "    assert decide(one()) == 1\n")


# -- (a) a bundle with no product code: the proof does not apply --------------


def test_a_test_only_bundle_is_not_held_for_mutants_it_cannot_have(repo):
    """Red on main: ``red_on_base`` was "missing" with "0 mutant(s) applied,
    at least 3 needed" and one "not red on the base" finding per test."""
    repo.change("tests/__init__.py", "")
    repo.change("tests/helper_values.py", HELPER)
    repo.change("tests/test_uses_helper.py", USES_HELPER)
    repo.commit("a test helper and its use")
    result = _run(repo)
    assert result["not_red"] and all(n["state"] == "pass" for n in result["not_red"])
    assert result["added_not_green_on_head"] == []
    assert result["red_on_base"] == "not_applicable", result["mutation_proof"]
    assert _not_red(result) == [], result["findings"]
    assert "not applicable" in result["mutation_proof"]["why"]


def test_a_test_only_bundle_whose_test_is_red_on_the_head_is_still_held(repo):
    """Not applicable needs a green head: a failing added test is no pass."""
    repo.change("tests/__init__.py", "")
    repo.change("tests/helper_values.py", HELPER)
    repo.change("tests/test_uses_helper.py", USES_HELPER.replace("== 1", "== 2"))
    repo.commit("a red test")
    result = _run(repo)
    assert result.get("red_on_base") != "not_applicable", result.get("mutation_proof")
    assert result["ok"] is False


#: Product logic placed under tests/ and imported by delfin/ -- three ways.
GAMING = {
    "import": "def decide(value):\n    import tests.rules_impl\n"
              "    return tests.rules_impl.decide(value)\n",
    "from": "def decide(value):\n    from tests import rules_impl\n"
            "    return rules_impl.decide(value)\n",
    "importlib": "def decide(value):\n    import importlib\n"
                 "    return importlib.import_module('tests.rules_impl').decide(value)\n",
}


@pytest.mark.parametrize("how", sorted(GAMING))
def test_product_logic_moved_under_tests_is_still_held(repo, how):
    """The gaming route: main's product already delegates to a module under
    ``tests/``; the bundle changes only that module. It is product code, so
    the proof is required -- and no mutant is drawn there, so it is held."""
    _on_main(repo, {"tests/__init__.py": "",
                    "tests/rules_impl.py": "def decide(value):\n    return value\n",
                    "delfin/mod.py": GAMING[how]})
    repo.change("tests/rules_impl.py",
                "def decide(value):\n    if value > 5:\n        return 5\n"
                "    return value\n")
    repo.change("tests/test_rules_impl.py",
                "from delfin.mod import decide\n\n\n"
                "def test_small_values_pass_through():\n"
                "    assert decide(1) == 1\n")
    repo.commit("move the decision under tests")
    result = _run(repo)
    assert result["not_red"] and all(n["state"] == "pass" for n in result["not_red"])
    assert result["mutation_proof"].get("applicable", True), result["mutation_proof"]
    assert result["red_on_base"] == "missing"
    assert _not_red(result), result["findings"]
    assert result["ok"] is False


def test_a_changed_test_package_is_product_when_delfin_imports_its_submodule(repo):
    """``import tests.impl.core`` runs ``tests/impl/__init__.py`` first, so a
    bundle that changes only that ``__init__`` changes product behaviour."""
    _on_main(repo, {"tests/__init__.py": "", "tests/impl/__init__.py": "",
                    "tests/impl/core.py": "def decide(value):\n    return value\n",
                    "delfin/mod.py": "def decide(value):\n    import tests.impl.core\n"
                                     "    return tests.impl.core.decide(value)\n"})
    repo.change("tests/impl/__init__.py", "LIMIT = 5\n")
    repo.change("tests/test_impl.py", "from delfin.mod import decide\n\n\n"
                "def test_one_passes():\n    assert decide(1) == 1\n")
    repo.commit("logic in a test package")
    result = _run(repo)
    assert result["red_on_base"] == "missing", result["mutation_proof"]
    assert _not_red(result), result["findings"]


@pytest.mark.parametrize("rel", ["delfin/agent/pack/x.md", "delfin/tasks/bench.yaml",
                                 "delfin/data/table.json"])
def test_a_bundle_that_changes_only_non_python_product_files_is_still_held(repo, rel):
    """A prompt, a task file or data under ``delfin/`` changes behaviour; no
    mutant can be drawn there, so the old rule holds it."""
    repo.change(rel, "changed: true\n")
    repo.change("tests/test_decide_keeps.py", "from delfin.mod import decide\n\n\n"
                "def test_one_passes():\n    assert decide(1) == 1\n")
    repo.commit("a non-python product file")
    result = _run(repo)
    assert result["not_red"] and all(n["state"] == "pass" for n in result["not_red"])
    assert result["red_on_base"] == "missing", result["mutation_proof"]
    assert _not_red(result), result["findings"]


def test_a_bundle_of_tests_docs_and_patches_is_not_applicable(repo):
    repo.change("tests/__init__.py", "")
    repo.change("tests/helper_values.py", HELPER)
    repo.change("tests/data/values.yaml", "one: 1\n")
    repo.change("docs/fixtures.md", "# fixtures\n")
    repo.change("patches/note.patch", "--- a\n+++ b\n")
    repo.change("tests/test_uses_helper.py", USES_HELPER)
    repo.commit("tests, docs and a patch")
    result = _run(repo)
    assert result["red_on_base"] == "not_applicable", result["mutation_proof"]
    assert _not_red(result) == [], result["findings"]


def test_a_bundle_that_changes_product_code_still_needs_three_mutants(repo):
    """A product change with only a constant (no decision to mutate) and a
    green-on-base test: the proof applies and fails on its count."""
    repo.change("delfin/safe.py", "LIMIT = 1\nNAME = 'safe'\n")
    repo.change("tests/test_safe.py",
                "from delfin.safe import LIMIT\n\n\n"
                "def test_limit_is_one():\n    assert LIMIT == 1\n")
    repo.commit("a constant")
    result = _run(repo)
    proof = result["mutation_proof"]
    assert proof.get("applicable", True) and "needed" in proof["why"], proof
    assert result["red_on_base"] == "missing"
    assert _not_red(result), result["findings"]


# -- (b) pyproject.toml: only a test-run change is run configuration ----------

PYPROJECT = """\
[build-system]
requires = ["setuptools>=77"]

[project]
name = "planted"
version = "1.0.0"
dependencies = ["numpy>=1.24"]

[project.optional-dependencies]
test = ["pytest"]

[tool.pytest.ini_options]
addopts = "-ra"
testpaths = ["tests"]
filterwarnings = ["error"]

[tool.coverage.run]
branch = true
"""

INERT_EDITS = {
    "dependency": ('"numpy>=1.24"', '"numpy>=1.26", "scipy"'),
    "version": ('version = "1.0.0"', 'version = "1.1.0"'),
    "extra": ('test = ["pytest"]', 'test = ["pytest", "hypothesis"]'),
    "build requires": ('requires = ["setuptools>=77"]', 'requires = ["setuptools>=80"]'),
}

RUN_EDITS = {
    "addopts": ('addopts = "-ra"', 'addopts = "-ra --deselect tests/test_old.py"'),
    "testpaths": ('testpaths = ["tests"]', 'testpaths = ["docs"]'),
    "filterwarnings": ('filterwarnings = ["error"]', 'filterwarnings = ["ignore"]'),
    "coverage": ("branch = true", "branch = false"),
    "entry point": ("[tool.pytest.ini_options]",
                    '[project.entry-points.pytest11]\nhook = "tests.hook"\n\n'
                    "[tool.pytest.ini_options]"),
    "unknown table": ("[tool.coverage.run]", "[tool.newtool]\nx = 1\n\n[tool.coverage.run]"),
    "unparseable": ("branch = true", "branch = "),
}


def _pyproject_bundle(repo, old: str, new: str) -> list[str]:
    _on_main(repo, {"pyproject.toml": PYPROJECT})
    assert old in PYPROJECT
    repo.change("pyproject.toml", PYPROJECT.replace(old, new))
    repo.commit("edit pyproject")
    return landcheck.config_paths(repo.wt, repo.base)


@pytest.mark.parametrize("edit", sorted(INERT_EDITS))
def test_a_dependency_or_version_edit_is_not_run_configuration(repo, edit):
    """Red on main: every pyproject.toml change was held for a person."""
    assert _pyproject_bundle(repo, *INERT_EDITS[edit]) == []


@pytest.mark.parametrize("edit", sorted(RUN_EDITS))
def test_a_test_run_edit_of_pyproject_is_still_held(repo, edit):
    assert _pyproject_bundle(repo, *RUN_EDITS[edit]) == ["pyproject.toml"]


def test_a_new_pyproject_is_still_held(repo):
    """No file on the merge base: everything in it is new, test tables too."""
    repo.change("pyproject.toml", PYPROJECT)
    repo.commit("add pyproject")
    assert landcheck.config_paths(repo.wt, repo.base) == ["pyproject.toml"]


def test_a_conftest_change_is_still_held_beside_an_inert_pyproject(repo):
    _on_main(repo, {"pyproject.toml": PYPROJECT})
    repo.change("pyproject.toml", PYPROJECT.replace(*INERT_EDITS["dependency"]))
    repo.change("tests/conftest.py", "import os\n")
    repo.commit("a conftest and a dependency")
    assert landcheck.config_paths(repo.wt, repo.base) == ["tests/conftest.py"]
    result = _run(repo)
    held = [f for f in result["findings"] if "ships test-run configuration" in f]
    assert held == ["the bundle ships test-run configuration (tests/conftest.py): "
                    "it decides how its own failures are reported, so a person "
                    "reads it"], result["findings"]


def test_a_conftest_is_held_even_when_its_text_reads_as_toml(repo):
    """The pyproject rule is for ``pyproject.toml`` only: a conftest whose
    change is a comment (valid, empty TOML on both sides) is still held."""
    _on_main(repo, {"tests/conftest.py": "# a\n"})
    repo.change("tests/conftest.py", "# b\n")
    repo.commit("a conftest comment")
    assert landcheck.config_paths(repo.wt, repo.base) == ["tests/conftest.py"]


def test_a_pyproject_absent_on_both_sides_is_not_called_inert(repo):
    """Nothing readable on either side is not measured, never inert."""
    from delfin.agent.swarm import pyproject_fit
    assert pyproject_fit.changes_test_run_at(repo.wt, repo.base, "HEAD",
                                             "nowhere/pyproject.toml") is True
