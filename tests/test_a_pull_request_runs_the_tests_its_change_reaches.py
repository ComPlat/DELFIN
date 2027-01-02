"""A pull request runs the tests its change reaches; everything else, all of them.

Input: .github/ci/select_tests.py (the selection), .github/ci/ci_shards.py
(plan over a selection, idle reports, verify) and .github/ci/shard_plugin.py,
driven on synthetic trees, real git repositories in tmp_path and the
workflow in ci.yml.
Output: the properties the required check `tests (py3.11)` rests on when a
pull request runs a selection:

- a test is selected when it changed, imports (through any chain) a changed
  module, names a changed data file, or is always-run;
- every full-suite fallback (conftest.py, build and dependency files, the
  workflow that runs the suite and the files it names, .github/ci/, a file
  a conftest loads or names, an unmapped
  non-Python file, a selection carrying most of the suite, any error) runs
  the full suite -- each one is a case below, so removing a fallback fails a
  test;
- MANIFEST.in, another workflow and tests/support/ are mapped, not a
  fallback: MANIFEST.in reaches the tests that name it or build a
  distribution, the others the tests that import or name them;
- verify passes a selected run only for a pull request, only when the
  shards ran exactly the selected tests of the collected suite, the same
  selection everywhere and nothing past its active shards, and its summary
  names which of the two ran;
- the workflow runs the base commit's selector on pull requests only.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"


def _load(name: str):
    if str(CI_DIR) not in sys.path:
        sys.path.insert(0, str(CI_DIR))
    spec = importlib.util.spec_from_file_location(
        f"{name}_under_test", CI_DIR / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


st = _load("select_tests")
cs = _load("ci_shards")


# --------------------------------------------------------------------------
# the selection, as a pure function of a tree
# --------------------------------------------------------------------------

_TREE = {
    "delfin/__init__.py": "",
    "delfin/core/__init__.py": "",
    "delfin/core/units.py": "HARTREE = 1.0\n",
    "delfin/core/energy.py":
        "from delfin.core import units\n\n\ndef e():\n    return units.HARTREE\n",
    "delfin/viewer.py":
        "def show():\n    from .core.energy import e\n    return e()\n",
    "delfin/other.py": "X = 1\n",
    "delfin/prompts/answer.md": "text\n",
    "delfin/prompts/loader.py":
        "from pathlib import Path\n\n"
        "def load():\n    return (Path(__file__).parent / 'answer.md').read_text()\n",
    "docs/GUIDE.md": "guide\n",
    "docs/ORPHAN.md": "nobody reads me\n",
    "tests/conftest.py": "import os\n",
    "tests/helpers.py": "from delfin.other import X\n",
    "tests/test_energy.py": "from delfin.core.energy import e\n",
    "tests/test_viewer.py": "import delfin.viewer\n",
    "tests/test_lazy.py":
        "def test_x():\n    from delfin.core.energy import e\n    e()\n",
    "tests/test_other.py": "from helpers import X\n",
    "tests/test_patch.py":
        "def test_p(monkeypatch):\n"
        "    monkeypatch.setattr('delfin.other.X', 2)\n",
    "tests/test_guide.py":
        "ROOT = None\nGUIDE = 'docs/GUIDE.md'\n",
    "tests/test_prompts.py": "from delfin.prompts.loader import load\n",
    "tests/test_alone.py": "def test_a():\n    pass\n",
    "tests/test_secret_guard.py": "def test_g():\n    pass\n",
}
_DUR = {f: 10.0 for f in _TREE if st.is_test_file(f)}


def _select(changed, tree=None, durations=None, always=("tests/*guard*",),
            shards=4):
    tree = dict(_TREE if tree is None else tree)
    texts = {f: t for f, t in tree.items() if f.endswith(".py")}
    return st.select(sorted(changed), sorted(tree), texts,
                     _DUR if durations is None else durations, shards,
                     list(always))


def test_a_changed_module_selects_its_importers_through_the_chain():
    r = _select(["delfin/core/units.py"])
    assert r["mode"] == "selected", r["reason"]
    # energy imports units when it loads; test_lazy imports energy inside
    # a test, which counts like a module-level import
    assert {"tests/test_energy.py", "tests/test_lazy.py"} <= set(r["files"])
    assert "tests/test_alone.py" not in r["files"]
    assert "tests/test_other.py" not in r["files"]


def test_a_function_level_import_inside_the_package_is_not_followed():
    """The stated limit: viewer imports energy inside a function, so a test
    of viewer is not selected by a change to units. Followed, nearly every
    module of this repository reaches nearly every other; the full run on
    main after the merge is what covers this edge."""
    r = _select(["delfin/core/units.py"])
    assert "tests/test_viewer.py" not in r["files"]
    r = _select(["delfin/viewer.py"])
    assert "tests/test_viewer.py" in r["files"]


def test_a_test_using_a_module_that_reads_the_package_sources_always_runs():
    tree = {**_TREE, "delfin/census.py":
            "from pathlib import Path\n"
            "def count():\n"
            "    return len(list(Path(__file__).parent.rglob('*.py')))\n",
            "tests/test_census.py": "from delfin.census import count\n"}
    r = _select(["tests/test_alone.py"], tree=tree)
    assert "tests/test_census.py" in r["files"]


def test_a_changed_test_file_is_selected_and_the_always_run_set_with_it():
    r = _select(["tests/test_alone.py"])
    assert r["mode"] == "selected"
    assert set(r["files"]) == {"tests/test_alone.py",
                               "tests/test_secret_guard.py"}


def test_a_helper_reaches_its_tests_and_a_dotted_string_counts():
    r = _select(["delfin/other.py"])
    assert {"tests/test_other.py", "tests/test_patch.py"} <= set(r["files"])
    assert "tests/test_energy.py" not in r["files"]


def test_a_data_file_reaches_the_module_beside_it_and_its_tests():
    r = _select(["delfin/prompts/answer.md"])
    assert r["mode"] == "selected", r["reason"]
    assert "tests/test_prompts.py" in r["files"]


def test_a_named_document_reaches_the_test_that_names_it():
    r = _select(["docs/GUIDE.md"])
    assert r["mode"] == "selected", r["reason"]
    assert "tests/test_guide.py" in r["files"]


def test_a_tree_scanning_test_always_runs():
    tree = {**_TREE, "tests/test_scan.py":
            "import subprocess\nREPO = 1\n"
            "subprocess.run(['git', 'ls-files'])\n"}
    r = _select(["tests/test_alone.py"], tree=tree)
    assert "tests/test_scan.py" in r["files"]


def test_the_active_shards_follow_the_selected_seconds():
    r = _select(["tests/test_alone.py"], shards=4)
    assert r["active"] == 1
    heavy = {**_DUR, "tests/test_alone.py": 30.0,
             "tests/test_secret_guard.py": 30.0}
    r = _select(["tests/test_alone.py"], durations={
        **{f: 1.0 for f in _DUR}, **heavy}, shards=4, always=())
    assert r["mode"] == "selected"
    assert 1 <= r["active"] <= 4


def test_the_active_shards_keep_each_planned_shard_under_the_target(
        monkeypatch):
    """The fewest shards whose slowest planned shard fits the target.

    Base: the count was the selected seconds over one full-run shard's
    share of the suite, so a selection the size of #1706's (5482 measured
    seconds) was planned on 3 shards at about 1830 s of tests each, and one
    shard was cancelled at the job's 40-minute limit.
    """
    monkeypatch.setattr(st, "SHARD_TARGET_SECONDS", 100.0)
    files = [f"tests/test_{i:02d}.py" for i in range(10)]
    durations = {f: 45.0 for f in files}          # 450 s in all
    k = st.active_shards(files, durations, 7)
    assert k == 5                                  # 4 shards would carry 135 s
    plan = cs.plan(files, durations, k)
    load = [sum(durations[f] for f in files if plan[f] == s)
            for s in range(1, k + 1)]
    assert max(load) <= st.SHARD_TARGET_SECONDS, load
    assert set(plan) == set(files)


def test_the_active_shards_stop_at_the_cap_and_at_the_matrix(monkeypatch):
    monkeypatch.setattr(st, "SHARD_TARGET_SECONDS", 1.0)
    files = [f"tests/test_{i:02d}.py" for i in range(20)]
    durations = {f: 10.0 for f in files}
    assert st.active_shards(files, durations, 7) == st.MAX_ACTIVE == 6
    assert st.active_shards(files, durations, 4) == 4
    assert st.active_shards(files[:2], durations, 7) == 2
    assert st.active_shards([], durations, 7) == 1


def test_a_selection_short_of_the_full_run_fits_the_shard_cap():
    """MAX_ACTIVE is enough for the heaviest selection that does not run
    the full suite: FULL_ABOVE of the measured suite, at the target."""
    durations = cs.load_durations()
    heaviest = st.FULL_ABOVE * sum(durations.values())
    assert heaviest <= st.MAX_ACTIVE * st.SHARD_TARGET_SECONDS * 1.05, (
        heaviest, st.MAX_ACTIVE)


@pytest.mark.parametrize("path", [
    "tests/conftest.py",
    "tests/sub/conftest.py",
    "conftest.py",
    ".github/workflows/ci.yml",
    ".github/ci/select_tests.py",
    ".github/ci/test-durations.json",
    "pyproject.toml",
    "setup.py",
    "setup.cfg",
    "pytest.ini",
    "tox.ini",
    "requirements-dev.txt",
    "constraints.txt",
    "tui/bun.lock",
    "env/reference-environment.yml",
    ".github/ci/shard_plugin.py",
    ".github/ci/always-run.txt",
    ".github/actions/setup/action.yml",
])
def test_a_change_the_selection_cannot_trust_runs_everything(path):
    # A test that names the file, so it is not merely unmapped: the full
    # run has to come from the rule for this kind of file.
    tree = {**_TREE, "tests/test_names_it.py": f"P = {path!r}\n"}
    r = _select(["tests/test_alone.py", path], tree=tree)
    assert r["mode"] == "full", (path, r)
    assert r["files"] == [] and r["active"] == r["shards"]
    assert path in r["reason"] and "no Python file names" not in r["reason"]


@pytest.mark.parametrize("gone", ["delfin/core/energy.py", "docs/GUIDE.md"])
def test_a_path_gone_from_head_runs_everything(gone):
    """A deleted file (or the old side of a rename) has no node in HEAD's
    graph: test_lazy imports energy inside a test, so deleting energy
    selected nothing that uses it and the run stayed green."""
    tree = {f: t for f, t in _TREE.items() if f != gone}
    r = _select([gone], tree=tree)
    assert r["mode"] == "full", r
    assert gone in r["reason"] and r["files"] == []


_PACKAGING_TREE = {
    **_TREE,
    "MANIFEST.in": "include delfin/prompts/*.md\n",
    "tests/test_manifest_lists.py":
        "from pathlib import Path\nTEXT = Path('MANIFEST.in').read_text()\n",
    "tests/test_wheel_carries.py":
        "import subprocess, sys\n"
        "def test_w(tmp_path):\n"
        "    subprocess.run([sys.executable, '-m', 'pip', 'wheel', '.'])\n",
}


def test_a_manifest_change_runs_its_readers_and_the_builds_not_everything():
    r = _select(["MANIFEST.in"], tree=_PACKAGING_TREE)
    assert r["mode"] == "selected", r["reason"]
    assert {"tests/test_manifest_lists.py", "tests/test_wheel_carries.py",
            "tests/test_secret_guard.py"} <= set(r["files"])
    assert "tests/test_energy.py" not in r["files"]
    assert "tests/test_alone.py" not in r["files"]


def test_a_manifest_a_conftest_names_runs_everything():
    tree = {**_PACKAGING_TREE, "tests/conftest.py": "M = 'MANIFEST.in'\n"}
    r = _select(["MANIFEST.in"], tree=tree)
    assert r["mode"] == "full" and "conftest" in r["reason"]


def test_a_manifest_change_keeps_the_rest_of_the_change_s_selection():
    r = _select(["MANIFEST.in", "delfin/core/units.py"], tree=_PACKAGING_TREE)
    assert r["mode"] == "selected"
    assert {"tests/test_energy.py", "tests/test_wheel_carries.py"} <= set(
        r["files"])


_PYPROJECT = (
    '[project]\nname = "x"\ndependencies = ["numpy"]\n\n'
    '[tool.setuptools.package-data]\n"delfin" = ["*.md"]\n')


@pytest.mark.parametrize("after, packaging_only", [
    (_PYPROJECT.replace('["*.md"]', '["*.md", "rules/*.txt"]'), True),
    (_PYPROJECT + '\n[tool.setuptools.exclude-package-data]\n"delfin" = ["*.bin"]\n', True),
    ("# a comment\n" + _PYPROJECT, True),
    (_PYPROJECT.replace('["numpy"]', '["numpy", "scipy"]'), False),
    (_PYPROJECT.replace('["*.md"]', '["*.md"]\n[tool.pytest.ini_options]\naddopts = "-x"'), False),
    (_PYPROJECT + "[broken\n", False),
], ids=["package-data", "exclude-package-data", "comment", "dependency",
        "pytest-options", "unparsable"])
def test_only_a_package_data_change_to_pyproject_is_packaging(after, packaging_only):
    assert st.packaging_only_change(_PYPROJECT, after) is packaging_only
    assert st.packaging_only_change(None, after) is False


def test_a_package_data_only_pyproject_change_is_mapped_like_the_manifest():
    tree = {**_PACKAGING_TREE, "pyproject.toml": _PYPROJECT}
    texts = {f: t for f, t in tree.items() if f.endswith(".py")}
    r = st.select(["pyproject.toml"], sorted(tree), texts, _DUR, 4,
                  ["tests/*guard*"], "", frozenset({"pyproject.toml"}))
    assert r["mode"] == "selected", r["reason"]
    assert "tests/test_wheel_carries.py" in r["files"]
    assert "tests/test_energy.py" not in r["files"]
    r = st.select(["pyproject.toml"], sorted(tree), texts, _DUR, 4,
                  ["tests/*guard*"], "")
    assert r["mode"] == "full" and "pyproject.toml" in r["reason"]


def test_another_workflow_runs_the_tests_that_read_workflows():
    tree = {**_TREE,
            ".github/workflows/pages.yml": "on: push\n",
            "tests/test_workflows_pin.py":
                "ROOT = None\nW = ROOT / '.github' / 'workflows'\n"}
    r = _select([".github/workflows/pages.yml"], tree=tree)
    assert r["mode"] == "selected", r["reason"]
    assert "tests/test_workflows_pin.py" in r["files"]
    assert "tests/test_energy.py" not in r["files"]


def test_a_github_file_no_test_names_still_runs_everything():
    tree = {**_TREE, ".github/CODEOWNERS": "* @x\n"}
    r = _select([".github/CODEOWNERS"], tree=tree)
    assert r["mode"] == "full"
    assert "no Python file names" in r["reason"]


def test_a_file_the_suite_workflow_names_runs_everything():
    tree = {**_TREE, ".github/workflows/shared.yml": "on: workflow_call\n",
            "tests/test_names_it.py": "P = '.github/workflows/shared.yml'\n"}
    r = st.select([".github/workflows/shared.yml"], sorted(tree),
                  {f: t for f, t in tree.items() if f.endswith(".py")}, _DUR,
                  4, [], "jobs:\n  x:\n    uses: ./.github/workflows/shared.yml\n")
    assert r["mode"] == "full"
    assert "named by .github/workflows/ci.yml" in r["reason"]


def test_shared_test_support_runs_the_tests_that_import_it():
    tree = {**_TREE,
            "tests/support/__init__.py": "",
            "tests/support/render_equality.py": "def same(a, b):\n    return a == b\n",
            "tests/test_render.py":
                "from tests.support.render_equality import same\n"}
    r = _select(["tests/support/render_equality.py"], tree=tree)
    assert r["mode"] == "selected", r["reason"]
    assert "tests/test_render.py" in r["files"]
    assert "tests/test_energy.py" not in r["files"]


def test_an_unmapped_non_python_file_runs_everything():
    r = _select(["docs/ORPHAN.md"])
    assert r["mode"] == "full"
    assert "docs/ORPHAN.md" in r["reason"]


def test_a_module_a_conftest_loads_runs_everything():
    tree = {**_TREE, "tests/conftest.py": "from delfin.core import energy\n"}
    r = _select(["delfin/core/units.py"], tree=tree)
    assert r["mode"] == "full"
    assert "conftest" in r["reason"]


def test_a_file_a_conftest_names_runs_everything():
    tree = {**_TREE, "tests/conftest.py": "GUIDE = 'docs/GUIDE.md'\n"}
    r = _select(["docs/GUIDE.md"], tree=tree)
    assert r["mode"] == "full"


def test_a_selection_carrying_most_of_the_suite_runs_everything():
    r = _select(["tests/test_alone.py"], durations={
        **{f: 1.0 for f in _DUR}, "tests/test_alone.py": 1000.0})
    assert r["mode"] == "full"
    assert "of the suite" in r["reason"]


def test_no_change_runs_everything():
    assert _select([])["mode"] == "full"


def test_the_always_run_file_names_the_guards():
    patterns = st.always_run_patterns(
        (CI_DIR / "always-run.txt").read_text(encoding="utf-8"))
    for word in ("secur", "guard", "ledger", "budget", "size"):
        assert any(word in p for p in patterns), word


def test_the_red_team_replay_runs_in_every_selected_run():
    """The corpus replay, the suite index and every cage regression the
    index derives (``tests/test_rt*``) are pinned, so a change to a gate
    whose suite no import reaches still replays the recorded attacks."""
    patterns = st.always_run_patterns(
        (CI_DIR / "always-run.txt").read_text(encoding="utf-8"))
    tests_dir = ROOT / "tests"
    wanted = ["tests/test_every_recorded_attack_is_blocked.py",
              "tests/test_every_attack_suite_is_registered.py"]
    wanted += sorted(f"tests/{p.name}" for p in tests_dir.glob("test_rt*.py"))
    assert len(wanted) > 2
    missing = [f for f in wanted
               if not any(st._match(f, p) for p in patterns)]
    assert not missing, missing


# --------------------------------------------------------------------------
# the selection over real commits
# --------------------------------------------------------------------------

def _git(repo: Path, *args: str) -> str:
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
           "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": os.devnull}
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True, env=env).stdout


def _repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    for f, text in _TREE.items():
        (repo / f).parent.mkdir(parents=True, exist_ok=True)
        (repo / f).write_text(text)
    ci = repo / ".github" / "ci"
    ci.mkdir(parents=True)
    (ci / "always-run.txt").write_text("# comment\ntests/*guard*\n")
    (ci / "test-durations.json").write_text(json.dumps({"files": _DUR}))
    _git(repo, "init", "-q", "-b", "main")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "base")
    return repo


def _run_select(repo: Path, tmp_path: Path, *args: str):
    out = tmp_path / "sel.json"
    gh_out = tmp_path / "gh_output"
    gh_out.write_text("")
    env = {**child_env(tmp_path), "GITHUB_OUTPUT": str(gh_out)}
    proc = subprocess.run(
        [sys.executable, str(CI_DIR / "select_tests.py"), "select",
         "--repo", str(repo), "--shards", "4", "--out", str(out), *args],
        capture_output=True, text=True, env=env, cwd=str(tmp_path))
    return proc, (json.loads(out.read_text()) if out.exists() else None), \
        gh_out.read_text()


def test_the_command_selects_over_two_commits(tmp_path):
    repo = _repo(tmp_path)
    (repo / "delfin/core/units.py").write_text("HARTREE = 2.0\n")
    _git(repo, "commit", "-qam", "change")
    proc, doc, gh = _run_select(repo, tmp_path, "--base", "HEAD^1",
                                "--head", "HEAD", "--shard", "3")
    assert proc.returncode == 0, proc.stderr
    assert doc["mode"] == "selected", doc["reason"]
    assert doc["changed"] == ["delfin/core/units.py"]
    assert "tests/test_energy.py" in doc["files"]
    assert len(doc["head"]) == 40 and len(doc["base"]) == 40
    # 30 s selected fits one shard's SHARD_TARGET_SECONDS: one carries it
    assert doc["active"] == 1
    assert "idle=true" in gh   # shard 3 of 4 has nothing to run


def test_the_command_reads_a_pyproject_change_from_both_commits(tmp_path):
    repo = _repo(tmp_path)
    (repo / "pyproject.toml").write_text(_PYPROJECT)
    (repo / "tests/test_wheel_carries.py").write_text(
        _PACKAGING_TREE["tests/test_wheel_carries.py"])
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "pyproject")
    (repo / "pyproject.toml").write_text(
        _PYPROJECT.replace('["*.md"]', '["*.md", "rules/*.txt"]'))
    _git(repo, "commit", "-qam", "package data")
    proc, doc, _ = _run_select(repo, tmp_path, "--base", "HEAD^1",
                               "--head", "HEAD")
    assert proc.returncode == 0, proc.stderr
    assert doc["mode"] == "selected", doc["reason"]
    assert "tests/test_wheel_carries.py" in doc["files"]
    (repo / "pyproject.toml").write_text(
        _PYPROJECT.replace('["numpy"]', '["numpy", "scipy"]'))
    _git(repo, "commit", "-qam", "a dependency")
    proc, doc, _ = _run_select(repo, tmp_path, "--base", "HEAD^1",
                               "--head", "HEAD")
    assert doc["mode"] == "full" and "pyproject.toml" in doc["reason"]


def test_the_command_reads_the_suite_workflow_of_the_head(tmp_path):
    repo = _repo(tmp_path)
    wf = repo / ".github" / "workflows"
    wf.mkdir(parents=True)
    (wf / "ci.yml").write_text(
        "jobs:\n  x:\n    uses: ./.github/workflows/shared.yml\n")
    (wf / "shared.yml").write_text("on: workflow_call\n")
    (repo / "tests/test_names_it.py").write_text(
        "P = '.github/workflows/shared.yml'\n")
    _git(repo, "add", ".")
    _git(repo, "commit", "-qm", "workflows")
    (wf / "shared.yml").write_text("on: workflow_call # changed\n")
    _git(repo, "commit", "-qam", "shared")
    proc, doc, _ = _run_select(repo, tmp_path, "--base", "HEAD^1",
                               "--head", "HEAD")
    assert doc["mode"] == "full", doc["reason"]
    assert "named by .github/workflows/ci.yml" in doc["reason"]


def test_an_error_while_selecting_is_the_full_suite_not_a_failure(tmp_path):
    repo = _repo(tmp_path)
    proc, doc, gh = _run_select(repo, tmp_path, "--base", "no-such-rev",
                                "--head", "HEAD", "--shard", "3")
    assert proc.returncode == 0, proc.stderr
    assert doc["mode"] == "full"
    assert "failed" in doc["reason"]
    assert "idle=false" in gh


# --------------------------------------------------------------------------
# verify over a selected run
# --------------------------------------------------------------------------

_UNIVERSE = [f"tests/test_{c}.py::test_{i}" for c in "abcdef" for i in range(3)]
_SELECTED_FILES = ["tests/test_a.py", "tests/test_b.py", "tests/test_c.py",
                   "tests/test_gone.py"]


def _selection(root: Path, active: int = 2) -> Path:
    path = root / "selection.json"
    root.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({
        "mode": "selected", "reason": "test", "files": _SELECTED_FILES,
        "active": active, "shards": 3, "changed": ["delfin/x.py"]},
        indent=1, sort_keys=True) + "\n")
    return path


def _selected_reports(root: Path, shards: int = 3, active: int = 2) -> Path:
    sel_path = _selection(root.parent / "sel", active)
    doc, digest = cs.load_selection(sel_path)
    assignment = cs.plan_selection(_UNIVERSE, {}, shards, doc)
    for k in range(1, shards + 1):
        d = root / f"tests-shard-{k}"
        if k > active:
            assert cs.write_idle_report(d, k, shards, sel_path, "abc") == []
            continue
        d.mkdir(parents=True)
        sel = [n for n in _UNIVERSE if assignment.get(cs.file_of(n)) == k]
        (d / "universe.txt").write_text("\n".join(sorted(_UNIVERSE)) + "\n")
        (d / "selected.txt").write_text("".join(n + "\n" for n in sel))
        (d / "ran.txt").write_text("".join(n + "\n" for n in sel))
        shutil.copy(sel_path, d / "selection.json")
        (d / "meta.json").write_text(json.dumps({
            "shard": k, "shards": shards, "sha": "abc", "exitstatus": 0,
            "plan_digest": cs.plan_digest(assignment), "selection": digest}))
    return root


def test_a_complete_selected_run_passes_for_a_pull_request(tmp_path):
    problems, summary = cs.verify(_selected_reports(tmp_path / "r"), 3,
                                  "abc", allow_selection=True)
    assert problems == []
    text = "\n".join(summary)
    assert "**Selection** (pull request): 9 of 18 collected tests" in text
    assert "3 of 6 files" in text and "on 2 of 3 shards" in text
    assert "idle: nothing selected" in text


def test_a_full_run_says_so(tmp_path):
    root = tmp_path / "r"
    files = sorted({cs.file_of(n) for n in _UNIVERSE})
    plan = cs.plan(files, {}, 2)
    for k in (1, 2):
        d = root / f"tests-shard-{k}"
        d.mkdir(parents=True)
        sel = [n for n in _UNIVERSE if plan[cs.file_of(n)] == k]
        (d / "universe.txt").write_text("\n".join(sorted(_UNIVERSE)) + "\n")
        (d / "selected.txt").write_text("".join(n + "\n" for n in sel))
        (d / "ran.txt").write_text("".join(n + "\n" for n in sel))
        (d / "meta.json").write_text(json.dumps({
            "shard": k, "shards": 2, "sha": "abc", "exitstatus": 0,
            "plan_digest": cs.plan_digest(plan)}))
    for allow in (False, True):
        problems, summary = cs.verify(root, 2, "abc", allow_selection=allow)
        assert problems == []
        assert "**Full suite**" in "\n".join(summary)


def _meta(d: Path, **change):
    meta = json.loads((d / "meta.json").read_text())
    meta.update(change)
    (d / "meta.json").write_text(json.dumps(meta))


def _drop_first(path: Path):
    lines = path.read_text().splitlines()
    path.write_text("".join(l + "\n" for l in lines[1:]))


def _other_selection(r: Path):
    d = r / "tests-shard-2"
    doc = json.loads((d / "selection.json").read_text())
    doc["files"] = doc["files"][:1]
    text = json.dumps(doc)
    (d / "selection.json").write_text(text)
    _meta(d, selection=cs.hashlib.sha256(text.encode()).hexdigest())


_SELECTED_TAMPER = {
    "a selected test that ran in no shard":
        lambda r: [_drop_first(r / "tests-shard-1" / n)
                   for n in ("selected.txt", "ran.txt")],
    "a test outside the selection ran":
        lambda r: [(r / "tests-shard-1" / n).write_text(
            (r / "tests-shard-1" / n).read_text() + "tests/test_f.py::test_0\n")
            for n in ("selected.txt", "ran.txt")],
    "the shards ran different selections": _other_selection,
    "a selection.json that does not match its digest":
        lambda r: (r / "tests-shard-1" / "selection.json").write_text("{}"),
    "an idle report inside the active shards":
        lambda r: _meta(r / "tests-shard-3", shard=2) or _meta(
            r / "tests-shard-2", shard=3),
    "an idle report that lists tests":
        lambda r: (r / "tests-shard-3" / "ran.txt").write_text(
            "tests/test_a.py::test_0\n"),
    "every collecting shard is missing":
        lambda r: [shutil.rmtree(r / f"tests-shard-{k}") for k in (1, 2)],
    "a selected shard that failed":
        lambda r: _meta(r / "tests-shard-1", exitstatus=1),
}


@pytest.mark.parametrize("case", sorted(_SELECTED_TAMPER))
def test_an_incomplete_selected_run_fails(tmp_path, case):
    root = _selected_reports(tmp_path / "r")
    _SELECTED_TAMPER[case](root)
    problems, _ = cs.verify(root, 3, "abc", allow_selection=True)
    assert problems, f"{case}: verify passed"


def test_a_selection_fails_where_the_full_suite_is_required(tmp_path):
    root = _selected_reports(tmp_path / "r")
    problems, _ = cs.verify(root, 3, "abc")
    assert any("full suite is required" in p for p in problems), problems
    cli = subprocess.run(
        [sys.executable, str(CI_DIR / "ci_shards.py"), "verify", str(root),
         "--shards", "3", "--sha", "abc", "--event", "push"],
        capture_output=True, text=True,
        env={**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""})
    assert cli.returncode == 1
    ok = subprocess.run(
        [sys.executable, str(CI_DIR / "ci_shards.py"), "verify", str(root),
         "--shards", "3", "--sha", "abc", "--event", "pull_request"],
        capture_output=True, text=True,
        env={**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""})
    assert ok.returncode == 0, ok.stdout + ok.stderr


def test_an_idle_report_is_refused_for_a_shard_with_work(tmp_path):
    sel = _selection(tmp_path / "sel", active=2)
    assert cs.write_idle_report(tmp_path / "o1", 2, 3, sel, "abc")
    assert not (tmp_path / "o1").exists()
    full = tmp_path / "full.json"
    full.write_text(json.dumps({"mode": "full", "reason": "x", "files": []}))
    assert cs.write_idle_report(tmp_path / "o2", 3, 3, full, "abc")
    assert cs.write_idle_report(tmp_path / "o3", 3, 3, sel, "abc") == []


def test_the_durations_command_refuses_a_selected_run(tmp_path):
    root = _selected_reports(tmp_path / "r")
    problems, _ = cs.verify(root, 3)
    assert problems


# --------------------------------------------------------------------------
# the plugin, driven through pytest itself
# --------------------------------------------------------------------------

def _suite(root: Path) -> Path:
    root.mkdir()
    for i in range(5):
        (root / f"test_f{i}.py").write_text(
            "import pytest\n"
            "@pytest.mark.parametrize('x', [1, 2])\n"
            "def test_a(x):\n    pass\n")
    return root


def _run_shard(tree: Path, k: int, n: int, report: Path, select: Path):
    env = {**os.environ, "GITHUB_SHA": "abc",
           "PYTHONPATH": str(CI_DIR),
           "PYTEST_ADDOPTS": f"-p shard_plugin --shard={k}/{n} "
                             f"--shard-report={report} "
                             f"--shard-select={select}"}
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=120)


def _write_selection(path: Path, files, active: int) -> Path:
    path.write_text(json.dumps({"mode": "selected", "reason": "t",
                                "files": files, "active": active,
                                "shards": 3, "changed": []}))
    return path


def test_selected_shards_run_the_selection_once(tmp_path):
    tree = _suite(tmp_path / "suite")
    sel = _write_selection(tmp_path / "selection.json",
                           ["test_f0.py", "test_f1.py", "test_f2.py"], 2)
    reports = tmp_path / "reports"
    for k in (1, 2):
        proc = _run_shard(tree, k, 3, reports / f"tests-shard-{k}", sel)
        assert proc.returncode == 0, proc.stdout + proc.stderr
    assert cs.write_idle_report(reports / "tests-shard-3", 3, 3, sel,
                                "abc") == []
    problems, summary = cs.verify(reports, 3, "abc", allow_selection=True)
    assert problems == [], problems
    assert "6 of 10 collected tests" in "\n".join(summary)
    universe = (reports / "tests-shard-1" / "universe.txt").read_text()
    assert universe.count("\n") == 10, "the universe is the whole suite"


def test_a_selected_shard_left_without_tests_passes_and_says_so(tmp_path):
    tree = _suite(tmp_path / "suite")
    sel = _write_selection(tmp_path / "selection.json", ["test_f0.py"], 2)
    report = tmp_path / "reports" / "tests-shard-2"
    proc = _run_shard(tree, 2, 3, report, sel)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    meta = json.loads((report / "meta.json").read_text())
    assert meta["empty"] is True and meta["exitstatus"] == 0
    assert (report / "selected.txt").read_text() == ""


def test_a_missing_selection_file_runs_the_full_suite(tmp_path):
    tree = _suite(tmp_path / "suite")
    report = tmp_path / "reports" / "tests-shard-1"
    proc = _run_shard(tree, 1, 1, report, tmp_path / "absent.json")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    meta = json.loads((report / "meta.json").read_text())
    assert meta["selection"] == ""
    assert (report / "selected.txt").read_text().count("\n") == 10


def test_a_malformed_selection_file_is_a_usage_error(tmp_path):
    tree = _suite(tmp_path / "suite")
    bad = tmp_path / "selection.json"
    bad.write_text('{"mode": "selected"}')
    proc = _run_shard(tree, 1, 2, tmp_path / "r", bad)
    assert proc.returncode != 0


# --------------------------------------------------------------------------
# the workflow
# --------------------------------------------------------------------------

def _jobs() -> dict:
    return yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml")
                          .read_text(encoding="utf-8"))["jobs"]


def _step(job: dict, part: str) -> dict:
    hits = [s for s in job["steps"] if part in s.get("name", "")]
    assert len(hits) == 1, [s.get("name") for s in job["steps"]]
    return hits[0]


def test_only_a_pull_request_selects_and_with_the_base_s_selector():
    shard = _jobs()["test-shard"]
    select = _step(shard, "Select the tests")
    assert select["id"] == "select"
    assert select["if"].replace(" ", "") == \
        "${{github.event_name=='pull_request'&&!startsWith(github.head_ref,'batch/')}}"
    run = select["run"]
    assert "git show HEAD^1:.github/ci/select_tests.py" in run
    assert "git show HEAD^1:.github/ci/ci_shards.py" in run
    assert "--base HEAD^1 --head HEAD" in run
    assert "--out test-selection/selection.json" in run
    # a selector that fails leaves no selection behind: the full suite runs
    assert "rm -f test-selection/selection.json" in run
    names = [s.get("name", "") for s in shard["steps"]]
    assert names.index(select["name"]) == 1, names   # right after checkout


def test_an_idle_shard_skips_the_setup_and_writes_its_report():
    shard = _jobs()["test-shard"]
    idle = "${{steps.select.outputs.idle!='true'}}"
    for part in ("Set up Python", "Install package", "Install xtb",
                 "Run fast test suite"):
        assert _step(shard, part)["if"].replace(" ", "") == idle, part
    report = _step(shard, "Report an idle shard")
    assert report["if"].replace(" ", "") == \
        "${{steps.select.outputs.idle=='true'}}"
    assert "ci_shards.py idle" in report["run"]
    assert "--out shard-report" in report["run"]
    addopts = _step(shard, "Run fast test suite")["env"]["PYTEST_ADDOPTS"]
    assert "--shard-select=test-selection/selection.json" in addopts
    upload = _step(shard, "Keep the shard's report")
    assert upload["if"].replace(" ", "") == "${{always()}}"


def test_the_required_check_allows_a_selection_only_on_a_pull_request():
    verify = _step(_jobs()["test"], "exactly once")
    assert '--event "$EVENT"' in verify["run"]
    assert verify["env"]["EVENT"].replace(" ", "") == (
        "${{github.event_name=='pull_request'&&startsWith(github.head_ref,'batch/')"
        "&&'batch_pull_request'||github.event_name}}")
    cov = _step(_jobs()["coverage"], "measured every collected test")
    assert "--event" not in cov["run"]


def test_a_batch_pull_request_runs_and_requires_the_full_suite(tmp_path):
    """A batch/* pull request is the only test of the combination it merges:
    the selection step does not run there, and the verify step is given an
    event under which a selection fails."""
    shard = _jobs()["test-shard"]
    assert "!startsWith(github.head_ref,'batch/')" in \
        _step(shard, "Select the tests")["if"].replace(" ", "")
    env = _step(_jobs()["test"], "exactly once")["env"]["EVENT"].replace(" ", "")
    assert "startsWith(github.head_ref,'batch/')&&'batch_pull_request'" in env
    # and under that event name a selected run fails the required check
    root = _selected_reports(tmp_path / "r")
    cli = subprocess.run(
        [sys.executable, str(CI_DIR / "ci_shards.py"), "verify", str(root),
         "--shards", "3", "--sha", "abc", "--event", "batch_pull_request"],
        capture_output=True, text=True,
        env={**child_env(tmp_path), "GITHUB_STEP_SUMMARY": ""})
    assert cli.returncode == 1, cli.stdout + cli.stderr
    assert "full suite is required" in cli.stdout, cli.stdout

