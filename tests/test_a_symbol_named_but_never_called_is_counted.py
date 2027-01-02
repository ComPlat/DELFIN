"""The uncalled census counts what the caller ratchet lets through.

``commit_metrics.reachability`` (the ratchet of
``tests/test_every_capability_has_a_caller.py``) asks whether anything in
``delfin/`` NAMES a module-level function. Each test here builds a tree
whose true answer is known for one shape that question passes -- a name in
a docstring only, a class, a method, a module, a caller under a test
directory, an export of the terminal client -- and for one shape that must
keep counting as a call (a dispatch string, an entry point, an f-string
expression, a decorator's registration).

The last tests run the pull-request check itself
(``.github/ci/effect_check.py --only dead-code``) on a tree large enough to
be a population: a planted unwired function fails it by name, the same
function wired passes.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from delfin.agent import commit_metrics as cm

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / ".github" / "ci" / "effect_check.py"


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    for rel, text in files.items():
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    (tmp_path / "pyproject.toml").touch()
    return tmp_path


def _uncalled(tree: Path) -> set[str]:
    symbols = cm.symbol_definitions(tree)
    hits = cm.code_references(tree, symbols)
    return {key for key, n in hits.items() if n == 0}


USER = "from delfin.agent import {mod}\n\ndef run():\n    return {mod}.{call}\n"


def test_a_name_in_a_docstring_only_is_uncalled(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            '"""Use begin_call() before and end_call() after."""\n'
            "def begin_call():\n    return 1\n\n"
            "def end_call():\n    return 2\n",
        "delfin/agent/user.py":
            '"""The caller wraps its work in begin_call and end_call."""\n'
            "from delfin.agent import feature\n\n"
            "def run():\n    return feature.begin_call()\n",
        "delfin/agent/cli.py": "from delfin.agent import user\nuser.run()\n",
    })
    dead = _uncalled(tree)
    assert "delfin/agent/feature.py::end_call" in dead
    assert "delfin/agent/feature.py::begin_call" not in dead
    # the loose question the ratchet asks passes both: that is the gap
    defs = cm.definitions(tree)
    loose = cm.mentions(tree / "delfin", defs, skip_own_definition=True,
                        repo_root=tree)
    assert loose["end_call"] > 0


def test_a_function_that_only_names_itself_is_uncalled(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            "def walk(n):\n"
            '    """walk calls walk."""\n'
            "    return walk(n - 1) if n else 0\n",
        "delfin/agent/cli.py": "import delfin.agent.feature\n",
    })
    assert "delfin/agent/feature.py::walk" in _uncalled(tree)


def test_a_class_a_method_and_a_module_are_asked_too(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            "class Renderer:\n"
            "    def draw(self):\n        return 1\n"
            "    def unused_mode(self):\n        return 2\n\n"
            "class Orphan:\n    pass\n",
        "delfin/agent/lonely.py": "VALUE = 1\n",
        "delfin/agent/cli.py":
            "from delfin.agent.feature import Renderer\n"
            "print(Renderer().draw())\n",
    })
    dead = _uncalled(tree)
    assert "delfin/agent/feature.py::Orphan" in dead
    assert "delfin/agent/feature.py::Renderer.unused_mode" in dead
    assert "delfin/agent/lonely.py::<module>" in dead
    assert "delfin/agent/feature.py::Renderer" not in dead
    assert "delfin/agent/feature.py::Renderer.draw" not in dead
    assert "delfin/agent/feature.py::<module>" not in dead


def test_a_method_of_a_class_with_a_base_is_not_asked(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            "import ast\n\n"
            "class Visitor(ast.NodeVisitor):\n"
            "    def visit_Name(self, node):\n        return node\n",
        "delfin/agent/cli.py":
            "from delfin.agent.feature import Visitor\nVisitor()\n",
    })
    assert not {k for k in _uncalled(tree) if "visit_Name" in k}


def test_a_caller_under_a_test_directory_is_no_caller(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py": "def proven_only():\n    return 1\n",
        "delfin/agent/tests/test_feature.py":
            "from delfin.agent.feature import proven_only\n"
            "def test_it():\n    assert proven_only() == 1\n",
        "delfin/agent/cli.py": "import delfin.agent.feature\n",
    })
    assert "delfin/agent/feature.py::proven_only" in _uncalled(tree)


def test_dispatch_strings_entry_points_and_fstrings_are_calls(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            "def _check_credentials():\n    return 1\n\n"
            "def swarm_observe_feed():\n    return 2\n\n"
            "def console_main():\n    return 0\n\n"
            "def shown():\n    return 'x'\n\n"
            "def named_in_yaml():\n    return 3\n\n"
            "def run_as_code(argv):\n    return 4\n",
        "delfin/agent/cli.py":
            "from delfin.agent import feature\n"
            'CHECKS = (("credentials", "_check_credentials"),)\n'
            'METHODS = ["swarm.observe.feed"]\n'
            'print(f"value: {feature.shown()}")\n'
            'CODE = "raise SystemExit(feature.run_as_code([]))"\n',
        "delfin/agent/pack/tasks.yaml": "accept: named_in_yaml\n",
    })
    (tree / "pyproject.toml").write_text(
        '[project.scripts]\nx = "delfin.agent.feature:console_main"\n')
    dead = _uncalled(tree)
    assert not {k for k in dead if k.startswith("delfin/agent/feature.py::")}, dead


def test_an_entry_point_in_pyproject_is_the_only_thing_that_saves_it(tmp_path):
    """The pyproject rule, both ways: without the entry-point line the
    function is uncalled."""
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py": "def console_main():\n    return 0\n",
        "delfin/agent/cli.py": "import delfin.agent.feature\n",
    })
    assert "delfin/agent/feature.py::console_main" in _uncalled(tree)
    (tree / "pyproject.toml").write_text(
        '[project.scripts]\nx = "delfin.agent.feature:console_main"\n')
    assert "delfin/agent/feature.py::console_main" not in _uncalled(tree)


def test_a_registering_decorator_is_taken_as_the_caller(tmp_path):
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py":
            "from dataclasses import dataclass\n"
            "from delfin.agent.registry import tool\n\n"
            "@tool('geometry')\n"
            "def registered():\n    return 1\n\n"
            "@dataclass\n"
            "class Shaped:\n    x: int = 0\n",
        "delfin/agent/registry.py": "def tool(name):\n    return lambda f: f\n",
        "delfin/agent/cli.py": "import delfin.agent.feature\n",
    })
    dead = _uncalled(tree)
    assert "delfin/agent/feature.py::registered" not in cm.symbol_definitions(tree)
    assert "delfin/agent/feature.py::Shaped" in dead     # a plain decorator calls nothing


def test_an_export_of_the_terminal_client_nobody_imports_is_found(tmp_path):
    """The shape of the diff renderer that was built and never wired."""
    tree = _tree(tmp_path, {
        "tui/src/scrollback/writers.ts":
            "export function diffBlock(diff: string) {\n  return diff\n}\n"
            "export function textBlock(text: string) {\n  return text\n}\n"
            "export function helper() {\n  return textBlock('x')\n}\n",
        "tui/src/app.tsx":
            "import { textBlock, helper } from './scrollback/writers'\n"
            "textBlock(helper())\n",
        "tui/src/scrollback/writers.test.ts":
            "import { diffBlock } from './writers'\ndiffBlock('')\n",
    })
    assert cm.unreferenced_exports(tree) == {
        "tui/src/scrollback/writers.ts::diffBlock": 1}


# ---------------------------------------------------------------------------
# The pull-request check on a population
# ---------------------------------------------------------------------------

def _population(tmp_path: Path, extra: str = "", wired: bool = False) -> Path:
    """A tree of 320 wired functions (over the instrument's floor), plus
    *extra* appended to the feature module."""
    names = [f"step_{i:03d}" for i in range(320)]
    body = "".join(f"def {n}():\n    return {i}\n\n" for i, n in enumerate(names))
    calls = "".join(f"    feature.{n}()\n" for n in names)
    if wired:
        calls += "    feature.render_preview()\n"
    tree = _tree(tmp_path, {
        "delfin/agent/feature.py": body + extra,
        "delfin/agent/cli.py":
            "from delfin.agent import feature\n\ndef main():\n" + calls
            + "\nmain()\n",
        "delfin/tools/__init__.py": "",
        "tests/fixtures/uncalled_symbols.txt": "# empty\n",
    })
    (tree / "pyproject.toml").write_text(
        '[project.scripts]\nfixture = "delfin.agent.cli:main"\n')
    return tree


def _script(tree: Path):
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--only", "dead-code", "--range",
         "HEAD..HEAD", "--tree", str(tree)],
        capture_output=True, text=True, timeout=300)


PLANTED = ('def render_preview():\n'
           '    """render_preview draws the preview."""\n'
           '    return "preview"\n')


def test_the_check_fails_a_planted_unwired_function_and_passes_it_wired(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    unwired = _script(_population(tmp_path / "a", PLANTED))
    assert unwired.returncode == 1, unwired.stdout + unwired.stderr
    assert "FAIL: delfin/agent/feature.py: the function render_preview" in unwired.stdout
    wired = _script(_population(tmp_path / "b", PLANTED, wired=True))
    assert wired.returncode == 0, wired.stdout + wired.stderr
    assert "no new symbol without a caller" in wired.stdout


def test_a_listed_symbol_passes_and_a_stale_row_fails(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    row = ("# reached through a name built at run time\n"
           "function\tdelfin/agent/feature.py::render_preview\n")
    listed = _population(tmp_path / "a", PLANTED)
    (listed / "tests/fixtures/uncalled_symbols.txt").write_text(row)
    assert _script(listed).returncode == 0
    stale = _population(tmp_path / "b", PLANTED, wired=True)
    (stale / "tests/fixtures/uncalled_symbols.txt").write_text(row)
    out = _script(stale)
    assert out.returncode == 1 and "called again or gone" in out.stdout


def test_a_new_dead_function_with_a_reasoned_row_still_fails(tmp_path, monkeypatch):
    """The bypass the row count closes: a ledger already at its limit, one
    more dead function and one more row with a reason. Count and rows agree,
    and the check fails on the number of rows.

    The fixture ledger is filled to the product's own limit with rows for
    real dead functions of the fixture tree, so nothing is patched."""
    from delfin.agent import ci_proof_of_effect

    limit = ci_proof_of_effect._UNCALLED_MAX_ROWS
    dead = "".join(f"def idle_{i:03d}():\n    return {i}\n\n" for i in range(limit))
    rows = "".join(f"# recorded before the rule\nfunction\t"
                   f"delfin/agent/feature.py::idle_{i:03d}\n" for i in range(limit))
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    at_limit = _population(tmp_path / "a", dead)
    (at_limit / "tests/fixtures/uncalled_symbols.txt").write_text(rows)
    control = _script(at_limit)
    assert control.returncode == 0, control.stdout + control.stderr
    one_more = _population(tmp_path / "b", dead + PLANTED)
    (one_more / "tests/fixtures/uncalled_symbols.txt").write_text(
        rows + "# reached in a way the scan cannot read, says the author\n"
        "function\tdelfin/agent/feature.py::render_preview\n")
    out = _script(one_more)
    assert out.returncode == 1, out.stdout + out.stderr
    assert f"holds {limit + 1} rows and may hold {limit}" in out.stdout
    assert "newly" not in out.stdout and "called again" not in out.stdout


def test_a_row_without_its_reason_is_refused_not_accepted(tmp_path):
    tree = _population(tmp_path, PLANTED)
    (tree / "tests/fixtures/uncalled_symbols.txt").write_text(
        "function\tdelfin/agent/feature.py::render_preview\n")
    out = _script(tree)
    assert out.returncode == 2 and "no '#' reason line" in out.stdout


def test_a_test_named_module_outside_a_test_directory_is_product_code(tmp_path):
    """``delfin/agent/test_runner.py`` is a product module: the census asks
    it, and a caller in it counts."""
    tree = _tree(tmp_path, {
        "delfin/agent/test_runner.py":
            "from delfin.agent import feature\n\n"
            "def run_all():\n    return feature.used_by_the_runner()\n\n"
            "def orphan_in_the_runner():\n    return 0\n",
        "delfin/agent/feature.py": "def used_by_the_runner():\n    return 1\n",
        "delfin/agent/cli.py":
            "from delfin.agent import test_runner\ntest_runner.run_all()\n",
    })
    dead = _uncalled(tree)
    assert "delfin/agent/test_runner.py::orphan_in_the_runner" in dead
    assert "delfin/agent/feature.py::used_by_the_runner" not in dead


def test_a_tree_that_is_no_population_is_refused_not_passed(tmp_path):
    tree = _tree(tmp_path, {"delfin/agent/feature.py": "def f():\n    return 1\n"})
    out = _script(tree)
    assert out.returncode == 2 and "not measured" in out.stdout


def test_the_ci_step_runs_the_check_on_every_pull_request():
    text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    assert 'python .github/ci/effect_check.py --range "HEAD^1..HEAD"' in text
