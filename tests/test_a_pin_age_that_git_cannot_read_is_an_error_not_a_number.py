"""W3 pin age: a pin whose commit git cannot read is an error, never a number.

links.pins() read a pin's commit date with ``git show -s --format=%ct`` and
returned 0 when git printed nothing, so an unreadable pin scored as a
number instead of failing with a named reason (measured on base: the sha
lands as -1, and a pin-less tree reports pin_age_days 0 -- either way the
unreadable revision leaves no trace). Driven through the product entry
point: ``python -m scripts.docs_measure deterministic`` on a tree whose
website pins a revision the repository does not hold.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_GIT_ENV = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
            "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
            "HOME": None, "PATH": "/usr/bin:/bin"}  # HOME set per call below

FAKE_SHA = "0123456789abcdef0123456789abcdef01234567"


def _tree(tmp_path: Path, pin: str) -> Path:
    """The minimal tree the deterministic verb walks, with one website pin."""
    scripts = 'delfin="delfin.cli:main"\n'
    files = {
        "README.md": "# R\n\nA small page.\n",
        "docs/USER_MANUAL.md": (
            "# Manual\n\n## A. CLI\n\n`delfin`\n\n"
            "## B. CONTROL.txt Reference\n\n`K`\n\n"
            "## C. Dashboard\n\n`Settings`\n\n"
            "## D. Settings\n\n`a.b`\n\n"
            "## E. AI Agents\n\n`/stop`\n"),
        "docs/SETTINGS_AND_SETUP.md": "# S\n",
        "docs/RETRY_LOGIC.md": "# R\n",
        "docs/methodology.md": "# M\n",
        "pyproject.toml": f'[project]\nname="x"\nversion="0"\n[project.scripts]\n{scripts}',
        "delfin/__init__.py": "",
        "delfin/cli.py": ("import argparse\n"
                          "def main(argv=None):\n"
                          "    ap = argparse.ArgumentParser()\n"
                          "    p = ap.add_argument\n"
                          "    p('--pal')\n"
                          "    ap.parse_known_args(argv)\n"),
        "delfin/define.py": 'TEMPLATE = """K = 1\\n"""\nNEW_TEMPLATE_READY = False\n',
        "delfin/user_settings.py": "DEFAULT_SETTINGS = {'a': {'b': 1}}\n",
        "delfin/dashboard/__init__.py": "TABS = [{'id': 't', 'title': 'T', 'default_order': 1}]\n",
        "delfin/dashboard/tab_registry.py": "_BUILTIN_DYNAMIC_TABS = ['delfin.dashboard.tab_agent']\n",
        "delfin/dashboard/tab_agent.py": "_SLASH_COMMANDS = (\n '/stop',\n)\n",
        "delfin/agent/__init__.py": "",
        "delfin/agent/repl_commands.py": ("BUILTINS = {'/stop': 'x'}\n"
                                          "import os\n"
                                          "AGENT_HOME = os.environ.get('DELFIN_AGENT_HOME', '')\n"),
        "website/index.html": (f'<html><body><a href="https://github.com/ComPlat/DELFIN'
                               f'/blob/{pin}/README.md">src</a></body></html>\n'),
    }
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return tmp_path


def _git(repo: Path, *args: str) -> str:
    env = {**_GIT_ENV, "HOME": str(repo)}
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True, env=env).stdout.strip()


def _deterministic(tree: Path) -> subprocess.CompletedProcess:
    env = {**os.environ, "PYTHONPATH": str(ROOT), "HOME": str(tree)}
    return subprocess.run(
        [sys.executable, "-m", "scripts.docs_measure", "deterministic"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=300)


def test_a_pin_whose_commit_git_cannot_read_fails_with_a_named_reason(tmp_path):
    # Red on base: the unreadable sha scored as a number (measured: -1) and
    # the verb exited 0 with no reason anywhere.
    tree = _tree(tmp_path / "repo", FAKE_SHA)
    _git(tree, "init", "-q")
    _git(tree, "add", "-A")
    _git(tree, "commit", "-qm", "one")
    res = _deterministic(tree)
    assert res.returncode != 0, res.stdout + res.stderr
    out = res.stdout + res.stderr
    assert FAKE_SHA in out, out
    assert re.search(r"pin age", out), out


def test_control_a_pin_to_a_commit_the_repository_holds_still_scores(tmp_path):
    # Green on base AND branch (both score a readable pin; branch reports 0
    # days because HEAD is the pinned commit itself). It asserts the exact
    # W3_pins value so it also kills a mutant on the missing-path guard.
    tree = _tree(tmp_path / "repo", "PLACEHOLDER")
    _git(tree, "init", "-q")
    _git(tree, "add", "-A")
    _git(tree, "commit", "-qm", "one")
    head = _git(tree, "rev-parse", "HEAD")
    (tree / "website" / "index.html").write_text(
        f'<html><body><a href="https://github.com/ComPlat/DELFIN/blob/{head}/README.md">src</a>'
        "</body></html>\n", encoding="utf-8")
    res = _deterministic(tree)
    assert res.returncode == 0, res.stdout + res.stderr
    w3 = json.loads(res.stdout)["W3_pins"]
    assert w3["pins"][head] == 0, w3


def test_a_pinned_path_missing_from_the_tree_is_reported(tmp_path):
    # Green on base AND branch: a readable pin to a path that is not in the
    # tree is reported in pinned_paths_missing_on_this_tree. It pins that
    # field against the guard at links.py:175 -- negating that guard empties
    # the list, which this test fails.
    tree = _tree(tmp_path / "repo", "PLACEHOLDER")
    _git(tree, "init", "-q")
    _git(tree, "add", "-A")
    _git(tree, "commit", "-qm", "one")
    head = _git(tree, "rev-parse", "HEAD")
    (tree / "website" / "index.html").write_text(
        f'<html><body><a href="https://github.com/ComPlat/DELFIN/blob/{head}/docs/ABSENT.md">src</a>'
        "</body></html>\n", encoding="utf-8")
    res = _deterministic(tree)
    assert res.returncode == 0, res.stdout + res.stderr
    w3 = json.loads(res.stdout)["W3_pins"]
    missing = w3["pinned_paths_missing_on_this_tree"]
    assert len(missing) == 1, missing
    assert "docs/ABSENT.md" in missing[0], missing
    assert head[:9] in missing[0], missing