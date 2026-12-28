"""M1: a program whose flags cannot be walked is an error, not zero flags.

``product.cli_names`` walks every ``[project.scripts]`` entry point by
replacing ``argparse``'s ``parse_known_args`` with a capture.  A program that
failed to import, timed out or crashed was swallowed by
``except BaseException: out.setdefault(prog, [])`` — so its flags vanished
from the M1 denominator and the coverage percentage went UP over a smaller
total, with no signal anywhere.

Driven through the command-line verb ``python -m scripts.docs_measure
deterministic`` (M1 is its product-coverage measure), with a tree holding one
unimportable entry point next to one good program and a clean twin.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _tree(tmp_path: Path, broken: bool) -> Path:
    scripts = 'delfin="delfin.cli:main"\ngood-prog="argparse_entry:main"\n'
    if broken:
        scripts += 'broken-prog="nonexistent_module_xyz:main"\n'
    files = {
        "README.md": "# R\n\nA small page.\n",
        "docs/USER_MANUAL.md": (
            "# Manual\n\n## A. CLI\n\n`delfin` `good-prog`\n\n"
            "## B. CONTROL.txt Reference\n\n`K`\n\n"
            "## C. Dashboard\n\n`Settings`\n\n"
            "## D. Settings\n\n`a.b`\n\n"
            "## E. AI Agents\n\n`/stop`\n"),
        "docs/SETTINGS_AND_SETUP.md": "# S\n",
        "docs/RETRY_LOGIC.md": "# R\n",
        "docs/methodology.md": "# M\n",
        "pyproject.toml": f'[project]\nname="x"\nversion="0"\n[project.scripts]\n{scripts}',
        "argparse_entry.py": ("import argparse\n"
                              "def main():\n"
                              "    p = argparse.ArgumentParser()\n"
                              "    p.add_argument('--good-flag')\n"
                              "    p.parse_known_args()\n"),
        "delfin/__init__.py": "",
        "delfin/cli.py": ("import argparse\n"
                          "def main(argv=None):\n"
                          "    ap = argparse.ArgumentParser()\n"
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
        "website/index.html": "<html><body></body></html>",
        "website/content.js": "var a = 1;\n",
    }
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return tmp_path


def _deterministic(tree: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    return subprocess.run(
        [sys.executable, "-m", "scripts.docs_measure", "deterministic"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=300)


def test_an_entry_point_that_cannot_be_walked_is_an_error_not_zero_flags(tmp_path):
    tree = _tree(tmp_path, broken=True)
    res = _deterministic(tree)
    assert res.returncode != 0, res.stdout + res.stderr
    out = res.stdout + res.stderr
    assert "broken-prog" in out, out
    assert "nonexistent_module_xyz" in out or "ModuleNotFoundError" in out, out


def test_the_clean_twin_walks_every_program(tmp_path):
    tree = _tree(tmp_path, broken=False)
    res = _deterministic(tree)
    assert res.returncode == 0, res.stdout + res.stderr
    data = json.loads(res.stdout)
    assert "cli" in data["M1_percent"], data["M1_percent"]


def test_a_walk_report_without_its_failure_line_is_refused(tmp_path, monkeypatch):
    # Fail closed: a child that printed a names table but no @@FAIL@@ line
    # cannot prove nothing failed, so cli_names refuses instead of trusting it.
    from scripts.docs_measure import product

    tree = _tree(tmp_path, broken=False)
    real_run = subprocess.run

    def fake_run(cmd, *args, **kwargs):
        if isinstance(cmd, list) and "-c" in cmd and any("@@CLI@@" in str(c) for c in cmd):
            return subprocess.CompletedProcess(cmd, 0, stdout='@@CLI@@{"delfin": []}\n',
                                               stderr="")
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(product.subprocess, "run", fake_run)
    try:
        product.cli_names(tree)
    except RuntimeError as exc:
        assert "no failure report" in str(exc), str(exc)
    else:
        raise AssertionError("cli_names accepted a walk report with no @@FAIL@@ line")
