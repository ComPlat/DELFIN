"""W4: one asset is one count, whatever its query string.

An external asset URL that carries a cache-busting query (or fragment) is an
external load and nothing else.  ``webtext.first_load`` stripped ``?query``
from every URL for the local set but then subtracted only the unstripped
external strings, so the stripped external URL survived in ``local`` and
inflated ``local_files`` (and ``bytes``) by one per CDN asset.

Driven through the command-line verb the documentation harness ships
(``python -m scripts.docs_measure deterministic``), which prints W4, plus a
clean twin whose assets carry no query string.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _tree(tmp_path: Path, page_html: str) -> Path:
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
        "pyproject.toml": ('[project]\nname="x"\nversion="0"\n'
                           '[project.scripts]\ndelfin="delfin.cli:main"\n'),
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
        "website/index.html": page_html,
        "website/app.js": "console.log(1);\n",
        "website/styles.css": "body { margin: 0; }\n",
    }
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return tmp_path


def _w4(tree: Path) -> dict:
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    res = subprocess.run(
        [sys.executable, "-m", "scripts.docs_measure", "deterministic"],
        cwd=tree, env=env, capture_output=True, text=True, timeout=180)
    assert res.returncode == 0, res.stderr[-2000:]
    return json.loads(res.stdout)["W4_static_first_load"]


def test_a_query_string_on_an_external_asset_is_not_also_a_local_file(tmp_path):
    tree = _tree(tmp_path, (
        '<html><body>'
        '<link rel="stylesheet" href="https://cdn.example/x.css?v=2">'
        '<script src="//cdn.example/y.js#x" defer></script>'
        '<link rel="stylesheet" href="app.js?v=1">'
        '<script src="app.js" defer></script>'
        '<link rel="stylesheet" href="styles.css#part">'
        '</body></html>'))
    w4 = _w4(tree)
    assert w4["external_loads"] == 2, w4
    # index.html + app.js + styles.css: one count per local asset, the CDN
    # URLs are not local files whatever their query string.
    assert w4["local_files"] == 3, w4
    assert w4["bytes"] == (
        (tree / "website" / "index.html").stat().st_size
        + (tree / "website" / "app.js").stat().st_size
        + (tree / "website" / "styles.css").stat().st_size), w4
    assert w4["external"] == ["//cdn.example/y.js#x",
                              "https://cdn.example/x.css?v=2"], w4


def test_the_clean_twin_with_no_query_string_measures_the_same(tmp_path):
    tree = _tree(tmp_path, (
        '<html><body>'
        '<link rel="stylesheet" href="app.js">'
        '<script src="app.js" defer></script>'
        '<link rel="stylesheet" href="styles.css">'
        '</body></html>'))
    w4 = _w4(tree)
    assert w4["external_loads"] == 0, w4
    assert w4["local_files"] == 3, w4
