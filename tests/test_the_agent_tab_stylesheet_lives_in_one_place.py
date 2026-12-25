"""The agent tab's stylesheet is defined once, in ``agent_tab/style.py``, and
the old path ``delfin.dashboard.tab_agent._AGENT_CSS`` still reaches it.

Other pages read the stylesheet through the old path (the live tab, the swarm
tab's palette check, a dozen layout tests); a move that left a second copy in
``tab_agent`` would let the two drift, and a move that dropped the re-import
would break those readers at import.
"""

from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def test_the_old_path_is_the_same_object():
    from delfin.dashboard import tab_agent
    from delfin.dashboard.agent_tab import style

    assert tab_agent._AGENT_CSS is style._AGENT_CSS
    assert style._AGENT_CSS.startswith("<style>")
    assert style._AGENT_CSS.rstrip().endswith("</style>")


def _assigns_css(path: Path) -> bool:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return any(isinstance(node, ast.Assign)
               and any(getattr(t, "id", None) == "_AGENT_CSS" for t in node.targets)
               for node in tree.body)


def test_the_stylesheet_is_defined_in_one_module_only():
    defining = [p.relative_to(REPO).as_posix()
                for p in sorted((REPO / "delfin" / "dashboard").rglob("*.py"))
                if _assigns_css(p)]
    assert defining == ["delfin/dashboard/agent_tab/style.py"], defining


def test_the_style_module_does_not_import_the_tab():
    """The import runs one way: tab_agent -> style, never back."""
    tree = ast.parse((REPO / "delfin/dashboard/agent_tab/style.py")
                     .read_text(encoding="utf-8"))
    imported = [n.module or "" for n in ast.walk(tree)
                if isinstance(n, ast.ImportFrom)]
    imported += [a.name for n in ast.walk(tree) if isinstance(n, ast.Import)
                 for a in n.names]
    assert not [m for m in imported if "tab_agent" in m], imported
