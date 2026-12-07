"""Every caller of the drop-closing helper keeps the rule it states.

``delfin.dashboard.widget_lifecycle.close_dropped`` closes rows a list built
for itself. A widget a cache still holds -- a row a panel hands out again, a
separator kept for the next render -- must not be in what a caller passes as
dropped, or the next render hands a closed widget to the page and ipywidgets
raises ``'NoneType' object has no attribute 'comm_id'``.

Review of 2026-12-07 found the agent tab breaking that twice, in the two places
where the dropped list is *derived* rather than built. So this is the rule as
an invariant over the code, not only over those two sites: every module that
fills a box through ``replace_children`` or calls ``close_dropped`` directly is
listed here with the reason it is safe. A new caller that is not listed is a
finding, and so is a listed one that no longer calls the helper -- the list
cannot go stale without that failing.

The runtime half of the rule (a cached row keeps its comm across a swap) is
driven in test_a_cached_dashboard_row_is_never_closed_by_a_swap.py.
"""

from __future__ import annotations

import ast
import pathlib

DASHBOARD = pathlib.Path(__file__).resolve().parents[1] / "delfin" / "dashboard"

#: module -> why its dropped widgets are its own.
CALLERS = {
    # The one implementation.
    "widget_lifecycle.py": "defines the helper",
    # Boxes whose rows are built per render and never cached elsewhere.
    "tab_help.py": "key-reference rows are built per search and held nowhere",
    "tab_settings.py": "status rows are built per read and held nowhere",
    "tab_swarm.py": "board and wait rows are built per refresh",
    "tab_calculations_browser.py": "the TS/GOAT panel is emptied before a new run",
    "tab_literature.py": "search result rows are built per search",
    "tab_remote_archive.py": "the table column row is rebuilt from the listing",
    "dashboards_menu.py": "one row per listed dashboard, built per render",
    "header_keysearch.py": "the card and the dropdown are built per keystroke",
    # Rows a cache holds: these assign their children and close only in their
    # own pop loop (branch_panel.forget_hidden_rows, agent_sessions.RunningPanel).
    "branch_panel.py": "rows are cached per ref and closed in _forget_hidden_rows",
    "agent_sessions.py": "rows are cached and closed in RunningPanel's pop loop",
}


def _callers() -> dict[str, str]:
    """Which dashboard modules call the helper, read from the source."""
    found = {}
    for path in sorted(DASHBOARD.glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        calls = False
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            name = getattr(node.func, "id", None) or getattr(node.func, "attr", None)
            if name in ("replace_children", "close_dropped"):
                calls = True
                break
        if calls:
            found[path.name] = path.name
    return found


def test_every_module_that_closes_what_it_drops_is_a_known_caller():
    found = _callers()
    unknown = sorted(set(found) - set(CALLERS))
    assert not unknown, (
        "these modules fill a box through widget_lifecycle and are not listed "
        f"here: {unknown}. Say why the dropped widgets are the box's own (or "
        "assign the children instead, if a cache holds them)")


def test_no_listed_caller_has_stopped_calling_the_helper():
    found = _callers()
    gone = sorted(set(CALLERS) - set(found) - {"widget_lifecycle.py"})
    assert not gone, (
        f"listed as a caller but no longer calls the helper: {gone}. Drop the "
        "row from CALLERS rather than widening the list")


def test_the_helper_still_closes_only_what_it_says():
    """Control: the rule is a licence for containers, not a general no-op.
    A widget the caller built and dropped is still closed, Layout and Style
    with it -- otherwise the helper could be disabled and the tests above
    (which only read the source) would still pass."""
    import pytest

    pytest.importorskip("ipywidgets")
    import ipywidgets as widgets

    from delfin.dashboard.widget_lifecycle import close_dropped, _subtree

    label = widgets.HTML("x")
    row = widgets.HBox([label])
    parts = list(_subtree(row))
    # The row itself, its label, and the Layout and Style widgets of both.
    assert {type(w).__name__ for w in parts} >= {"HBox", "HTML", "Layout"}
    assert {id(w.layout) for w in (row, label)} <= {id(w) for w in parts}

    closed = close_dropped([row], [])
    assert closed == len(parts), f"{closed} of {len(parts)} parts were closed"
    assert all(w.comm is None for w in parts)
