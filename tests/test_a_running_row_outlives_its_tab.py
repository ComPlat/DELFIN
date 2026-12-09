"""A row the session list does not show right now is not a row it may close.

The one session list shows every session once: a session open in this
dashboard is shown as the open session, and ``RunningPanel.ordered()``
leaves its row out -- but that row is still cached in ``_rows`` and is
the one the panel shows again when the tab is closed. Closing it with the
rest of the list left a closed (dead) widget in that cache: the next
render raised ``'NoneType' object has no attribute 'comm_id'`` from
ipywidgets (measured through ``create_tab`` on the branch's base).

The same holds for the one "Headless runs" separator the panel builds
once and reuses: the first empty listing closed it.

Both are measured here through the tab's own entry point
(``agent_sessions.create_tab``) and through the widgets it hands out.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets  # noqa: E402

from delfin.dashboard import agent_sessions as AS  # noqa: E402

SID = "0123456789abcdef0123456789abcdef"
HEADLESS_SID = "fedcba9876543210fedcba9876543210"


def _summary(sid: str, title: str, workspace: str = "/w") -> dict:
    return {"sessionId": sid, "name": title, "title": title,
            "workspace": workspace, "host": "dashboard", "keep": True,
            "state": "running", "model": "m", "pending": 0,
            "createdAt": 0, "lastActivity": 0}


class _Client:
    """The ``live_sessions.LiveClient`` surface the tab uses, standing in
    for the service: one listing, an attach reply, an unsubscribe."""

    def __init__(self, sessions: list) -> None:
        self._sessions = sessions

    def attach(self, sid, turns=0):
        return {"session": {"sessionId": sid}, "state": "running", "pending": [],
                "events": [], "summary": dict(self._sessions[0])}

    def subscribe(self, fn):
        return lambda: None

    def sessions(self):
        return {"sessions": [dict(s) for s in self._sessions]}

    def choices(self, sid, what):
        return {}

    def __getattr__(self, name):
        return lambda *a, **k: {}


def _tab(sessions: list):
    """A real agent tab on a stand-in service holding *sessions*."""
    from delfin.dashboard.context import DashboardContext

    ctx = DashboardContext()
    ctx.agent_workspace = "/w"
    ctx.run_js = lambda *a, **k: None
    client = _Client(sessions)
    _widget, refs = AS.create_tab(ctx, service=lambda: client, start_in="service")
    panel = refs["running_panel"]
    panel.running.load(client.sessions())
    panel.render()
    return refs, panel


# -- a row left out of the list while its session is open here ---------------

def test_a_running_row_is_alive_again_once_its_tab_is_closed():
    """The click opens the session here (its row leaves the list), the x
    closes it (the row comes back): it must never have been closed."""
    refs, panel = _tab([_summary(SID, "scan-a")])
    row = panel._rows[SID]["box"]
    assert row.comm is not None, "the row is listed to begin with"

    rec = refs["open_from_list"](SID)
    assert rec is not None, "the row's click opened the session"
    # Left out of the list while open, but not closed: the panel keeps it.
    assert row.comm is not None, "the open session's row is left out, not closed"

    refs["close"](rec["key"], "end")
    assert row.comm is not None, "the row is alive after the tab was closed"
    assert SID in panel._rows
    displayed = [w for w in refs["list_box"].children if w is row]
    assert displayed, "the row is displayed again in the session list"


def test_the_control_a_row_that_stays_listed_stays_open():
    """Control: a redraw that keeps the row closed nothing."""
    refs, panel = _tab([_summary(SID, "scan-a")])
    row = panel._rows[SID]["box"]
    for _ in range(3):
        panel.render()
    assert row.comm is not None
    assert any(w is row for w in refs["list_box"].children)


# -- the one separator the headless group is built around --------------------

def test_the_headless_separator_survives_the_group_emptying_and_refilling():
    refs, panel = _tab([_summary(HEADLESS_SID, "swarm run",
                                "/proj/.delfin/worktrees/wt-1")])
    head = panel._headless_row
    assert head.comm is not None

    panel.running.load({"sessions": []})
    panel.render()
    assert head.comm is not None, "an empty group does not close the separator"

    panel.running.load({"sessions": [_summary(HEADLESS_SID, "swarm run",
                                             "/proj/.delfin/worktrees/wt-1")]})
    panel.render()                       # raised AttributeError on the base
    assert head.comm is not None
    assert any(w is head for w in panel.list_box.children), \
        "the separator is shown again above the refilled group"


# -- every row a cache holds is open ----------------------------------------

def test_no_cache_holds_a_closed_row_after_a_redraw():
    """The invariant behind both defects, over the caches that hand rows
    out again: whatever a redraw closes must be out of every cache."""
    from delfin.dashboard.branch_panel import BranchPanel

    refs, panel = _tab([_summary(SID, "scan-a"),
                        _summary(HEADLESS_SID, "swarm run",
                                 "/proj/.delfin/worktrees/wt-1")])
    branch = BranchPanel("", synchronous=True,
                         start=lambda *a, **k: (False, "", None),
                         close=lambda *a, **k: None)
    branch._all = []
    branch.render_rows()
    for _ in range(2):
        panel.render()
        branch.render_rows()
    for sid, row in panel._rows.items():
        assert row["box"].comm is not None, f"RunningPanel cached a closed row: {sid}"
    for ref, (_key, row) in branch._rows.items():
        assert row.box.comm is not None, f"BranchPanel cached a closed row: {ref}"


def test_the_panels_rows_are_the_widgets_the_list_shows():
    """The rows of the list and the rows of the cache are the same objects
    -- so the list cannot treat them as its own to close."""
    refs, panel = _tab([_summary(SID, "scan-a")])
    row = panel._rows[SID]["box"]
    assert isinstance(row, widgets.Widget)
    assert any(w is row for w in refs["list_box"].children)
    assert [r["box"] for r in panel.ordered()] == [row]
