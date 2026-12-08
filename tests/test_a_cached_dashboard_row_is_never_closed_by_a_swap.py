"""A row a container only borrows is never closed when that container drops it.

The agent tab's session list and the running panel's own list show the same
widgets. ``RunningPanel._rows`` -- and its one cached "Headless runs"
separator -- hand a widget out on every render, and a session record owns its
sidebar row. A box that *displays* such a row does not own it.

Review of 2026-12-07 found what happens when the two are confused: the list
was filled through ``replace_children``, which closes every row it no longer
shows.

* ``ordered()`` leaves out the sessions open here, so opening a running
  session made the sidebar drop that row -- and close it -- while
  ``RunningPanel._rows`` still cached it. Closing the session put the dead
  row back on the page, and the next ``render()`` raised ``'NoneType' object
  has no attribute 'comm_id'``, hidden by ``render``'s own ``except``.
* the cached separator was closed when the headless group emptied and put
  back, dead, when the group returned.

The first test drives the tab's own entry point (``agent_sessions.create_tab``
and the ``open``/``close`` it hands out); the second drives the panel's own
render. Last is the control: a row a box built itself is still closed.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets  # noqa: E402

from delfin.dashboard import agent_sessions as AS  # noqa: E402
from delfin.dashboard.widget_lifecycle import replace_children  # noqa: E402

NOW = 1_000_000.0
SID = "a" * 16


def _summary(sid: str, name: str, *, workspace: str = "/proj") -> dict:
    return {"sessionId": sid, "name": name, "title": name, "workspace": workspace,
            "model": "m", "state": "running", "pending": 0, "keep": True,
            "createdAt": NOW - 600, "lastActivity": NOW}


def _listing(*summaries: dict) -> dict:
    return {"sessions": [dict(s) for s in summaries]}


class _Build:
    """A stand-in agent tab: a tab widget and the refs the tab expects."""

    def __call__(self, ctx):
        ctx.agent_state = {"active_session_id": "", "chat_messages": [],
                           "streaming": False, "engine": None}
        return widgets.VBox(), {"state": ctx.agent_state,
                                "shutdown": lambda: None}


@pytest.fixture
def tab(tmp_path, monkeypatch):
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    for name in ("launch", "calc", "agent_workspace", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    (tmp_path / "open.json").write_text("[]", encoding="utf-8")
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "launch"))
    monkeypatch.delenv(AS.SESSIONS_ENV, raising=False)

    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           agent_dir=tmp_path / "agent_workspace",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    _widget, refs = AS.create_tab(ctx, build=_Build(), service=False)
    yield refs, tmp_path
    try:
        refs["stop_refresh"]()
    except Exception:
        pass


# -- the row of a session open here -------------------------------------------------

def test_closing_the_tab_of_an_opened_running_session_leaves_its_row_alive(tab):
    """The row leaves the list while the session is open here and comes back
    when the session is closed: it is the panel's, so it stays open."""
    refs, tmp_path = tab
    panel = refs["running_panel"]
    panel.running.load(_listing(_summary(SID, "scan-a")))
    panel.render()
    row = panel._rows[SID]["box"]
    assert row in refs["list_box"].children and row.comm is not None

    # The person opens it from the list: the session is open here now, so the
    # service's row of it leaves the list (it is shown as the open one).
    rec = refs["open"](str(tmp_path / "launch"), SID, in_kernel=True)
    assert rec is not None, "the session did not open"
    assert row not in refs["list_box"].children, "the open session is shown once"
    assert row.comm is not None, ("the list closed a row its cache still holds; "
                                 "the next render puts a dead widget back")

    # And closing it puts the row back, alive and displayed.
    refs["close"](rec["key"])
    panel.render()
    assert row in refs["list_box"].children
    assert row.comm is not None


# -- the cached separator above the headless group -----------------------------------

def test_the_headless_separator_survives_its_group_emptying(tab):
    """The separator is cached across renders: it is dropped when the group is
    empty and reused when the group comes back."""
    refs, _tmp_path = tab
    panel = refs["running_panel"]
    own = _summary("c" * 16, "mine")
    headless = _summary("b" * 16, "swarm",
                        workspace="/proj/.delfin/worktrees/wt-1")
    panel.running.load(_listing(own, headless))
    panel.render()
    head = next(w for w in panel.list_box.children
                if "Headless runs" in str(getattr(w, "value", "")))
    assert head.comm is not None

    panel.running.load(_listing(own))                 # the group empties
    panel.render()
    assert head not in panel.list_box.children
    panel.running.load(_listing(own, headless))       # and comes back
    panel.render()
    assert head in panel.list_box.children
    assert head.comm is not None, ("the cached separator was closed while its "
                                   "group was empty; render put a dead one back")


# -- the cache closes its own row, exactly once --------------------------------------

def test_a_forgotten_row_is_closed_by_the_panel_that_owned_it(tab):
    """Not closing at all would be the leak this package exists to stop: the
    panel's pop loop closes the row when the service drops the session."""
    refs, _tmp_path = tab
    panel = refs["running_panel"]
    panel.running.load(_listing(_summary(SID, "scan-a")))
    panel.render()
    row = panel._rows[SID]["box"]
    assert row.comm is not None

    panel.running.load({"sessions": []})
    panel.render()
    assert panel._rows == {} and SID not in panel.buttons
    assert row.comm is None, "the forgotten row is never closed: it leaks"


# -- the control on the helper's contract -------------------------------------------

def test_a_row_the_container_built_itself_is_still_closed():
    """Control: the rule is about rows owned elsewhere. A row the container
    built and drops is closed with its Layout and Style, so routing a rebuild
    through the helper still closes what it alone owned."""
    label = widgets.HTML("x")
    row = widgets.HBox([label])
    box = widgets.VBox([row])

    replace_children(box, (widgets.HTML("new"),))
    assert row.comm is None and label.comm is None
    assert row.layout.comm is None and label.style.comm is None


# -- a woken record's row is closed once the session stands in its place ----------

def test_waking_a_not_running_row_closes_the_row_it_replaces(tmp_path, monkeypatch):
    """A not-running record (``open_dormant``) is replaced, on a click, by the
    session loaded from its record (``_wake``). The old record is then gone
    for good, so its sidebar row is closed with it -- as every other path that
    drops a record does (``_forget_row``). Before, the woken row stayed open
    in the kernel, one per wake, and was sent again on every page reload."""
    import json

    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    for name in ("launch", "calc", "agent_workspace", "archive", "office"):
        (tmp_path / name).mkdir()
    # Two remembered sessions: the one in front is loaded at start, the
    # other comes back as a not-running row.
    sid, front = "d" * 16, "e" * 16
    opened = tmp_path / "open.json"
    opened.write_text(json.dumps({"sessions": [
        {"session_id": sid, "workspace": str(tmp_path / "launch")},
        {"session_id": front, "workspace": str(tmp_path / "launch"),
         "front": True}]}), encoding="utf-8")
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", opened)
    monkeypatch.setattr(AS, "_saved_session",
                        lambda s: {"title": "saved run",
                                   "workspace": str(tmp_path / "launch")}
                        if s in (sid, front) else None)
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "launch"))
    monkeypatch.delenv(AS.SESSIONS_ENV, raising=False)

    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           agent_dir=tmp_path / "agent_workspace",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    _widget, refs = AS.create_tab(ctx, build=_Build(), service=False)
    try:
        dormant = next((r for r in refs["sessions"]()
                        if r.get("dormant") and r["session_id"] == sid), None)
        assert dormant is not None, "the remembered session came back without its row"
        old_row = dormant["row"]
        assert old_row.comm is not None

        refs["activate"](dormant["key"])               # the click on its row
        woken = refs["active"]()
        assert woken is not None and woken is not dormant and not woken.get("dormant"), \
            "the click did not load the session in the row's place"
        assert old_row not in refs["list_box"].children
        assert woken["row"].comm is not None, "the woken session's own row is alive"
        assert old_row.comm is None, ("the replaced record's row stayed open: "
                                      "each wake leaked one row")
    finally:
        try:
            refs["stop_refresh"]()
        except Exception:
            pass
