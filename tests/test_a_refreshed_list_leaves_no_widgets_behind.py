"""A list that rebuilds its rows does not leave the old rows in the kernel.

Pi, 2026-12-04: an hour-old dashboard held 23 600 widgets, 18 100 of
them no longer on the page. 2 680 of the loose ones were resume-list
buttons (the same rows again on every refresh), 169 help-tab rows (one
set per search). All of it is sent again when a page reopens the
session, which is what made that slow enough to hang.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets                                     # noqa: E402
from ipywidgets.widgets.widget import _instances                 # noqa: E402

from delfin.dashboard import agent_sessions as AS                # noqa: E402
from delfin.dashboard import kept_agent_sessions as K            # noqa: E402
from delfin.dashboard.widget_lifecycle import (                  # noqa: E402
    close_dropped, replace_children)


def _descendants(w):
    for child in getattr(w, "children", ()):
        yield child
        yield from _descendants(child)


def _open(*ws) -> list:
    return [w for w in ws if w.comm is not None]


# -- the helper ------------------------------------------------------------------

def test_a_dropped_row_is_closed_with_its_layout_and_style():
    label = widgets.HTML("x")
    row = widgets.HBox([label, widgets.Button(description="b")])
    box = widgets.VBox([row])
    parts = [row, row.layout, label, label.layout, label.style,
             row.children[1], row.children[1].style]
    replace_children(box, [])
    assert _open(*parts) == []
    assert box.comm is not None


def test_what_stays_on_the_page_stays_open():
    shared = widgets.Layout(width="10px")
    kept = widgets.Button(description="kept", layout=shared)
    gone = widgets.Button(description="gone", layout=shared)
    moved = widgets.HTML("moved")
    old_row = widgets.HBox([moved, gone])
    box = widgets.VBox([old_row, kept])
    replace_children(box, [kept, moved])
    assert _open(kept, shared, moved) == [kept, shared, moved]
    assert _open(gone, old_row) == []


def test_the_same_children_are_not_touched():
    row = widgets.HTML("x")
    box = widgets.VBox([row])
    replace_children(box, [row])
    assert box.children == (row,) and row.comm is not None
    assert close_dropped([row], [row]) == 0


# -- the resume list --------------------------------------------------------------

@pytest.fixture
def home(tmp_path, monkeypatch):
    from delfin.agent import scheduler as S

    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.delenv("DELFIN_RESUME_SESSION", raising=False)
    monkeypatch.setenv(K.DIR_ENV, str(tmp_path / "kept"))
    for name in ("launch", "calc", "agent_workspace", "archive", "office"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "launch"))
    monkeypatch.setattr(AS, "_saved_session", lambda sid: None)
    monkeypatch.setattr(AS, "keep_session_refusal", lambda: "")
    return tmp_path


class _Build:
    def __call__(self, ctx):
        state = {"active_session_id": ctx.initial_session_id or "",
                 "chat_messages": [], "streaming": False, "engine": None}
        ctx.agent_state = state
        stop = widgets.Button(description="Stop")
        row = widgets.HBox([widgets.Dropdown(options=["dashboard"]), stop, widgets.HBox()])
        return widgets.VBox([row]), {"state": state, "shutdown": lambda: None,
                                     "control_row": row, "stop_button": stop}


def _rows(n: int) -> list:
    return [{"session_id": f"s{i}", "title": f"Task {i}", "where": "",
             "background": i % 4 == 0, "updated": 1000 - i} for i in range(n)]


def test_refreshing_the_resume_list_leaves_no_widgets_behind(home, monkeypatch):
    from delfin.dashboard.context import DashboardContext

    rows = _rows(12)
    monkeypatch.setattr(AS, "resume_rows", lambda open_ids=(): list(rows))
    ctx = DashboardContext(calc_dir=home / "calc", agent_dir=home / "agent_workspace",
                           archive_dir=home / "archive", office_dir=home / "office")
    ctx.run_js = lambda script: None
    widget, refs = AS.create_tab(ctx, build=_Build(), service=False)
    try:
        search = next(w for w in _descendants(widget)
                      if "delfin-session-resume" in getattr(w, "_dom_classes", ()))
        box = next(w for w in _descendants(widget)
                   if "delfin-resume-rows" in getattr(w, "_dom_classes", ()))

        # "task" and "task " find the same rows: every change is a refresh
        # of an unchanged list, as the periodic refresh is.
        search.value = "task"
        before = len(_instances)
        first = box.children
        for _ in range(30):
            search.value = "task "
            search.value = "task"
        # The list is the same, so are its buttons, and nothing is added.
        assert box.children == first
        assert len(_instances) <= before

        # A row that leaves is closed; one that comes is a new button.
        gone = [b for b in box.children if "Task 1" == b.description][0]
        rows[:] = _rows(12)[2:] + _rows(14)[12:]
        search.value = "Task"; search.value = ""
        assert gone.comm is None and gone not in box.children
        assert all(w.comm is not None for w in box.children)
        assert {b.description for b in box.children if isinstance(b, widgets.Button)} \
            >= {"Task 12", "Task 13"}

        # The "no match" note comes and goes without being reused closed.
        for _ in range(3):
            search.value = "nothing matches this"
            note = box.children[0]
            assert note.comm is not None and "No saved session" in note.value
            search.value = ""
            assert note not in box.children
    finally:
        refs["stop_refresh"]()


# -- the help tab ------------------------------------------------------------------

def test_searching_the_help_tab_leaves_no_widgets_behind():
    from delfin.dashboard import tab_help

    class _Ctx:
        pass

    widget, refs = tab_help.create_tab(_Ctx())
    search = next(w for w in _descendants(widget)
                  if isinstance(w, widgets.Text)
                  and w.placeholder.startswith("filter keys"))
    search.value = "a"; search.value = ""
    before = len(_instances)
    for q in ("a", "pal", "", "xyz-nothing", "", "a", ""):
        search.value = q
    assert len(_instances) <= before


def test_two_refreshes_at_once_never_leave_a_closed_button_shown(home, monkeypatch):
    """The 3 s timer thread and the kernel thread both refresh the resume
    list. Held at the point where one refresh puts its rows on screen while
    the other filters, an unserialised pair left closed buttons displayed
    (measured: 12 shown, 9 of them closed, send_state raising). One refresh
    at a time leaves only open buttons."""
    import threading
    from delfin.dashboard.context import DashboardContext

    rows = _rows(12)
    monkeypatch.setattr(AS, "resume_rows", lambda open_ids=(): list(rows))
    ctx = DashboardContext(calc_dir=home / "calc", agent_dir=home / "agent_workspace",
                           archive_dir=home / "archive", office_dir=home / "office")
    ctx.run_js = lambda script: None
    widget, refs = AS.create_tab(ctx, build=_Build(), service=False)
    real = AS.replace_children
    hold, arrived = threading.Event(), threading.Event()

    def slow(box, children):
        if threading.current_thread().name == "tick":
            arrived.set()
            hold.wait(5)
        return real(box, children)

    monkeypatch.setattr(AS, "replace_children", slow)
    try:
        search = next(w for w in _descendants(widget)
                      if "delfin-session-resume" in getattr(w, "_dom_classes", ()))
        box = next(w for w in _descendants(widget)
                   if "delfin-resume-rows" in getattr(w, "_dom_classes", ()))
        search.value = "x"
        search.value = ""
        tick = threading.Thread(target=lambda: setattr(search, "value", " "), name="tick")
        tick.start()
        arrived.wait(5)
        typing = threading.Thread(target=lambda: setattr(search, "value", "Task 1"), name="typing")
        typing.start()
        typing.join(0.5)          # blocked behind the held refresh when serialised
        hold.set()
        tick.join(5)
        typing.join(5)
        shown = [c for c in box.children if isinstance(c, widgets.Button)]
        assert shown and all(c.comm is not None for c in shown)
    finally:
        hold.set()
        refs.get("stop_refresh", lambda: None)()
