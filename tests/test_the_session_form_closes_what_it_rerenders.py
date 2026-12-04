"""The session form and the agent tab close the widgets a refresh drops.

The folder browser, the path suggestions and the quick-access row rebuilt
their children on every navigation, keystroke and New click; the old rows
were only taken out of ``children``, so ipywidgets kept them (and their
Layout and Style) open in the kernel, and every one of them is sent again
when the page reopens the session (delfin/dashboard/widget_lifecycle.py).

Measured through the tab's own entry point (``agent_sessions.create_tab``)
and through the widgets its ``refs`` hand out -- the clicks and typing the
person does. One button is three open widgets (it, its Layout, its Style);
one HTML is two.
"""

from __future__ import annotations

import json

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets                                     # noqa: E402
from ipywidgets.widgets.widget import _instances                 # noqa: E402

from delfin.dashboard import agent_sessions as AS                # noqa: E402
from delfin.dashboard import folder_browser as FB                # noqa: E402


def _walk(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(getattr(node, "children", ()) or ())


@pytest.fixture
def form(tmp_path, monkeypatch):
    """The New-session form of a real session tab, opened in a test home."""
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    me = tmp_path / "home" / "me"
    for d in ("agent_workspace/run1", "projects/nmr", "projects/alpha",
              "scratchpad", "zeta"):
        (me / d).mkdir(parents=True)
    monkeypatch.setattr(AS.Path, "home", classmethod(lambda cls: me))
    monkeypatch.setattr(FB.Path, "home", classmethod(lambda cls: me))
    monkeypatch.setenv("HOME", str(me))
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    (tmp_path / "open.json").write_text("[]")
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.delenv("DELFIN_RESUME_SESSION", raising=False)
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(me))
    ws = me / "agent_workspace"
    monkeypatch.setattr(AS, "default_workspace", lambda ctx: str(ws))

    def build(ctx):
        state = {"active_session_id": "", "chat_messages": [],
                 "streaming": False, "engine": None}
        ctx.agent_state = state
        row = widgets.HBox([widgets.Dropdown(options=["dashboard"]),
                            widgets.Button(description="Stop"), widgets.HBox()])
        return widgets.VBox([row]), {"state": state, "shutdown": lambda: None,
                                     "control_row": row,
                                     "stop_button": row.children[1]}

    ctx = DashboardContext(calc_dir=tmp_path / "calc", agent_dir=str(ws),
                           repo_dir=me / "repo")
    ctx.run_js = lambda *a, **k: None
    root, refs = AS.create_tab(ctx, build=build, service=False)
    for rec in list(refs["sessions"]()):
        refs["close"](rec["key"])
    new = refs["form"]["new"]
    new.click()
    try:
        yield root, refs["form"], me
    finally:
        refs["stop_refresh"]()


def _open(box):
    return [w for w in _walk(box) if w.comm is not None]


# -- the path suggestion list, rebuilt on every keystroke ---------------------

def test_typing_a_path_leaves_no_suggestion_widgets_behind(form):
    root, form, me = form
    suggest = next(w for w in _walk(root)
                   if "delfin-path-suggest" in getattr(w, "_dom_classes", ()))
    box = form["workdir"]
    box.value = str(me) + "/"
    shown = tuple(suggest.children)
    assert len(shown) >= 3, "the fixture's home lists several folders"
    before = len(_instances)
    for _ in range(10):
        box.value = str(me) + "/p"
        box.value = str(me) + "/"
    # The same list twice over: the buttons on screen are the ones from the
    # last render and every earlier set is closed.
    assert all(w.comm is not None for w in suggest.children)
    assert len(_instances) - before <= len(shown) * 3, (
        f"{len(_instances) - before} widgets opened by 20 keystrokes over a "
        f"{len(shown)}-row list")


# -- the folder browser, rebuilt on every navigation -------------------------

def test_navigating_the_folder_browser_leaves_no_rows_behind(form):
    _root, form, me = form
    before = len(_instances)
    for i in range(10):
        form["folder_open"].value = json.dumps({"path": str(me / "projects"),
                                                "at": i})
        form["folder_up"].click()
    rows = _open(form["folders"])
    assert all(r.comm is not None for r in form["folders"].children)
    assert all(c.comm is not None for c in form["folder_bar"].children)
    # Back where it started: the listing is the same, so the open widgets
    # are the same ones -- 20 navigations may not accumulate a set each.
    assert len(_instances) - before <= len(rows) * 3, (
        f"{len(_instances) - before} widgets opened by 20 navigations over a "
        f"{len(rows)}-row listing")


# -- quick access, rebuilt on every New click --------------------------------

def test_reopening_the_form_leaves_no_quick_access_widgets_behind(form):
    _root, form, me = form
    before = len(_instances)
    for _ in range(10):
        form["new"].click()
    quick = _open(form["folder_quick"])
    assert quick, "the quick-access row lists the known folders"
    assert all(w.comm is not None for w in form["folder_quick"].children)
    assert len(_instances) - before <= len(quick) * 2, (
        f"{len(_instances) - before} widgets opened by 10 New clicks over a "
        f"{len(quick)}-row quick-access row")


# -- the control: what is still displayed is still open -----------------------

def test_the_button_a_person_just_clicked_is_not_closed_under_them(form):
    """Closing what a render drops must not close what it keeps: the row
    whose click navigated is closed (a new listing built new rows), the
    folder Start bar and the quick-access row stay usable."""
    _root, form, me = form
    form["folder_open"].value = json.dumps({"path": str(me / "projects"),
                                            "at": 1})
    row = next(r for r in form["folders"].children
               if r.tooltip == str(me / "projects" / "nmr"))
    assert row.comm is not None
    rows = [r for r in form["folders"].children
            if "delfin-folder-row" in r._dom_classes]
    assert rows and all(r.comm is not None for r in rows)
    assert form["folder_go"].comm is not None
    assert form["workdir"].comm is not None
    # Clicking a row still selects its folder (a live handler).
    row.click()
    assert form["workdir"].value.rstrip("/") == str(me / "projects" / "nmr")
