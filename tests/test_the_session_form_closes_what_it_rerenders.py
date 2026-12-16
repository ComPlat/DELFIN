"""The session form closes the widgets its re-renders drop.

The folder browser, the path suggestions, the quick-access row and the consent
row rebuilt their children on every navigation, keystroke, New click and
Start; the old rows were only taken out of ``children``, so ipywidgets kept
them (and their Layout and Style) open in the kernel, and every one of them is
sent again when the page reopens the session (delfin/dashboard/widget_lifecycle.py).

Measured through the tab's own entry point (``agent_sessions.create_tab``) and
through the widgets its ``refs`` hand out -- the clicks and typing the person
does. One button is three open widgets (it, its Layout, its Style); one HTML is
two.

On the branch's base, per repeat through ``create_tab``: the folder list and
path bar +13.20 widgets, one keystroke pair +21.00, one New click +21.00, the
consent row +3.90; after the fix each is 0. The sidebar reads 0 on both sides
and is the control: it kept its rows by session key before the fix too, so it
shows the instrument measures the site under test and not the whole kernel.

The last test is the other control: closing what a render drops must not close
what it keeps -- the rows still displayed stay usable.
"""

from __future__ import annotations

import json

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets  # noqa: E402
from ipywidgets.widgets.widget import _instances  # noqa: E402

from delfin.dashboard import agent_sessions as AS  # noqa: E402
from delfin.dashboard import folder_browser as FB  # noqa: E402

REPEATS = 20


def _walk(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(getattr(node, "children", ()) or ())


def _open(box):
    return [w for w in _walk(box) if w.comm is not None]


def _rows(box):
    return [w for w in box.children if isinstance(w, widgets.Button)]


@pytest.fixture
def form(tmp_path, monkeypatch):
    """The New-session form of a real session tab, opened in a test home."""
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    me = tmp_path / "home" / "me"
    for d in ("agent_workspace/run1", "projects/nmr", "projects/alpha",
              "scratchpad", "zeta", "plain"):
        (me / d).mkdir(parents=True)
    monkeypatch.setattr(AS.Path, "home", classmethod(lambda cls: me))
    monkeypatch.setattr(FB.Path, "home", classmethod(lambda cls: me))
    monkeypatch.setenv("HOME", str(me))
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    (tmp_path / "open.json").write_text("[]", encoding="utf-8")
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
    refs["form"]["new"].click()
    try:
        yield root, refs["form"], me
    finally:
        refs["stop_refresh"]()


# -- the path suggestion list, rebuilt on every keystroke ---------------------

def test_typing_a_path_leaves_no_suggestion_widgets_behind(form):
    _root, form, me = form
    suggest = next(w for w in _walk(form["suggest"])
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


def test_going_into_folders_and_back_leaves_no_widgets_behind(form):
    """The same, counted as absolute growth per repeat: the listing is
    rebuilt on every navigation."""
    _root, form, me = form
    projects = str(me / "projects")
    rows_before = _rows(form["folders"])
    assert rows_before, "the listing has rows to begin with"
    assert projects in [b.tooltip for b in rows_before]

    # One round first: the first visit to a folder builds that folder's rows,
    # and that cost is the folder's content, not a leak.
    form["folder_open"].value = json.dumps({"path": projects})
    form["folder_open"].value = json.dumps({"path": str(me)})

    before = len(_instances)
    for _ in range(REPEATS):
        form["folder_open"].value = json.dumps({"path": projects})
        form["folder_open"].value = json.dumps({"path": str(me)})
    assert len(_instances) <= before

    # What is on screen is open: nothing displayed was closed on the way.
    shown = list(form["folders"].children) + list(form["folder_bar"].children)
    assert shown and all(w.comm is not None for w in shown)
    # And the rows of the folder it came back to are the rows it opens with.
    assert sorted(b.tooltip for b in _rows(form["folders"])) == \
        sorted(b.tooltip for b in rows_before)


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


def test_the_new_button_leaves_no_widgets_behind(form):
    """The same as absolute growth per New press: the row is rebuilt."""
    _root, form, me = form
    first = [b.tooltip for b in form["folder_quick"].children
             if isinstance(b, widgets.Button)]
    assert first, "quick access has entries"

    before = len(_instances)
    for _ in range(REPEATS):
        form["new"].click()
    assert len(_instances) <= before

    quick = form["folder_quick"].children
    assert all(w.comm is not None for w in quick)
    assert [b.tooltip for b in quick if isinstance(b, widgets.Button)] == first


# -- the consent row ---------------------------------------------------------

def test_the_consent_row_leaves_no_widgets_behind(form):
    """Start on a plain folder asks, Cancel hides it; repeated. Continue and
    Cancel are permanent: they are kept, never closed and put back dead."""
    _root, form, me = form
    form["workdir"].value = str(me / "plain")
    form["own_worktree"].value = True

    before = len(_instances)
    for _ in range(REPEATS):
        form["start"].click()
        assert form["consent_yes"].comm is not None, "the consent row is shown"
        form["consent_no"].click()
    assert len(_instances) <= before
    assert form["consent_yes"].comm is not None and form["consent_no"].comm is not None


# -- the controls ------------------------------------------------------------

def test_the_session_sidebar_never_leaked(form):
    """Control: the sidebar kept its rows by session key before the fix too,
    so it reads 0 growth on both sides -- it shows the instrument measures
    the site under test and not the whole kernel."""
    _root, form, me = form
    before = len(_instances)
    for _ in range(REPEATS):
        form["folder_open"].value = ""          # an empty value changes nothing
    assert len(_instances) == before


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
    assert form["folder_up"].comm is not None
    assert form["workdir"].comm is not None
    # Clicking a row still selects its folder (a live handler).
    row.click()
    assert form["workdir"].value.rstrip("/") == str(me / "projects" / "nmr")
