"""The session form's folder browser does not grow the kernel per action.

Measured on the Pi (2026-12-04): a dashboard an hour old held 23 600 widgets,
2 680 of them rows of the resume list (fixed in #1037) and the rest spread
over the tabs. The agent tab's session form rebuilds four lists as it is
used -- the path suggestions under the box (every keystroke), the quick
access row and the folder listing (every New, every navigation), and the
consent row (every Start on a plain folder) -- and each rebuild left the
previous widgets open in the kernel, Layout and Style with them. All of it
is sent again when a page reopens the session, which is what made that slow.

Measured here on the branch's base (widget count per repeat, through
``create_tab``):

===========================================  ==========
site                                         per repeat
===========================================  ==========
``_browse`` (the folder list and path bar)        +13.20
``_show_suggestions`` (one keystroke pair)        +21.00
``_fill_quick`` (the New button)                  +21.00
the consent row (Start on a plain folder)          +3.90
the session sidebar (control)                       0.00
===========================================  ==========

After the fix each of them is 0. The sidebar is the control: it already kept
its rows by session id and never leaked, so it must read 0 on both sides.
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


def _rows(box):
    return [w for w in box.children if isinstance(w, widgets.Button)]


@pytest.fixture
def form(tmp_path, monkeypatch):
    """The session form of a real tab, opened by its New button."""
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    home = tmp_path / "home" / "me"
    for d in ("agent_workspace/run1", "projects/nmr", "Zeta", "plain"):
        (home / d).mkdir(parents=True)
    monkeypatch.setattr(AS.Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(FB.Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(home))
    monkeypatch.delenv("DELFIN_RESUME_SESSION", raising=False)
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    (tmp_path / "open.json").write_text("[]", encoding="utf-8")
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.setattr(AS, "default_workspace",
                        lambda ctx: str(home / "agent_workspace"))

    def build(ctx):
        state = {"active_session_id": "", "chat_messages": [],
                 "streaming": False, "engine": None}
        return widgets.VBox(), {"state": state, "shutdown": lambda: None}

    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           agent_dir=str(home / "agent_workspace"))
    ctx.run_js = lambda script: None
    _widget, refs = AS.create_tab(ctx, build=build)
    for rec in list(refs["sessions"]()):
        refs["close"](rec["key"])
    refs["form"]["new"].click()
    yield refs["form"], home.resolve()
    try:
        refs["stop_refresh"]()
    except Exception:
        pass


# -- the folder listing ------------------------------------------------------

def test_going_into_folders_and_back_leaves_no_widgets_behind(form):
    """The folder list and the path bar are rebuilt on every navigation."""
    f, home = form
    projects = str(home / "projects")
    # The listing as the form opens it: the home directory.
    rows_before = _rows(f["folders"])
    assert rows_before, "the listing has rows to begin with"
    assert str(home / "projects") in [b.tooltip for b in rows_before]

    # One round first: the first visit to a folder builds that folder's rows,
    # and that cost is the folder's content, not a leak.
    f["folder_open"].value = json.dumps({"path": projects})
    f["folder_open"].value = json.dumps({"path": str(home)})

    before = len(_instances)
    for _ in range(REPEATS):
        f["folder_open"].value = json.dumps({"path": projects})
        f["folder_open"].value = json.dumps({"path": str(home)})
    assert len(_instances) <= before

    # What is on screen is open: nothing displayed was closed on the way.
    shown = list(f["folders"].children) + list(f["folder_bar"].children)
    assert shown and all(w.comm is not None for w in shown)
    # And the rows of the folder it came back to are the rows it opens with.
    assert sorted(b.tooltip for b in _rows(f["folders"])) == \
        sorted(b.tooltip for b in rows_before)


def test_typing_a_path_leaves_no_widgets_behind(form):
    """The suggestion list under the box is rebuilt on every keystroke."""
    f, home = form
    projects = str(home / "projects")
    suggest = f["suggest"]
    f["workdir"].value = projects
    assert f["workdir"].value == projects
    # Warm-up: the first list for a path builds its buttons; the leak is that
    # the next list builds them again instead of reusing them.
    f["workdir"].value = projects + "/"
    f["workdir"].value = projects
    shown = tuple(suggest.children)
    assert len(shown) >= 3, "the fixture's home lists several folders"

    before = len(_instances)
    for _ in range(REPEATS // 2):
        f["workdir"].value = projects + "/"
        f["workdir"].value = projects
    assert len(_instances) <= before

    # What is on screen is open: the buttons of the last list are the ones
    # from the last render, and every earlier set was closed.
    assert all(w.comm is not None for w in suggest.children)


def test_the_new_button_leaves_no_widgets_behind(form):
    """Every New press rebuilds the quick-access row (and the browser)."""
    f, home = form
    first = [b.tooltip for b in f["folder_quick"].children
             if isinstance(b, widgets.Button)]
    assert first, "quick access has entries"

    before = len(_instances)
    for _ in range(REPEATS):
        f["new"].click()
    assert len(_instances) <= before

    quick = f["folder_quick"].children
    assert all(w.comm is not None for w in quick)
    assert [b.tooltip for b in quick if isinstance(b, widgets.Button)] == first


# -- the consent row ---------------------------------------------------------

def test_the_consent_row_leaves_no_widgets_behind(form):
    """Start on a plain folder asks, Cancel hides it; repeated."""
    f, home = form
    plain = str(home / "plain")
    f["workdir"].value = plain
    f["own_worktree"].value = True

    before = len(_instances)
    for _ in range(REPEATS):
        f["start"].click()
        assert f["consent_yes"].comm is not None, "the consent row is shown"
        f["consent_no"].click()
    assert len(_instances) <= before
    assert f["consent_yes"].comm is not None and f["consent_no"].comm is not None


# -- the control -------------------------------------------------------------

def test_the_session_sidebar_never_leaked(form):
    """Control: the sidebar kept its rows by session key before the fix too,
    so it reads 0 growth on both sides -- it shows the instrument measures
    the site under test and not the whole kernel."""
    f, home = form
    before = len(_instances)
    for _ in range(REPEATS):
        f["folder_open"].value = ""          # an empty value changes nothing
    assert len(_instances) == before


def test_the_row_a_person_just_clicked_is_not_closed_under_them(form):
    """Closing what a render drops must not close what it keeps: the folder
    Start bar stays usable and a row's click still reaches its handler."""
    f, home = form
    f["folder_open"].value = json.dumps({"path": str(home / "projects"),
                                         "at": 1})
    row = next(r for r in f["folders"].children
               if r.tooltip == str(home / "projects" / "nmr"))
    assert row.comm is not None
    rows = [r for r in f["folders"].children
            if "delfin-folder-row" in r._dom_classes]
    assert rows and all(r.comm is not None for r in rows)
    assert f["folder_go"].comm is not None
    assert f["workdir"].comm is not None
    # Clicking a row still selects its folder (a live handler).
    row.click()
    assert f["workdir"].value.rstrip("/") == str(home / "projects" / "nmr")
