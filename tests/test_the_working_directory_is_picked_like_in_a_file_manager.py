"""The working directory of a new session is picked in a folder browser.

Asked for on 2026-12-04: pick the folder the way a file manager's folder
dialog does -- it opens in the home directory, lists the sub-folders of
the folder it is in, has a path bar and an "up" button, a click selects a
folder and a double-click goes into it. Typing a path with Tab completion
stays. Only folders this account may read are shown; another person's
home directory never; a link out of the browsable folders is left out;
no file is read.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

from delfin.dashboard import agent_sessions as AS
from delfin.dashboard import folder_browser as FB

widgets = pytest.importorskip("ipywidgets")


@pytest.fixture
def homes(tmp_path):
    """``<tmp>/home/{me,other}`` with a few folders, a hidden one, a file."""
    root = tmp_path / "home"
    me = root / "me"
    for d in ("agent_workspace/run1", "projects/nmr", "Zeta", ".cache"):
        (me / d).mkdir(parents=True)
    (me / "notes.txt").write_text("secret contents", encoding="utf-8")
    other = root / "other"
    (other / "private").mkdir(parents=True)
    shared = tmp_path / "opt" / "delfin" / "src"
    (shared / "delfin").mkdir(parents=True)
    return {"me": me, "other": other, "shared": shared, "root": root}


def _names(listing):
    return [n for n, _p in listing["folders"]]


# -- the listing --------------------------------------------------------------

def test_the_home_folder_lists_its_visible_sub_folders_sorted(homes):
    b = FB.Browser(home=homes["me"])
    got = b.listing(homes["me"])
    assert got["error"] == ""
    assert _names(got) == ["agent_workspace", "projects", "Zeta"]
    assert ".cache" not in _names(got) and "notes.txt" not in _names(got)
    assert got["up"] is None                          # top of the home tree
    assert got["crumbs"] == [("~", str(homes["me"].resolve()))]


def test_going_down_and_up_follows_the_path_bar(homes):
    b = FB.Browser(home=homes["me"])
    me = homes["me"].resolve()
    down = b.listing(me / "projects")
    assert _names(down) == ["nmr"]
    assert down["crumbs"] == [("~", str(me)), ("projects", str(me / "projects"))]
    assert down["up"] == str(me)
    deeper = b.listing(me / "projects" / "nmr")
    assert deeper["folders"] == [] and deeper["up"] == str(me / "projects")
    assert b.listing(deeper["up"])["path"] == str(me / "projects")


def test_another_persons_home_and_the_homes_directory_are_refused(homes):
    b = FB.Browser(home=homes["me"], roots=[homes["other"] / "private"])
    for where in (homes["other"], homes["other"] / "private", homes["root"]):
        got = b.listing(where)
        assert got["error"] and got["folders"] == [], where
    # A root inside another home is dropped, not browsable.
    assert all(not str(r).startswith(str(homes["other"].resolve())) for r in b.roots)
    # Going up never leaves the own home for /home.
    assert b.up(homes["me"]) is None


def test_a_folder_outside_the_roots_is_refused(homes, tmp_path):
    b = FB.Browser(home=homes["me"])
    assert b.listing(tmp_path / "opt")["error"]
    assert not b.allowed(tmp_path / "opt")


def test_a_quick_access_root_is_browsable_up_to_its_top(homes):
    b = FB.Browser(home=homes["me"], roots=[homes["shared"]])
    got = b.listing(homes["shared"])
    assert got["error"] == "" and _names(got) == ["delfin"]
    assert got["up"] is None
    assert got["crumbs"][0][1] == str(homes["shared"].resolve())
    assert b.listing(homes["shared"].parent)["error"]


@pytest.mark.skipif(sys.platform == "win32", reason="symlinks need privileges")
def test_a_link_out_of_the_browsable_folders_is_left_out(homes):
    me = homes["me"]
    (me / "to_other").symlink_to(homes["other"] / "private")
    (me / "to_projects").symlink_to(me / "projects")
    b = FB.Browser(home=me)
    got = b.listing(me)
    assert "to_other" not in _names(got)
    # A link inside the home tree opens at its target: the path bar says
    # where one really is.
    assert ("to_projects", str((me / "projects").resolve())) in got["folders"]


def test_an_unreadable_folder_is_refused_and_left_out(homes, monkeypatch):
    me = homes["me"]
    locked = (me / "projects").resolve()
    real = FB._readable
    monkeypatch.setattr(FB, "_readable", lambda p: p != locked and real(p))
    b = FB.Browser(home=me)
    assert "projects" not in _names(b.listing(me))
    got = b.listing(locked)
    assert got["error"] and got["folders"] == []


@pytest.mark.skipif(sys.platform == "win32" or getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="permission bits are not enforced here")
def test_an_unreadable_folder_is_refused_by_the_file_system(homes):
    me = homes["me"]
    locked = me / "projects"
    locked.chmod(0o000)
    try:
        b = FB.Browser(home=me)
        assert "projects" not in _names(b.listing(me))
        assert b.listing(locked)["error"]
    finally:
        locked.chmod(0o755)


def test_no_file_is_opened_while_listing(homes, monkeypatch):
    opened = []
    real_open = open

    def spy(*a, **k):
        opened.append(a[0] if a else None)
        return real_open(*a, **k)

    monkeypatch.setattr("builtins.open", spy)
    FB.Browser(home=homes["me"]).listing(homes["me"])
    assert opened == []


def test_the_listing_is_bounded(homes, monkeypatch):
    monkeypatch.setattr(FB, "MAX_LISTED", 5)
    for i in range(12):
        (homes["me"] / f"d{i:02d}").mkdir()
    got = FB.Browser(home=homes["me"]).listing(homes["me"])
    assert len(got["folders"]) == 5 and got["more"] is True


# -- the form -----------------------------------------------------------------

def _form(tmp_path, monkeypatch, homes):
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext

    me = homes["me"]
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
        return widgets.VBox(), {"state": state, "shutdown": lambda: None}

    ctx = DashboardContext(calc_dir=tmp_path / "calc", agent_dir=str(ws),
                           repo_dir=homes["shared"])
    _widget, refs = AS.create_tab(ctx, build=build)
    for rec in list(refs["sessions"]()):
        refs["close"](rec["key"])
    form = refs["form"]
    form["new"].click()
    return refs, form


def _rows(form):
    return {r.tooltip: r for r in form["folders"].children
            if "delfin-folder-row" in r._dom_classes}


def _double_click(form, path):
    form["folder_open"].value = json.dumps({"path": str(path), "at": 1})


def test_the_form_opens_in_home_and_keeps_the_default_folder(
        tmp_path, monkeypatch, homes):
    _refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    assert form["folder_at"]() == str(me)
    assert sorted(Path(p).name for p in _rows(form)) == [
        "Zeta", "agent_workspace", "projects"]
    assert form["folder_up"].disabled
    # Start still uses the default folder, highlighted in the list.
    assert form["workdir"].value == str(homes["me"] / "agent_workspace")
    ws = _rows(form)[str(me / "agent_workspace")]
    assert "delfin-folder-selected" in ws._dom_classes
    # Quick access: the known folders, the shared checkout among them.
    quick = [b.tooltip for b in form["folder_quick"].children
             if isinstance(b, widgets.Button)]
    assert "~/agent_workspace" in quick and str(homes["shared"].resolve()) in quick


def test_click_selects_double_click_goes_in_up_comes_back(
        tmp_path, monkeypatch, homes):
    _refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    projects = str(me / "projects")
    _rows(form)[projects].click()                      # single click
    assert form["workdir"].value == projects
    assert form["folder_at"]() == str(me)              # still in home
    assert "delfin-folder-selected" in _rows(form)[projects]._dom_classes
    _double_click(form, projects)                      # double click
    assert form["folder_at"]() == projects
    assert list(_rows(form)) == [str(me / "projects" / "nmr")]
    assert form["workdir"].value == projects
    crumbs = [c.description for c in form["folder_bar"].children
              if "delfin-folder-crumb" in c._dom_classes]
    assert crumbs == ["~", "projects"]
    form["folder_up"].click()                          # up
    assert form["folder_at"]() == str(me)
    assert form["workdir"].value == str(me)


def test_typing_a_path_still_completes_and_the_browser_follows(
        tmp_path, monkeypatch, homes):
    _refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    form["workdir"].value = str(me) + "/pro"
    # Tab completion list as before.
    suggest = [c for c in AS.workspace_choices(None, str(me) + "/pro")]
    assert str(me / "projects") in suggest
    form["workdir"].value = str(me / "projects") + "/"
    assert form["folder_at"]() == str(me / "projects")


def test_a_double_click_on_another_home_is_refused(tmp_path, monkeypatch, homes):
    refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    _double_click(form, homes["other"] / "private")
    assert form["folder_at"]() == str(me)
    assert "outside" in refs["notice"].value
    other = str(homes["other"].resolve())
    assert not any(p.startswith(other) for p in _rows(form))


def test_start_uses_the_folder_chosen_in_the_browser(tmp_path, monkeypatch, homes):
    refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    opened = []
    monkeypatch.setattr(AS, "_live_session_in", lambda target: "", raising=False)
    _double_click(form, me / "projects")
    _rows(form)[str(me / "projects" / "nmr")].click()
    before = {r["key"] for r in refs["sessions"]()}
    form["start"].click()
    new = [r for r in refs["sessions"]() if r["key"] not in before]
    opened = [r["workspace"] for r in new]
    assert opened == [str(me / "projects" / "nmr")]


def test_double_click_reaches_the_kernel_through_the_hidden_field():
    js = AS._PATH_KEYS_JS
    assert "'dblclick'" in js and ".delfin-folder-row" in js
    assert ".delfin-folder-open input" in js
    css = AS._SIDEBAR_CSS
    for cls in (".delfin-folder-list", ".delfin-folder-row",
                ".delfin-folder-selected", ".delfin-folder-up",
                ".delfin-folder-crumb", ".delfin-folder-quick"):
        assert cls in css, cls
