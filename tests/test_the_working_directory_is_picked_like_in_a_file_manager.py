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
    # The shared checkout is one of DELFIN's own directories (known).
    b = FB.Browser(home=homes["me"], roots=[homes["shared"]],
                   known=[homes["shared"]])
    got = b.listing(homes["shared"])
    assert got["error"] == "" and _names(got) == ["delfin"]
    assert got["up"] is None
    assert got["crumbs"][0][1] == str(homes["shared"].resolve())
    assert b.listing(homes["shared"].parent)["error"]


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


@pytest.mark.skipif(getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="permission bits are not enforced for root")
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


# -- one boundary for the browser, the completion and Start ------------------

def _fence_other(monkeypatch, homes):
    """``other`` is another account's home, as the password database says
    (a stand-in: the test's folders all belong to this account)."""
    other = homes["other"].resolve()
    monkeypatch.setattr(FB, "_other_homes", lambda account: [other],
                        raising=False)


def _started(refs, form):
    before = {r["key"] for r in refs["sessions"]()}
    form["start"].click()
    return [r["workspace"] for r in refs["sessions"]() if r["key"] not in before]


def test_completion_never_offers_another_accounts_home(monkeypatch, homes):
    _fence_other(monkeypatch, homes)
    me = homes["me"]
    monkeypatch.setattr(AS.Path, "home", classmethod(lambda cls: me))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(me))
    other = str(homes["other"].resolve())
    for typed in (other + "/", other + "/pr", str(homes["root"]) + "/"):
        offered = AS.workspace_choices(None, typed)
        assert not any(os.path.realpath(p).startswith(other) for p in offered), typed


def test_start_refuses_a_typed_path_in_another_accounts_home(
        tmp_path, monkeypatch, homes):
    _fence_other(monkeypatch, homes)
    refs, form = _form(tmp_path, monkeypatch, homes)
    monkeypatch.setattr(AS, "_live_session_in", lambda target: "", raising=False)
    form["workdir"].value = str(homes["other"] / "private")
    assert _started(refs, form) == []
    assert "another account" in refs["notice"].value
    form["workdir"].value = str(homes["root"])         # the homes directory
    assert _started(refs, form) == []
    assert "home directories" in refs["notice"].value


def test_a_folder_holding_the_homes_is_refused(homes, tmp_path):
    b = FB.Browser(home=homes["me"])
    for where in (homes["root"], tmp_path, Path(tmp_path.anchor)):
        assert b.listing(where)["error"], where


# -- people mode ---------------------------------------------------------------

@pytest.fixture
def people(tmp_path):
    """One account in the launcher's people mode with persons anna, ben."""
    acct = tmp_path / "home" / "acct"
    for d in ("projects", "delfin/src", "people/anna/agent_workspace",
              "people/anna/notes", "people/ben/secret"):
        (acct / d).mkdir(parents=True)
    conf = acct / ".config" / "delfin" / "launcher-people.conf"
    conf.parent.mkdir(parents=True)
    conf.write_text("", encoding="utf-8")
    return {"acct": acct, "anna": acct / "people" / "anna",
            "ben": acct / "people" / "ben"}


def test_the_owners_browser_leaves_the_people_folder_out(people):
    acct = people["acct"]
    b = FB.Browser(home=acct)
    assert _names(b.listing(acct)) == ["delfin", "projects"]
    for where in (acct / "people", people["anna"], people["ben"] / "secret"):
        assert b.listing(where)["error"], where


def test_a_person_sees_and_starts_only_in_their_own_folder(
        tmp_path, monkeypatch, people):
    refs, form = _form(tmp_path, monkeypatch,
                       {"me": people["anna"], "shared": people["acct"] / "delfin"})
    monkeypatch.setattr(AS, "_live_session_in", lambda target: "", raising=False)
    for where, why in ((people["ben"] / "secret", "another person"),
                       (people["acct"] / "people", "another person"),
                       (people["acct"] / "projects", "belongs to the account"),
                       (people["acct"], "home directories")):
        form["workdir"].value = str(where)
        assert _started(refs, form) == [], where
        assert why in refs["notice"].value, (where, refs["notice"].value)
    offered = AS.workspace_choices(None, str(people["ben"]) + "/")
    assert not any("/ben" in p for p in offered)


def test_a_person_may_use_delfins_own_folders_of_the_account(people):
    acct = people["acct"].resolve()
    bound = FB.Boundary(home=people["anna"], known=[acct / "delfin"])
    assert bound.is_person and bound.account == acct
    assert bound.allows(people["anna"] / "notes")
    assert bound.allows(acct / "delfin" / "src")             # the checkout
    assert bound.refusal(acct / "projects") == FB.OWNER_FOLDER
    assert bound.refusal(people["ben"]) == FB.OTHER_PERSON
    assert bound.refusal(acct)                               # holds the people


def test_a_folder_owned_by_another_account_beside_the_home_is_a_home(
        homes, monkeypatch):
    # Seen from another uid, the folder beside the home is someone else's.
    real_uid = os.getuid()
    monkeypatch.setattr(FB.os, "getuid", lambda: real_uid + 4242)
    homes_found = FB._other_homes(homes["me"].resolve())
    assert homes["other"].resolve() in homes_found
    assert homes["me"].resolve() not in homes_found


# -- a folder swapped for a link while it is opened ----------------------------

def _swap_on_check(monkeypatch, folder: Path, to: Path):
    """Replace *folder* by a link to *to* right after the browser checked
    it (the moment between the check and the read)."""
    real = FB._readable
    done = []

    def check(p):
        ok = real(p)
        if not done and Path(p) == folder.resolve():
            done.append(1)
            folder.rename(folder.with_name(folder.name + "_moved"))
            folder.symlink_to(to)
        return ok

    monkeypatch.setattr(FB, "_readable", check)


def test_a_folder_swapped_for_a_link_is_not_listed(homes, monkeypatch):
    (homes["other"] / "private" / "secret_sub").mkdir()
    b = FB.Browser(home=homes["me"])
    _swap_on_check(monkeypatch, homes["me"] / "projects",
                   homes["other"] / "private")
    got = b.listing(homes["me"] / "projects")
    assert "secret_sub" not in _names(got) and got["error"]


@pytest.mark.parametrize("proc", [True, False], ids=["proc", "no-proc"])
def test_a_parent_swapped_for_a_link_is_not_listed(homes, monkeypatch, proc):
    if not proc:
        # A system without /proc (macOS): the descriptor is compared with
        # the folder it was opened as.
        real_readlink = os.readlink

        def readlink(path, *a, **k):
            if str(path).startswith("/proc/self/fd/"):
                raise OSError("no /proc here")
            return real_readlink(path, *a, **k)

        monkeypatch.setattr(FB.os, "readlink", readlink)
    (homes["other"] / "nmr" / "secret_sub").mkdir(parents=True)
    b = FB.Browser(home=homes["me"])
    projects = homes["me"] / "projects"
    real = FB._readable
    done = []

    def check(p):
        ok = real(p)
        if not done and Path(p) == (projects / "nmr").resolve():
            done.append(1)
            projects.rename(projects.with_name("projects_moved"))
            projects.symlink_to(homes["other"])
        return ok

    monkeypatch.setattr(FB, "_readable", check)
    got = b.listing(projects / "nmr")
    assert "secret_sub" not in _names(got) and got["error"]


# -- quick-access roots ---------------------------------------------------------

def test_the_file_system_root_is_no_quick_access_root(homes, tmp_path):
    anchor = Path(tmp_path.anchor)
    b = FB.Browser(home=homes["me"], roots=[anchor])
    assert anchor not in b.roots
    assert b.listing(tmp_path / "opt")["error"]


def test_a_root_in_another_home_is_dropped_for_a_home_outside_home(
        tmp_path, monkeypatch, homes):
    me = tmp_path / "srv" / "me"
    me.mkdir(parents=True)
    _fence_other(monkeypatch, homes)
    b = FB.Browser(home=me, roots=[homes["other"] / "private"])
    assert b.roots == [me.resolve()]
    assert b.listing(homes["other"] / "private")["error"]


def test_a_quick_access_root_outside_the_home_and_delfins_folders_is_dropped(
        homes, tmp_path):
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    b = FB.Browser(home=homes["me"], roots=[elsewhere])
    assert b.roots == [homes["me"].resolve()]
    assert b.listing(elsewhere)["error"]


# -- hidden folders -------------------------------------------------------------

def test_a_typed_hidden_folder_in_the_home_opens_and_is_gone_into(
        tmp_path, monkeypatch, homes):
    _refs, form = _form(tmp_path, monkeypatch, homes)
    cache = (homes["me"] / ".cache").resolve()
    (cache / "sub").mkdir()
    form["workdir"].value = str(cache) + "/"
    assert form["folder_at"]() == str(cache)
    _double_click(form, cache / "sub")
    assert form["folder_at"]() == str(cache / "sub")


def test_a_hidden_folder_is_not_reached_by_a_click(tmp_path, monkeypatch, homes):
    refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    _double_click(form, me / ".cache")
    assert form["folder_at"]() == str(me)
    assert "Hidden" in refs["notice"].value


def test_a_typed_hidden_folder_outside_the_home_is_refused(
        tmp_path, monkeypatch, homes):
    git = homes["shared"] / ".git"
    git.mkdir()
    _refs, form = _form(tmp_path, monkeypatch, homes)
    form["workdir"].value = str(git.resolve()) + "/"
    assert form["folder_at"]() != str(git.resolve())


# -- Open: going in without a double-click ---------------------------------------

def test_open_goes_into_the_selected_folder(tmp_path, monkeypatch, homes):
    _refs, form = _form(tmp_path, monkeypatch, homes)
    me = homes["me"].resolve()
    go = form.get("folder_go")
    assert go is not None, "no Open button"
    _rows(form)[str(me / "projects")].click()
    assert not go.disabled
    go.click()
    assert form["folder_at"]() == str(me / "projects")
    assert go.disabled                       # nothing selected inside yet
    _rows(form)[str(me / "projects" / "nmr")].click()
    assert not go.disabled


def test_enter_on_a_folder_row_goes_into_it():
    js = AS._PATH_KEYS_JS
    keydown = js[js.index("'keydown'"):]
    keydown = keydown[:keydown.index("}, true);")]
    assert "'Enter'" in keydown and ".delfin-folder-row" in keydown
