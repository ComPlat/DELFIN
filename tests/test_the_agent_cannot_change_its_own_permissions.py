"""The agent cannot move its own permission profile or mode, and a /ui click
that writes waits for the person.

Before (measured on the tree this branch starts from, driving the Agent tab's
own ACTION dispatcher with a scripted model reply):

* ``ACTION: /ui perm value all_free`` under Plan moved the profile to
  ``all_free`` (Bypass). ``/perms`` is reserved for the person, but the
  selector behind it is a /ui control; its tier was 2 ("value") and its zone
  was read from the text ``value all_free``, which resolves inside calc/,
  where Plan allows tier 2.
* ``ACTION: /ui mode value solo`` switched the mode the same way.
* ``ACTION: /ui input value /perms all_free`` + ``ACTION: /ui send-btn click``
  ran ``/perms all_free`` through the Send button.
* ``/ui remote-to-calc-btn``, ``remote-rename-btn``, ``remote-new-folder-btn``,
  ``remote-duplicate-btn``, ``calc-rename-btn`` and ``calc-new-folder-btn``
  clicks ran at once, even under Plan: a click was tier 3 only when its alias
  contained one of seven keywords.

After: the Perms and Mode selectors only answer ``show`` and ``options`` to
``/ui``; Send refuses to carry a command only the person may run; every
clickable alias has an explicit risk in ``ui_click_policy.CLICK_RISK``, and
the remote archive's writes and every DESTRUCTIVE control wait for the
person's Approve in every profile.
"""

from __future__ import annotations

import gc
import threading
import types

import pytest

from delfin.dashboard import control_vocabulary as cv
from delfin.dashboard import ui_click_policy as policy

_WRITING_CLICKS = (
    "remote-to-calc-btn", "remote-rename-btn", "remote-new-folder-btn",
    "remote-duplicate-btn", "calc-rename-btn", "calc-new-folder-btn",
)

# Clicks that were tier 3 under the keyword rule; none may become cheaper.
_WAS_TIER3 = (
    "submit-btn", "orca-submit-btn", "calc-recalc-btn",
    "calc-submit-recalc-btn", "calc-ssh-btn", "calc-to-archive-btn",
    "calc-override-btn", "remote-to-archive-btn", "remote-transfers-btn",
    "remote-transfers-refresh-btn",
)


# --- the tables -----------------------------------------------------------

def test_every_clickable_control_has_a_decided_risk():
    clickable = {a for a, d in cv.DOCS.items()
                 if d.get("type") in ("Button", "ToggleButton")}
    assert clickable - set(policy.CLICK_RISK) == set()
    assert set(policy.CLICK_RISK) - set(cv.aliases()) == set()


def test_what_the_vocabulary_calls_destructive_waits_for_the_person():
    for alias, doc in cv.DOCS.items():
        purpose = doc.get("purpose", "")
        if "(DESTRUCTIVE)" in purpose:
            assert policy.click_risk(alias) in (policy.CONFIRM, policy.BLOCKED), alias
        if "(BLOCKED)" in purpose:
            assert policy.click_risk(alias) == policy.BLOCKED, alias


def test_the_remote_archive_writes_only_with_the_persons_approve():
    for alias in ("remote-to-calc-btn", "remote-to-archive-btn",
                  "remote-rename-btn", "remote-new-folder-btn",
                  "remote-duplicate-btn", "remote-download-btn"):
        assert alias in policy.confirm_aliases(), alias
    assert "remote-delete-btn" in policy.blocked_aliases()


@pytest.mark.parametrize("alias", _WAS_TIER3)
def test_no_click_became_cheaper(alias):
    from delfin.dashboard.tab_agent import _command_tier
    assert _command_tier(f"/ui {alias} click") == 3


@pytest.mark.parametrize("alias", _WRITING_CLICKS)
def test_a_writing_click_is_a_mutation(alias):
    from delfin.dashboard.tab_agent import _command_tier
    assert _command_tier(f"/ui {alias} click") == 3


def test_an_unknown_alias_fails_closed():
    assert policy.click_tier("not-a-control-btn") == 3


def test_every_alias_of_the_selectors_is_protected():
    targets = {a for a, _t, ref in cv.CONTROLS
               if ref in ("perm_dropdown", "mode_dropdown")}
    assert targets and targets == policy.person_only_aliases()
    for alias in targets:
        for prop in ("value", "replace", "disabled", "visible", "text",
                     "style", "click", "width"):
            assert policy.refusal(alias, prop), (alias, prop)
        for prop in ("show", "options"):
            assert policy.refusal(alias, prop) == "", (alias, prop)


# --- the Agent tab's own dispatcher ---------------------------------------

@pytest.fixture()
def tab(tmp_path, monkeypatch):
    """A headless Agent tab with stand-in Calculations and Remote Archive
    buttons that record their clicks; HOME is private, so a mode switch
    cannot reach the developer's settings."""
    widgets = pytest.importorskip("ipywidgets")
    from delfin.agent import scheduler as S
    from delfin.dashboard import tab_agent
    from delfin.dashboard.context import DashboardContext

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    monkeypatch.setattr(threading.Thread, "start", lambda self: None)
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    clicks: list[str] = []

    def button(name):
        b = widgets.Button(description=name)
        b.on_click(lambda _b: clicks.append(name))
        return b

    by_ref = {ref: alias for alias, _t, ref in cv.CONTROLS}
    ctx.calc_browser_refs = {r: button(by_ref[r]) for r in (
        "calc_rename_btn", "calc_new_folder_btn", "calc_copy_path_btn")}
    ctx.remote_archive_refs = {r: button(by_ref[r]) for r in (
        "transfer_back_btn", "rename_btn", "new_folder_btn", "duplicate_btn")}
    tab_widget, refs = tab_agent.create_tab(ctx)
    state = refs["state"]

    def closure(name):
        for o in gc.get_objects():
            if (isinstance(o, types.FunctionType)
                    and o.__module__ == tab_agent.__name__
                    and o.__qualname__ == f"create_tab.<locals>.{name}"):
                free = o.__code__.co_freevars
                if ("state" in free and o.__closure__[
                        free.index("state")].cell_contents is state):
                    return o
        raise AssertionError(name)

    def walk(w, seen):
        if id(w) in seen:
            return
        seen.add(id(w))
        yield w
        for c in getattr(w, "children", ()) or ():
            yield from walk(c, seen)

    def dropdown_with(value):
        for w in walk(tab_widget, set()):
            if isinstance(w, widgets.Dropdown):
                vals = [o[1] if isinstance(o, tuple) else o for o in w.options]
                if value in vals:
                    return w
        raise AssertionError(value)

    ns = types.SimpleNamespace(
        state=state, clicks=clicks, auto_exec=closure("_dashboard_auto_exec"),
        perm=dropdown_with("all_free"), mode=dropdown_with("dashboard"),
        approve=next(w for w in walk(tab_widget, set())
                     if isinstance(w, widgets.Button)
                     and w.description == "Approve (Enter)"))

    def profile(name):
        ns.perm.disabled = False
        ns.perm.value = name
        state["_perm_profile"] = name
    ns.profile = profile
    return ns


def _said(tab, n):
    return " ".join(str(m["content"]) for m in tab.state["chat_messages"][n:])


def test_the_agent_cannot_set_the_permission_profile(tab):
    tab.profile("plan")
    n = len(tab.state["chat_messages"])
    tab.auto_exec("ACTION: /ui perm value all_free\n")
    assert tab.perm.value == "plan"
    assert tab.state["_perm_profile"] == "plan"
    assert "Refused" in _said(tab, n)


def test_the_agent_cannot_set_the_mode(tab):
    before = tab.mode.value
    target = "solo" if before != "solo" else "dashboard"
    n = len(tab.state["chat_messages"])
    tab.auto_exec(f"ACTION: /ui mode value {target}\n")
    assert tab.mode.value == before
    assert "Refused" in _said(tab, n)


@pytest.mark.parametrize("line", ["/perms all_free", "/ui perm value all_free",
                                  "/perm-cycle"])
def test_the_send_button_does_not_carry_the_persons_command(tab, line):
    tab.profile("plan")
    n = len(tab.state["chat_messages"])
    tab.auto_exec(f"ACTION: /ui input value {line}\nACTION: /ui send-btn click\n")
    assert tab.perm.value == "plan"
    assert tab.state["_perm_profile"] == "plan"
    assert "Refused" in _said(tab, n)


@pytest.mark.parametrize("alias", _WRITING_CLICKS)
def test_plan_does_not_click_a_writing_button(tab, alias):
    tab.profile("plan")
    tab.auto_exec(f"ACTION: /ui {alias} click\n")
    assert tab.clicks == []


@pytest.mark.parametrize("alias", _WRITING_CLICKS)
def test_bypass_still_asks_before_a_writing_click(tab, alias):
    """all_free skips the batch gate for calc/; the click itself still waits
    for the person, and their Approve is what presses it."""
    tab.profile("all_free")
    tab.auto_exec(f"ACTION: /ui {alias} click\n")
    assert tab.clicks == []
    pending = tab.state.get("_pending_dashboard_action")
    assert pending and pending["action_id"] == f"ui-click-{alias}"
    tab.approve.click()
    assert tab.clicks == [alias]


def test_what_the_agent_may_do_still_runs(tab):
    tab.profile("plan")
    n = len(tab.state["chat_messages"])
    tab.auto_exec("ACTION: /ui calc-copy-path-btn click\n"
                  "ACTION: /ui perm show\n"
                  "ACTION: /ui perm options\n"
                  "ACTION: /ui input value hello\n")
    said = _said(tab, n)
    assert tab.clicks == ["calc-copy-path-btn"]
    assert "Widget 'perm'" in said and "'perm' options" in said
    assert "Refused" not in said
    assert tab.perm.value == "plan"


def test_send_names_the_reason_before_the_line_runs():
    """Refused at the click, before the line reaches the dispatcher, and an
    ordinary line or a read of the selector is still sent."""
    def reserved(line):
        return line.split()[0] in ("/perms", "/perm-cycle")
    assert policy.refusal("send-btn", "click", "/perms all_free", reserved)
    assert policy.refusal("send-btn", "click", "/ui perm value all_free", reserved)
    assert policy.refusal("send-btn", "click", "/ui mode value solo", None)
    assert policy.refusal("send-btn", "click", "/ui perm show", reserved) == ""
    assert policy.refusal("send-btn", "click", "hello", reserved) == ""
    assert policy.refusal("send-btn", "click", "", reserved) == ""
