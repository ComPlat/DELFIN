"""The session list's presentation answers through the path it has always had.

The sidebar CSS, the page scripts, the label, the dot and the init-script
registry were the top of ``delfin/dashboard/agent_sessions.py`` and are now
``delfin/dashboard/session_list_style.py``. Two things have to hold for every
caller and every test to be unaffected:

* the OLD path still answers -- ``agent_sessions.session_label`` is the same
  function object, ``agent_sessions._SIDEBAR_CSS`` the same string;
* a value PATCHED on the old path still bites inside the function that moved.
  A re-export alone would not do that: after the move the function resolves its
  names in the new module's globals, so a patch set on the old module would be
  read by nobody and a patched test would quietly stop testing what it says.

So each test below patches a name on ``delfin.dashboard.agent_sessions`` and
then calls the function THROUGH that same old path, and asserts the patched
value is what the answer uses. A control case in each test calls the same
function with nothing patched and asserts the ordinary answer, so the test can
fail for the reason it names rather than passing on any change.
"""

from __future__ import annotations

import types

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets                                # noqa: E402

from delfin.agent import scheduler as S                     # noqa: E402
from delfin.dashboard import agent_sessions as AS           # noqa: E402
from delfin.dashboard import session_list_style as SLS      # noqa: E402
from delfin.dashboard.context import DashboardContext       # noqa: E402


def test_the_sidebar_css_and_the_page_scripts_are_the_same_strings():
    """The constants are re-exported, not rebuilt: the tab builder reads the
    very objects the new module holds, so the page it emits cannot drift."""
    assert AS._SIDEBAR_CSS is SLS._SIDEBAR_CSS
    assert AS._PATH_KEYS_JS is SLS._PATH_KEYS_JS
    assert AS._COMPLETE_JS is SLS._COMPLETE_JS
    assert AS._RESUME_KEYS_JS is SLS._RESUME_KEYS_JS
    assert AS._RENAME_KEYS_JS is SLS._RENAME_KEYS_JS
    assert AS._SPLITTER_INIT_JS is SLS._SPLITTER_INIT_JS
    assert AS.KEPT_PILL is SLS.KEPT_PILL
    assert AS.BACKGROUND_TAG is SLS.BACKGROUND_TAG
    assert ".delfin-session-shell" in AS._SIDEBAR_CSS
    assert "window.__delfinPathKeys" in AS._PATH_KEYS_JS


def test_the_label_ceiling_patched_on_the_old_path_is_the_one_truncation_uses(
        monkeypatch):
    """``_LABEL_MAX`` is read by ``session_label``, which moved.

    Patched on the OLD path at 10, a 23-character title must be cut to what ten
    characters allow; with nothing patched the same title comes back whole. A
    re-export without the run-time lookup fails the first assert (the label
    would still be cut at 40 and come back unshortened).
    """
    title = "alpha beta gamma delta"                   # 22 characters
    assert AS.session_label(title) == title             # control: under 40

    monkeypatch.setattr(AS, "_LABEL_MAX", 10)
    assert AS.session_label(title) == "alpha\u2026"      # word boundary at 10


def test_the_dot_classes_patched_on_the_old_path_are_the_ones_a_row_gets(
        monkeypatch):
    """``session_dot`` reads ``_DOT_CLASSES``; patched through the old path, the
    row must carry the patched class, and the ordinary class without it."""
    assert AS.session_dot(busy=True, needs=False, unseen=False) == \
        "delfin-session-busy"                          # control

    monkeypatch.setattr(AS, "_DOT_CLASSES",
                        dict(AS._DOT_CLASSES, busy="patched-busy"))
    assert AS.session_dot(busy=True, needs=False, unseen=False) == "patched-busy"


def test_the_init_script_registry_patched_on_the_old_path_is_the_one_read(
        monkeypatch):
    """``_register_init_js`` reads ``_REGISTERED_INIT_JS``.

    A patch that replaces the module-level registry with a fresh set is the
    shape a test uses to isolate itself; against the OLD path it must be the
    set the function consults, or the guard would double-register into the
    real one and the isolation would be pretend.
    """
    sent = []
    ctx = types.SimpleNamespace(add_init_js=sent.append)   # kept alive below
    key = (id(ctx), hash("A()"))

    # The control, nothing patched: the module-level registry is the one the
    # guard fills, and the same script twice is registered once.
    AS._register_init_js(ctx, "A()")
    assert key in SLS._REGISTERED_INIT_JS
    assert sent == ["A()"]
    AS._register_init_js(ctx, "A()")
    assert sent == ["A()"]

    # Patched on the old path: the replacement set is what the guard consults,
    # so the script it does not hold yet is registered again -- against a
    # function reading only the new module's globals this call is skipped.
    fresh = set()
    monkeypatch.setattr(AS, "_REGISTERED_INIT_JS", fresh)
    AS._register_init_js(ctx, "A()")
    assert sent == ["A()", "A()"]
    assert key in fresh


class _Build:
    """Stands in for tab_agent.create_tab (same stub as the session tests)."""

    def __init__(self):
        self.contexts = []

    def __call__(self, ctx):
        state = {"active_session_id": ctx.initial_session_id or "",
                 "chat_messages": [], "streaming": False, "engine": None}
        ctx.agent_state = state
        self.contexts.append(ctx)
        return widgets.VBox(), {
            "state": state,
            "shutdown": lambda: None,
            "workspace": lambda: ctx.agent_workspace,
        }


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", tmp_path / "open.json")
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    monkeypatch.delenv("DELFIN_RESUME_SESSION", raising=False)
    for name in ("launch", "calc", "agent_workspace", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "launch"))
    monkeypatch.setattr(AS, "_saved_session", lambda sid: None)
    return tmp_path


def _ctx(tmp_path):
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           agent_dir=tmp_path / "agent_workspace",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    return ctx


def _html_values(widget):
    for child in getattr(widget, "children", ()) or ():
        if isinstance(child, widgets.HTML):
            yield child.value
        yield from _html_values(child)


def test_a_patch_on_the_old_path_changes_the_tab_create_tab_builds(home):
    """``create_tab`` reads the sidebar CSS from THIS module's namespace:
    patching ``AS._SIDEBAR_CSS`` must land in the widget tree it really
    builds.

    The failure this pins: a split that made ``create_tab`` read
    ``session_list_style._SIDEBAR_CSS`` directly would pass every read-only
    test (the re-export still answers the same object) and silently detach
    every monkeypatch on the old path. Reading ``create_tab``'s source for
    the name would not catch that: a mention is not a call.
    """
    marker = "<style>/*delfin-sas-marker*/</style>"

    # Patch the name create_tab resolves -- agent_sessions' own global, not
    # the moved one; the re-import is what routes it into the tab.
    old = AS._SIDEBAR_CSS
    AS._SIDEBAR_CSS = marker
    try:
        _widget, _refs = AS.create_tab(_ctx(home), build=_Build())
        values = list(_html_values(_widget))
    finally:
        AS._SIDEBAR_CSS = old
    assert any(marker in v for v in values), (
        "create_tab did not read _SIDEBAR_CSS through agent_sessions -- "
        "a monkeypatch on the old path no longer bites")


def test_the_unpatched_tab_builds_the_real_css(home):
    """CONTROL: without a patch the tab carries the real chrome."""
    _widget, _refs = AS.create_tab(_ctx(home), build=_Build())
    values = list(_html_values(_widget))
    assert any(".delfin-session-shell" in v for v in values)
    joined = " ".join(values)
    assert "__delfinPathKeys" in joined or "delfin-sessions-js" in joined
