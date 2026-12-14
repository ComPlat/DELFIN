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

import ipywidgets as widgets

from delfin.agent import scheduler as S
from delfin.dashboard import agent_sessions as AS
from delfin.dashboard.context import DashboardContext

# ``ipywidgets`` is a core dependency (the dashboard does not import without
# it), so it is imported plainly: an ``importorskip`` here would be a skip that
# can never fire legitimately and would only hide this file's claims.
#
# ``session_list_style`` is imported INSIDE ``_moved`` and the tests that need
# it, never at module scope: on the base that module does not exist, and a
# module-level import turns the whole file into a collection error -- an error
# is not a red test, and the land stage is right to refuse one as a verdict.


def _moved(name: str):
    """The new module, after proving ``name`` is DEFINED there.

    Without this the tests below are green on the base too: the functions were
    always reachable as ``agent_sessions.<name>``, so a test that only calls
    them measures behaviour that did not change. What changed is WHERE they are
    defined, so every test states that premise and fails on the base with this
    ImportError -- the module it is about does not exist there.

    The ``__module__`` half matters for the callables: a copy that merely
    imported them back into the new module would pass a bare ``in vars`` test.
    """
    from delfin.dashboard import session_list_style as SLS

    assert name in vars(SLS), f"{name} is not in session_list_style"
    obj = vars(SLS)[name]
    if hasattr(obj, "__module__"):
        assert obj.__module__ == SLS.__name__, (
            f"{name} is defined in {obj.__module__}, not session_list_style")
    return SLS


def test_the_sidebar_css_and_the_page_scripts_are_the_same_strings():
    """The constants are re-exported, not rebuilt: the tab builder reads the
    very objects the new module holds, so the page it emits cannot drift."""
    from delfin.dashboard import session_list_style as SLS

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
    _moved("session_label")
    title = "alpha beta gamma delta"                   # 22 characters
    assert AS.session_label(title) == title             # control: under 40

    monkeypatch.setattr(AS, "_LABEL_MAX", 10)
    assert AS.session_label(title) == "alpha\u2026"      # word boundary at 10


def test_the_dot_classes_patched_on_the_old_path_are_the_ones_a_row_gets(
        monkeypatch):
    """``session_dot`` reads ``_DOT_CLASSES``; patched through the old path, the
    row must carry the patched class, and the ordinary class without it."""
    _moved("session_dot")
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
    from delfin.dashboard import session_list_style as SLS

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
    _moved("_SIDEBAR_CSS")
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
    _moved("_SIDEBAR_CSS")
    _widget, _refs = AS.create_tab(_ctx(home), build=_Build())
    values = list(_html_values(_widget))
    assert any(".delfin-session-shell" in v for v in values)
    joined = " ".join(values)
    assert "__delfinPathKeys" in joined or "delfin-sessions-js" in joined


def test_the_dashboards_own_agent_tab_builds_the_moved_chrome(home):
    """The page's entry point, not this module's helper: the tab the dashboard
    actually puts on screen carries the moved stylesheet.

    ``delfin.dashboard.agent_tab_with_session_list`` is what ``create_dashboard``
    calls for the Agent tab (``delfin/dashboard/__init__.py:47``), and it
    resolves ``agent_sessions.create_tab`` itself. Driving it is the difference
    between "the function exists" and "the page reaches it": a split that broke
    that call would leave the note in its ``except`` branch instead of the
    session list, which the assertion on the chrome rules out.
    """
    _moved("_SIDEBAR_CSS")
    from delfin.dashboard import agent_tab_with_session_list

    widget = agent_tab_with_session_list(_ctx(home))
    values = list(_html_values(widget))
    joined = " ".join(values)
    assert ".delfin-session-shell" in joined, (
        "the dashboard's Agent tab did not carry the session list's chrome")
    assert "delfin-agent-fallback-note" not in joined, (
        "the Agent tab fell back to the single tab: agent_sessions.create_tab "
        "raised through the page's own path")



def test_a_title_inside_the_budget_comes_back_whole_and_over_it_is_cut(
        monkeypatch):
    """The two sides of the ceiling's comparison, and the empty-label rule.

    ``session_label`` decides with ``len(line) <= limit``: a title EQUAL to the
    budget is returned intact, one character longer is cut and ellipsised. A
    mutant that swaps the operator turns the first into a truncated label, so
    the equal-to-budget case is the one that names the boundary, and the
    over-budget case is the control that must be cut either way.

    The budget is lowered to 10 first: at the default 40 every title below is
    inside it and nothing would be cut.
    """
    _moved("session_label")
    monkeypatch.setattr(AS, "_LABEL_MAX", 10)
    exact = "x" * 10                                     # exactly the budget
    assert AS.session_label(exact) == exact              # not cut
    assert AS.session_label("x" * 9) == "x" * 9
    assert AS.session_label("x" * 11) == "x" * 10 + "\u2026"   # one over

    # A title that is nothing but markup has no first line to show, so the id
    # is what the row gets -- the fallback after the loop.
    assert AS.session_label("###   ***", "abcdef123456") == "Session abcdef12"
    assert AS.session_label("", "") == "Untitled session"


def test_the_label_budget_patched_on_the_old_path_is_the_one_each_call_uses(
        monkeypatch):
    """The budget is read per CALL, not captured once.

    Two calls at two different budgets in the same process: at 4 the title is
    cut on its first word ("alph"), at 8 the word boundary keeps "alpha" and
    drops the fragment "be" that would end mid-word. A reader that bound the
    limit once cannot answer both.
    """
    _moved("session_label")
    title = "alpha beta gamma delta"
    monkeypatch.setattr(AS, "_LABEL_MAX", 4)
    assert AS.session_label(title) == "alph\u2026"
    monkeypatch.setattr(AS, "_LABEL_MAX", 8)
    assert AS.session_label(title) == "alpha\u2026"


def test_a_word_boundary_that_leaves_too_little_falls_back_to_the_character_cut(
        monkeypatch):
    """Below half the budget the word boundary is abandoned.

    At 10 a title that opens with a long unbroken run has no usable space
    inside the budget: ``line[:10].rsplit()`` leaves "abcd" -- four characters,
    under half the budget -- so the character cut says more and the label keeps
    the first ten characters before the ellipsis. The control has a boundary
    that leaves five, which is not under half, so it is kept and the fragment
    after it is dropped.
    """
    _moved("session_label")
    monkeypatch.setattr(AS, "_LABEL_MAX", 10)
    assert AS.session_label("abcdefghijklmnop rest") == "abcdefghij\u2026"
    assert AS.session_label("abcd efghijkl") == "abcd efghi\u2026"   # fallback
    assert AS.session_label("abcde fghijkl") == "abcde\u2026"        # kept


def test_a_session_waiting_on_an_approval_open_question_or_plan_needs_you():
    """``needs_you`` answers for the three sources the row's dot depends on.

    It is the function behind the orange dot (``agent_sessions.py:1800``), and
    the three branches are independent: each is given its own state below, so a
    mutant that negates one condition or flips one return is caught by the
    other two still answering False.
    """
    _moved("needs_you")

    class _Broker:
        _pending = True

    class _UnsetEvent:
        def is_set(self):
            return False

    class _SetEvent:
        def is_set(self):
            return True

    assert AS.needs_you({}) is False                       # nothing to show
    assert AS.needs_you({"streaming": True}) is False      # busy is not "needs"
    assert AS.needs_you({"_kit_confirm_broker": _Broker()}) is True
    assert AS.needs_you({"_ask_user_event": _UnsetEvent()}) is True
    assert AS.needs_you({"_pending_plan_body": "## plan"}) is True
    # Each source alone gives False when it says so; the others do not leak in.
    assert AS.needs_you({"_ask_user_event": _SetEvent()}) is False
    assert AS.needs_you({"_pending_plan_body": ""}) is False
    assert AS.needs_you({"_kit_confirm_broker": None}) is False
    # A state that raises while being read must answer False, not propagate.
    class _Raises(dict):
        def get(self, key, default=None):
            raise RuntimeError("state is not a dict")

    assert AS.needs_you(_Raises()) is False


def test_the_row_class_order_is_needs_then_busy_then_unseen_then_none():
    """One dot per row: the order is the meaning.

    Needs beats busy beats unseen, and a row that is none of them carries no
    dot class. All four branches and the empty return are asserted, so flipping
    a return or negating a condition changes an answer here.
    """
    _moved("session_dot")
    assert AS.session_dot(busy=False, needs=True, unseen=False) == \
        "delfin-session-needs"
    assert AS.session_dot(busy=True, needs=True, unseen=True) == \
        "delfin-session-needs"                            # needs wins
    assert AS.session_dot(busy=True, needs=False, unseen=True) == \
        "delfin-session-busy"                             # busy beats unseen
    assert AS.session_dot(busy=False, needs=False, unseen=True) == \
        "delfin-session-unseen"
    assert AS.session_dot(busy=False, needs=False, unseen=False) == ""
