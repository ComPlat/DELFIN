"""A window of its own: the URL, the page it builds, and what it attaches to.

The person wants the agent beside the home tab, in a second browser window,
on the SAME running session -- no second session, no second agent process,
nothing lost or doubled between the two, and closing either window leaving
the session alone.

Three things are measured here, each at the product's own entry point:

* the REQUEST: ``?only=agent&agent=<id>`` parses, and the address of a
  session's window is built from the page's own request URL
  (``agent_window``). Driven through the module the dashboard uses.
* the CONTROL: the agent tab carries a plain link to that address -- the
  person's own click, so no popup blocker decides -- and it carries it only
  where a window of its own can be opened (a session windows attach to,
  not one running in this kernel, and not inside the solo window itself).
  Driven through ``agent_sessions.create_tab`` itself, not a helper.

Why the session it opens is not driven here: attaching to a session is the
service's, and this suite cannot reach a private service in this
environment (its connections are proxied, so the service cannot tell the
test from an agent -- recorded in scratch/PR.md). What a solo window must
NOT do is measured instead, because that is the part that could break the
session: it must not take a session over into its own kernel and must not
rewrite the browser's list of open sessions. Those are the two functions
that would do it.
"""

from __future__ import annotations

import os

import pytest

from delfin.dashboard import agent_window as W

SID = "0123456789abcdef0123456789abcdef"


# -- the request ------------------------------------------------------------------

def test_the_query_names_one_session_and_one_tab():
    got = W.request_from_url(
        f"http://h:8888/voila/render/d.ipynb?only=agent&agent={SID}&token=x")
    assert got == {"solo": True, "session": SID}


def test_anything_else_is_the_whole_dashboard():
    """A typo must not quietly give a page with one tab: the person would
    lose every other tab and not know why."""
    for url in ("", "http://h/d.ipynb", "http://h/d.ipynb?only=agentx&agent=" + SID,
                "http://h/d.ipynb?only=home&agent=" + SID,
                "http://h/d.ipynb?session=kept-1234"):
        assert W.request_from_url(url)["solo"] is False, url
        assert W.request_from_url(url)["session"] == "", url


def test_a_session_id_with_an_ampersand_cannot_become_a_second_parameter():
    """A value that splits into two parameters is not a session id.

    Unquoted, ``a&b`` would split into a second parameter and the window
    would open a different session. The URL allow-list refuses it outright
    (a minted id is 32 lowercase hex and carries no ``&``), so no address
    is built for it at all -- which is stronger than quoting it: nothing
    downstream can unquote the value back into a second parameter.
    """
    href = W.solo_url(request_url="http://h:1/voila/render/d.ipynb?only=agent&agent=a%26b")
    assert href == ""
    # A real id round-trips quoted-safe, so the refusal is about the value,
    # not about the path being unable to carry one.
    ok = W.solo_url(request_url="http://h:1/voila/render/d.ipynb?only=agent&agent=" + SID)
    assert ok.endswith(f"?only=agent&agent={SID}")
    assert "agent=a&b" not in ok


def test_the_address_is_the_pages_own_path():
    """Relative to the page's origin, so it works under whatever host, port
    or prefix the browser used (an ssh forward, a tunnel), and carries no
    server token -- the browser holds the login cookie."""
    href = W.solo_url(request_url=f"http://elsewhere:9/prefix/voila/render/d.ipynb"
                                  f"?only=agent&agent={SID}&token=secret")
    assert href == f"/prefix/voila/render/d.ipynb?only=agent&agent={SID}"
    assert "token" not in href
    assert "elsewhere" not in href


def test_no_request_url_means_no_address():
    """Outside a render there is no path to return to; a guessed one would
    open the wrong page, which is worse than no link."""
    assert W.solo_url(env={}) == ""
    assert W.solo_url(request_url="") == ""


def test_the_link_is_the_persons_own_click():
    href = f"/voila/render/d.ipynb?only=agent&agent={SID}"
    markup = W.solo_link_html(href)
    assert 'target="_blank"' in markup
    assert 'rel="noopener' in markup
    # The attribute carries the address HTML-escaped (`&` is `&amp;` in
    # markup): the browser reads one query with one `&`, so this is the
    # same href, not a mangled one.
    import html as _html
    assert f'href="{_html.escape(href, quote=True)}"' in markup
    # No script: a popup a page opens without a click is what blockers stop.
    assert "window.open" not in markup
    assert "<script" not in markup
    assert W.solo_link_html("") == ""
    # Drawn as the button beside Keep session (agent_sessions._SIDEBAR_CSS).
    assert 'class="delfin-agent-own-window"' in markup and "<svg" in markup
    from delfin.dashboard import agent_sessions as AS
    assert "a.delfin-agent-own-window {" in AS._SIDEBAR_CSS


def test_a_path_with_two_leading_slashes_gives_no_address():
    """`//evil.example/...` as the page's path would make a protocol-relative
    link to another host; such a page gets no link at all."""
    assert W.solo_url(SID, request_url="http://h//evil.example/voila/render/d.ipynb") == ""
    assert W.solo_url(SID, request_url="http://h:8888/voila/render/d.ipynb").startswith(
        "/voila/render/d.ipynb?")


def test_the_solo_rules_are_scoped_to_the_solo_page():
    """Every rule must be under the marker class, or a normal dashboard
    would lose its tab bar."""
    css = W.solo_css()
    for rule in css.split("}")[:-1]:
        selector = rule.split("{")[0]
        assert W.SOLO_PAGE_CLASS in selector, selector
    assert ".lm-TabBar" in css


def test_the_hidden_bar_is_the_bar_the_repo_sizes():
    """The rule must name the element that exists: the dashboard's tab bar
    is ``.jupyter-widgets.jupyter-widget-tab.delfin-dashboard-tabs``
    (helpers._BAR), and a rule for a class no element carries hides
    nothing -- which is how a solo page keeps a bar it was meant to lose."""
    from delfin.dashboard import helpers
    css = W.solo_css()
    bar_rule = [r for r in css.split("}") if ".lm-TabBar" in r]
    assert bar_rule, "no rule hides the tab bar"
    for rule in bar_rule:
        assert ".jupyter-widget-tab" in rule, rule
        assert helpers.DASHBOARD_TABS_CLASS in rule, rule


def test_the_solo_page_does_not_guess_a_height():
    """The agent tab sizes itself from a MEASURED top edge
    (tab_agent._MEASURE_AGENT_TOP_JS -> --delfin-agent-top). A height rule
    here that subtracted the tab bar again would subtract it twice, so the
    solo layout must remove elements and never compute a height of its own.
    """
    css = W.solo_css()
    assert "100vh" not in css, css
    assert "--delfin-agent-top" not in css, css


def test_the_solo_window_is_the_whole_agent_tab():
    """The window is the agent tab, not one chat: the session list keeps its
    splitter; only the dashboard's tab bar is hidden."""
    css = W.solo_css()
    assert "splitter" not in css, css


# -- the page that is built -------------------------------------------------------

@pytest.fixture
def ctx():
    from delfin.dashboard.context import DashboardContext
    return DashboardContext()


def test_a_solo_tab_builds_one_session_and_no_new_one(ctx):
    """The window was opened FOR one session. A session that could not be
    opened says so: it must not silently hand the person a new empty
    session, which reads as their conversation having been replaced."""
    from delfin.dashboard import agent_sessions as AS

    widget, refs = AS.create_tab(ctx, service=False, solo=SID)
    notice = refs["notice"].value or ""
    assert SID[:8] in notice
    assert "could not be opened" in notice
    # Nothing was opened, and no empty session was made in its place.
    assert refs["sessions"]() == []
    assert refs["active"]() is None


def test_a_solo_window_does_not_rewrite_the_browsers_open_sessions(ctx, tmp_path,
                                                                  monkeypatch):
    """The list of open sessions belongs to the window the person works in.
    Rewriting it from a second window would replace their arrangement with
    this window's one session, and the next start would reopen that and drop
    the rest."""
    from delfin.dashboard import agent_sessions as AS

    path = tmp_path / "agent_open_sessions.json"
    monkeypatch.setattr(AS, "_OPEN_SESSIONS_PATH", path)
    AS.create_tab(ctx, service=False, solo=SID)
    assert not path.exists(), "a solo window wrote the shared open-session list"

    # The control: an ordinary tab DOES write it (its restore completes and
    # persists), so the assertion above is about `solo` and not about the
    # function being unreachable.
    other = __import__("delfin.dashboard.context", fromlist=["DashboardContext"])
    AS.create_tab(other.DashboardContext(), service=False)
    assert path.exists(), "the control case did not write the list; the check is vacuous"


def test_a_control_case_diverges_only_because_of_solo(ctx, monkeypatch):
    """The two runs differ by `solo` alone: same service, same folders."""
    from delfin.dashboard import agent_sessions as AS
    got = {}

    monkeypatch.setattr(AS, "load_open_sessions", lambda: got.setdefault("asked", True) and [])
    AS.create_tab(ctx, service=False, solo=SID)
    assert got.get("asked") is not True, "a solo window restored the open sessions"


# -- the control on the page ------------------------------------------------------

SID2 = "fedcba9876543210fedcba9876543210"

_SUMMARY = {"sessionId": SID, "name": "scan-a", "workspace": "/w",
            "host": "dashboard", "keep": True, "state": "idle"}


class _Client:
    """The ``live_sessions.LiveClient`` surface ``live_tab`` uses.

    A stand-in of the documented contract, not a mock of the code under
    test: ``attach`` answers an attach reply, ``subscribe`` returns its
    unsubscribe, ``sessions`` the listing the running panel loads.
    """

    def attach(self, sid, turns=0):
        return {"session": {"sessionId": sid}, "state": "idle", "pending": [],
                "events": [], "summary": dict(_SUMMARY)}

    def subscribe(self, fn):
        return lambda: None

    def sessions(self):
        return {"sessions": [dict(_SUMMARY)]}

    def choices(self, sid, what):
        return {}

    def __getattr__(self, name):
        return lambda *a, **k: {}


def _agent_tab(solo=""):
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import agent_sessions as AS
    ctx = DashboardContext()
    ctx.agent_workspace = "/w"
    widget, refs = AS.create_tab(ctx, service=lambda: _Client(),
                                 start_in="service", solo=solo)
    refs["running_panel"].running.load({"sessions": [dict(_SUMMARY)]})
    return refs


def test_the_control_opens_this_very_session(monkeypatch):
    """Driven through the tab's own view path (open_live), which is where a
    service session is opened. The address must name THAT session, and be
    the page's own path -- not the session the page's URL happens to carry,
    which for an ordinary dashboard is none at all."""
    monkeypatch.setenv("VOILA_REQUEST_URL",
                       "http://h:8888/voila/render/d.ipynb?token=abc")
    refs = _agent_tab()
    rec = refs["open_live"](SID)
    link = rec["own_window_link"]
    assert f"agent={SID}" in link.value
    assert "only=agent" in link.value
    assert "/voila/render/d.ipynb?" in link.value
    assert "token" not in link.value


def test_the_solo_window_does_not_offer_itself(monkeypatch):
    """The point of the second window is that there is one of it. A control
    that reopens the same session in a third window is noise."""
    monkeypatch.setenv("VOILA_REQUEST_URL", "http://h:8888/voila/render/d.ipynb")
    refs = _agent_tab(solo=SID)
    rec = refs["open_live"](SID)
    assert rec is not None, "the solo window did not open its session at all"
    assert rec.get("own_window_link") is None


def test_a_session_of_this_kernel_gets_no_control(monkeypatch):
    """A session running in this dashboard's kernel has no window to attach
    to: a second window would take it over and this one would lose it, so
    the control is withheld rather than offered and then refused.

    Driven through create_tab with no service, which is where an in-kernel
    session is made; the same page carries an address, so the absence is
    about the session and not about a missing request URL.
    """
    monkeypatch.setenv("VOILA_REQUEST_URL", "http://h:8888/voila/render/d.ipynb")
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import agent_sessions as AS
    ctx = DashboardContext()
    ctx.agent_workspace = "/w"
    widget, refs = AS.create_tab(ctx, service=False)
    opened = refs["sessions"]()
    assert opened, "no session was opened at all; the check would be vacuous"
    for rec in opened:
        assert rec.get("own_window_link") is None


def test_a_session_started_here_gets_the_control_once_the_service_hosts_it(
        monkeypatch):
    """A new session runs in this kernel and has no id until its first
    message; the service hosts it on the next tick, and only then can a
    second window attach. Its row was built before that, so the control
    must come with the hosting -- built only with the row, it never
    appeared for a session started here (measured in the real page)."""
    monkeypatch.setenv("VOILA_REQUEST_URL", "http://h:8888/voila/render/d.ipynb")
    from delfin.agent.service import host as service_host
    from delfin.dashboard import hosted_sessions
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import agent_sessions as AS

    class _Host:
        """The TabHost surface _host_rec uses: started and hosting."""
        hosted, why, title = True, "", ""

        def __init__(self, *a, **k):
            pass

        def start(self):
            return True

        def __getattr__(self, name):
            return lambda *a, **k: None

    monkeypatch.setattr(hosted_sessions, "TabHost", _Host)
    monkeypatch.setattr(service_host, "hosting_available", lambda hello: True)
    ctx = DashboardContext()
    ctx.agent_workspace = "/w"
    widget, refs = AS.create_tab(ctx, service=lambda: _Client(), start_in="kernel")
    rec = refs["sessions"]()[0]
    assert not rec.get("live"), "the session must be this kernel's own"
    assert rec.get("own_window_link") is None, "no id yet, so no window to open"
    rec["refs"]["state"]["active_session_id"] = SID      # its first message
    refs["refresh"]()
    link = rec.get("own_window_link")
    assert link is not None, "hosted, but the row offers no window"
    assert f"agent={SID}" in link.value
    refs["refresh"]()
    controls = rec["refs"]["control_row"].children
    assert sum(c is link for c in controls) == 1, "the control was added twice"


def test_the_control_needs_an_address(ctx, monkeypatch):
    """Without a request URL there is no page to return to, so no link. A
    link that opened the wrong session would be worse than none."""
    monkeypatch.delenv("VOILA_REQUEST_URL", raising=False)
    assert W.solo_url(SID) == ""
