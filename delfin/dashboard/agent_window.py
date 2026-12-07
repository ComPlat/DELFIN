"""One agent session in a window of its own.

A person works in the dashboard with the home tab beside it and wants the
agent beside that, in a second browser window, on the SAME session -- not
a second session, not a second agent process, no message lost between the
two, and closing either window leaving the session as it was.

What a second window can be is decided by where a session lives. A session
of the agent service already lives outside every window: the service holds
it, fans its events out to every window attached to it
(``service.supervisor``), and a window that attaches gets its last turns
first. So the second window must ATTACH to the same session -- and that is
exactly what the session list's own view does (``live_tab`` through
``live_sessions.LiveClient``). Nothing here re-implements that.

What was missing is a way to OPEN such a window:

``?only=agent&agent=<session id>``
    The dashboard rendered with one tab, the agent tab, attached to the
    session named. ``create_dashboard`` reads the request URL through the
    one channel that carries it into a kernel (``session._request_url``:
    Voila sets ``VOILA_REQUEST_URL``), and builds that single tab.

Why a query on the dashboard's own render path rather than a notebook of
its own: the dashboard's address already renders and builds the whole
page, and a second address would need its own staging, its own trust and
its own copy of the layout rule. The query is one string the tab reads,
and the page it produces is the dashboard with a shorter tab bar.

Rejected: a second session for the second window, with the two kept in
step by copying messages across. Two writers on one conversation, and the
person's answer to "which one is my session?" would be "both".

Rejected: a popup opened by script (``window.open``). Browsers block a
popup that a page opens without a click it can trace, and every popup
blocker decides for itself. A plain link (``target="_blank"``) is the
person's own click and is what the header's Dashboards menu already uses
for its windows.
"""

from __future__ import annotations

import html
import os
import re
from typing import Any, Optional
from urllib.parse import parse_qs, quote, urlsplit

__all__ = [
    "ONLY_KEY",
    "AGENT_KEY",
    "SOLO_ONLY",
    "request_from_url",
    "solo_url",
    "solo_request",
    "is_solo",
    "solo_link_html",
    "solo_css",
]

#: ``?only=agent``: render the dashboard with the agent tab alone.
ONLY_KEY = "only"

#: ``&agent=<session id>``: the session that window attaches to.
AGENT_KEY = "agent"

#: The one value of ONLY_KEY this module knows. Anything else is not a
#: solo request and the dashboard is built whole, as it always was.
SOLO_ONLY = "agent"

#: The tab whose id a solo window keeps. Spelled here so the dashboard can
#: select it without importing the tab module.
AGENT_TAB_ID = "agent"

#: The class a solo page's roots carry. Every rule of ``solo_css`` is scoped
#: to it, so none of them can reach a normal dashboard.
SOLO_PAGE_CLASS = "delfin-solo-agent"


def _query(url: str) -> dict:
    if not url:
        return {}
    try:
        return parse_qs(urlsplit(url).query)
    except ValueError:
        return {}


def _first(query: dict, key: str) -> str:
    values = query.get(key) or []
    return str(values[0] or "").strip() if values else ""


#: What a session id is, as the product mints it: ``uuid.uuid4().hex``
#: (``service/worker.py``, ``service/fake_engine.py``), i.e. 32 lowercase
#: hex characters and nothing else. This is an ALLOW-LIST, not a filter:
#: a value that does not match is not a session id and no part of it is
#: kept. The query string is written by whoever types the URL, so a
#: traversal (``../../..``), a control character, an HTML fragment or a
#: 400-character string must not become one -- they are refused, and the
#: page stays the whole dashboard the browser asked for.
SESSION_ID_RE = re.compile(r"^[0-9a-f]{32}$")


def session_id_ok(value: str) -> bool:
    """Whether ``value`` is a session id this product could have minted."""
    return bool(SESSION_ID_RE.match(str(value or "")))


def request_from_url(url: str) -> dict:
    """What a request URL asks for, as plain fields.

    ``{"solo": bool, "session": str}``. Unknown ``only=`` values mean the
    whole dashboard: a typo must not silently give a page with one tab.
    A session id that is not one (``session_id_ok``) is not accepted
    either -- the request falls back to the whole dashboard rather than
    building a one-tab page that names something no session manager
    holds. A solo request is the ONE page this URL can choose: there is no
    ``only=`` value, and no ``agent=`` value, that builds anything else.
    """
    query = _query(url)
    only = _first(query, ONLY_KEY).lower()
    session = _first(query, AGENT_KEY) if only == SOLO_ONLY else ""
    if not session_id_ok(session):
        # No session name, no solo request: absent and malformed are the
        # same answer, so the page stays the dashboard the browser asked
        # for instead of a one-tab page naming nothing.
        return {"solo": False, "session": ""}
    return {"solo": True, "session": session}


def solo_request(*, request_url: str = "", env: Optional[dict] = None) -> dict:
    """The solo request of the page being rendered right now.

    The URL comes from ``VOILA_REQUEST_URL`` unless one is given: that is
    the only thing a rendered kernel is told about the request that
    reached it, and it is the same channel the resume route reads.
    """
    url = request_url or str((os.environ if env is None else env)
                             .get("VOILA_REQUEST_URL") or "")
    return request_from_url(url)


def is_solo(*, request_url: str = "", env: Optional[dict] = None) -> bool:
    """Whether this page is a solo agent window."""
    return bool(solo_request(request_url=request_url, env=env)["solo"])


def solo_url(session: str = "", *, request_url: str = "",
             env: Optional[dict] = None) -> str:
    """The address of ``session``'s window of its own, relative to the page.

    ``session`` is named by the caller -- the control is drawn per session,
    so the address must be that session's and not whatever the page's own
    URL happens to carry (a normal dashboard's carries no session at all).

    Empty when there is nothing to name: no session id, or no request URL to
    take the path from. Relative to the page's own origin, so it works under
    whatever host, port or prefix the browser reached the dashboard through
    -- an ssh forward, a tunnel, a reverse proxy -- and carries no server
    token (the browser holds the login cookie), the same rule the header's
    Dashboards menu follows for its links.
    """
    e = os.environ if env is None else env
    url = request_url or str(e.get("VOILA_REQUEST_URL") or "")
    sid = str(session or "").strip() or str(
        solo_request(request_url=url, env=e)["session"] or "")
    if not url or not sid or not session_id_ok(sid):
        # No address for a value that is not a session id: the link would
        # name something no window can open.
        return ""
    try:
        path = urlsplit(url).path or ""
    except ValueError:
        return ""
    if not path.startswith("/") or path.startswith("//"):
        # `//host/...` is a protocol-relative address: the link would leave
        # this server for whatever host the path names.
        return ""
    # The page's own path is the dashboard's; a solo request rides on it.
    # The session id is quoted: it is opaque, and a value with a ``&`` in
    # it would otherwise become a second parameter.
    return f"{path}?{ONLY_KEY}={SOLO_ONLY}&{AGENT_KEY}={quote(sid, safe='')}"


def solo_link_html(href: str, *, title: str = "") -> str:
    """The control: one link the person clicks, opening a new window.

    ``target="_blank"`` rather than a script: the click is the person's,
    so a popup blocker has nothing to block, and the new window is a
    plain navigation the browser bookmarks like any other. ``noopener``
    keeps the new page from reaching back into this one through
    ``window.opener``.
    """
    if not href:
        return ""
    tip = title or ("Open this session in a new window, beside this one: "
                    "the whole agent tab, on the same session, so a message "
                    "in either appears in both")
    # Drawn as a button (agent_sessions._SIDEBAR_CSS, beside Keep session);
    # the icon is the usual "opens elsewhere" square with an arrow.
    icon = ('<svg aria-hidden="true" width="13" height="13" viewBox="0 0 16 16" '
            'fill="none" stroke="currentColor" stroke-width="1.6" '
            'stroke-linecap="round" stroke-linejoin="round">'
            '<path d="M9 2.5h4.5V7"/><path d="M13.5 2.5 7.5 8.5"/>'
            '<path d="M12 9.5v3.25c0 .41-.34.75-.75.75h-8a.75.75 0 0 1-.75-.75v-8'
            'c0-.41.34-.75.75-.75H6.5"/></svg>')
    return (
        f'<a class="delfin-agent-own-window" href="{html.escape(href, quote=True)}"'
        f' target="_blank" rel="noopener noreferrer"'
        f' title="{html.escape(tip, quote=True)}">'
        f'{icon}<span>New window</span></a>'
    )


def solo_css() -> str:
    """The layout of a solo window: the whole agent tab, at full height.

    One rule for the tab bar, and nothing else about height. The agent tab
    already sizes itself from a MEASURED value: ``tab_agent._MEASURE_AGENT_TOP_JS``
    writes ``--delfin-agent-top`` from the agent root's real top edge and
    ``.delfin-agent-root`` takes ``calc(100vh - var(--delfin-agent-top) - 6px)``,
    which is correct with a tab bar and without one, so a rule here that
    subtracted the tab bar again would subtract it twice.

    So this only removes what a one-tab page does not need: the bar itself
    (a bar with one tab is a label the header already says, and it costs the
    chat 32 px) and its top border. The agent tab stays whole -- the session
    list, its splitter, new and saved sessions -- because the window is the
    agent tab, not one chat.

    Every rule is scoped to ``delfin-solo-agent``, a class only a solo page's
    roots carry, so none of it can reach a normal dashboard.
    """
    return (
        "<style>"
        # The repo's own selector for this bar (helpers._BAR), so the rule
        # lands on the element that exists.
        f".{SOLO_PAGE_CLASS} .jupyter-widgets.jupyter-widget-tab"
        f".delfin-dashboard-tabs > .lm-TabBar {{ display:none !important; }}"
        f".{SOLO_PAGE_CLASS} .delfin-dashboard-tabs {{ border-top:0 !important; }}"
        "</style>"
    )
