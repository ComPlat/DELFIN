"""Telling a closed window apart from a dropped connection.

The server ends a kernel whose last window has been gone for the grace.
From the server that is one fact -- the websocket count fell to zero --
but from the person at the browser it is two very different ones:

  they closed the page      the session is over; ending it frees the
                            port, which is the point of the short grace
  the connection dropped    a laptop slept, a VPN turned over, a ping
                            timed out. The page is still open and the
                            person is coming back to it

Only the first can say so. A page that is being unloaded gets one last
moment to send a beacon; a connection that is simply gone sends
nothing. So the short grace now belongs to the windows that announced
their own closing, and everything else -- every silence -- is read as a
drop and given far longer.

The beacon can only ever shorten a kernel's stay, never lengthen it,
and a lost beacon leaves the session running. Both directions of
failure end on the safe side.

Voila also sends a shutdown beacon of its own.  Its widget manager reads
the ``_xsrf`` cookie, but a token-authenticated render does not always
mint that cookie.  That made the exact same page depend on how its port
was forwarded: a browser that had seen Jupyter through VS Code often had
the cookie already, while a fresh ``ssh -L`` address did not.  The page
therefore primes an XSRF cookie with an authenticated GET.  Both beacons
then keep Jupyter's normal XSRF check.

Voila's beacon ordinarily kills the kernel immediately, which also
happens on a reload.  In a DELFIN server that one handler is bridged to
the same close notice as our beacon.  It does not weaken any other API
route, and the manager still protects kept sessions and running turns.
"""

from __future__ import annotations
from . import output_guard

from typing import Any, Optional

#: The route the page's beacon calls, under the server's base url.
ROUTE = "delfin-api/window-closing"

#: The query key naming the kernel whose window closed.
KERNEL_ARG = "kernel"


def beacon_script(kernel_id: str) -> str:
    """The page's side of it: one beacon as the window goes.

    ``pagehide`` rather than ``unload``: it is the event a browser still
    fires for a page it puts in its back/forward cache, and the one
    ``sendBeacon`` is specified to survive. The url is derived from the
    page's own path because the server may be mounted under a prefix,
    and the beacon carries nothing but the kernel id and the XSRF value
    that Jupyter requires for every cookie-authenticated POST.
    """
    import json

    kid = json.dumps(str(kernel_id))
    route = json.dumps(ROUTE)
    arg = json.dumps(KERNEL_ARG)
    return (
        "<script>(function(){\n"
        f"  var kid = {kid}, route = {route}, arg = {arg}, sent = false;\n"
        "  function base(){\n"
        "    var p = window.location.pathname || '/';\n"
        "    var i = p.indexOf('/voila/');\n"
        "    return i >= 0 ? p.slice(0, i + 1) : '/';\n"
        "  }\n"
        "  function xsrf(){\n"
        "    var found = document.cookie.match('(?:^|;\\\\s*)_xsrf=([^;]*)');\n"
        "    return found ? found[1] : '';\n"
        "  }\n"
        "  function arm(){\n"
        "    try {\n"
        "      fetch(base() + route, {method: 'GET', credentials: 'same-origin',\n"
        "        cache: 'no-store'}).catch(function(){});\n"
        "    } catch (e) {}\n"
        "  }\n"
        "  function bye(){\n"
        "    if (sent) { return; }\n"
        "    sent = true;\n"
        "    try {\n"
        "      var token = xsrf();\n"
        "      if (!token) { return; }\n"
        "      var body = new FormData();\n"
        "      body.append('_xsrf', token);\n"
        "      navigator.sendBeacon(base() + route + '?' + arg + '=' +\n"
        "        encodeURIComponent(kid), body);\n"
        "    } catch (e) {}\n"
        "  }\n"
        "  window.addEventListener('pageshow', function(event){\n"
        "    if (event.persisted) { sent = false; arm(); }\n"
        "  });\n"
        "  window.addEventListener('pagehide', bye);\n"
        "  arm();\n"
        "})();</script>"
    )


def beacon_widget(kernel_id: str = ""):
    """A widget that carries the beacon into the page, or None.

    An Output rather than an HTML widget: ``widgets.HTML`` sanitises its
    value and strips the script, which would leave every close looking
    like a drop.
    """
    kid = kernel_id
    if not kid:
        from delfin.dashboard import session as _session
        try:
            kid = _session.kernel_id()
        except Exception:
            kid = ""
    if not kid:
        return None
    try:
        import ipywidgets as widgets
        from IPython.display import HTML, display
    except Exception:
        return None
    out = output_guard.guarded_output(layout=widgets.Layout(width="0px", height="0px"))
    with out:
        display(HTML(beacon_script(kid)))
    return out


def handler_class():
    """The server's side of it, built late so importing this module
    costs nothing outside a server."""
    from jupyter_server.base.handlers import JupyterHandler
    from tornado import web

    class WindowClosingHandler(JupyterHandler):
        """One page saying it is going away.

        Authenticated and XSRF-checked like every other state-changing
        API call. A beacon that cannot prove both is simply lost, and a
        lost beacon reads as a drop, which keeps the session -- the safe
        way round.
        """

        @web.authenticated
        async def get(self) -> None:
            # Accessing the property mints the cookie when a token-authenticated
            # render did not.  Voila's own beforeunload handler and ours can
            # then make an ordinary XSRF-checked POST.  Never put the value in
            # the response body or a URL.
            _ = self.xsrf_token
            self.set_header("Cache-Control", "no-store")
            self.set_status(204)
            self.finish()

        @web.authenticated
        async def post(self) -> None:
            kid = self.get_argument(KERNEL_ARG, "")
            _note_window_closed(self, kid)
            self.set_status(204)
            self.finish()

    return WindowClosingHandler


def _known_kernel(manager: Any, kernel_id: str) -> bool:
    """Whether *kernel_id* belongs to this server, without guessing.

    The close routes deliberately answer 404 for an absent id.  Besides
    avoiding an unbounded marker store, this means an authenticated page
    cannot use either route to influence a kernel it cannot name and this
    server does not own.
    """
    if not kernel_id:
        return False
    try:
        return bool(kernel_id in manager)
    except Exception:
        try:
            return kernel_id in set(manager.list_kernel_ids())
        except Exception:
            return False


def _note_window_closed(handler: Any, kernel_id: str) -> None:
    """Record one authenticated, XSRF-checked close notice."""
    from tornado import web

    manager = handler.kernel_manager
    noted = getattr(manager, "delfin_window_closed", None)
    if not _known_kernel(manager, kernel_id) or not callable(noted):
        # Do not reveal whether a differently owned/managed kernel exists.
        raise web.HTTPError(404)
    noted(kernel_id)


_BRIDGE_MARKER = "_delfin_safe_window_close_bridge"


def bridge_voila_shutdown(handler_type: Any = None) -> bool:
    """Turn Voila's destructive unload route into a close notice.

    Voila registers its handler before DELFIN's server extension is loaded,
    so replacing the method on that exact handler class also updates the
    already-registered route.  Authentication and the inherited XSRF check
    are intentionally untouched.  Only the action after both checks changes:
    the manager gets a close notice and applies its reload grace, kept-session
    rule, and running-turn rule instead of killing the kernel immediately.

    *handler_type* is injectable so the security boundary can be tested
    without changing the process-wide Voila class in the test runner.
    """
    if handler_type is None:
        try:
            from voila.shutdown_kernel_handler import VoilaShutdownKernelHandler
        except Exception:
            return False
        handler_type = VoilaShutdownKernelHandler

    if getattr(handler_type, _BRIDGE_MARKER, False):
        return True

    from tornado import web

    @web.authenticated
    async def _safe_post(self, kernel_id: str) -> None:
        _note_window_closed(self, kernel_id)
        self.set_status(204)
        self.finish()

    # Do not replace check_xsrf_cookie.  The whole point of priming the cookie
    # above is that this POST remains protected by Jupyter's normal check.
    handler_type.post = _safe_post
    setattr(handler_type, _BRIDGE_MARKER, True)
    return True


def register(serverapp: Any) -> Optional[str]:
    """Add the route to a running server. Returns it, or None."""
    try:
        from jupyter_server.utils import url_path_join
    except Exception:
        return None
    try:
        web_app = serverapp.web_app
        base_url = web_app.settings.get("base_url", "/")
        route = url_path_join(base_url, ROUTE)
        web_app.add_handlers(".*$", [(route, handler_class())])
    except Exception:
        return None
    return route
