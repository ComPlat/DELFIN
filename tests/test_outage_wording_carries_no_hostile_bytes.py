"""Outage wording from the routed transports carries no hostile bytes.

WHY. ``mcp_preflight._send`` turns transport failures into outage strings
(``{what}: HTTP {code}``, ``{what}: unparseable reply``, ``{what}: {type}``).
These strings reach the terminal and notice channels; a hostile reply body,
a forged host name, or terminal-control bytes (ESC, CR/LF line forging,
OSC 52) must never be carried into them. This file drives the REAL
``_send`` path with a hostile endpoint and asserts the wording.
"""
from __future__ import annotations

import delfin.agent.http_json as http_json
import delfin.agent.mcp_preflight as mcp_preflight


def test_send_outage_wording_carries_no_hostile_bytes(monkeypatch):
    """A 500 whose body carries ESC/OSC-52/host text yields a typed outage.

    The endpoint is faked at the transport boundary, so the test drives the
    real ``_send`` -> ``http_json.request_json`` path and the real
    ``StatusError`` the owner raises, never a stub judged by its own copy.
    """
    def fake_request_json(url, *, method="GET", timeout_s=None, body=None,
                          headers=None):
        raise http_json.StatusError(500, url)

    monkeypatch.setattr(http_json, "request_json", fake_request_json, raising=True)
    try:
        mcp_preflight._send("https://api.osv.dev/v1/query", "GET", 5.0,
                            what="osv query")
    except mcp_preflight.OutageQuery as exc:
        message = str(exc)
        assert message.startswith("osv query: HTTP 500"), message
        for bad in ("\x1b", "\r", "\n", "\x07", "\u009b", "api.osv.dev"):
            assert bad not in message, f"outage wording carries {bad!r}: {message}"
    else:
        raise AssertionError("_send did not raise OutageQuery on a 500")


def test_send_bad_reply_wording_is_typed_not_echoed(monkeypatch):
    """An unparseable reply yields 'unparseable reply', never the body."""
    def fake_request_json(url, *, method="GET", timeout_s=None, body=None,
                          headers=None):
        raise http_json.BadReply("spoofed-terminal-line\\nESC[0m\\x1b]52;c")

    monkeypatch.setattr(http_json, "request_json", fake_request_json, raising=True)
    try:
        mcp_preflight._send("https://api.osv.dev/v1/query", "GET", 5.0,
                            what="osv query")
    except mcp_preflight.OutageQuery as exc:
        message = str(exc)
        assert message == "osv query: unparseable reply", message
        assert "\x1b" not in message and "spoofed" not in message
    else:
        raise AssertionError("_send did not raise OutageQuery on a bad reply")
