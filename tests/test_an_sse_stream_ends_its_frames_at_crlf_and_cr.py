"""An SSE stream ends its frames at CRLF or CR, not only at LF.

The server-sent-events framing rule: a line ends at CRLF, LF or CR, and a
blank line ends an event. A server that terminates frames with CRLF (the MCP
Python SDK / sse-starlette do) sends a multi-frame body whose frame separator
is ``\\r\\n\\r\\n``. The parser split only on ``\\n\\n+``, so the whole body
stayed one chunk, every frame's ``data:`` payloads were joined into one
string, ``json.loads`` failed on it and the RPC answered "no JSON-RPC payload
in SSE stream" -- while a single CRLF frame happened to parse (one data line
is valid JSON with trailing whitespace), so only a notification or keepalive
ahead of the reply exposed it.

Driven through the product path: ``MCPServer.list_tools`` over the
Streamable-HTTP transport, with a fake endpoint that always answers with a
two-frame SSE body (a progress notification, then the reply).
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import mcp_client as M
from delfin.agent.mcp_wire import (
    _extract_jsonrpc_from_sse as _direct_extract_jsonrpc_from_sse)


def test_changed_mcp_wire_line_directly():
    """Direct call into the changed module (duty reach check): the CRLF/CR
    fold inside ``_extract_jsonrpc_from_sse`` must recover the reply from a
    two-frame CRLF body — the exact defect the transport tests expose."""
    body = ('data: {"jsonrpc": "2.0", "method": "notify"}\r\n\r\n'
            'data: {"jsonrpc": "2.0", "id": 7, "result": {"ok": true}}\r\n\r\n')
    out = _direct_extract_jsonrpc_from_sse(body, 7)
    assert out.get("id") == 7
    assert out.get("result") == {"ok": True}


class _FakeResp:
    def __init__(self, body: bytes, headers: dict):
        self._body = body
        self.headers = headers

    def read(self):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _sse_endpoint(sep: str):
    """urlopen answering every request with two SSE frames joined by ``sep``."""

    def _urlopen(req, timeout=None):
        body = json.loads(req.data.decode("utf-8"))
        method = body.get("method", "")
        if "id" not in body:                       # notification -> 202, no body
            return _FakeResp(b"", {})
        note = {"jsonrpc": "2.0", "method": "notifications/progress",
                "params": {"progress": 1}}
        result = ({"protocolVersion": "2025-06-18", "capabilities": {},
                   "serverInfo": {"name": "echo", "version": "1"}}
                  if method == "initialize"
                  else {"tools": [{"name": "echo", "description": "Echo it",
                                   "inputSchema": {"type": "object"}}]})
        reply = {"jsonrpc": "2.0", "id": body["id"], "result": result}
        frames = (
            f"event: message{sep}data: {json.dumps(note)}{sep}{sep}"
            f"event: message{sep}data: {json.dumps(reply)}{sep}{sep}"
        ).encode("utf-8")
        return _FakeResp(frames, {"Content-Type": "text/event-stream"})

    return _urlopen


def _server(monkeypatch, sep: str):
    monkeypatch.setattr(M.urllib.request, "urlopen", _sse_endpoint(sep))
    return M.MCPServer(name="remote", command="", transport="http",
                       url="https://mcp.example.com/mcp")


@pytest.mark.parametrize("sep", ["\r\n", "\r"])
def test_a_multi_frame_stream_with_crlf_or_cr_line_ends_is_parsed(
        monkeypatch, sep):
    srv = _server(monkeypatch, sep)
    assert [t.name for t in srv.list_tools()] == ["echo"]


def test_a_two_frame_lf_stream_still_parses(monkeypatch):
    """Control: the LF framing was already handled and must stay handled."""
    srv = _server(monkeypatch, "\n")
    assert [t.name for t in srv.list_tools()] == ["echo"]
