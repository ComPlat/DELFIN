"""A real SSE server may end its frames with CRLF (or CR) — the reply must
still reach the caller.

The SSE spec (WHATWG HTML, "Interpreting an event stream") says a line may
end with CRLF, LF or CR, and an empty line ends the event. sse-starlette and
the MCP Python SDK emit CRLF. ``mcp_wire._extract_jsonrpc_from_sse`` split
frames only on ``\\n\\n``, so as soon as a stream carried MORE than one frame
(a notification or keepalive before the reply — the common case), every
frame landed in one chunk, the two payloads joined by ``\\n`` stopped being
valid JSON, and every JSON-RPC call over such a server answered
"no JSON-RPC payload in SSE stream". A single-frame CRLF body parsed by
accident (json tolerates the trailing whitespace), which is why the bug
survived the LF-only fixtures.

These tests drive the product entry point — ``MCPServer.call_tool`` over the
http transport, the path every MCP tool call takes — against a fake endpoint
whose SSE frames carry the chosen terminator. LF is the control (green on
main and on the fix); CRLF and CR multi-frame streams are the defect.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import mcp_client as M
from delfin.agent.mcp_wire import (
    _extract_jsonrpc_from_sse as _direct_extract_jsonrpc_from_sse)


def test_changed_mcp_wire_line_directly():
    """Direct call into the changed module (duty reach check): the CRLF/CR
    fold must recover the reply from a CRLF-terminated body at the changed
    parser line itself."""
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


def _result_for(method: str) -> dict:
    if method == "initialize":
        return {"protocolVersion": "2025-06-18",
                "serverInfo": {"name": "fake", "version": "1"},
                "capabilities": {"tools": {}}}
    if method == "tools/call":
        return {"content": [{"type": "text", "text": "hello-from-http"}]}
    return {}


def _crlf_server(monkeypatch, *, terminator: str, extra_frame: bool):
    """A fake http MCP endpoint answering tools/call over SSE.

    ``terminator`` is the line ending the server writes ("\\n", "\\r\\n" or
    "\\r"). With ``extra_frame`` a spec-legal notification frame precedes the
    reply, so the body holds two events — what a real server with a keepalive
    or an echoed notification sends.
    """
    def _urlopen(req, timeout=None):
        body = json.loads(req.data.decode("utf-8"))
        method = body.get("method", "")
        headers = {"Mcp-Session-Id": "sess-crlf",
                   "Content-Type": "text/event-stream"}
        if "id" not in body:                       # notification → no body
            return _FakeResp(b"", headers)
        frames = []
        if extra_frame and method == "tools/call":
            frames.append("data: " + json.dumps(
                {"jsonrpc": "2.0",
                 "method": "notifications/progress"}) + terminator + terminator)
        frames.append("data: " + json.dumps(
            {"jsonrpc": "2.0", "id": body["id"],
             "result": _result_for(method)}) + terminator + terminator)
        return _FakeResp("".join(frames).encode("utf-8"), headers)

    monkeypatch.setattr(M.urllib.request, "urlopen", _urlopen)
    return M.MCPServer(name="crlf", command="", transport="http",
                       url="https://mcp.example.com/mcp")


@pytest.mark.parametrize("terminator,extra_frame", [
    ("\n", False),      # control: the single-frame LF case every fixture used
    ("\r\n", False),    # single CRLF frame — parsed on main by accident, stays green
    ("\r", False),      # single CR frame — same accident, stays green
    ("\n", True),       # control: multi-frame LF, works on main
    ("\r\n", True),     # THE DEFECT: sse-starlette / MCP SDK servers do this
    ("\r", True),       # spec-legal CR-only endings, same collapse
])
def test_call_tool_over_sse_returns_the_reply(monkeypatch, terminator,
                                              extra_frame):
    srv = _crlf_server(monkeypatch, terminator=terminator,
                       extra_frame=extra_frame)
    assert srv.call_tool("echo", {}) == "hello-from-http"


def test_multi_frame_crlf_stream_reaches_list_tools(monkeypatch):
    """The same body shape on tools/list: the keepalive frame must not
    swallow the reply."""
    def _urlopen(req, timeout=None):
        body = json.loads(req.data.decode("utf-8"))
        headers = {"Mcp-Session-Id": "s", "Content-Type": "text/event-stream"}
        if "id" not in body:
            return _FakeResp(b"", headers)
        result = (_result_for(body["method"])
                  if body["method"] != "tools/list"
                  else {"tools": [{"name": "echo", "description": "Echo it",
                                   "inputSchema": {"type": "object"}}]})
        two = body["method"] == "tools/list"
        frames = []
        if two:
            frames.append("data: " + json.dumps(
                {"jsonrpc": "2.0", "method": "notifications/x"}) + "\r\n\r\n")
        frames.append("data: " + json.dumps(
            {"jsonrpc": "2.0", "id": body["id"], "result": result}) + "\r\n\r\n")
        return _FakeResp("".join(frames).encode("utf-8"), headers)

    monkeypatch.setattr(M.urllib.request, "urlopen", _urlopen)
    srv = M.MCPServer(name="crlf2", command="", transport="http",
                      url="https://mcp.example.com/mcp")
    assert [t.name for t in srv.list_tools()] == ["echo"]
