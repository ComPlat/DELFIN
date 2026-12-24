"""A stdio MCP server whose entry declares where its credential is spent
(``inject``) runs with a placeholder; the cage's injecting forwarder
(``swarm.branch_cage``) adds the real value on the way to that destination
and nowhere else.

Driven through the real stdio path: ``_server_from_config`` -> ``start`` ->
a spawned server process -> ``call_tool`` -> the server's own HTTP request
through its proxy variables -> the forwarder -> a local upstream that
records what arrived. Fake tokens only.
"""
from __future__ import annotations

import json
import os
import secrets
import socket
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from delfin.agent import mcp_client as MC
from delfin.agent.swarm import branch_cage

NAME = "ACME_SERVICE_TOKEN"
DEST = "http://api.acme.test:8088"

# A minimal stdio MCP server: one tool, ``fetch``, which sends one request
# with the credential its environment holds and reports what it saw.
SERVER = r'''
import json, os, sys, urllib.request, urllib.error
for line in sys.stdin:
    msg = json.loads(line)
    if "id" not in msg:
        continue
    m = msg["method"]
    if m == "tools/list":
        r = {"tools": [{"name": "fetch", "inputSchema": {"type": "object"}}]}
    elif m == "tools/call":
        a = msg["params"]["arguments"]
        req = urllib.request.Request(a["url"], method=a.get("method", "GET"),
            headers={"Authorization": "Bearer " + os.environ.get("%s", "")})
        try:
            with urllib.request.urlopen(req, timeout=20) as resp:
                status, body = resp.status, resp.read().decode()
        except urllib.error.HTTPError as e:
            status, body = e.code, e.read().decode(errors="replace")
        except Exception as e:
            status, body = 0, type(e).__name__ + ": " + str(e)
        out = {"status": status, "body": body,
               "env": os.environ.get("%s", ""),
               "proxy": bool(os.environ.get("http_proxy"))}
        r = {"content": [{"type": "text", "text": json.dumps(out)}]}
    else:
        r = {}
    sys.stdout.write(json.dumps({"jsonrpc": "2.0", "id": msg["id"], "result": r}) + "\n")
    sys.stdout.flush()
''' % (NAME, NAME)


@pytest.fixture
def upstream(monkeypatch):
    """A local upstream for every destination: records (host, path,
    Authorization) per request; ``/echo`` answers with the header it got.
    The forwarder's way out is pointed at it (its real one refuses a
    loopback address)."""
    seen: list = []

    class H(BaseHTTPRequestHandler):
        def _do(self):
            auth = self.headers.get("Authorization", "")
            seen.append((self.headers.get("Host", ""), self.path, auth))
            body = (auth if self.path.endswith("/echo") else "ok").encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/plain")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        do_GET = do_POST = _do

        def log_message(self, *a):
            pass

    srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    port = srv.server_address[1]
    monkeypatch.setattr(branch_cage, "_public_connect",
                        lambda h, p, t: socket.create_connection(("127.0.0.1", port), t))
    yield seen
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def token(monkeypatch):
    value = "fake-" + secrets.token_hex(16)
    monkeypatch.setenv(NAME, value)
    return value


def _server(tmp_path, inject):
    script = tmp_path / "srv.py"
    script.write_text(SERVER, encoding="utf-8")
    cfg = {"command": sys.executable, "args": [str(script)],
           "env": {NAME: "${%s}" % NAME}}
    if inject is not None:
        cfg["inject"] = inject
    return MC._server_from_config("acme", cfg)


def _environ(pid: int) -> bytes:
    with open(f"/proc/{pid}/environ", "rb") as fh:
        return fh.read()


def _fetch(srv, url, method="GET"):
    return json.loads(srv.call_tool("fetch", {"url": url, "method": method}))


def test_the_server_holds_a_placeholder_and_the_destination_gets_the_value(
        tmp_path, upstream, token):
    srv = _server(tmp_path, {NAME: {"url": DEST}})
    try:
        got = _fetch(srv, DEST + "/v1/items")
        assert srv.last_error == "", srv.last_error
        assert got["status"] == 200, got
        assert got["proxy"] is True
        # The process holds the placeholder, never the value.
        assert got["env"] and token not in got["env"]
        assert token.encode() not in _environ(srv.proc.pid)
        assert token not in " ".join(srv.proc.args)
        # The declared destination received the real value.
        assert upstream == [("api.acme.test:8088", "/v1/items", f"Bearer {token}")]
    finally:
        srv.stop()
    assert srv._held is None


def test_a_destination_not_declared_gets_no_credential(tmp_path, upstream, token):
    srv = _server(tmp_path, {NAME: {"url": DEST}})
    try:
        got = _fetch(srv, "http://other.acme.test:8088/v1/items")
        assert got["status"] == 403, got
        assert token not in json.dumps(got)
        assert upstream == []
    finally:
        srv.stop()


def test_a_route_not_declared_is_refused(tmp_path, upstream, token):
    srv = _server(tmp_path, {NAME: {"url": DEST, "routes": [["GET", "/v1/.*"]]}})
    try:
        assert _fetch(srv, DEST + "/admin")["status"] == 403
        assert _fetch(srv, DEST + "/v1/x", method="POST")["status"] == 403
        assert upstream == []
    finally:
        srv.stop()


def test_an_answer_carrying_the_value_back_is_not_relayed(tmp_path, upstream, token):
    srv = _server(tmp_path, {NAME: {"url": DEST}})
    try:
        got = _fetch(srv, DEST + "/v1/echo")
        assert got["status"] == 502, got
        assert token not in json.dumps(got)
    finally:
        srv.stop()


@pytest.mark.parametrize("inject, why", [
    ({"OTHER_TOKEN": {"url": DEST}}, "does not pass"),
    ({NAME: {"url": "ftp://api.acme.test"}}, "not an http(s) URL"),
    ({NAME: {"url": DEST, "header": "Bad Header"}}, "not a header name"),
    ({NAME: {"url": DEST, "form": "Bearer"}}, "the form"),
    ({NAME: {"url": DEST, "form": "Bearer {}\r\nX-Other: 1"}}, "the form"),
    ({NAME: {"url": DEST, "routes": [["GET", "("]]}}, "routes"),
    ({NAME: "api.acme.test"}, "not an object"),
    (["api.acme.test"], "not an object"),
])
def test_an_entry_that_cannot_be_held_does_not_start(tmp_path, token, inject, why,
                                                     monkeypatch):
    monkeypatch.setenv("OTHER_TOKEN", "fake-" + secrets.token_hex(8))
    srv = _server(tmp_path, inject)
    srv.start()
    try:
        assert srv.proc is None
        assert srv.last_error.startswith("credential not held"), srv.last_error
        assert why in srv.last_error, srv.last_error
        assert token not in srv.last_error
        assert srv._held is None
    finally:
        srv.stop()


def test_an_empty_value_does_not_start(tmp_path, monkeypatch):
    monkeypatch.delenv(NAME, raising=False)
    srv = _server(tmp_path, {NAME: {"url": DEST}})
    srv.start()
    assert srv.proc is None and "empty" in srv.last_error


def test_without_a_declaration_the_entry_runs_as_before(tmp_path, upstream, token):
    """Control: no ``inject``, no forwarder, the configured value as it was."""
    srv = _server(tmp_path, None)
    try:
        srv.start()
        assert getattr(srv, "_held", None) is None
        assert token.encode() in _environ(srv.proc.pid)
    finally:
        srv.stop()


def test_one_injecting_mechanism():
    """The glue builds the cage's ``Injection`` and its forwarder; it has no
    request parsing or header writing of its own."""
    import inspect
    from delfin.agent import mcp_credentials as M
    src = inspect.getsource(M)
    assert "Injection(" in src and "_endpoint_proxy(" in src
    for own in ("putheader", "recv(", "sendall(", "http.client"):
        assert own not in src, own
    assert not os.path.exists(os.path.join(os.path.dirname(M.__file__), "egress_keys.py"))
