"""A remote ELN is reached: the transport's non-loopback path sends.

The real transport opened loopback targets through a proxy-free
OpenerDirector (``.open``) and every other target through the module
itself -- ``urllib.request.open``, which does not exist. Every test used a
fake server on 127.0.0.1, so only the loopback branch ever ran; the first
request to a real instance (2026-12-04) raised AttributeError before any
byte left the machine. No network here: sockets stay on this machine.
"""
from __future__ import annotations

import http.server
import io
import threading
import urllib.request

import pytest

from delfin.lab import eln_api


class _Resp(io.BytesIO):
    status = 200
    headers = {"Content-Type": "application/json"}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_a_remote_target_is_sent(monkeypatch):
    seen = []

    class _Opener:
        def open(self, req, timeout=None):
            seen.append((req.get_method(), req.full_url, timeout))
            return _Resp(b'{"own": []}')

    monkeypatch.setattr(urllib.request, "build_opener", lambda *h: _Opener())
    status, _headers, body = eln_api._urlopen_send(
        "GET", "https://eln.example.org/api/v1/collections", None,
        {"Authorization": "Bearer x"}, 5.0)
    assert status == 200 and body == b'{"own": []}'
    assert seen == [("GET", "https://eln.example.org/api/v1/collections", 5.0)]


def test_a_loopback_target_still_bypasses_the_proxy(monkeypatch):
    """Control: the loopback branch keeps its proxy-free opener and never
    touches the module-level urlopen."""
    monkeypatch.setattr(urllib.request, "urlopen",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("urlopen used")))
    opened = []

    class _Opener:
        def open(self, req, timeout=None):
            opened.append(req.full_url)
            return _Resp(b"{}")

    monkeypatch.setattr(urllib.request, "build_opener", lambda *h: _Opener())
    status, _h, _b = eln_api._urlopen_send("GET", "http://127.0.0.1:9/api/v1/x", None, {}, 5.0)
    assert status == 200 and opened == ["http://127.0.0.1:9/api/v1/x"]


@pytest.mark.parametrize("remote", [False, True])
@pytest.mark.parametrize("method", ["GET", "POST"])
@pytest.mark.parametrize("code", [301, 302, 303, 307, 308])
def test_a_redirect_does_not_carry_the_token_to_another_host(
        monkeypatch, code, method, remote):
    """Two servers on this machine; the first points to the second. With
    ``remote`` the first counts as another machine."""
    for name in ("http_proxy", "HTTP_PROXY", "all_proxy", "ALL_PROXY"):
        monkeypatch.delenv(name, raising=False)
    if remote:
        monkeypatch.setattr(eln_api, "is_loopback", lambda url: False)
    asked = []

    def serve(answer):
        class Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                self.rfile.read(int(self.headers.get("Content-Length") or 0))
                answer(self)
                self.send_header("Content-Length", "0")
                self.end_headers()

            do_POST = do_GET

            def log_message(self, *a):
                pass

        server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        return server

    def other(request):
        asked.append(dict(request.headers))
        request.send_response(200)

    second = serve(other)

    def notebook(request):
        request.send_response(code)
        request.send_header(
            "Location", f"http://localhost:{second.server_port}/api/v1/x")

    first = serve(notebook)
    try:
        with pytest.raises(eln_api.ClientError) as why:
            eln_api._urlopen_send(
                method, f"http://127.0.0.1:{first.server_port}/api/v1/x",
                b"{}" if method == "POST" else None,
                {"Authorization": "Bearer placeholder"}, 5.0)
        assert asked == []
        assert "redirects" in str(why.value)
        assert "placeholder" not in str(why.value)
    finally:
        for server in (first, second):
            server.shutdown()
            server.server_close()
