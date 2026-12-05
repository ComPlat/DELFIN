"""A remote ELN is reached: the transport's non-loopback path sends.

The real transport opened loopback targets through a proxy-free
OpenerDirector (``.open``) and every other target through the module
itself -- ``urllib.request.open``, which does not exist. Every test used a
fake server on 127.0.0.1, so only the loopback branch ever ran; the first
request to a real instance (2026-12-04) raised AttributeError before any
byte left the machine. No network here: ``urlopen`` is replaced.
"""
from __future__ import annotations

import io
import urllib.request

from delfin.lab import eln_api


class _Resp(io.BytesIO):
    status = 200
    headers = {"Content-Type": "application/json"}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_a_remote_target_is_sent_through_urlopen(monkeypatch):
    seen = []

    def fake_urlopen(req, timeout=None):
        seen.append((req.get_method(), req.full_url, timeout))
        return _Resp(b'{"own": []}')

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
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
