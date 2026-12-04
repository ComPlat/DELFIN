"""The driver's real LAN send runs, with only ``build_opener`` stubbed.

The existing driver suite replaces the module global ``TRANSPORT`` with an
in-process ``FakeTransport``, which is right for measuring the driver's
protocol logic but returns before ``_http_transport`` is reached: the function
that actually opens a device connection never executed in any test. This file
drives that function through the lowest level it uses -- ``urllib.request
.build_opener`` -- so the production body between the kernel write and the
socket runs, and records what it asked the network to send.

No socket is opened: the stub answers with a response object, so the suite
stays runnable where outbound connections are blocked.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request

import pytest

from delfin.lab import safety as _safety
from delfin.lab.drivers import shelly_tasmota as _st

from tests.test_lab_shelly_tasmota_driver import (  # noqa: F401  (fixtures)
    SHELLY_PASS,
    SHELLY_USER,
    _approved_set,
    _kernel,
    manifest_text,
)


class _RecordedResponse:
    """What a device answers, with the attributes the branch reads back."""

    def __init__(self, status: int, payload: bytes, headers: dict | None = None):
        self.status = status
        self._payload = payload
        self.headers = headers or {"Content-Type": "application/json"}

    def read(self) -> bytes:
        return self._payload

    def items(self):
        return list(self.headers.items())

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class _Device:
    """A Shelly switch that answers the RPC frames the driver sends.

    The answers are keyed on the JSON-RPC ``method`` rather than on a request
    count, so the test measures the sequence the driver really produces
    instead of imposing one on it.
    """

    def __init__(self, *, challenge: bool = False, on: bool = True):
        self.output = on
        self.challenge = challenge
        self.sent: list = []
        self.handlers_seen: list = []
        self.authorized = False

    def build_opener(self, *handlers):
        self.handlers_seen.append([type(h).__name__ for h in handlers])
        return self

    def open(self, req, timeout=None):
        method = req.get_method()
        headers = dict(req.headers)
        auth = {k.lower(): v for k, v in headers.items()}.get("authorization")
        self.sent.append({"method": method, "url": req.full_url,
                          "body": req.data, "headers": headers,
                          "timeout": timeout, "authorization": auth})
        if self.challenge and not auth:
            return _RecordedResponse(
                401, b'{"error":"unauthorized"}',
                {"Content-Type": "application/json",
                 "WWW-Authenticate": ('Digest realm="shelly", nonce="abc123", '
                                      'algorithm=MD5, qop="auth"')})
        if self.challenge:
            self.authorized = True
        frame = json.loads(req.data or b"{}")
        name = frame.get("method", "")
        if name == "Switch.Set":
            self.output = bool((frame.get("params") or {}).get("on"))
            return self._answer(frame, {"was_on": not self.output})
        if name == "Switch.GetStatus":
            return self._answer(frame, {"output": self.output, "apower": 1.5})
        return self._answer(frame, {})

    @staticmethod
    def _answer(frame, result):
        body = json.dumps({"id": frame.get("id"), "src": "device",
                           "result": result}).encode()
        return _RecordedResponse(200, body)


@pytest.fixture(name="device")
def device_fixture(tmp_path, monkeypatch):
    """A plug lab whose driver keeps its production transport."""
    dev = _Device()
    monkeypatch.setattr(urllib.request, "build_opener", dev.build_opener)
    _seed_lab(tmp_path, monkeypatch)
    return dev


def _seed_lab(tmp_path, monkeypatch):
    """The manifest, the pinned credentials and the person, as ``plug`` does."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.delenv("DELFIN_LAB_MANIFEST", raising=False)
    from delfin.agent import trust_store
    from delfin.agent import credentials as _cred
    from delfin.lab import store as _store
    from delfin.lab import manifest as _manifest
    trust_store.forget_cached_keys()
    _cred.set_credential("plug-shelly", f"{SHELLY_USER}:{SHELLY_PASS}",
                         store="file")
    path = _store.manifest_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(manifest_text(80), encoding="utf-8")
    manifest = _manifest.load(path)
    _safety.pin(manifest, by="alice")


def test_the_real_transport_sends_the_kernels_write_to_the_device(device):
    """A kernel write reaches the network through ``_http_transport``.

    The assertion that would fail: ``device.sent`` staying empty. It stays
    empty on the base, because every existing test substitutes the driver's
    ``TRANSPORT`` global and the real function is never entered.
    """
    kernel = _kernel()
    actor = _safety.Actor.here("s1")

    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert out["ok"], out
    assert device.sent, "the production transport never ran"
    # LAN-only: the egress proxy bypassed, HTTP and HTTPS handlers carried.
    assert "ProxyHandler" in device.handlers_seen[0]
    assert "HTTPHandler" in device.handlers_seen[0]
    assert "HTTPSHandler" in device.handlers_seen[0]
    write = [r for r in device.sent if b'"Switch.Set"' in (r["body"] or b"")]
    assert write, [r["body"] for r in device.sent]
    assert write[0]["method"] == "POST"
    assert write[0]["url"] == "http://192.0.2.10:80/rpc"
    assert write[0]["timeout"] == _st.DEFAULT_TIMEOUT_S
    assert device.output is True


def test_the_readback_goes_through_the_real_transport_too(device):
    """The confirm-after-write read is a second real request.

    A fake transport makes write and readback indistinguishable; here they
    are separated by the method each frame names.
    """
    kernel = _kernel()
    actor = _safety.Actor.here("s1")

    out = _approved_set(kernel, actor, "plug_shelly", "power", "off")

    assert out["ok"], out
    status = [r for r in device.sent if b'"Switch.GetStatus"' in (r["body"] or b"")]
    assert status, [r["body"] for r in device.sent]
    assert all(r["url"] == "http://192.0.2.10:80/rpc" for r in device.sent)


def test_the_real_transport_answers_a_digest_challenge(tmp_path, monkeypatch):
    """A 401 is answered by the driver's own digest code, not by urllib.

    The production branch computes the ``Authorization`` header itself (that
    is why it builds an opener with no auth handler); with ``TRANSPORT``
    replaced the header is never built by the production path at all.
    """
    dev = _Device(challenge=True)
    monkeypatch.setattr(urllib.request, "build_opener", dev.build_opener)
    _seed_lab(tmp_path, monkeypatch)

    kernel = _kernel()
    actor = _safety.Actor.here("s1")
    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert out["ok"], out
    assert dev.authorized, "the device never received an answer to its challenge"
    challenged = [r for r in dev.sent if r["authorization"]]
    assert challenged, "no request carried an Authorization header"
    auth = challenged[0]["authorization"]
    assert auth.startswith("Digest "), auth
    assert 'username="' in auth and "response=" in auth and "nonce=" in auth
    # the secret itself never appears in the header
    assert SHELLY_PASS not in auth


def test_a_device_that_cannot_be_reached_fails_the_kernel_closed(device, monkeypatch):
    """``URLError`` from the real branch becomes a DriverError, kernel safe.

    On the base the production ``except`` clause is never entered either;
    here the exception is raised from the network layer the branch calls.
    """

    def unreachable(req, timeout=None):
        device.sent.append({"method": req.get_method(), "url": req.full_url,
                            "body": req.data})
        raise urllib.error.URLError("no route to host")

    monkeypatch.setattr(device, "open", unreachable)

    kernel = _kernel()
    actor = _safety.Actor.here("s1")
    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert not out["ok"], out
    assert device.sent, "the production transport never ran"
    assert "cannot reach device" in str(out), out



def test_the_write_really_passes_through_the_production_function(device, monkeypatch):
    """The call that reaches ``_http_transport``, named rather than assumed.

    Wrapping the production function and counting its calls is the assertion
    that fails if the driver were routed around it again: the count stays 0
    for any run that takes the fake, and every write here needs it to be 1+.
    """
    from delfin.lab.drivers import shelly_tasmota as st

    calls = []
    real = st._http_transport

    def counted(dev, method, path, body, headers):
        calls.append((dev.id, method, path))
        return real(dev, method, path, body, headers)

    monkeypatch.setattr(st, "TRANSPORT", counted)
    kernel = _kernel()
    actor = _safety.Actor.here("s1")

    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert out["ok"], out
    assert calls, "the write never reached _http_transport"
    assert calls[0][0] == "plug_shelly"
    assert calls[0][1] == "POST"
    assert calls[0][2] == "/rpc"


def test_a_401_is_delivered_as_an_httperror_and_keeps_its_challenge(
        device, monkeypatch):
    """The ``HTTPError`` branch carries the challenge the digest needs.

    ``urllib`` reports a 401 by RAISING ``HTTPError``, not by returning a
    response, so lines 203-204 of the transport are the production path of
    every authenticated request. The assertion that fails if it is wrong:
    the device receives no ``Authorization`` header, because the challenge
    was dropped with the exception.
    """
    real_open = device.open

    def open_raising(req, timeout=None):
        challenge = ('Digest realm="shelly", nonce="abc123", '
                     'algorithm=MD5, qop="auth"')
        auth = {k.lower(): v for k, v in dict(req.headers).items()}.get(
            "authorization")
        if auth:
            device.authorized = True
            return real_open(req, timeout=timeout)
        device.sent.append({"method": req.get_method(), "url": req.full_url,
                            "body": req.data, "authorization": None})
        raise urllib.error.HTTPError(
            req.full_url, 401, "Unauthorized",
            {"WWW-Authenticate": challenge}, None)

    monkeypatch.setattr(device, "open", open_raising)

    kernel = _kernel()
    actor = _safety.Actor.here("s1")
    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert out["ok"], out
    assert device.authorized, "the HTTPError branch lost the challenge"
    assert any(r.get("authorization") for r in device.sent), device.sent


def test_a_timeout_is_a_driver_error_naming_the_timeout(device, monkeypatch):
    """``TimeoutError`` (``OSError``'s sibling) must not look like a 500.

    The transport turns it into a ``DriverError`` that names the timeout;
    if that clause were missing the kernel would see a bare OSError and the
    device would be retried instead of failed closed.
    """

    def slow(req, timeout=None):
        device.sent.append({"method": req.get_method(), "url": req.full_url})
        raise TimeoutError("timed out")

    monkeypatch.setattr(device, "open", slow)

    kernel = _kernel()
    actor = _safety.Actor.here("s1")
    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert not out["ok"], out
    assert device.sent, "the production transport never ran"
    assert "timed out after" in str(out), out


def test_an_os_error_is_a_transport_error(device, monkeypatch):
    """A plain ``OSError`` from the socket layer becomes a DriverError too."""

    def broken(req, timeout=None):
        device.sent.append({"method": req.get_method(), "url": req.full_url})
        raise OSError("connection reset by peer")

    monkeypatch.setattr(device, "open", broken)

    kernel = _kernel()
    actor = _safety.Actor.here("s1")
    out = _approved_set(kernel, actor, "plug_shelly", "power", "on")

    assert not out["ok"], out
    assert device.sent, "the production transport never ran"
    assert "transport error" in str(out), out
