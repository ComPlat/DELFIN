"""Configured-endpoint JSON queries share one capped transport (http_json).

The MCP package preflight asks OSV and the npm/PyPI registries — hosts a
person can point at a mirror (``mcp_preflight_npm_url`` /
``mcp_preflight_pypi_url``), so the guarded public-API owner's SSRF
deny-list would refuse a legitimate query (its own stand-in registries
answer on 127.0.0.1). The owner for those calls is therefore the NEW
``delfin.agent.http_json``: unguarded but CAPPED. On the base
``mcp_preflight._send`` read the reply with NO size limit at all — the
first test is red there because a huge answer was parsed happily; after
it arrives as an outage, the wording every outage already had.

Product caller: ``delfin.agent.mcp_client.MCPServer.list_tools()`` →
preflight → ``_osv_query`` / ``_release_age_h`` → ``_send`` — exercised
end-to-end below with the suite's real stand-in registries.
"""
from __future__ import annotations

import pytest

from _mcp_preflight_support import PKG_OLD, private_home, serve_registries
from delfin.agent import http_json, mcp_preflight as PF


@pytest.fixture
def fake_registries():
    yield from serve_registries()


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    return private_home(tmp_path, monkeypatch, fake_registries)


# --- the transport itself ------------------------------------------------------

class _Resp:
    def __init__(self, body: bytes, status: int = 200):
        self._body, self.status = body, status

    def read(self, n=-1):
        return self._body if n < 0 else self._body[:n]

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_an_oversized_reply_is_refused_not_parsed(monkeypatch):
    """The defect closed: the base read ``resp.read()`` without limit.
    A reply over MAX_BODY_BYTES must raise TooBig, and the read must ask
    for at most cap+1 bytes (never buffer the whole answer)."""
    asked = []

    class Big(_Resp):
        def read(self, n=-1):
            asked.append(n)
            return b"x" * (http_json.MAX_BODY_BYTES + 10)

    monkeypatch.setattr(http_json.urllib.request, "urlopen",
                        lambda req, timeout=None: Big(b""))
    with pytest.raises(http_json.TooBig):
        http_json.request_bytes("http://reg.invalid/x", method="GET",
                                timeout_s=5)
    # Not just "TooBig was raised" — the read itself must have been
    # bounded (a capped first read, never read-all/-1, which downloads
    # the whole oversized body into memory before any check can fire).
    assert asked, "the reply was never read at all"
    assert 0 < asked[0] <= http_json.MAX_BODY_BYTES + 1, (
        f"read({asked[0]}) is not a bounded read — the oversized body "
        "would be buffered whole before the cap check")


def test_non_200_and_bad_json_are_typed(monkeypatch):
    """Control-adjacent: the transport's own contract — a non-200 is a
    StatusError carrying the code, a non-JSON body a BadReply; nothing
    comes back as an empty stand-in."""
    monkeypatch.setattr(http_json.urllib.request, "urlopen",
                        lambda req, timeout=None: _Resp(b"{}", status=503))
    with pytest.raises(http_json.StatusError) as got:
        http_json.request_json("http://reg.invalid/x", method="GET",
                               timeout_s=5)
    assert got.value.code == 503
    monkeypatch.setattr(http_json.urllib.request, "urlopen",
                        lambda req, timeout=None: _Resp(b"<html>hi</html>"))
    with pytest.raises(http_json.BadReply):
        http_json.request_json("http://reg.invalid/x", method="GET",
                               timeout_s=5)


def test_the_timeout_reaches_the_socket(monkeypatch):
    """The caller's timeout is the socket's timeout — a named literal at
    the call site, not a hidden global (op09-7 names, not unifies)."""
    seen = {}

    def _capture(req, timeout=None):
        seen["t"] = timeout
        return _Resp(b"{}")

    monkeypatch.setattr(http_json.urllib.request, "urlopen", _capture)
    http_json.request_json("http://reg.invalid/x", method="GET",
                           timeout_s=5.0)
    assert seen["t"] == 5.0


# --- the preflight, through the real entry path --------------------------------

def test_the_registry_answer_now_arrives_capped(home, fake_registries,
                                                monkeypatch):
    """End-to-end: MCPServer's preflight asks the stand-in PyPI registry
    through http_json and gets the release age (the query still works on
    the unguarded route — this pins the wiring, not a regression)."""
    import time

    fake_registries.ages = {PKG_OLD: 48.0}
    pkg = PF.PackageRef(ecosystem="PyPI", name=PKG_OLD, version="1.0.0")
    settings = {"mcp_preflight_pypi_url": f"{fake_registries.base}/pypi",
                "mcp_preflight_npm_url": f"{fake_registries.base}/npm"}
    age, outage = PF._release_age_h(pkg, settings=settings, timeout=5.0,
                                    now=time.time())
    assert outage == "" and age is not None and 47.0 < age < 49.0


def test_an_oversized_registry_reply_is_an_outage_not_a_verdict(
        home, fake_registries, monkeypatch):
    """The behaviour difference: a registry document larger than the cap
    was read whole and parsed on the base; it now comes back as the
    outage wording every failed query already used ('PyPI: ...'), so an
    unbounded read can never become a silent 'old enough' verdict."""
    import time

    monkeypatch.setattr(http_json, "MAX_BODY_BYTES", 16)
    fake_registries.ages = {PKG_OLD: 48.0}
    pkg = PF.PackageRef(ecosystem="PyPI", name=PKG_OLD, version="1.0.0")
    settings = {"mcp_preflight_pypi_url": f"{fake_registries.base}/pypi",
                "mcp_preflight_npm_url": f"{fake_registries.base}/npm"}
    age, outage = PF._release_age_h(pkg, settings=settings, timeout=5.0,
                                    now=time.time())
    assert age is None
    assert outage.startswith("PyPI: "), outage
    # base wording for a transport failure was '<what>: <ErrorName>';
    # TooBig keeps that shape through the same except arm.
    assert "TooBig" in outage or "exceeded" in outage, outage


def test_osv_outage_wording_is_unchanged(home, fake_registries):
    """Control (green on both): a 500 from OSV still reads
    'OSV query: HTTP 500' — the routing kept every outage text byte for
    byte, including the one cached and shown to the person."""
    import time

    fake_registries.osv_dead = True
    pkg = PF.PackageRef(ecosystem="PyPI", name=PKG_OLD, version="1.0.0")
    vulns, outage = PF._osv_query(pkg, url=f"{fake_registries.base}/osv",
                                  timeout=5.0)
    assert vulns == [] and outage == "OSV query: HTTP 500", outage


def test_an_unparseable_reply_keeps_its_wording(home, fake_registries,
                                                monkeypatch):
    """Control (green on both): 'unparseable reply' survives the move —
    a registry answering with HTML must still name itself the same."""
    import time

    def _html(url, **kw):
        return b"<html>not json</html>"

    monkeypatch.setattr(http_json, "request_bytes", _html)
    pkg = PF.PackageRef(ecosystem="PyPI", name=PKG_OLD, version="1.0.0")
    settings = {"mcp_preflight_pypi_url": f"{fake_registries.base}/pypi",
                "mcp_preflight_npm_url": f"{fake_registries.base}/npm"}
    age, outage = PF._release_age_h(pkg, settings=settings, timeout=5.0,
                                    now=time.time())
    assert age is None and outage.endswith("unparseable reply"), outage
