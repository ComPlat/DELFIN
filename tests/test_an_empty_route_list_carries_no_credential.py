"""An explicit empty route list carries no credential anywhere.

Found 2026-12-24: ``routes = use.get("routes") or _DEFAULT_ROUTES`` turned
``"routes": []`` -- the natural way to write "no route may carry this
credential" -- into every method on ``/.*``. A missing key still means the
default routes; a written one is read as written.

Fake tokens only; nothing here opens a socket.
"""
from __future__ import annotations

import pytest

from delfin.agent import mcp_credentials as MCRED

NAME = "ACME_SERVICE_TOKEN"
VALUE = "fake-token-0123456789"


def _injections(use: dict):
    """The forwarder injections for one declaration, as hold() builds them."""
    return MCRED._injections({NAME: use}, {NAME: VALUE}, {NAME})



def test_an_explicit_empty_routes_list_carries_no_credential():
    """It granted GET/HEAD/POST/PUT/PATCH/DELETE on /.* instead."""
    with pytest.raises(ValueError) as exc:
        _injections({"url": "https://api.acme.test", "routes": []})
    assert "names no route" in str(exc.value), exc.value


def test_a_missing_routes_key_still_serves_the_default_routes():
    injs = _injections({"url": "https://api.acme.test"})
    assert injs[0].allows("GET", "/v1/items")
    assert injs[0].allows("DELETE", "/v1/items")


def test_declared_routes_are_the_only_ones_served():
    injs = _injections({"url": "https://api.acme.test",
                        "routes": [["GET", "/v1/.*"]]})
    assert injs[0].allows("GET", "/v1/items")
    assert not injs[0].allows("DELETE", "/v1/items")
    assert not injs[0].allows("GET", "/admin")
