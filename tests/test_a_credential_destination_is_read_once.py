"""The destination of a credential is read once: scheme, host and port.

Found 2026-12-24: ``tls`` was read off the raw url string while the host
and the port came from the stripped one (``urlsplit`` strips surrounding
space and drops tabs and newlines), so ``" https://api.example.org"``
meant host api.example.org, port 443 and ``tls=False`` -- the credential
header on a cleartext leg to the TLS port, with no CA in the server
environment either. The same ``x or default`` reading let an explicitly
empty ``header`` or ``form`` become the module default.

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



def test_a_url_that_only_looks_like_https_is_refused():
    """A space before the scheme made the leg cleartext, silently."""
    with pytest.raises(ValueError) as exc:
        _injections({"url": " https://api.acme.test"})
    assert "no surrounding space" in str(exc.value)
    for bad in ("https://api.acme.test\n", "https://api.acme.test\t",
                "\thttps://api.acme.test"):
        with pytest.raises(ValueError):
            _injections({"url": bad})


def test_the_scheme_the_port_and_tls_come_from_the_same_url():
    injs = _injections({"url": "https://api.acme.test"})
    assert (injs[0].host, injs[0].port, injs[0].tls) == (
        "api.acme.test", 443, True)
    injs = _injections({"url": "http://api.acme.test:8088"})
    assert (injs[0].host, injs[0].port, injs[0].tls) == (
        "api.acme.test", 8088, False)


def test_a_url_that_is_not_a_string_is_refused_by_name():
    for bad in (None, 42, ["https://api.acme.test"], {"url": "x"}):
        with pytest.raises(ValueError) as exc:
            _injections({"url": bad})
        assert "inject " + NAME in str(exc.value), bad


def test_an_empty_header_or_form_is_refused_rather_than_defaulted():
    """Written-and-empty is a mistake, not a request for the default."""
    with pytest.raises(ValueError) as exc:
        _injections({"url": "https://api.acme.test", "header": ""})
    assert "names no header" in str(exc.value), exc.value
    with pytest.raises(ValueError) as exc:
        _injections({"url": "https://api.acme.test", "form": "   "})
    assert "names no form" in str(exc.value), exc.value
    # Absent keys keep the documented defaults.
    injs = _injections({"url": "https://api.acme.test"})
    assert injs[0].header == "Authorization"
    assert injs[0].value == "Bearer " + VALUE
