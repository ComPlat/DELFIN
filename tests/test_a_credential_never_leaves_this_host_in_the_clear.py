"""A credential never leaves this host in the clear.

A declared destination carries the credential as a header, so an http url
sends it unencrypted. Follow-up to the pull request that made tls, host
and port come from one parse: that fixed a url which only looked like
https; this refuses one that honestly is not, unless the leg cannot reach
a network at all -- a loopback address, or a name RFC 6761 reserves
(``.localhost`` resolves to loopback, ``.test`` is never delegated and is
what the end-to-end harness uses).

Fake tokens only; nothing here opens a socket.
"""
from __future__ import annotations

import pytest

from delfin.agent import mcp_credentials as MCRED

NAME = "ACME_SERVICE_TOKEN"
VALUE = "fake-token-0123456789"


def _injections(use: dict):
    return MCRED._injections({NAME: use}, {NAME: VALUE}, {NAME})


@pytest.mark.parametrize("url", ["http://api.acme.example.org",
                                 "http://198.51.100.7:8080",
                                 "http://api.acme.example.org:443"])
def test_a_cleartext_destination_off_this_host_is_refused(url):
    """The header would go out unencrypted, to a host that can be reached."""
    with pytest.raises(ValueError) as exc:
        _injections({"url": url})
    assert "in the clear" in str(exc.value), exc.value
    assert "https" in str(exc.value), exc.value


@pytest.mark.parametrize("url", ["http://127.0.0.1:8088",
                                 "http://[::1]:8088",
                                 "http://localhost:8088",
                                 "http://srv.localhost:8088",
                                 "http://api.acme.test:8088"])
def test_a_leg_that_reaches_no_network_still_runs(url):
    """Loopback and the reserved names: no wire to listen on."""
    injs = _injections({"url": url})
    assert injs[0].tls is False
    assert injs[0].value == "Bearer " + VALUE


def test_https_is_unaffected():
    injs = _injections({"url": "https://api.acme.example.org"})
    assert (injs[0].port, injs[0].tls) == (443, True)


def test_the_names_that_reach_no_network_are_read_exactly():
    """A name that merely CONTAINS one of them is a public name."""
    assert MCRED._reaches_no_network("127.0.0.1") is True
    assert MCRED._reaches_no_network("API.ACME.TEST.") is True
    assert MCRED._reaches_no_network("test.example.org") is False
    assert MCRED._reaches_no_network("nottest") is False
    assert MCRED._reaches_no_network("localhost.example.org") is False
    assert MCRED._reaches_no_network("198.51.100.7") is False
