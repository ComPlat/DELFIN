"""A malformed credential declaration refuses the server, never starts it.

Found 2026-12-24: the start path asked ``if self.inject:``, so an entry
written as ``"inject": []`` (or ``""``, ``false``, ``0``) skipped the
holding altogether and the server ran with the real credential in its own
environment -- the one thing this path exists to prevent. The refusal
already lived in ``_injections``; what was missing was a caller that asks
for it, and a config load that does not coerce the written value to an
empty object before anyone can see it.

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



@pytest.mark.parametrize("spec", [[], "", False, 0, [NAME], "ACME", 7])
def test_a_malformed_declaration_is_not_read_as_no_credentials(spec):
    """``if self.inject:`` was false for every one of these."""
    assert MCRED.declares(spec) is True, spec


@pytest.mark.parametrize("spec", [None, {}])
def test_an_absent_declaration_declares_nothing(spec):
    assert MCRED.declares(spec) is False, spec


def test_a_malformed_declaration_refuses_the_server():
    """hold() refuses and names the field; the server does not start."""

    class _Server:
        name = "acme"
        env = {NAME: "${%s}" % NAME}
        inject: object = []
        _held = None

    refusal = MCRED.hold(_Server(), {NAME: VALUE})
    assert "credential not held, server not started" in refusal, refusal
    assert "inject" in refusal, refusal


def test_the_config_keeps_a_malformed_declaration_for_the_refusal():
    """Coercing it to an empty object at config load hid it from hold()."""
    from delfin.agent import mcp_client as MC

    srv = MC._server_from_config("acme", {"command": "/bin/true",
                                          "inject": []})
    assert srv.inject == []
    assert MCRED.declares(srv.inject) is True
    # An entry that names nothing still declares nothing.
    bare = MC._server_from_config("acme", {"command": "/bin/true"})
    assert MCRED.declares(bare.inject) is False
