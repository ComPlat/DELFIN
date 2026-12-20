"""A server that names no registry package still spawns — on BOTH trees.

The control for tests/test_a_third_party_mcp_package_is_refused_before_spawn.py:
same stand-in server, same private HOME, same spawn marker; the only
difference is the launch line — ``python -c <script>``, which names no
npm/PyPI package, so the package preflight has nothing to say about it
and the spawn proceeds exactly as it always did.

This file is green on ``origin/main`` and green on the branch. Its
purpose is to fail if the preflight ever refuses what it must not
touch: an over-broad refusal (every stdio launch refused, a built-in
refused for naming no package) turns this red while the refusal tests
stay green, and the pair together says the check fires where it should
and stays out where it should not.

It imports ``mcp_client`` only — never the module under test — so it
runs unchanged on a base tree that has no preflight at all.
"""
from __future__ import annotations

import sys

import pytest

from _mcp_preflight_support import audit_lines, private_home, serve_registries
from delfin.agent import mcp_client as M


@pytest.fixture
def fake_registries():
    yield from serve_registries()


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    return private_home(tmp_path, monkeypatch, fake_registries)


def test_a_registry_free_server_still_spawns(home, tmp_path):
    from _mcp_preflight_support import stand_in_script
    srv = M.MCPServer(
        name="builtin-shape", command=sys.executable,
        # The same shape as DELFIN's own builtins: an interpreter with no
        # registry package in the launch line.
        args=["-c", stand_in_script(home.marker)])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "a server naming no package did not start"
    assert srv.last_error == ""
    assert audit_lines(home.home) == [], "the preflight spoke about a " \
        "launch that names no package"
