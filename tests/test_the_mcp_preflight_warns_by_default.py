"""The MCP package preflight warns by default and enforces on request.

Input: the real launch path (``MCPServer.list_tools()`` through
``start``) for a stand-in ``npx`` server, with the reputation services
served locally (``_mcp_preflight_support``) and a private HOME whose
settings name no ``mcp_preflight`` mode, which is the shipped default.

Output: whether the stand-in was spawned (its marker file), the
server's ``last_error``, and the audit record.

Semantics under test. While the preflight does not yet recognise every
package launcher, the default is ``"warn"``: a launch it would refuse
for want of a provable release (no version, a range, an outage, a
release under the age floor) still starts, and the verdict is recorded
as ``allowed_with_warning``, so a working configuration keeps working
and nothing is silent. A release that a public advisory database names
(``MAL-`` or any other advisory id) is refused in every mode except
``"off"``, because refusing it breaks no legitimate setup. The same
versionless launch is refused under ``"enforce"``.
"""
from __future__ import annotations

import pytest

from _mcp_preflight_support import (
    PKG_MAL, PKG_OLD, audit_lines, make_npx, private_home, serve_registries,
)
from delfin.agent import mcp_client as M


@pytest.fixture
def fake_registries():
    yield from serve_registries()


@pytest.fixture
def home(tmp_path, monkeypatch, fake_registries):
    return private_home(tmp_path, monkeypatch, fake_registries)


@pytest.fixture
def npx(tmp_path, home):
    return make_npx(tmp_path, home.marker)


def _server(npx_cmd: str, args: list[str]):
    return M.MCPServer(name="fixture", command=npx_cmd, args=args)


def test_a_versionless_launch_starts_with_a_recorded_warning(home, npx):
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", PKG_OLD])

    tools = srv.list_tools()

    assert [t.name for t in tools] == ["echo"], srv.last_error
    assert home.marker.exists(), "the default mode refused a working launch"
    rec = audit_lines(home.home)[-1]
    assert rec["decision"] == "allowed_with_warning"
    assert rec["kind"] == "no_version"
    assert "mcp_preflight=warn" in rec["reason"]


def test_a_known_malicious_release_is_refused_even_in_the_default_mode(home, npx):
    home.answers.vulns[PKG_MAL] = [{"id": "MAL-2025-0001",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    srv = _server(npx, ["-y", f"{PKG_MAL}@1.0.0"])

    tools = srv.list_tools()

    assert tools == []
    assert not home.marker.exists(), "warn mode spawned a malicious release"
    assert "MAL-2025-0001" in srv.last_error
    assert audit_lines(home.home)[-1]["decision"] == "denied"


def test_an_advisory_hit_is_refused_even_in_the_default_mode(home, npx):
    home.answers.vulns[PKG_OLD] = [{"id": "GHSA-xxxx-yyyy-zzzz",
                                    "affected": [{"versions": ["1.0.0"]}]}]
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", f"{PKG_OLD}@1.0.0"])

    assert srv.list_tools() == []
    assert not home.marker.exists()
    assert audit_lines(home.home)[-1]["kind"] == "advisory"


def test_enforce_refuses_the_same_versionless_launch(home, npx):
    home.configure(mcp_preflight="enforce")
    home.answers.ages[PKG_OLD] = 48.0
    srv = _server(npx, ["-y", PKG_OLD])

    assert srv.list_tools() == []
    assert not home.marker.exists()
    assert "version" in srv.last_error
    assert audit_lines(home.home)[-1]["decision"] == "denied"


@pytest.mark.parametrize("value,mode", [
    (None, "warn"), ("on", "warn"), ("warn", "warn"), ("WARN", "warn"),
    ("enforce", "enforce"), ("off", "off"), ("nonsense", "warn"),
])
def test_the_mode_setting_reads_unknown_values_as_the_default(value, mode,
                                                              monkeypatch):
    from delfin.agent import mcp_preflight
    monkeypatch.delenv("DELFIN_MCP_PREFLIGHT", raising=False)
    settings = {} if value is None else {"mcp_preflight": value}
    assert mcp_preflight.preflight_mode(settings) == mode
