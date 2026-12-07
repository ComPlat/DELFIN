"""A role spec's ``tools:`` list admits a tool by NAME, on every route.

``api_client._tool_denied_for_role`` is where a specialist's declared tools
are enforced, and ``role_specs.admits`` is the rule it asks. This pins that
rule itself, because no suite covered it (probe of 2026-12-06: seven
spellings of an undeclared tool, and the only ones answered false were the
ones that had to be).

The property, as ``role_specs.admits``' docstring states it:

* a native name is admitted by its bare entry and nothing else -- not by a
  case variant, not by a leading space, not by a dotted spelling;
* ``mcp__server__tool`` is admitted by that EXACT pinned entry, or by the
  bare ``tool`` when *server* is one of ``TRUSTED_MCP_SERVERS`` -- so a bare
  name does not reach an undeclared tool through a trusted server either,
  and an untrusted server reaches nothing by a bare name.

Every case below is one input a model could write. The negative cases are
the point of the test: each would be a bypass if it answered true.
"""
from __future__ import annotations

from delfin.agent import role_specs

#: What a specialist declares. ``read_file`` is the declared native tool;
#: ``bash`` is the one an escape would be built out of.
DECLARED = ("lab_devices", "lab_read", "read_file", "subagent_result")


def test_a_declared_native_tool_is_admitted():
    assert role_specs.admits(DECLARED, "read_file") is True


def test_an_undeclared_native_tool_is_refused():
    assert role_specs.admits(DECLARED, "bash") is False


def test_an_undeclared_tool_reached_through_a_trusted_server_by_bare_name_is_refused():
    """The bare name is not a route around the spec: ``bash`` is undeclared,
    so pinning it onto a trusted server's namespace must not admit it."""
    trusted = sorted(role_specs.TRUSTED_MCP_SERVERS)
    assert trusted, "the trusted-server list is what this case is about"
    for server in trusted:
        assert role_specs.admits(DECLARED, f"mcp__{server}__bash") is False, server


def test_an_exact_pinned_mcp_entry_is_admitted():
    """``mcp__server__tool`` is judged by its exact entry before any bare
    name is considered: a spec that pins one declares that tool."""
    assert role_specs.admits(("mcp__some-server__bash",), "mcp__some-server__bash") is True


def test_an_untrusted_server_reaches_nothing_by_a_bare_name():
    assert role_specs.admits(DECLARED, "mcp__not-a-trusted-server__read_file") is False


def test_a_declared_tool_on_a_trusted_server_is_admitted_by_its_bare_name():
    """The positive half of the same rule: a declared tool stays reachable
    through a trusted server, or the rule would only ever subtract."""
    trusted = sorted(role_specs.TRUSTED_MCP_SERVERS)[0]
    assert role_specs.admits(DECLARED, f"mcp__{trusted}__read_file") is True


def test_a_spelling_of_an_undeclared_tool_is_refused():
    """Case, whitespace and dotted spellings are not the tool."""
    for spelling in ("BASH", "Bash", " bash", "bash ", "delfin.bash", "bash_tool"):
        assert role_specs.admits(DECLARED, spelling) is False, spelling
