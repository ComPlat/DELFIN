"""The startup notice may not call a shipped specialist's tools typos.

WHAT THIS PROTECTS. ``delfin-agent chat`` prints, for every name in
``--allowed-tools``, ``--disallowed-tools`` and every permission rule that
names a tool, one notice per name the product does not know: "no tool of
that name exists ... most likely a typo". The advice is followed in practice,
because a person who reads it deletes the name.

``known_tool_names`` is the one derivation behind that notice. It reads the
advertised catalogue, four frozen name sets, and the ``delfin-ops`` server's
``tool_*`` handlers -- and, until this change, NOT the ``delfin-tools``
server's ``h_*`` handlers, which is the server that serves
``resolve_spec``, ``run_application``, ``get_guide`` and 23 more. Measured
2026-12-06: of the 101 distinct tool names the shipped specialists list, the
notice called 24 of them typos, and every one of the 24 is a real tool of
``delfin.tools.mcp_server``.

The consequence is not cosmetic. ``workflow-operator`` is the preset that
runs calculations through the adapters instead of writing engine input by
hand, and its 40-name list -- 24 of them from that server -- is exactly what
the notice told a person to delete.

RED ON THE BASE for that reason: ``unknown_tool_names(["resolve_spec"])``
answered ``["resolve_spec"]`` there. The control below passes on both trees
and pins the half that must not change: a genuine misspelling is still
reported, and an ``mcp__`` name from a foreign server is still exempt.

Every test drives ``delfin.agent.cli._bounding_notices`` -- the function the
``chat`` banner actually prints -- so what is proven is that the notice a
person reads is right, never that a helper could be.
"""

from __future__ import annotations

import argparse
import types

import pytest

from delfin.agent import api_client as ac
from delfin.agent import cli


def _notice_for(*, allowed: str = "", disallowed: str = "") -> str:
    """The tool lines of the banner ``delfin-agent chat`` prints for *args*.

    Built the way the banner builds them: the parsed arguments plus the
    engine, whose ``client`` is None here because no session is started --
    the tool-name check reads only the flags.
    """
    args = argparse.Namespace(
        allowed_tools=allowed, disallowed_tools=disallowed, bare=False,
        permission_mode="", max_budget_usd=0.0, cwd=".")
    engine = types.SimpleNamespace(client=None)
    return "\n".join(cli._bounding_notices(args, engine))


def test_the_notice_does_not_call_a_tools_server_tool_a_typo():
    """FALSIFIED on the base: the notice named get_guide, resolve_spec and
    run_application -- three real tools of delfin.tools.mcp_server."""
    line = _notice_for(allowed="resolve_spec,get_guide,run_application")
    assert "no tool of that name exists" not in line, line


def test_the_notice_does_not_call_any_shipped_specialists_tool_a_typo():
    """The whole population, not three examples: 101 names, 24 of them wrong
    on the base. A fix that special-cases the three above still fails here."""
    from delfin.agent import subagents as sa

    listed = sorted({name for preset in sa._build_preset_registry().values()
                     for name in (getattr(preset, "tools", ()) or ())})
    assert len(listed) > 80, f"only {len(listed)} names read from the presets"
    line = _notice_for(allowed=",".join(listed))
    assert "no tool of that name exists" not in line, line


def test_the_control_a_misspelt_name_is_still_reported():
    """The other direction, and it passes on both trees: widening the judge
    to the second server must not turn it into a judge that accepts
    anything. `reed_file` is not a tool of any server, and it must still be
    refused with the reason a person needs."""
    line = _notice_for(allowed="reed_file")
    assert "no tool of that name exists" in line, line
    assert "reed_file" in line, line


def test_the_control_a_foreign_mcp_name_is_still_exempt():
    """A server a person configured is discovered inside a turn, so at
    startup there is nothing to check it against. Naming it must not be
    called a typo -- that exemption is deliberate and was already there."""
    assert ac.unknown_tool_names(["mcp__someones-own-server__do_thing"]) == []


@pytest.mark.parametrize("name", [
    "get_manifest", "get_guide", "resolve_spec", "scientific_lint",
    "list_capabilities", "describe_capability", "catalog",
    "compatible_successors", "new_capability_template", "list_keys",
    "describe_key", "list_applications", "describe_application",
    "run_application", "submit_application", "run_status", "list_runs",
    "cancel_run", "run_metrics", "run_diagnostics", "probe", "install_plan",
    "save_application", "validate_spec",
])
def test_each_tool_the_notice_refused_is_known(name):
    """One row per name measured wrong on the base, so a fix that misses one
    says which. The namespaced spelling must be known too: a preset may pin
    it, and ``known_tool_names`` promises both forms for its own servers."""
    assert ac.unknown_tool_names([name]) == [], name
    assert ac.unknown_tool_names([f"mcp__delfin-tools__{name}"]) == [], name


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(pytest.main([__file__, "-q"]))
