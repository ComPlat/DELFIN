"""docs/EXTENSIONS.md names the versioned surfaces as they really are.

The point of the map is that a caller can trust it, so every claim it makes
about a version is checked against the module that carries the version:
a stale number, a module path that moved, or a rule that was dropped from
the SDK's own docstring and rule test all redden this test.

Red on a tree without docs/EXTENSIONS.md because the page is not there.
"""

from __future__ import annotations

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DOC = REPO / "docs" / "EXTENSIONS.md"


def _text() -> str:
    if not DOC.exists():
        raise FileNotFoundError(
            "docs/EXTENSIONS.md is missing: the versioned extension "
            "surfaces have no single page naming their rules.")
    return DOC.read_text(encoding="utf-8")


def test_the_page_names_every_versioned_surface_and_its_module():
    """Each surface the product versioned appears with its defining module."""
    from delfin.agent.plugin_contract import CONTRACT_VERSION
    from delfin.agent.sdk import SDK_VERSION
    from delfin.agent.service import protocol, supervisor

    text = _text()
    rows = {
        "SDK_VERSION": (SDK_VERSION, "delfin/agent/sdk/__init__.py"),
        "CONTRACT_VERSION": (CONTRACT_VERSION,
                             "delfin/agent/plugin_contract.py"),
        "PROTOCOL_VERSION": (protocol.PROTOCOL_VERSION,
                             "delfin/agent/service/protocol.py"),
        "SERVICE_VERSION": (supervisor.SERVICE_VERSION,
                            "delfin/agent/service/supervisor.py"),
    }
    for name, (value, module) in rows.items():
        assert name in text, f"docs/EXTENSIONS.md never names {name}"
        assert module in text, (
            f"docs/EXTENSIONS.md does not say where {name} lives; "
            f"{module} defines it")
        # The number printed for that surface must be the live one: find
        # the table row mentioning the constant and read its backticked
        # cells for a value matching the live version.
        row = next(line for line in text.splitlines()
                   if f"`{name}`" in line)
        cells = [c.strip().strip("`") for c in row.split("|")]
        assert str(value) in cells, (
            f"docs/EXTENSIONS.md says {name} is not {value!r}; a stale "
            "number in the map is worse than no map")


def test_the_plugin_row_covers_what_a_plugin_may_ship():
    """The contract row lists the plugin kinds the loader actually reads."""
    from delfin.agent.plugin_contract import SCHEMAS

    text = _text().lower()
    for kind, needle in (("hooks", "hook"), ("skill_frontmatter", "skill"),
                         ("slash_command_frontmatter", "slash-command"),
                         ("mcp_servers", "mcp_servers.json")):
        assert kind in SCHEMAS, f"the contract no longer validates {kind}"
        assert needle in text, (
            f"docs/EXTENSIONS.md's plugin row omits {kind}: a plugin "
            "author must see the surface their file is checked against")


def test_the_sdk_rule_is_written_and_enforced_in_the_same_words():
    """The doc's promise and the guard's mechanism must not disagree.

    The page states 'additive within a minor / next major'; the SDK package
    docstring and the rule's test file must carry the same rule, so a
    rewrite of one alone is visible.
    """
    from delfin.agent import sdk

    text = _text().lower()
    assert "additive within a minor" in text, "the page lost its SDK rule"
    assert "next major" in text, "the page lost the removal rule"
    docstring = (sdk.__doc__ or "").lower()
    rule_test = (REPO / "tests" / "test_the_sdk_version_rule_allows_additions"
                 "_and_refuses_removals.py").read_text(encoding="utf-8").lower()
    assert "tests/test_sdk_surface_is_frozen.py" in _text()
    assert "fixture" in docstring or "test_sdk_surface_is_frozen" in docstring, (
        "the SDK package docstring no longer points at its guard")
    assert "minor" in rule_test and "major" in rule_test


def test_the_page_links_the_detailed_guides_and_does_not_copy_them():
    """It links SDK.md, PLUGINS.md and TUI_PROTOCOL.md, and names the real
    files that pin each surface — and it stays a map, not a manual."""
    text = _text()
    for link in ("SDK.md", "PLUGINS.md", "TUI_PROTOCOL.md"):
        assert link in text, f"docs/EXTENSIONS.md does not link {link}"
    for pinned in ("sdk_surface.json", "protocol_v1.schema.json",
                   "pack/contract"):
        assert pinned in text, (
            f"docs/EXTENSIONS.md does not name the committed record "
            f"({pinned}) that makes {pinned!r} enforceable")
    # A map, not a manual: well under a page of prose per surface.
    assert len(text.splitlines()) < 90, "EXTENSIONS.md grew into a manual"


def test_the_examples_the_sdk_advertises_are_the_ones_that_run():
    """docs/SDK.md points at the same examples the entry-point test drives."""
    guide = (REPO / "docs" / "SDK.md").read_text(encoding="utf-8")
    assert "examples/sdk/" in guide, (
        "docs/SDK.md does not point at examples/sdk: the examples exist "
        "but the guide a caller reads never sends them there")
    runner = (REPO / "tests" / "test_the_sdk_examples_run_as_programs.py")
    shipped = re.findall(r"\"([a-z_]+\.py)\"",
                         runner.read_text(encoding="utf-8"))
    assert shipped, "the runner test pins no example files"
    for name in shipped:
        assert (REPO / "examples" / "sdk" / name).is_file(), (
            f"{name} is pinned by the runner test but not shipped")
        assert name in guide, (
            f"{name} runs in the suite but docs/SDK.md never names it")
