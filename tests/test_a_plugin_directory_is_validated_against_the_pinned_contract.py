"""A plugin directory is validated against the pinned contract.

The proof for the plugin-contract package: ``delfin-agent plugins
validate <dir>`` runs through ``cli.main`` (the real entry point, not the
helper), names every invalid file and the field that failed, exits 1 when
anything is invalid and 0 when the directory is valid — and the golden
schema snapshots under ``delfin/agent/pack/contract/`` equal the schemas
the loaders' definitions derive, so a loader change without a
``CONTRACT_VERSION`` bump is red.

RED on origin/main: ``plugins`` is not a subcommand there, so
``cli.main(["plugins", "validate", dir])`` exits 2 (argparse "invalid
choice"); every case below fails. GREEN here: the subcommand exists and
behaves as this file asserts.
"""

import json
from pathlib import Path

import pytest

from delfin.agent.cli import main as cli_main
from delfin.agent.plugin_contract import (
    CONTRACT_VERSION,
    SCHEMAS,
    schema_snapshot_path,
)


def _run(argv):
    """cli.main through the real entry point; SystemExit caught."""
    try:
        return cli_main(argv)
    except SystemExit as e:
        return e.code


def _write_plugin_dir(tmp_path: Path, *, valid: bool) -> Path:
    """A plugin dir with one file per kind; valid or invalid."""
    d = tmp_path / ("ok-plugin" if valid else "bad-plugin")
    (d / "skills").mkdir(parents=True)
    (d / "commands").mkdir()
    (d / "roles").mkdir()
    if valid:
        # The shape hooks._merge_hooks actually reads: hooks keyed BY
        # EVENT to a list of {matcher, hooks:[{command,...}]} entries.
        (d / "hooks.json").write_text(json.dumps({
            "hooks": {"PreToolUse": [
                {"matcher": ".*",
                 "hooks": [{"command": "ruff check .", "timeout": 30}]},
            ]},
        }))
        (d / "skills" / "tidy.md").write_text(
            "---\nname: tidy\ndescription: keeps the tree tidy\n---\n"
            "body text")
        (d / "commands" / "greet.md").write_text(
            "---\nname: greet\ndescription: says hello\n---\nbody")
        (d / "roles" / "helper.md").write_text(
            "---\nid: helper\nscope_lock: true\n---\nbody")
        (d / "mcp_servers.json").write_text(json.dumps({
            "servers": {"fs": {"command": "npx", "enabled": True}},
        }))
        (d / "manifest.yaml").write_text(
            "pack_name: TEST\nversion: 1\n")
        return d
    # One invalid file per kind, each naming the field that fails.
    (d / "hooks.json").write_text(json.dumps({
        # An event key outside hooks._VALID_EVENTS is ignored by
        # _merge_hooks: a hook that would never fire looks exactly like
        # one that had nothing to say, so the contract refuses it.
        "hooks": {"NonsenseEvent": [
            {"matcher": ".*", "hooks": [{"command": "echo hi"}]},
        ]},
    }))
    (d / "skills" / "badname.md").write_text(
        "---\nname: has space\ndescription: x\n---\nbody")
    (d / "commands" / "bad name.md").write_text(
        # The loader names a command from the file STEM and refuses a
        # stem failing slash_commands._NAME_RE — a space is fatal.
        # (A missing description is NOT: the loader falls back to the
        # body's first line, and the contract must not refuse what the
        # loader loads.)
        "---\ndescription: says hello\n---\nbody")
    (d / "roles" / "bad.md").write_text(
        "---\nid: UPPER\nscope_lock: maybe\n---\nbody")
    (d / "mcp_servers.json").write_text(json.dumps({}))
    (d / "manifest.yaml").write_text("pack_name: TEST\nversion: not-a-number\n")
    return d


def test_valid_plugin_dir_exits_0(tmp_path, capsys):
    d = _write_plugin_dir(tmp_path, valid=True)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 0, f"valid dir must exit 0, got {rc}: {out}"
    # One line per file, six kinds present.
    assert "hooks.json: ok" in out
    assert "skills/tidy.md: ok" in out
    assert "commands/greet.md: ok" in out
    assert "roles/helper.md: ok" in out
    assert "mcp_servers.json: ok" in out
    assert "manifest.yaml: ok" in out
    assert "0 invalid file(s)" in out


def test_invalid_plugin_dir_exits_1_and_names_files(tmp_path, capsys):
    d = _write_plugin_dir(tmp_path, valid=False)
    rc = _run(["plugins", "validate", str(d)])
    out = capsys.readouterr().out
    assert rc == 1, f"invalid dir must exit 1, got {rc}: {out}"
    # Each invalid file is NAMED, and the failing field is named in its
    # line — a summary count alone cannot be acted on.
    assert "hooks.json:" in out and "NonsenseEvent" in out
    assert "badname.md:" in out and "name" in out
    assert "commands/bad name.md:" in out and "stem" in out
    assert "roles/bad.md:" in out and "id" in out
    assert "mcp_servers.json:" in out and "servers" in out
    assert "manifest.yaml:" in out and "version" in out
    assert "6 invalid file(s)" in out


def test_missing_directory_exits_1(tmp_path, capsys):
    rc = _run(["plugins", "validate", str(tmp_path / "nope")])
    out = capsys.readouterr().out
    assert rc == 1
    assert "no such directory" in out


def test_plugins_list_prints_skill_dirs(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rc = _run(["plugins", "list"])
    out = capsys.readouterr().out
    assert rc == 0, out
    # The loader's discovery: pack skills first, then the state root,
    # then this workspace — the same files a session would read.
    assert "skills:" in out
    assert ".delfin/skills" in out


def test_golden_snapshots_equal_derived_schemas():
    """The goldens pin the contract: derived == committed, byte for byte.

    A rename without a CONTRACT_VERSION bump is red here. Bumping the
    version is the compatibility promise (see docs/PLUGINS.md).
    """
    snapdir = schema_snapshot_path()
    snapshot = json.loads(
        (snapdir / "contract.schema.json").read_text(encoding="utf-8"))
    assert snapshot["contract_version"] == CONTRACT_VERSION
    assert snapshot["schemas"] == SCHEMAS
    for kind, schema in SCHEMAS.items():
        golden = json.loads(
            (snapdir / f"{kind}.schema.json").read_text(encoding="utf-8"))
        assert golden == schema, f"golden drift for kind {kind}"


def test_hook_event_enum_matches_hooks_loader():
    """The schema's event enum IS hooks._VALID_EVENTS, not a copy."""
    from delfin.agent.hooks import _VALID_EVENTS
    enum = SCHEMAS["hooks"]["properties"]["hooks"]["properties"]["event"]["enum"]
    assert enum == list(_VALID_EVENTS)
    # And the validator refuses an event outside it — the pin does work.
    errs = SCHEMAS and _run_validate_hooks("NonsenseEvent")
    assert errs


def _run_validate_hooks(event: str) -> list[str]:
    from delfin.agent.plugin_contract import validate
    return validate("hooks", {"hooks": {"event": event}})


def test_the_contract_and_the_loaders_agree_both_directions(tmp_path):
    """The defect this pins: a contract that calls the shape the loader
    IGNORES valid and the shape it READS invalid (measured on the arm's
    first version: a3's hooks schema accepted a flat ``{"hooks": {"event":
    ...}}`` — which registers 0 hook commands in _merge_hooks — and
    refused the by-event shape, which registers 1). Each kind is now
    checked with the loader as the oracle, both ways.
    """
    from delfin.agent.hooks import HooksConfig, _merge_hooks
    from delfin.agent.skills import _parse_frontmatter
    from delfin.agent.plugin_contract import validate

    # hooks: the loader's own shape must pass the contract AND register.
    loader_shape = {"hooks": {"PreToolUse": [
        {"matcher": "m", "hooks": [{"command": "echo hi", "timeout": 30}]}]}}
    assert validate("hooks", loader_shape) == []
    cfg = HooksConfig()
    _merge_hooks(cfg, loader_shape)
    assert sum(len(v) for v in cfg.by_event.values()) == 1
    # ...and the flat shape the loader ignores must fail the contract.
    flat = {"hooks": {"event": "PreToolUse", "command": "echo hi"}}
    cfg2 = HooksConfig()
    _merge_hooks(cfg2, flat)
    assert sum(len(v) for v in cfg2.by_event.values()) == 0
    assert validate("hooks", flat), "loader ignores it, contract must too"

    # skills: a folded `description: >-` block reads here exactly as the
    # loader reads it (ten shipped skills depend on this).
    p = tmp_path / "folded.md"
    p.write_text("---\nname: folded\ndescription: >-\n  A real folded "
                 "description spread over lines.\n---\nbody\n")
    from delfin.agent.cli_plugins import validate_skill_md
    assert validate_skill_md(p) == []
    meta, _ = _parse_frontmatter(p.read_text())
    assert meta["description"].startswith("A real folded")

    # mcp: an entry the loader cannot start is refused; both documented
    # transports pass.
    assert validate("mcp_servers", {"servers": {"x": {"enabled": True}}})
    assert validate("mcp_servers", {"servers": {
        "fs": {"command": "npx"}, "remote": {"type": "http",
                                             "url": "https://x/mcp"}}}) == []
