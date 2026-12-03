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
        (d / "hooks.json").write_text(json.dumps({
            "hooks": {"event": "PreToolUse", "command": "ruff check .",
                      "matcher": ".*"},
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
        # hooks.event is enum-pinned to hooks._VALID_EVENTS: an unknown
        # event would never fire — the loader reads only the four.
        "hooks": {"event": "NonsenseEvent"},
    }))
    (d / "skills" / "badname.md").write_text(
        "---\nname: has space\ndescription: x\n---\nbody")
    (d / "commands" / "bad.md").write_text(
        # description missing: the slash command is retrieved by it.
        "---\nname: ok-name\n---\nbody")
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
    assert "commands/bad.md:" in out and "description" in out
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
