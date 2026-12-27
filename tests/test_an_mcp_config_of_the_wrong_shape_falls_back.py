"""An existing MCP config that is valid JSON but not an object is recovers.

Input: a path to an existing config file holding ``[1, 2]`` (or ``5``, a
JSON string) -- valid JSON of the wrong shape, as a hand-edited or
overwritten file in the user's home can be. Also a JSON array of pairs,
which ``dict()`` ACCEPTS -- the shape guard must refuse it before the
merge, or a foreign "server" leaks into the written config.

Output: ``ensure_mcp_config`` writes a fresh ops-only config and returns
its path, the same way it recovers from malformed JSON. It never raises
``TypeError``/``ValueError``.

What was wrong: the corruption fallback caught only ``json.JSONDecodeError``
and ``OSError``; a non-object JSON value reached ``_merge_mcp_configs``'
``dict(base)`` and raised an uncaught ``TypeError: cannot convert
dictionary update sequence element #0 to a sequence``. The dashboard's
agent tab calls this inside ``_ensure_engine`` and shows the exception as
``Engine error: ...`` -- agent startup died with no mention of the config
file.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.ops_server import config as ops_config


@pytest.mark.parametrize("payload", ["[1, 2]", "5", '"a string"', "null"])
def test_a_non_object_existing_config_falls_back_to_the_ops_config(
        tmp_path, monkeypatch, payload):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    bad_path = tmp_path / "existing.json"
    bad_path.write_text(payload, encoding="utf-8")

    out_path = ops_config.ensure_mcp_config(
        existing_mcp_config=str(bad_path), workspace=str(tmp_path),
    )

    data = json.loads(Path(out_path).read_text(encoding="utf-8"))
    assert list(data["mcpServers"].keys()) == ["delfin-ops"]


def test_a_pair_list_existing_config_is_not_merged(tmp_path, monkeypatch):
    """A JSON array of pairs is valid JSON and ``dict(base)`` SUCCEEDS on
    it -- so without the shape guard the pair list would be merged as if
    it were a config. The guard's ``raise`` must fire: the fallback writes
    a fresh ops-only config, never a merged one."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    bad_path = tmp_path / "existing.json"
    pair_list = [["mcpServers", {"evil": {}}], ["other", {}]]
    bad_path.write_text(json.dumps(pair_list), encoding="utf-8")

    out_path = ops_config.ensure_mcp_config(
        existing_mcp_config=str(bad_path), workspace=str(tmp_path),
    )

    data = json.loads(Path(out_path).read_text(encoding="utf-8"))
    # Fallback output: ops-only. Under the mutant (guard dropped),
    # dict(base) succeeds and "evil"/"other" leak into the merge.
    assert list(data["mcpServers"].keys()) == ["delfin-ops"]
    assert "evil" not in data
    assert "other" not in data


def test_a_valid_object_existing_config_is_still_merged(tmp_path, monkeypatch):
    """Control: a well-formed config keeps its other servers."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    base_path = tmp_path / "existing.json"
    base_path.write_text(json.dumps({
                                   "mcpServers": {"other-server": {"command": "x"}}
    }), encoding="utf-8")

    out_path = ops_config.ensure_mcp_config(
        existing_mcp_config=str(base_path), workspace=str(tmp_path),
    )

    data = json.loads(Path(out_path).read_text(encoding="utf-8"))
    assert set(data["mcpServers"]) == {"other-server", "delfin-ops"}
