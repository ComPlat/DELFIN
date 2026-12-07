"""A tracked plugin-contract pin that cannot be read is not overwritten.

Second review of #1021 (2026-12-05): with the tracked contract.schema.json
corrupt, write_golden_snapshots wrote the derived golden over it and then
raised UnboundLocalError -- the broken pin was healed with whatever the code
now says.
"""
from __future__ import annotations

from delfin.agent import plugin_contract as pc


def test_a_corrupt_tracked_pin_is_refused_and_left_as_it_is(tmp_path, monkeypatch):
    tracked = tmp_path / "goldens"
    tracked.mkdir()
    pin = tracked / "contract.schema.json"
    pin.write_text("{ not json")
    monkeypatch.setattr(pc, "schema_snapshot_path", lambda: tracked)
    result = pc.write_golden_snapshots(tracked)
    assert result.refusal and "nothing was written" in result.refusal
    assert pin.read_text() == "{ not json"
    assert sorted(p.name for p in tracked.iterdir()) == ["contract.schema.json"]
