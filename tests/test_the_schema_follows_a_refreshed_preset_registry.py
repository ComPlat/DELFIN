"""The subagent tool's role list follows the preset registry on every rebuild.

Seen 2026-12-06 in CI: ``test_subagent_type_enum_is_still_resolved_dynamically``
failed in shard 5 of three unrelated pull requests -- the ``subagent_type``
enum listed five roles the registry no longer held -- and passed whenever a
new test file moved the shard plan. The registry is rebuilt in two places:
``reload_subagent_presets`` refreshes the tool schema after it, the lazy
refresh of the load-problem record (``_LoadProblemRecord._refresh``) did
not. Which one ran last depended on test order.

Input: a refresh of the load-problem record whose rebuild yields a
different registry. Output: the enum names exactly the registry's roles.
"""

from __future__ import annotations

from delfin.agent import subagents as S
from delfin.agent.tool_catalog import refresh_subagent_tool


def _enum() -> set:
    from delfin.agent.api_client import _DOC_TOOLS_OPENAI
    fn = next(t["function"] for t in _DOC_TOOLS_OPENAI
              if t["function"]["name"] == "subagent")
    return set(fn["parameters"]["properties"]["subagent_type"]["enum"])


def test_a_refreshed_load_record_carries_the_schema_with_it(monkeypatch):
    before = dict(S.SUBAGENT_PRESETS)
    assert len(before) > 4
    dropped = sorted(before)[-1]
    rebuilt = {name: preset for name, preset in before.items() if name != dropped}
    monkeypatch.setattr(S, "_build_preset_registry", lambda: dict(rebuilt))
    monkeypatch.setattr(S._LoadProblemRecord, "_refreshed", False)
    record = S.PRESET_LOAD_PROBLEMS
    assert isinstance(record, S._LoadProblemRecord)
    problems = dict.copy(record)         # the base class's copy: no refresh
    try:
        len(record)                      # the first read runs the refresh
        assert set(S.SUBAGENT_PRESETS) == set(rebuilt)
        assert _enum() == set(S.SUBAGENT_PRESETS), "the enum follows the rebuilt registry"
        assert dropped not in _enum()
    finally:
        dict.clear(record)
        dict.update(record, problems)
        S.PRESET_LOAD_PROBLEMS = record
        S.SUBAGENT_PRESETS.clear()
        S.SUBAGENT_PRESETS.update(before)
        refresh_subagent_tool()
    assert _enum() == set(before)
