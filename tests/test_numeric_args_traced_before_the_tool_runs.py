"""Pre-run numeric provenance trace: a numeric tool argument that appears
in no observed value is FLAGGED before the tool runs.

The seeded pair the package is judged on:
  * a float in no tool output is flagged pre-run (``numeric_flags``);
  * the same value, re-typed from a prior tool result, passes clean;
  * the post-hoc scan is untouched (its own suite stays green).
"""

import json
import os

import pytest

from delfin.agent import verify_guard_evidence as vg
from delfin.agent.tool_args import check

SCHEMA = {"type": "object",
          "properties": {"charge": {"type": "number"}}}


def test_untraced_float_is_flagged_before_the_tool_runs():
    # A charge the model invented: no tool returned it, no setting
    # registers it. The call still runs (default FLAG, not refuse), and
    # the flag names the field -- recorded on the Result, where the
    # dispatch reads it.
    result = check(SCHEMA, {"charge": -2})
    assert result.ok, "flag must not refuse by default"
    assert result.numeric_flags == ["charge: untraced numeric value"]


def test_the_same_value_from_a_tool_result_passes_clean():
    # Seed the EXISTING per-turn pool exactly as the engine feed does
    # (engine.py:4290 record_tool_numbers on every tool result), then
    # send the same number as an argument: traced, so no flag.
    vg.record_tool_numbers("the cell held at 298.15 K", truncated=False)
    result = check({"type": "object",
                    "properties": {"temp": {"type": "number"}}},
                   {"temp": 298.15})
    assert result.ok
    assert result.numeric_flags == []


def test_registered_setting_answers_for_the_value(tmp_path, monkeypatch):
    # A project setting (registered JSON registry) is a witness too.
    # The registry lives in tmp_path -- a test writes nothing into the
    # repository -- and an UNREADABLE registry flags (fail closed),
    # shown first.
    registry = {"default_charge": -2}
    import delfin.agent.numeric_trace as nt
    monkeypatch.delenv("DELFIN_NUMERIC_SETTINGS", raising=False)
    monkeypatch.setenv("DELFIN_NUMERIC_SETTINGS",
                       str(tmp_path / "missing.json"))
    # unreadable registry -> every value untraced -> flags
    assert nt.trace_value("charge", -2) is None
    fixture = tmp_path / "settings.json"
    fixture.write_text(json.dumps(registry), encoding="utf-8")
    monkeypatch.setenv("DELFIN_NUMERIC_SETTINGS", str(fixture))
    result = check(SCHEMA, {"charge": -2})
    assert result.ok
    assert result.numeric_flags == []


def test_refuse_mode_blocks_the_call_before_it_runs():
    # The setting turns the flag into a refusal: ok False, and the
    # error names the field the trace could not answer for.
    os.environ["DELFIN_NUMERIC_TRACE_MODE"] = "refuse"
    try:
        result = check(SCHEMA, {"charge": -2})
        assert not result.ok
        assert "untraced numeric arguments" in (result.error_text or "")
        assert "charge" in (result.error_text or "")
    finally:
        os.environ.pop("DELFIN_NUMERIC_TRACE_MODE", None)


def test_shape_verdict_still_outranks_the_trace():
    # Shape first, trace second, both halves measured. CONTROL: a
    # malformed call keeps its shape refusal -- the trace never runs on
    # it, so the error does not name the trace (passes on the base and
    # on the branch). WITNESS: a shape-clean call carrying an untraced
    # number IS refused under refuse mode -- RED on the base, which has
    # no trace and passes that call cleanly; green on the branch.
    os.environ["DELFIN_NUMERIC_TRACE_MODE"] = "refuse"
    try:
        control = check(SCHEMA, {"charge": "not a number"})
        assert not control.ok
        assert "untraced numeric arguments" not in (control.error_text or "")
        witness = check(SCHEMA, {"charge": -2})
        assert not witness.ok
        assert "untraced numeric arguments" in (witness.error_text or "")
        assert "charge" in (witness.error_text or "")
    finally:
        os.environ.pop("DELFIN_NUMERIC_TRACE_MODE", None)


def test_nested_and_list_numeric_args_are_traced():
    vg.record_tool_numbers("cell potential 1.451", truncated=False)
    # The executor's lenient mode (unknown="hint") is the shape the
    # trace meets in production: nested fields pass shape and reach
    # the trace. (unknown="refuse" rejects a nested dict the schema
    # does not name -- the SHAPE verdict outranking the trace, tested
    # in test_shape_verdict_still_outranks_the_trace.)
    schema = {"type": "object", "properties": {}}
    result = check(schema,
                   {"options": {"potential": 1.451, "tags": [7, "x"],
                                "label": "n/a"}},
                   unknown="hint")
    assert result.ok
    # 1.451 is witnessed by the tool result; 7 is untraced and flags;
    # bool/string leaves are not value questions.
    assert result.numeric_flags == ["options.tags[0]: untraced numeric value"]


def test_bool_leaves_are_never_numeric_flags():
    # A boolean argument is a shape question (true/false), never a value
    # witness question: it must not appear in numeric_flags. Killed
    # mutant: _walk treating bool like a numeric leaf -> the flag list
    # gains 'options.enabled' and this assertion fails.
    vg.record_tool_numbers("nothing relevant", truncated=False)
    schema = {"type": "object", "properties": {}}
    result = check(schema, {"enabled": True}, unknown="hint")
    assert result.ok
    assert result.numeric_flags == []
