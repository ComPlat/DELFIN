"""CONTROL for package a1: passes on origin/main AND on the branch.

The automation detector (``delfin.agent.automations``, branch-only) is
built entirely on ``tool_trace.record`` / ``tool_trace.read``: two
sessions match because their recorded tool sequences match. This test
locks that foundation with cases that must refuse — it passes on the
base (where it is the only part that exists) and must keep passing on
the branch. It CAN fail: if the recorder stopped persisting the tool
name, or ``read`` returned another session's entries, every assertion
here would go red and the automation proposal would be built on sand.

It lives in its own file because a control inside
``test_an_automation_is_detected_then_used.py`` could never run green on
the base: that file imports ``delfin.agent.automations`` at module
level, which fails collection on origin/main by design.
"""
import pytest

from delfin.agent import tool_trace


@pytest.fixture
def traces(tmp_path, monkeypatch):
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "traces")
    (tmp_path / "traces").mkdir()
    return tmp_path


def test_recorded_shapes_survive_the_roundtrip_and_differ(traces):
    """A two-step retry and a four-step process are NOT the same shape.

    The refusal the automation rule depends on ('one step repeated
    twice is a retry, not a process') starts from the trace actually
    showing the difference — this is the case the detector reuses.
    """
    for step in ("eln_find", "eln_find"):
        tool_trace.record("retry", tool=step, tool_input={},
                          output="{}", ok=True)
    for step in ("eln_find", "eln_read", "eln_draft", "eln_attach"):
        tool_trace.record("process", tool=step, tool_input={},
                          output="{}", ok=True)
    retry = [e["tool"] for e in tool_trace.read("retry")]
    process = [e["tool"] for e in tool_trace.read("process")]
    assert retry == ["eln_find", "eln_find"], retry
    assert process == ["eln_find", "eln_read", "eln_draft", "eln_attach"]
    assert retry != process, (
        "two different recorded sequences must read back different: "
        "the detector's match rests on this")
