"""``do-tool`` and ``do-tools`` script a call of any tool by name.

The scripted endpoint (tests/agent_terminal_probes/fake_model.py) had one
marker per tool call it could make. The two generic markers let a test drive
any tool family with one spelling, the carve transcripts among them. A
malformed marker must answer that it is malformed: a silent text answer
would be scored by a scenario as a pass.
"""
from __future__ import annotations

import pytest

from tests.agent_terminal_probes import fake_model


def _plan(text: str) -> dict:
    return fake_model.plan([{"role": "user", "content": text}])


def test_one_call_of_any_tool():
    assert _plan('do-tool read_file {"path": "a.txt"}') == {
        "tool": "read_file", "args": {"path": "a.txt"}}


def test_several_calls_in_one_round():
    step = _plan('do-tools [{"tool": "task_create", "args": {"subject": "s"}},'
                 ' {"tool": "task_list", "args": {}}]')
    assert step == {"tools": [{"tool": "task_create", "args": {"subject": "s"}},
                              {"tool": "task_list", "args": {}}]}


@pytest.mark.parametrize("text", [
    "do-tool read_file",
    "do-tool read_file {not json}",
    "do-tool read_file [1, 2]",
    "do-tools []",
    "do-tools {\"tool\": \"x\"}",
    'do-tools [{"tool": "x"}]',
    'do-tools [{"tool": 1, "args": {}}]',
])
def test_a_malformed_marker_says_so(text):
    step = _plan(text)
    assert set(step) == {"text"}
    assert step["text"].startswith("malformed do-tool")


def test_a_tool_result_still_ends_the_turn():
    """The round after the call answers in text, so a scripted call cannot
    loop."""
    step = fake_model.plan([{"role": "user", "content": 'do-tool bash {"command": "true"}'},
                            {"role": "tool", "content": "ok"}])
    assert set(step) == {"text"}
