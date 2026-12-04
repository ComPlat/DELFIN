"""A tool the model described is in the tool list of the requests after it.

Deferral sends the schemas of the hot tools only and lets the model fetch a
cold one with describe_native_tool. The schema then sat in a tool RESULT,
but the request's ``tools`` array never gained the tool, and a vLLM-served
model can only call what that array lists. Field case (Hydrogen 1.0 on the
Pi, 2026-12-01): asked for a reminder in one minute, the model described
schedule_wakeup, could not call it, and improvised -- an xtb job, stray
files and 23 ``bash true`` calls, 36 tool calls and no reminder.
"""
from __future__ import annotations

import json

from delfin.agent import api_client as ac
from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
    _Choice, _Chunk, _Delta, _Stream, _Usage, _make_client)

COLD = "schedule_wakeup"


class _Fn:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _Call:
    def __init__(self, index, id_, name, arguments):
        self.index = index
        self.id = id_
        self.type = "function"
        self.function = _Fn(name, arguments)


def _names(tools) -> set[str]:
    return {ac._tool_name_of(t) for t in tools or ()}


def test_the_field_tool_is_deferred_at_all():
    """The premise: schedule_wakeup is not in the hot set, so its schema
    reaches the model only through describe_native_tool."""
    assert COLD not in ac._hot_tool_names(False)


def test_described_names_are_read_from_the_conversation():
    rows = [
        {"role": "user", "content": "remind me"},
        {"role": "assistant", "content": "", "tool_calls": [
            {"id": "a", "type": "function", "function": {
                "name": "describe_native_tool",
                "arguments": json.dumps({"name": COLD})}}]},
        {"role": "tool", "tool_call_id": "a", "content": "{}"},
        {"role": "assistant", "content": "", "tool_calls": [
            {"id": "b", "type": "function", "function": {
                "name": "describe_native_tool",
                "arguments": json.dumps({"name": "push_notification"})}}]},
    ]
    assert ac.described_tool_names(rows) == ["push_notification", COLD]
    many = [{"role": "assistant", "tool_calls": [
        {"function": {"name": "describe_native_tool",
                      "arguments": json.dumps({"name": f"t{i}"})}}]}
        for i in range(20)]
    assert len(ac.described_tool_names(many)) == ac.DESCRIBED_TOOLS_MAX


def test_a_tool_described_in_one_round_is_offered_in_the_next(monkeypatch, tmp_path):
    # A model the weak-model gate does not cut to the core tools (it would
    # drop describe_native_tool with every other deferred-surface tool).
    _A, client, _gate = _make_client(monkeypatch, tmp_path, model="deepseek-v4-flash")
    # The DELFIN surface (doc tools, describe_native_tool, the deferred
    # listing), as a session with the literature index has it.
    monkeypatch.setattr(ac._doc_executor, "_ensure_loaded", lambda: True)
    requests: list[dict] = []
    replies = [
        _Stream([_Chunk([_Choice(_Delta(tool_calls=[_Call(
            0, "call-1", "describe_native_tool", json.dumps({"name": COLD}))]),
            finish="tool_calls")], usage=_Usage())]),
        _Stream([_Chunk([_Choice(_Delta(content="done"), finish="stop")],
                        usage=_Usage())]),
    ]

    def _create(**kwargs):
        requests.append(kwargs)
        return replies.pop(0)

    client.client.chat.completions.create = _create
    for _ in client.stream_message(
            "sys", [{"role": "user", "content": "erinnere mich in einer minute"}],
            max_tokens=200):
        pass
    assert len(requests) == 2, "the round loop asked twice"
    first, second = (_names(r.get("tools")) for r in requests)
    assert "describe_native_tool" in first and COLD not in first
    assert COLD in second, "the described tool must be callable in the next round"
