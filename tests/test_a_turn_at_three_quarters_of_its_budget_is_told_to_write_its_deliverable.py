"""At 75 % of its budget a turn is told once: stop investigating, write the
deliverable now.

Measured over every swarm run to 2026-12-27 (``swarm wave friction``): 1,012
member sessions ended ``budget`` and 1,732 ``timeout``, most before their
report or commit existed. A member's session is one turn; its own ceilings
(tool rounds, output tokens) were not dimensions of the run budget's
wind-down, and nothing told the turn that its allowance was running out.

Driven through the real tool loop (``OpenAIClient.stream_message``) with a
faked model stream (the harness of test_loop_hardening.py). Output: the
request of the first round at which a share reaches 75 % carries the nudge
as a harness row, the stream carries it once as a notice (which
``swarm.friction`` counts as ``nudge``/``deliverable``), and no earlier
request carries it; a turn far from every ceiling gets nothing.
"""
from __future__ import annotations

import json

from tests import test_loop_hardening as _loop

_final = _loop._final
_tool_round = _loop._tool_round
client = _loop.client
_isolate_failure_log = _loop._isolate_failure_log


def _rounds(tmp_path, n):
    out = []
    for i in range(n):
        (tmp_path / f"f{i}.txt").write_text(f"line {i}\n")
        out.append(_tool_round("read_file", json.dumps({"path": f"f{i}.txt"}),
                               tc_id=f"c{i}"))
    return out + [_final()]


def _drive(client, streams):
    """test_loop_hardening's driver, keeping what each request carried WHEN
    it was sent: the loop appends to one message list across rounds."""
    sent = []

    def _create(**kwargs):
        sent.append([str(m.get("content") or "") for m in kwargs["messages"]
                     if isinstance(m, dict)])
        return streams[min(len(sent) - 1, len(streams) - 1)]

    client.client.chat.completions.create = _create
    events = list(client.stream_message(
        "sys", [{"role": "user", "content": "go"}], max_tokens=100))
    return events, sent


def _carries_nudge(contents) -> bool:
    return any("[deliverable]" in c for c in contents)


def _notices(events):
    return [e.text for e in events if getattr(e, "type", "") == "notice"
            and "[deliverable]" in (getattr(e, "text", "") or "")]


def test_the_round_at_three_quarters_of_the_round_cap_is_nudged_once(client, tmp_path):
    client.max_tool_rounds = 8
    events, captured = _drive(client, _rounds(tmp_path, 7))
    flags = [_carries_nudge(r) for r in captured]
    assert flags.index(True) == 6, flags          # 6 of 8 rounds = 75 %
    notes = _notices(events)
    assert len(notes) == 1, notes
    assert "Stop investigating and write your deliverable now" in notes[0]
    assert "tool rounds" in notes[0]


def test_the_run_budget_counts_too(client, tmp_path):
    """The engine's run fraction (wall clock, spend, turns) reaches the loop
    through the client's ``run_ceiling`` probe."""
    class _Engine:
        def _run_ceiling_hit(self, spent=0.0, tokens=0):
            return ""

        def _run_budget_status(self):
            return 0.8, False

    client.run_ceiling = _Engine()._run_ceiling_hit
    events, captured = _drive(client, _rounds(tmp_path, 2))
    assert _carries_nudge(captured[0])
    notes = _notices(events)
    assert len(notes) == 1 and "run budget" in notes[0], notes


def test_a_turn_far_from_every_ceiling_is_not_nudged(client, tmp_path):
    """Control."""
    client.max_tool_rounds = 100
    events, captured = _drive(client, _rounds(tmp_path, 3))
    assert not any(_carries_nudge(r) for r in captured)
    assert not _notices(events)


def test_the_friction_ledger_counts_the_nudge():
    from delfin.agent.swarm import friction
    line = json.dumps({"type": "notice", "text": "\n[deliverable] 75% of this "
                       "turn's budget is used (tool rounds). Stop ...\n"})
    assert [r[:2] for r in friction.records([line])] == [("nudge", "deliverable")]
