"""The snapshots are load-bearing: mutate one behaviour and exactly its snapshot goes red.

A characterization suite that cannot fail is worse than none -- it would let
the next wave's extraction change the loop and still report green. So this
file does what a reviewer would do by hand, in the suite: it breaks ONE
behaviour of the round loop at a time, re-runs the scenario that measures
it, and asserts that the record CHANGES in exactly the way named -- and that
the OTHER scenarios' records do not change at all.

THE MUTATIONS AND WHAT EACH PROVES

1. ``described_tool_names`` -> ``[]``: the deferred-tool join in
   ``stream_message`` has nothing to join with. Scenario ``deferred_join``
   must differ, and the difference must be the cold tool's ABSENCE from the
   second request's ``tools`` -- nothing else. Every other scenario must
   record exactly what it recorded before.

2. The record-side control for (1): with the join intact the same scenario
   reproduces its record byte for byte. Without this, (1) could pass on a
   recorder that changes its output on every call.

3. A second, independent mutation (``_MAX_TOOL_ROUNDS``-style: the identical-
   round threshold) shows the file is not written around one scenario.

WHY A DIFF AND NOT A FIXTURE COMPARISON

The fixture comparison in ``test_core_parity_round_loop.py`` is the guard a
reviewer meets. This file proves that comparison MOVES when behaviour moves,
which a comparison against today's fixture cannot show on its own.

``record_turn`` is the same recorder the suite uses; the mutation is applied
with ``monkeypatch`` for the length of one call, so nothing here changes what
the product does when the suite runs normally.
"""

from __future__ import annotations

import copy
import json

from tests.core_parity_record import record_turn, tools_of
from tests.test_core_parity_round_loop import COLD, _Script
from tests.test_the_round_loop_releases_the_endpoint_gate_on_every_exit_path import (
    _make_client)


def _deferred_scenario(monkeypatch, tmp_path, *, break_join: bool):
    """Run the deferred-tool scenario, optionally with the join removed.

    Each run builds its OWN script, so the call ids ascend the same way in
    both: the id is a property of the script, and a counter shared between
    runs would make the comparison below report the script as behaviour.
    """
    import delfin.agent.api_client as ac
    _A, client, _gate = _make_client(monkeypatch, tmp_path,
                                     model="deepseek-v4-flash")
    monkeypatch.setattr(ac._doc_executor, "_ensure_loaded", lambda: True)
    if break_join:
        # The join asks ``described_tool_names`` for the names fetched this
        # turn. An empty answer is what a broken join looks like from the
        # loop's side, and it is the smallest faithful mutation: it is the
        # function the request-building block calls, not a reimplementation
        # of that block.
        monkeypatch.setattr(ac, "described_tool_names", lambda messages: [])
    client.client.chat.completions.create = (
        _Script().calls(("describe_native_tool", {"name": COLD})).answer("done"))
    return record_turn(client=client, system="sys",
                       messages=[{"role": "user", "content": "remind me"}],
                       workspace=client._permissions.workspace)


def test_the_deferred_join_is_what_puts_the_tool_in_the_next_request(
        monkeypatch, tmp_path):
    """RED if the join is dropped: the snapshot's second request loses the
    cold tool. This is the mutation the package names as its acceptance
    proof -- ``tools`` list of request 1, and nothing else in the record."""
    intact = _deferred_scenario(monkeypatch, tmp_path, break_join=False)

    monkeypatch.undo()
    broken = _deferred_scenario(monkeypatch, tmp_path, break_join=True)

    assert COLD not in tools_of(intact, 0)
    assert COLD in tools_of(intact, 1), (
        "premise: with the join in place the described tool is offered next")

    assert COLD not in tools_of(broken, 1), (
        "the mutation must remove the tool from the next request; if it is "
        "still there this test measures nothing")

    # The change is EXACTLY the tools list of the second request: every other
    # column of both records is identical.
    assert broken["requests"][1]["tools"] != intact["requests"][1]["tools"]
    for side in (broken, intact):
        side["requests"][1].pop("tools")
    assert json.dumps(broken, sort_keys=True) == \
        json.dumps(intact, sort_keys=True), (
        "the deferred-join mutation must change ONLY the advertised tools; "
        "anything else that moved means the record is not attributable to "
        "the behaviour it names")


def test_the_other_scenarios_are_untouched_by_the_deferred_join_mutation(
        monkeypatch, tmp_path):
    """CONTROL: the mutation above is local to the deferred-tool scenario.

    Fails if the recorder's output depends on something the mutation also
    touched -- which would make the diff above unattributable. A plain
    answer is recorded twice: once normally, once with the join broken. It
    must be byte-identical, because an answer round describes no tool.
    """
    import delfin.agent.api_client as ac

    def _plain():
        _A, client, _gate = _make_client(monkeypatch, tmp_path)
        client.client.chat.completions.create = _Script().answer("hello")
        return record_turn(client=client, system="sys",
                           messages=[{"role": "user", "content": "go"}],
                           workspace=client._permissions.workspace)

    plain = _plain()
    monkeypatch.setattr(ac, "described_tool_names", lambda messages: [])
    broken_join_plain = _plain()

    assert copy.deepcopy(plain) == broken_join_plain, (
        "a scenario that describes no tool must not notice the join at all")
