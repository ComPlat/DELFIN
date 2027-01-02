"""The size tells a wait for OUR slot from an endpoint that sent nothing.

Measured 2027-01-02: 25 of 35 members "stalled" at 12:33 UTC and the size
stepped down, while the friction ledger held 25 ``Waited 900 s for a local
slot ... the endpoint never got this request`` rows for the same window and
no ``No byte from the endpoint`` row at all. A turn record's clock starts
before the local endpoint gate, so a member that queued for a slot of our own
wrote the same token-less turn as one whose endpoint never answered, and the
size read its own queue as the provider stalling.

These cases pin the split, through ``guard.tick`` (the entry that runs both
decisions) and the product's own ``friction.sweep``:

* a member that waited for a local slot is a ``slot_wait``, not a stall, and
  the size does not step down for it;
* a member whose endpoint sent no first token -- no slot wait, or a cut
  request on top of one -- is still a stall;
* the decision row carries the slot waits, the slot timeouts and the 429s
  members retried through as their own counters, and the per-model report
  classifies the same members alike.

Fixture: the shared ``swarm`` waves root and test clock; nothing reaches a
model, the network, this host's waves root or its settings.
"""
from __future__ import annotations

import json

from test_swarm_capacity_holds_where_it_is_read import (  # noqa: F401
    M_A,
    swarm,
)

from delfin.agent.swarm import autoscale, capacity, friction, guard

ON = {"interval_s": 60, "min": 1, "max": 100}
URL = "https://api.example.test/v1"


def _models(out: dict) -> dict:
    return {r["model"]: r for r in out.get("models") or []}


def _live(world, n, cap=16):
    tids = world["members"](specs=[(f"h{i}", M_A) for i in range(n)])
    capacity._save({"at": world["clock"]["now"] - 61,
                    "models": {M_A: {"cap": cap, "clean": 0}}})
    return tids


def _queued(world, tid):
    """The two notices a member prints while it queues for a local slot,
    in the client's own words."""
    world["notice"](tid, f"⚠️ waiting for a slot on {URL}: 1 in use\n")
    world["notice"](tid, (
        f"\n⏳ Waited 900 s for a local slot on {URL} (SlotWaitTimeout): other "
        "sessions hold it, the endpoint never got this request. Retrying 1/7 "
        "in 2s waits for a slot again…\n"))


def _cut(world, tid):
    world["notice"](tid, (
        "\n⏳ No byte from the endpoint in 600 s (APITimeoutError): it cut the "
        "request before the model started. Retrying 1/7 in 96s joins its "
        "queue again; a different model answers sooner…\n"))


def _silent_turn(world, tid):
    """A turn whose first token never came, in the recorder's shape."""
    world["turn"](member_=tid, model=M_A, tool_calls=0, ttft_ms=None,
                  total_ms=950_000, output_chars=0)


def _working(world, tids):
    for tid in tids:
        world["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
        world["request"](member_=tid, model=M_A)


def _tick(world):
    friction.sweep(now=world["clock"]["now"])
    return guard.tick()


def test_a_member_queued_for_a_local_slot_is_not_a_stall(swarm):  # noqa: F811
    """RED ON BASE: 4 of 6 members stalled, the size steps down.

    Four members queued 900 s for a local slot and wrote token-less turns; the
    endpoint was never asked. GREEN: no stall, no step down, and the row names
    the local gate."""
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    _working(swarm, tids)
    for tid in tids[:4]:
        _queued(swarm, tid)
        _silent_turn(swarm, tid)

    did = _tick(swarm)
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert size["stalls"] == 0, size
    assert size["decision"] != "down", size
    assert size["slot_wait_members"] == 4, size
    assert size["slot_timeouts"] == 4 and size["slot_waits"] == 4, size
    assert cap["stalls"] == 0, cap            # the report reads them alike


def test_an_endpoint_that_sends_no_first_token_is_a_stall(swarm):  # noqa: F811
    """CONTROL, green on base as well: no local wait, no first token -- the
    endpoint's silence -- is a stall and steps the size down."""
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    _working(swarm, tids)
    for tid in tids[:4]:
        _silent_turn(swarm, tid)

    did = _tick(swarm)
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert size["stalls"] == 4, size
    assert size["decision"] == "down", size
    assert cap["stalls"] == 4, cap


def test_a_cut_request_after_a_slot_wait_is_still_a_stall(swarm):  # noqa: F811
    """A member that queued AND then saw its request cut before the first
    byte is an endpoint stall: the endpoint witness outranks the wait."""
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    _working(swarm, tids)
    _queued(swarm, "h0")
    _silent_turn(swarm, "h0")
    _cut(swarm, "h0")
    _queued(swarm, "h1")
    _silent_turn(swarm, "h1")

    size = _tick(swarm)["autoscale"]
    assert size["stalls"] == 1, size                  # h0: the endpoint
    assert size["slot_wait_members"] == 1, size       # h1: our own queue


def test_a_silent_request_record_is_the_endpoint_not_the_queue(swarm):  # noqa: F811
    """A REQUEST record's clock starts after the slot is taken, so a silent
    one is the endpoint's silence even for a member that also queued."""
    rec = {"_record": "request", "ttft_ms": None, "total_ms": 200_000,
           "ts": 10_000.0, "workflow_id": "r1", "_member": "h0"}
    waited = {("r1", "h0"): [9_900.0]}
    assert autoscale.kind_of(rec, 120_000.0, waited) == "stall"
    turn = dict(rec, _record=None)
    assert autoscale.kind_of(turn, 120_000.0, waited) == "slot_wait"
    assert autoscale.kind_of(turn, 120_000.0) == "stall"


def test_a_wait_before_the_turn_does_not_excuse_it(swarm):  # noqa: F811
    """RED ON 40d6f6fa0: any wait row of the member in the interval excused
    every token-less turn of it. A wait excuses only the turn it happened in:
    a member that queued briefly, then got a slot and heard nothing from the
    endpoint for 200 s, stalled on the endpoint."""
    swarm["settings"](autoscale=dict(ON, interval_s=900), capacity=dict(ON),
                      model_caps={})
    tids = _live(swarm, 6)
    _working(swarm, tids)
    swarm["notice"]("h0", f"⚠️ waiting for a slot on {URL}: 1 in use\n")
    friction.sweep(now=swarm["clock"]["now"])       # the wait, stamped now
    swarm["advance"](600)
    swarm["turn"](member_="h0", model=M_A, tool_calls=0, ttft_ms=None,
                  total_ms=200_000, output_chars=0)   # ran 400..600 s later
    size = _tick(swarm)["autoscale"]
    assert size["stalls"] == 1, size
    assert size["slot_wait_members"] == 0, size
    assert size["slot_waits"] == 1, size


def test_the_classifier_reads_the_turns_own_window():
    """The window rule on its own: inside the turn (or one sweep after it)
    excuses, before the turn does not, another member's wait does not."""
    turn = {"ttft_ms": None, "total_ms": 400_000, "ts": 2_000.0,
            "workflow_id": "r1", "_member": "h0"}
    slow = 120_000.0
    assert autoscale.kind_of(turn, slow, {("r1", "h0"): [1_700.0]}) == "slot_wait"
    assert autoscale.kind_of(turn, slow, {("r1", "h0"): [2_100.0]}) == "slot_wait"
    assert autoscale.kind_of(turn, slow, {("r1", "h0"): [1_001.0]}) == "stall"
    assert autoscale.kind_of(turn, slow, {("r1", "h1"): [1_700.0]}) == "stall"
    assert autoscale.kind_of(turn, slow, {}) == "stall"


def test_retried_429s_and_slot_waits_are_their_own_counters(swarm):  # noqa: F811
    """RED ON BASE: the row has no such columns, and the 429s a member
    survived were counted nowhere in the size.

    They are reported, not judged: a retried 429 is not a stall, so it does
    not step the size down on its own either."""
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    _working(swarm, tids)
    swarm["retry"]("h0", attempt=1)
    swarm["retry"]("h0", attempt=2)
    swarm["retry"]("h3", attempt=1)
    swarm["notice"]("h5", f"⚠️ waiting for a slot on {URL}: 3 in use\n")

    size = _tick(swarm)["autoscale"]
    assert size["rate_limit_retries"] == 3, size
    assert size["slot_waits"] == 1 and size["slot_timeouts"] == 0, size
    assert size["stalls"] == 0 and size["decision"] != "down", size
    rows = [json.loads(x) for x in
            autoscale.audit_path().read_text().splitlines() if x.strip()]
    assert rows[-1]["rate_limit_retries"] == 3


def test_a_full_local_gate_holds_growth(swarm):  # noqa: F811
    """Members that waited the whole slot timeout: the swarm neither steps
    down (the endpoint did not stall) nor grows (more members would only
    queue). Two clean intervals would otherwise raise it."""
    swarm["settings"](autoscale=dict(ON, min=6), capacity=dict(ON),
                      model_caps={})
    tids = _live(swarm, 6)
    for _ in range(2):
        for _ in range(4):
            _working(swarm, tids)
        _queued(swarm, tids[0])              # one member, one slot timeout
        size = _tick(swarm)["autoscale"]
        swarm["advance"](61)
    assert size["decision"] == "hold", size
    assert "local endpoint gate is full" in size["why"], size
