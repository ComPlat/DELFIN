"""One definition of a stall: the size and the report classify a member alike.

``autoscale`` (one swarm-wide size) and ``capacity`` (a cap per model, and the
report a person reads) decide from the same evidence, and until this file they
did not agree on WHAT that evidence is:

* both classify a RECORD through ``autoscale.kind_of`` -- that part was already
  shared;
* ``capacity.measure`` ALSO counted the friction ledger's ``no_first_byte``
  rows as stalls, and ``autoscale._tally`` did not.

So for one and the same window the two rows ``guard.tick`` prints could name a
different number of stalled members -- the size saying "no stall, the swarm may
grow" while the report said "two members stalled, the cap falls".

The rule these cases pin: a stall is classified in ONE place,
``capacity.stall_witnesses`` (which rows of the ledger are a stalled member) plus
``autoscale.kind_of`` (which records are), and both consumers read it. The
tables below are the PROPERTY -- every row with a turn-record stall, a cut
request, both, neither, a probe's row, a row outside the window and a row the
ledger files under another model -- and each case asks both entry points the
same question about the same fixture.

The population is a ``tmp_path`` waves root, the test clock the shared ``swarm``
fixture installs, stand-in members and fixture records; nothing here reaches a
model, the network, this host's waves root or its settings, and nothing depends
on what this machine has installed.
"""
from __future__ import annotations

import json

import pytest

from test_swarm_capacity_holds_where_it_is_read import (  # noqa: F401
    M_A,
    M_B,
    swarm,
)

from delfin.agent.swarm import autoscale, capacity, guard, wave

ON = {"interval_s": 60, "min": 1, "max": 100}
BAD = {"interval_s": 60, "min": 1, "max": 100}


def _models(out: dict) -> dict:
    return {r["model"]: r for r in out.get("models") or []}


def _cut(world, tid, *, attempt=1, seconds=600, run="r1", src=None):
    """One ``No byte from the endpoint`` line in the member's own log.

    Written through the fixture's ``notice`` writer, which is the shape
    ``api_client`` prints (see the shared fixture's ``retry``/``give_up``
    helpers); the ledger row then comes from ``friction.sweep``, not from a
    hand-written ledger, so the reading under test is the product's.
    """
    world["notice"](
        tid,
        (f"\n⏳ No byte from the endpoint in {seconds:.0f} s (APITimeoutError): "
         f"it cut the request before the model started. Retrying {attempt}/7 "
         "in 96s joins its queue again; a different model answers sooner…\n"),
        run=run,
    )
    return src


def _sweep(world):
    """Run the product's own sweep so the ledger holds what the logs say.

    ``now`` is the fixture's clock, the stamp the tick's window is measured
    against: ``friction.sweep`` takes the sweep's own clock because a member
    log line carries no timestamp, and a stamp taken from ``time.time()``
    would land outside a window the test controls.
    """
    from delfin.agent.swarm import friction
    return friction.sweep(now=world["clock"]["now"])


def _ledger_rows() -> list[dict]:
    from delfin.agent.swarm import friction
    return friction.read_ledger()


def _live(world, n, model=M_A, cap=16):
    tids = world["members"](specs=[(f"h{i}", model) for i in range(n)])
    capacity._save({"at": world["clock"]["now"] - 61,
                    "models": {model: {"cap": cap, "clean": 0}}})
    return tids


# -- the shared vocabulary ------------------------------------------------------------

def test_both_decision_entry_points_take_the_one_definition():
    """The seam both consumers read is ONE name, and each entry point accepts
    its answer.

    RED ON BASE: ``autoscale.step`` has no ``cut`` parameter and
    ``capacity`` has no ``stall_witnesses`` at all -- the base answers
    ``TypeError`` and ``AttributeError`` here, which is the defect stated as an
    interface: two consumers, two definitions.
    """
    assert hasattr(capacity, "stall_witnesses"), (
        "capacity must own the one definition of a stall from the ledger")
    import inspect
    assert "cut" in inspect.signature(autoscale.step).parameters, (
        "the size must be able to read the one definition")


# -- A. the property: one table, both classifiers -------------------------------------

_TABLE = [
    # (case, turn record fields, ledger rows, expect_kind)
    # ``slow_ms`` is 120_000 in the case below (the rule's own default), so a
    # row stating a total under it is NOT evidence about a stalled backend.
    ("a turn whose first token never came",
     {"ttft_ms": None, "total_ms": 200_000, "output_chars": 0}, [], "stall"),
    ("a healthy turn",
     {"ttft_ms": 500, "total_ms": 1_500}, [], ""),
    ("a slow first token",
     {"ttft_ms": 130_000, "total_ms": 140_000}, [], "slow"),
    ("a 429 on the turn",
     {"error": "429 Too Many Requests", "ttft_ms": None}, [], "rate_limit"),
    ("a crash",
     {"error": "APIConnectionError: dns failure", "ttft_ms": None}, [], ""),
    ("a legacy record with no ttft field",
     {"_legacy": True, "total_ms": 200_000}, [], "slow"),
]


@pytest.mark.parametrize("case,turn_fields,rows,expect", _TABLE,
                         ids=[c[0].replace(" ", "_") for c in _TABLE])
def test_the_record_classifier_is_the_same_for_both(
        swarm, case, turn_fields, rows, expect):  # noqa: F811
    """Property: a TURN record is classified identically by BOTH consumers.

    ``kind_of`` was already shared before this branch, so a turn-record case
    is a CONTROL: it passes on the base as well, and it is the control case
    rule 4 asks for beside the red-on-base divergence tests in this file.
    What it pins is that the unification did not change the record rule while
    it moved the ledger rule into one function: the SAME record, put through
    ``guard.tick``, must reach the size's row and the report's row with the
    same verdict -- one classifier, two readers, one answer. The reason this
    id is green on the base is recorded in scratch/PR.md.
    """
    slow_ms = 120_000.0
    rec = dict({"ttft_ms": 500, "total_ms": 1_000, "error": "",
                "output_chars": 10, "tool_calls": 0}, **turn_fields)
    legacy = rec.pop("_legacy", False)
    if legacy:
        rec.pop("ttft_ms", None)
    # The single classifier both modules call: one function, one answer.
    assert autoscale.kind_of(rec, slow_ms) == expect

    # The same record through the product's own reader: the report and the
    # size must file it under the same verdict. The fixture writes the
    # recorder's shape -- nulls, not omissions -- so the legacy case (an old
    # producer that omitted ``ttft_ms``) is written with the recorder's
    # ``null`` and the classifier reads it as a ``stall``: no first token in
    # 200 s. That is the verdict BOTH consumers must count.
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    _live(swarm, 4)
    fields = {k: v for k, v in rec.items() if k in
              ("ttft_ms", "total_ms", "error", "output_chars", "tool_calls")}
    if legacy:
        fields["ttft_ms"] = None
    swarm["turn"](member_="h0", model=M_A, **fields)
    did = guard.tick()
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    # Each consumer files the record under its OWN verdict -- the same
    # classifier decides it, so the two answers must agree on the CLASS and
    # on the count, not on a column name:
    #   a ``stall`` is the unified ``stalls`` in BOTH rows -- the one number
    #   the unification shares;
    #   a ``slow`` / ``rate_limit`` verdict is filed in the size's ``slow`` /
    #   ``rate_limits`` and ``capacity.measure``'s per-model ``slow`` /
    #   ``rate_limits`` (this row's own walk); ``decide``'s published line
    #   does not carry those columns, so the case asserts the size's column
    #   and the row's own count there.
    written = "stall" if legacy else expect
    if written == "stall":
        assert cap["stalls"] == 1, (case, cap)
        assert size["stalls"] == 1, (case, size)
    elif written == "slow":
        assert size["slow"] == 1, (case, size)
        assert cap["stalls"] == 0, (case, cap)
    elif written == "rate_limit":
        assert size["rate_limits"] == 1, (case, size)
        assert cap["stalls"] == 0, (case, cap)
    else:
        assert cap["stalls"] == 0 and size["stalls"] == 0, (case, cap, size)


# -- B. the divergence itself: a cut request is a stall in BOTH ----------------------

def test_a_member_whose_request_was_cut_is_one_stall_for_both(swarm):  # noqa: F811
    """ONE shared input -- a live model whose member had its request cut before
    the first token -- and both decisions must count it as a stalled member.

    RED ON BASE: ``capacity`` counts it (``stalls`` 1, the cap falls) while
    ``autoscale`` reads ``stalls`` 0 and holds the size, which is the whole
    defect: the same members, two answers. GREEN: both read 1.

    Driven through the two PRODUCT entry points (``guard.tick`` reaches both),
    not through the helper.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    _cut(swarm, "h0")
    _sweep(swarm)

    did = guard.tick()
    size = did["autoscale"]
    cap = _models(did["capacity"])[M_A]

    assert cap["stalls"] == 1, cap          # the report of the ledger row
    assert size["stalls"] == 1, size        # ...and the one size reads it too
    assert size["stalls"] == cap["stalls"], (size, cap)


def test_a_member_cut_twice_is_still_one_stall_for_both(swarm):  # noqa: F811
    """The per-member rule is unchanged by the unification: two retry lines for
    one member is ONE stalled member in both rows.

    RED ON BASE for the size (it reads 0 where the report reads 1) and the
    per-member dedupe itself is pinned by
    ``tests/test_the_cap_counts_the_stalls_a_member_retried_through.py``; this
    case adds the SIZE's half of it.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    _cut(swarm, "h0", attempt=1)
    _cut(swarm, "h0", attempt=2)
    _sweep(swarm)
    assert sum(1 for r in _ledger_rows() if r.get("kind") == "no_first_byte") == 2, \
        "the fixture must write two rows for one member, or this proves nothing"

    did = guard.tick()
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert cap["stalls"] == 1, cap
    assert size["stalls"] == 1, size


def test_a_member_that_stalled_a_turn_and_was_cut_is_one_member(swarm):  # noqa: F811
    """The union, per MEMBER, in the size as well as in the report.

    Two members, so the arithmetic cannot agree by luck: ``h0`` stalls a turn
    AND has its request cut, ``h1`` only has its request cut. The union is two
    members, and neither signal may be counted twice for ``h0``.

    RED ON BASE, measured: the size counts the turn-record stall only --
    ``stalls`` 1 for ``h0``, blind to ``h1`` -- while the report counts the
    union, so the two rows a person reads side by side say 1 and 2 for the same
    six members. GREEN: both read 2. A union applied per ROW instead of per
    member reads 3 here, which is the other half of the defect this pins.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    swarm["turn"](member_="h0", model=M_A, tool_calls=0, ttft_ms=None,
                  total_ms=200_000, output_chars=0)
    _cut(swarm, "h0")
    _cut(swarm, "h1")
    _sweep(swarm)

    did = guard.tick()
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert cap["stalls"] == 2, cap      # h0 and h1: the report's union
    assert size["stalls"] == 2, size    # ...and the one size reads it too
    assert size["stalls"] == cap["stalls"], (size, cap)


def test_a_probe_row_is_not_a_members_stall_in_either_row(swarm):  # noqa: F811
    """A ``realrun:*`` probe's cut request is the harness's traffic, not a
    member's, so it is a stalled member in NEITHER row.

    This is the asymmetry the one definition must keep: a probe's RETRIES are
    the provider's own statement (``_PROBE_COUNTS``) but its stalls are not
    about the swarm's members. GREEN ON BASE in the report's column and RED
    for the size is impossible to state on a base that has no ``stall_witnesses``,
    so this case is stated as the shared rule: both read the same answer.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    _cut(swarm, "h0")
    _sweep(swarm)

    # A probe row, written in the ledger's own shape, outside any member's log.
    from delfin.agent.swarm import friction
    led = friction._ledger_path()
    led.parent.mkdir(parents=True, exist_ok=True)
    with led.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps({"run": "r1", "id": "h1", "model": M_A,
                             "src": friction._SRC_REALRUN + "probe",
                             "t": swarm["clock"]["now"],
                             "kind": "no_first_byte", "code": "APITimeoutError",
                             "detail": "probe"}) + "\n")

    did = guard.tick()
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert cap["stalls"] == 1, cap          # the member's own cut request only
    assert size["stalls"] == 1, size


def test_the_window_boundary_is_the_same_for_both(swarm):  # noqa: F811
    """A ledger row inside the window is evidence for BOTH rows, and one at or
    before the window's start is evidence for NEITHER.

    Two members, two rows: ``h1`` cut inside the window, ``h2`` cut long before
    it. The window is ``(since, until]`` -- the strictly-after rule the turn
    records already use -- so the boundary cannot be counted by the report and
    dropped by the size.

    RED ON BASE: the size never asked the ledger for its window at all, so
    ``h1``'s row, inside the window, reaches the report as a stall and the size
    as nothing -- 1 against 0 for the same members. GREEN: the inside row is 1
    in both, and the rows before the window are 0 in both, which is the half
    that would break if the one definition were wide enough to take any row.

    The boundary itself is pinned, not just "far outside": ``h3`` is stamped at
    exactly the window's start, the one value ``since < t <= until`` excludes
    and ``since <= t`` includes. Without that row a mutant swapping the
    comparison survives, because every other row here is unambiguously in or
    unambiguously out.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    # One row INSIDE the window, one long before it, and one ON its start.
    # Written in the ledger's own shape: the sweep is not involved, so each
    # timestamp is the one the window is judged on. ``_live`` stores the last
    # decision at ``now - 61``, so that is the window's ``since``.
    from delfin.agent.swarm import friction
    led = friction._ledger_path()
    led.parent.mkdir(parents=True, exist_ok=True)
    now = swarm["clock"]["now"]
    with led.open("a", encoding="utf-8") as fh:
        for tid, t in (("h1", now - 5), ("h2", now - 10_000),
                       ("h3", now - 61)):
            fh.write(json.dumps({"run": "r1", "id": tid, "model": M_A,
                                 "src": f"member:r1/{tid}",
                                 "t": t,
                                 "kind": "no_first_byte",
                                 "code": "APITimeoutError",
                                 "detail": "cut"}) + "\n")

    did = guard.tick()
    size, cap = did["autoscale"], _models(did["capacity"])[M_A]
    assert cap["stalls"] == 1, cap      # h1 inside the window, h2 before it
    assert size["stalls"] == 1, size    # ...and the one size reads the same
    assert size["stalls"] == cap["stalls"], (size, cap)


def test_the_cut_stall_is_attributed_to_the_endpoint_that_cut_it(swarm):  # noqa: F811
    """The size's ``by_provider`` / ``by_key`` buckets name the endpoint that
    cut the request -- the same place the report's per-model row points.

    RED ON BASE: ``by_provider`` has no stall for the member at all (the size
    never saw it). GREEN: one, under the provider the member runs on.
    """
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1_500)
    _cut(swarm, "h0")
    _sweep(swarm)

    size = guard.tick()["autoscale"]
    assert size["by_provider"]["p1"]["stall"] == 1, size


def test_a_cut_row_with_no_model_makes_no_phantom_model_row(swarm, monkeypatch):  # noqa: F811
    """A ledger row filed under no model is still a stalled member for the
    swarm's size, but the per-model report has no model to put it under: it
    must not invent a row named ``""`` (the per-model walks skip model-less
    rows)."""
    from delfin.agent.swarm import friction
    swarm["settings"](autoscale=dict(ON), capacity=dict(ON), model_caps={})
    _live(swarm, 3)
    now = swarm["clock"]["now"]
    monkeypatch.setattr(friction, "read_ledger", lambda: [
        {"kind": "no_first_byte", "t": now - 5, "run": "r1", "id": "h0",
         "src": "member"},
    ])
    out = capacity.measure(now - 60, now, live=None)
    assert "" not in out, out
    assert "" in capacity.stall_witnesses(now - 60, now).values()
