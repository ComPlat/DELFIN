"""The cap is measured from the stalls the members retried through, is never
decided during a stop, and reports what it decided on.

Three things the operator's own script does are missing from
``capacity``, and each is a case below. The evidence for each is the shape a
production member log has, not a turn record:

* A **zero-byte stall**: the endpoint cut the request before the model
  started. ``api_client`` prints ``No byte from the endpoint in N s (...)``,
  the client RETRIES, and the turn survives -- so no turn record carries a
  stall and ``autoscale.kind_of`` (which reads turn records) sees nothing.
  ``friction`` classifies the line into the ledger as ``no_first_byte`` and
  nothing consumed it. The operator's rule lowers a model on
  ``stalls >= max(2, live // 3)``; with this stall uncounted that rule never
  fired on the very shape it was written for.
* A **stop**: while ``<root>/EMERGENCY_STOPPED`` exists, no pass may judge a
  model. The guard's early return was the only thing keeping it from
  happening, which means a second caller of ``decide`` -- the wave's own
  status pass, a repair, a person's command -- judged a stopped swarm from
  numbers the stop produced.
* The **report**: the package names stalls as a column; the decision row
  carried it and ``view`` dropped it, so a person asking why a cap moved
  could not see the count that moved it.

Each case drives the product entry point, not the helper: ``guard.tick``
(what the systemd unit and ``wave tick`` reach), ``capacity.decide`` (what
the tick calls), and the real CLI parser for
``delfin-agent swarm wave capacity``.

Base/branch: this file is ADDED by the change, so it is red on origin/main
because it is not there; inside it
``test_a_turn_record_stall_is_still_counted`` is the control whose SUBJECT
already works on the base, and it pins that the signal the rule already read
is unchanged by the new one.

Nothing here reaches this machine or the network: the waves root is a tmp
dir, the members' records are written into the metrics directory the tests
redirect, the stall lines go into fixture member logs through the fixture's
own ``notice`` writer, and the host is faked at the seams the guard reads.
"""
from __future__ import annotations

import json

from test_swarm_capacity_holds_where_it_is_read import (  # noqa: F401
    M_A,
    M_B,
    swarm,
)

from delfin.agent.swarm import capacity, guard, wave

ON = {"interval_s": 60, "min": 1, "max": 100}


def _audit() -> list[dict]:
    try:
        text = capacity.audit_path().read_text()
    except OSError:
        return []
    return [json.loads(x) for x in text.splitlines() if x.strip()]


def _models(out: dict) -> dict:
    return {r["model"]: r for r in out.get("models") or []}


def _zero_byte(world, tid, seconds=600, attempt=1, ceiling=7,
               exc="APITimeoutError", run="r1"):
    """One ``No byte from the endpoint`` notice, worded as ``api_client``
    prints it (``_retry_notice``): the endpoint cut the request before the
    model started, the client retries, the turn survives."""
    return world["notice"](
        tid,
        (f"\n⏳ No byte from the endpoint in {seconds:.0f} s ({exc}): it cut "
         f"the request before the model started. Retrying {attempt}/{ceiling} "
         "in 96s joins its queue again; a different model answers sooner…\n"),
        run=run)


def _live(world, n, model=M_A, cap=16):
    """``n`` members of ``model``, its cap ``cap``, and the decision due."""
    tids = world["members"](specs=[(f"h{i}", model) for i in range(n)])
    capacity._save({"at": world["clock"]["now"] - 61,
                    "models": {model: {"cap": cap, "clean": 0}}})
    return tids


# -- A. the stall the member retried through is counted -----------------------------

def test_a_zero_byte_stall_is_counted_though_the_turn_survived(swarm):  # noqa: F811
    """Twelve live members, six ``No byte from the endpoint`` notices, and
    NOT ONE turn record carrying a stall -- which is the production shape,
    because the client retried through each one and the turn ended normally.

    RED ON BASE: ``stalls`` 0 (``friction`` files ``no_first_byte`` and
    nothing reads it), so the model is not lowered. GREEN: ``stalls`` 6,
    which is ``>= max(2, 12 // 3)``, and the cap falls one step.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 12)
    for tid in tids:
        # A turn that ended normally: a first token, no error, so no turn
        # record can be read as a stall.
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    for tid in tids[:6]:
        _zero_byte(swarm, tid)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["stalls"] == 6, row
    assert row["zero_byte"] == 6, row          # ...and named for what it is
    assert row["action"] == "down", row
    assert row["cap"] == 8, row                # live 12 - step 4


def test_a_turn_record_stall_is_still_counted(swarm):  # noqa: F811
    """CONTROL, GREEN ON BASE AND BRANCH: a stall a TURN record carries (the
    first token never arrived) is the signal the rule already read -- it
    lowers the cap on the base exactly as it does on the branch, so the case
    names no field the base does not have. That is what pins the new signal
    as an ADDITION and not a replacement."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 12)
    for tid in tids[:6]:
        swarm["turn"](member_=tid, model=M_A, tool_calls=1, ttft_ms=None,
                      total_ms=900_000)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=1, ttft_ms=800,
                      total_ms=1500)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["stalls"] == 6, row             # the turn records' six
    assert row["action"] == "down", row
    assert row["cap"] == 8, row                # live 12 - step 4


def test_one_member_whose_request_was_cut_twice_counts_once(swarm):  # noqa: F811
    """ONE member, ONE request, cut on attempt 1/7 and again on 2/7: the client
    retried through both, and ``friction`` writes one ``no_first_byte`` row per
    RETRY LINE. Two rows, one stalled member.

    RED ON BASE: each row adds one, so ``stalls`` is 2 -- which meets
    ``max(2, 6 // 3)`` = 2 on its own and lowers the cap for a member that is
    merely slow to start. The production ledger has exactly this shape (two
    rows, one sweep). GREEN: ``stalls`` 1, under the floor, so the cap holds.

    The control is the sibling test: two DIFFERENT members cut once each still
    count 2, so deduplication cannot be passed by collapsing every row.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    # One member, one request, two retry lines.
    _zero_byte(swarm, "h0", attempt=1)
    _zero_byte(swarm, "h0", attempt=2)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["zero_byte"] == 1, row       # ...the rows are read, deduplicated
    assert row["stalls"] == 1, row          # ...and counted once, per member
    assert row["action"] == "hold", row
    assert row["cap"] == 16, row


def test_two_members_cut_once_each_are_two_stalls(swarm):  # noqa: F811
    """The control for the test above, GREEN ON BASE AND BRANCH: deduplication
    must not swallow a real second stall. Two different members, one cut each,
    is two stalled members -- the rule's own floor, and the cap falls. An
    implementation that collapsed every row of a model into one would pass the
    test above and fail here. PIN, not a claim: measured pass on the package's
    base (land/w204) with this file copied onto it, in a run where the four
    claims around it fail."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _zero_byte(swarm, "h0", attempt=1)
    _zero_byte(swarm, "h1", attempt=1)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["zero_byte"] == 2, row
    assert row["stalls"] == 2, row
    assert row["action"] == "down", row
    assert row["cap"] == 2, row             # live 6 - small step 4


def test_a_member_that_stalled_and_was_cut_is_one_member(swarm):  # noqa: F811
    """The union: a member with a TURN-record stall whose request was ALSO cut
    before it started is one stalled member, not two signals added together.

    RED ON BASE: ``stalls`` is 2 for one member -- the turn record's one plus
    the ledger's one -- which meets ``max(2, 6 // 3)`` and lowers the cap.
    GREEN: 1, and the cap holds. ``zero_byte`` still reports the ledger's own
    count, so a reader can see which signal was seen.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    # h0's turn never got started: no first token, and a wall time past
    # ``slow_s`` (120 s), which is what ``autoscale.kind_of`` calls a stall.
    swarm["turn"](member_="h0", model=M_A, tool_calls=0, ttft_ms=None,
                  total_ms=600_000, error="")
    _zero_byte(swarm, "h0", attempt=1)

    row = _models(guard.tick()["capacity"])[M_A]
    assert row["zero_byte"] == 1, row
    assert row["stalls"] == 1, row
    assert row["action"] == "hold", row
    assert row["cap"] == 16, row


def test_a_probe_rows_do_not_lower_a_models_cap(swarm):  # noqa: F811
    """A ``realrun:*`` row is a probe's evidence, not the model's: the probe
    runs a member against a failure on purpose, and ``friction`` files its
    lines under the member's TASK model rather than the model the probe ran.

    RED ON BASE: two probe lines lower the model's cap -- a test's evidence
    charged to a real model. GREEN: the rows are still read into the ledger
    and skipped by the decision.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 6, cap=16)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _zero_byte(swarm, "h0", attempt=1)
    _zero_byte(swarm, "h1", attempt=1)
    # The sweep writes the rows (that is the product's path into the ledger);
    # the same rows are then re-filed with a probe's source, which is what the
    # sweep does for a log below scratch/realrun.
    from delfin.agent.swarm import friction
    friction.sweep(now=swarm["clock"]["now"])
    led = friction._ledger_path()
    rows = [json.loads(x) for x in led.read_text().splitlines() if x.strip()]
    assert rows, "the sweep wrote nothing: the test would prove nothing"
    with led.open("a") as fh:
        for r in rows:
            fh.write(json.dumps(dict(r, src="realrun:probe-1")) + "\n")

    row = _models(guard.tick()["capacity"])[M_A]
    # The member log lines are still the member's own: two, deduplicated by
    # member. The probe's two copies are not added on top.
    assert row["zero_byte"] == 2, row
    assert row["stalls"] == 2, row
    assert row["cap"] == 2, row


def test_one_stall_on_a_small_model_does_not_lower_the_cap(swarm):  # noqa: F811
    """The floor in the operator's rule, kept: ``max(2, live // 3)``. Four
    live members and ONE zero-byte stall is under it, so nothing moves --
    otherwise every single slow request would shrink a small model."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 4)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    _zero_byte(swarm, "h0")
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["stalls"] == 1, row
    assert row["action"] == "hold", row


def test_a_stall_from_another_models_members_is_not_that_models(swarm):  # noqa: F811
    """The population of the count is the model's own members. Two models run
    side by side; only one endpoint stalls. The clean model must keep its cap
    -- which is the whole reason the decision is per model and not per
    swarm."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    a = _live(swarm, 6, model=M_A, cap=16)
    b = swarm["members"](run="r2", specs=[(f"c{i}", M_B) for i in range(6)])
    capacity._save({"at": swarm["clock"]["now"] - 61,
                    "models": {M_A: {"cap": 16, "clean": 0},
                               M_B: {"cap": 16, "clean": 0}}})
    for tid in a:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
        _zero_byte(swarm, tid)
    for tid in b:
        swarm["turn"](member_=tid, model=M_B, run="r2", tool_calls=3,
                      ttft_ms=800, total_ms=1500)
    rows = _models(guard.tick()["capacity"])
    assert rows[M_A]["stalls"] == 6, rows[M_A]
    assert rows[M_B]["stalls"] == 0, rows[M_B]
    assert rows[M_A]["action"] == "down", rows[M_A]
    assert rows[M_B]["action"] != "down", rows[M_B]


# -- B. never judge while the swarm is stopped --------------------------------------

def test_the_tick_says_why_it_judged_nothing_during_a_stop(swarm):  # noqa: F811
    """While ``EMERGENCY_STOPPED`` exists the tick decides nothing, and it
    SAYS so in the capacity answer.

    RED ON BASE: the tick's answer has no ``capacity`` key at all, so a
    person reading the pass cannot tell "nothing to judge" from "not judged
    on purpose". GREEN: ``{"decision": "held"}`` naming the flag, and no
    audit row.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(12)])
    swarm["root"].mkdir(parents=True, exist_ok=True)
    (swarm["root"] / "EMERGENCY_STOPPED").write_text("a person stopped it\n")

    out = guard.tick()
    assert "capacity" in out, sorted(out)
    assert out["capacity"]["decision"] == "held", out["capacity"]
    assert "EMERGENCY_STOPPED" in out["capacity"]["why"], out["capacity"]
    assert _audit() == []                       # nothing was judged


def test_a_second_caller_of_the_decision_is_held_too(swarm):  # noqa: F811
    """The guard's early return was the ONLY thing keeping a stopped swarm
    from being judged. A caller that reaches ``decide`` directly -- a repair,
    a person's command, the next consumer -- must be held by the SAME rule,
    not by whoever remembered to check first.

    RED ON BASE: an audit row is appended from a stopped swarm's numbers.
    GREEN: ``held``, and the audit file stays as it was.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(12)])
    swarm["root"].mkdir(parents=True, exist_ok=True)
    (swarm["root"] / "EMERGENCY_STOPPED").write_text("a person stopped it\n")

    out = capacity.decide(live=wave.live_members())
    assert out["decision"] == "held", out
    assert "EMERGENCY_STOPPED" in out["why"], out
    assert _audit() == [], _audit()


def test_the_decision_resumes_once_the_stop_is_cleared(swarm):  # noqa: F811
    """The other half: holding must not be sticky. Cleared, the pass after the
    settling one judges -- so a stop that is lifted does not silently leave a
    model unmeasured for the rest of the run.

    A stop costs exactly one window: the first pass after the clear settles it
    (sweeps at its own clock, writes ``at``, judges nothing), and the pass after
    that decides on real evidence. This case drives the second one and asserts
    it acts on six stalls of a 12-live model, so "hold the stop" cannot be met
    by never measuring again.

    CORRECTED: this used to claim "the base already resumes once the flag is
    gone -- measured 4 passed on an untouched base copy". That was wrong twice
    over. Main has no settling pass, so its FIRST post-clear pass decides and
    this assertion would see the stop's own boundary unmeasured; and the case
    is red there for a simpler reason still (measured on an untouched copy of
    main: ``KeyError: 'capacity'`` -- main's tick has no such key). It is a
    PROOF, not a pin.

    The clock is advanced before the stalls are written, because evidence
    written at the instant the stop is cleared IS the stop's evidence.
    """
    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 12)
    swarm["root"].mkdir(parents=True, exist_ok=True)
    flag = swarm["root"] / "EMERGENCY_STOPPED"
    flag.write_text("stopped\n")
    assert guard.tick()["capacity"]["decision"] == "held"
    flag.unlink()
    swarm["advance"](61)               # the next interval, past the stop
    assert guard.tick()["capacity"]["decision"] == "held"    # settles the stop
    swarm["advance"](61)
    for tid in tids[:6]:
        _zero_byte(swarm, tid)
    row = _models(guard.tick()["capacity"])[M_A]
    assert row["action"] == "down", row
    assert len(_audit()) == 1, _audit()


def test_an_unreadable_stop_flag_refuses_rather_than_judges(swarm, monkeypatch):  # noqa: F811
    """FAIL CLOSED. "The flag is not there" and "the flag could not be
    looked for" are different statements: a check that raises must refuse
    and say why, never fall through to judging a swarm that may be
    stopped."""
    swarm["settings"](capacity=dict(ON), model_caps={})
    swarm["members"](specs=[(f"h{i}", M_A) for i in range(12)])

    class _BadFlag:
        name = "EMERGENCY_STOPPED"

        def exists(self):
            raise OSError("the waves root went away")

    monkeypatch.setattr(guard, "_flag", lambda: _BadFlag())
    out = capacity.decide(live=wave.live_members())
    assert out["decision"] == "held", out
    assert "could not be read" in out["why"], out
    assert _audit() == []


# -- C. the report shows the stalls it decided on -----------------------------------

def test_the_capacity_verb_shows_the_stalls_behind_the_decision(swarm, capsys):  # noqa: F811
    """``delfin-agent swarm wave capacity`` through ``cli.main``: one row per
    model carrying the stalls and the zero-byte stalls the last decision was
    taken on.

    RED ON BASE: ``view`` copies ``rl_share``, ``giveups`` and ``calls`` from
    the decision row and drops ``stalls``, so the column the rule is decided
    on is the one a person cannot see. GREEN: both are there.
    """
    from delfin.agent import cli

    swarm["settings"](capacity=dict(ON), model_caps={})
    tids = _live(swarm, 12)
    for tid in tids:
        swarm["turn"](member_=tid, model=M_A, tool_calls=3, ttft_ms=800,
                      total_ms=1500)
    for tid in tids[:6]:
        _zero_byte(swarm, tid)
    assert _models(guard.tick()["capacity"])[M_A]["action"] == "down"

    assert cli.main(["swarm", "wave", "capacity"]) == 0
    shown = json.loads(capsys.readouterr().out)
    row = {r["model"]: r for r in shown["shown"]}[M_A]
    assert row["stalls"] == 6, row
    assert row["zero_byte"] == 6, row


def test_a_model_no_decision_touched_shows_no_counts(swarm, capsys):  # noqa: F811
    """A model the report lists but no decision has touched must not borrow
    another model's numbers: the columns are absent, not zero. Zero is a
    measurement; absent is the absence of one."""
    from delfin.agent import cli

    swarm["settings"](capacity=None, model_caps={M_B: 4}, provider_caps={})
    assert cli.main(["swarm", "wave", "capacity"]) == 0
    shown = json.loads(capsys.readouterr().out)
    row = {r["model"]: r for r in shown["shown"]}[M_B]
    assert row.get("stalls") is None, row
    assert row.get("zero_byte") is None, row
