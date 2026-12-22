"""The two capacity consumers resolve the members through ONE reader.

``autoscale`` (one swarm-wide size) and ``capacity`` (a cap per model) decide
different things from the same evidence, and both used to resolve the members
themselves:

* ``autoscale.member_records`` built the whole member index -- ``wave.load_state``
  for every run -- only to take ``{run for run, _tid in index}``, a set
  ``wave.runs()`` already produces from a directory listing;
* ``autoscale.step`` built that index again for ``_tally``;
* ``capacity._index`` was a clone of it, differing only in which field it
  projects (``model`` instead of ``key``), and ``capacity.measure`` spelled out
  the same ``(workflow_id, subagent_name)`` join a second time.

All three ran inside ONE ``guard.tick()``. Each case below drives
``guard.tick`` -- the systemd unit, the scheduler entry and ``wave tick`` --
and counts ``wave.load_state`` per RUN, so the claim is about the work the tick
does, not about which function exists.

Population: three runs with two members each, a waves root under ``tmp_path``,
the host faked at the seam the guard reads, and stand-in members. Nothing here
reaches a model, the live waves root, or this host's settings.
"""
from __future__ import annotations

import collections

from test_swarm_capacity_holds_where_it_is_read import M_A, swarm  # noqa: F401

from delfin.agent.swarm import autoscale, capacity, guard, wave

ON = {"interval_s": 60, "min": 1, "max": 100}
RUNS = ("r1", "r2", "r3")


def _join_walks(swarm, **settings):  # noqa: F811
    """How many times one ``guard.tick()`` RESOLVES the member join.

    A resolution is a call to anything that walks ``wave.runs()`` and
    ``wave.load_state`` to build ``{(run, member): {...}}`` -- the join the two
    consumers share. Counted by wrapping the resolvers themselves, because the
    tick's other state reads (``_holds``, ``observe``, ``_ledger``, ...) answer
    other questions and would drown a raw read count.
    """
    swarm["settings"](model_caps={}, **settings)
    for run in RUNS:
        swarm["members"](run=run, specs=[(f"m{i}", M_A) for i in range(2)])
        swarm["turn"](member_="m0", model=M_A, run=run, tool_calls=3)
    swarm["advance"](3600)          # past interval_s, so the tick DECIDES
    seen: collections.Counter = collections.Counter()
    # Whatever resolver THIS tree has: the shared ``member_index`` on the
    # branch, the per-module clones on the base. A counter that only knows the
    # branch's name would make this case fail on a missing attribute instead of
    # on the number it exists to measure.
    real_index = getattr(autoscale, "member_index", None) or \
        getattr(autoscale, "_member_index")
    real_capindex = capacity._index

    def count_index(*a, **kw):
        seen["index"] += 1
        return real_index(*a, **kw)

    def count_capindex(*a, **kw):
        seen["capacity"] += 1
        return real_capindex(*a, **kw)

    for name in ("member_index", "_member_index"):
        if hasattr(autoscale, name):
            setattr(autoscale, name, count_index)
    capacity._index = count_capindex
    try:
        did = guard.tick()
    finally:
        for name in ("member_index", "_member_index"):
            if hasattr(autoscale, name):
                setattr(autoscale, name, real_index)
        capacity._index = real_capindex
    return seen, did


def _tick_counting(swarm, **settings):  # noqa: F811
    """``(total, per_caller)`` run-state reads caused by one ``guard.tick()``.

    ``per_caller`` names the function that asked, so a case can say WHICH
    consumer read the state instead of only how much was read.
    """
    swarm["settings"](model_caps={}, **settings)
    for run in RUNS:
        swarm["members"](run=run, specs=[(f"m{i}", M_A) for i in range(2)])
        swarm["turn"](member_="m0", model=M_A, run=run, tool_calls=3)
    # Past interval_s, so this tick DECIDES instead of returning
    # {"decision": "waiting"} at once: the early return reads no state, and a
    # count taken there would pass the case by measuring nothing.
    swarm["advance"](3600)
    per_caller: collections.Counter = collections.Counter()
    real = wave.load_state

    def counting(run):
        import traceback
        per_caller[traceback.extract_stack(limit=3)[0].name] += 1
        return real(run)

    wave.load_state = counting
    try:
        did = guard.tick()
    finally:
        wave.load_state = real
    return sum(per_caller.values()), per_caller, did


def test_the_records_scan_does_not_read_run_state_at_all(swarm):  # noqa: F811
    """``member_records`` reads the join the tick handed it, never its own.

    RED on the base: ``member_records`` resolved the members for every run
    itself (one ``load_state`` per run) although ``step`` resolved the same
    join again for ``_tally``. It still needs the join -- to tell a member's
    own row from a delegate's (``member_of``) -- but takes the tick's.
    """
    _, per_caller, _ = _tick_counting(swarm, autoscale=dict(ON))
    assert per_caller["member_records"] == 0, (
        "member_records read the run state "
        f"{per_caller['member_records']} time(s) for a set of run names")


def test_the_capacity_scan_reads_run_state_once_through_the_shared_reader(swarm):  # noqa: F811
    """``capacity`` asks the shared reader; it does not walk the state itself.

    RED on the base: ``capacity._index`` was its own copy of the walk, so the
    reads arrived with ``measure`` as the caller as well as with ``_index``.
    """
    _, per_caller, _ = _tick_counting(swarm, capacity=dict(ON))
    assert per_caller["measure"] == 0, (
        "capacity.measure walked the run state itself "
        f"{per_caller['measure']} time(s) instead of using the shared reader")


def test_both_consumers_together_walk_the_join_once(swarm):  # noqa: F811
    """Sharing the reader means ONE walk of every run's state for the join.

    The two consumers decide different things, so switching autoscale on does
    add work of its own -- ``ceiling`` counts the live members per provider,
    which no join answers. What it must NOT add is a second resolution of
    ``{(run, member): ...}``: that walk is the duplicated one.

    RED on the base: the join was resolved FOUR times in one tick --
    ``member_records`` (3 calls), ``step``'s ``_tally`` and
    ``capacity.measure``'s own clone (1 call). The branch resolves it once, in
    ``tick``, and hands the same dict to both decisions.
    """
    seen, _ = _join_walks(swarm, autoscale=dict(ON), capacity=dict(ON))
    walked = sum(seen.values())
    assert walked == 1, (
        f"the member join was resolved {walked} time(s) in one tick "
        f"({dict(seen)}); the two consumers must share ONE walk")


def test_with_both_settings_off_the_tick_is_unchanged(swarm):  # noqa: F811
    """CONTROL: green on the base and on the branch.

    Off is the shipped state, and it must stay exactly as it was: neither
    consumer runs, so neither may add a read, and the one shared reader may not
    turn into a read of its own for callers that never ask for it.
    """
    off, per_caller, did = _tick_counting(swarm)
    assert per_caller["member_records"] == 0, per_caller
    assert per_caller["measure"] == 0, per_caller
    assert did["autoscale"]["decision"] == "off", did["autoscale"]
    assert did["capacity"]["decision"] == "off", did["capacity"]


def test_the_shared_reader_keeps_the_credential_on_the_entry_that_owns_it(swarm):  # noqa: F811
    """CONTROL: green on the base and on the branch.

    ``key`` lives on the member's AGENT record (``wave._state`` writes it beside
    ``pid``), while ``provider`` and ``model`` live in its ``task``. A shared
    reader that projected every field from one of them silently blanked the
    credential and emptied ``autoscale``'s ``by_key`` -- a real regression this
    package caused once and this case pins. Driven through ``guard.tick``,
    where the ``by_key`` bucket is what a person reads.
    """
    swarm["settings"](model_caps={}, autoscale=dict(ON))
    swarm["members"](run="r1", specs=[("m0", M_A)], provider="p1")
    st = wave.load_state("r1")
    st["agents"]["m0"]["key"] = "K1"
    wave._save_state("r1", st)
    # The record must land INSIDE the tick's window: the tick reads
    # ``(now - interval_s, now]``, so a record stamped before the clock moves
    # past the interval is not evidence for this tick (it answered
    # "1 live member(s) wrote no ... record in the last 1 min").
    swarm["advance"](3600)
    swarm["turn"](member_="m0", model=M_A, run="r1", tool_calls=1,
                  total_ms=2000, ttft_ms=None,
                  error="429 Too Many Requests")
    out = guard.tick()["autoscale"]
    assert out["by_key"]["K1"]["rate_limit"] == 1, out


def test_the_capacity_cli_verb_still_prints_its_view(swarm):  # noqa: F811
    """CONTROL: green on the base and on the branch.

    ``delfin-agent swarm wave capacity`` is the entry point a person reads
    (``cli_swarm.main`` -> ``mcp_server.h_capacity`` -> ``capacity.view``).
    Sharing the reader must not change what it prints, so its keys and its
    exit code are pinned here, alongside the ``autoscale`` view that
    ``wave.status`` carries under the same ``enabled``/``decisions`` shape.
    """
    from delfin.agent import cli_swarm
    swarm["settings"](capacity=dict(ON), autoscale=dict(ON), model_caps={})
    assert cli_swarm.main(["wave", "capacity"]) == 0
    assert sorted(capacity.view().keys()) == [
        "decisions", "enabled", "interval_s", "last", "max", "min", "models",
        "models_total", "shown"]
    assert sorted(autoscale.view().keys()) == [
        "decisions", "enabled", "interval_s", "last", "max", "min", "per_key",
        "recent", "slow_s", "target"]


def test_each_consumer_still_gets_its_own_field(swarm):  # noqa: F811
    """CONTROL: green on the base and on the branch.

    One reader, two projections. The base has two clones instead, and on both
    trees ``_tally`` must see the credential and ``measure`` the model -- a
    shared reader that returned only one of them would silently blank the
    other's join, which is the mistake this package must not make. Asserted
    through whatever resolver the tree has, so it is a control and not a red
    case.
    """
    swarm["members"](run="r1", specs=[("m0", M_A), ("m1", M_A)], provider="p1")
    credit = getattr(autoscale, "member_index", None) or autoscale._member_index
    # The credential projection: what ``_tally`` joins a refusal on. The
    # integrated reader carries provider, key AND model in one join (cfg-a2's
    # parity test asks for all three), so the projection is read per field.
    assert credit()[("r1", "m0")]["provider"] == "p1"
    assert credit()[("r1", "m0")]["key"] == ""
    # The model projection: what ``measure`` resolves a record's model from.
    assert capacity._index()[("r1", "m1")]["model"] == M_A
    assert capacity._index()[("r1", "m1")]["provider"] == "p1"

def test_an_unreadable_join_costs_a_decision_and_not_the_tick(swarm):  # noqa: F811
    """CONTROL: green on the base and on the branch.

    Both consumers catch their own failures and answer ``{"decision": "error"}``
    so that a broken state file never stops the tick's real work -- a start, a
    stop or a hold. On the base the join was read INSIDE those two ``try``
    blocks; this package shares one walk between them through a once-only
    reader the tick hands to both, and the walk still runs inside whichever
    decision asks first. This case pins the guarantee, so a later refactor that
    hoists the read out of those blocks fails here rather than in production.

    The failure is injected at the JOIN itself -- ``autoscale.member_index`` on
    the branch, its per-module predecessors on the base -- because that is the
    read this package moved. ``wave.load_state`` would be too broad: the guard
    reads it for the live members before either decision runs, and that path is
    not this package's.
    """
    swarm["settings"](model_caps={}, autoscale=dict(ON), capacity=dict(ON))
    for run in RUNS:
        swarm["members"](run=run, specs=[("m0", M_A)])

    def broken(*a, **kw):
        raise OSError("state file is unreadable")

    saved = []
    for name in ("member_index", "_member_index"):
        if hasattr(autoscale, name):
            saved.append((autoscale, name, getattr(autoscale, name)))
            setattr(autoscale, name, broken)
    saved.append((capacity, "_index", capacity._index))
    capacity._index = broken
    try:
        did = guard.tick()
    finally:
        for obj, name, real in saved:
            setattr(obj, name, real)
    # The tick COMPLETED (it returned a dict) and both decisions name the
    # failure instead of sizing on a join neither could read.
    assert did["autoscale"]["decision"] == "error", did["autoscale"]
    assert did["capacity"]["decision"] == "error", did["capacity"]
    assert "unreadable" in did["capacity"]["error"], did["capacity"]


def test_a_tick_where_both_decisions_wait_walks_no_join(swarm):  # noqa: F811
    """A tick inside ``interval_s`` resolves the member join zero times.

    The guard ticks every 60 s and each decision acts at most once per
    ``interval_s`` (300 s shipped), so most ticks are ones where both answer
    ``waiting``. On the base such a tick read no run state for the join: each
    decision returned before it asked. Hoisting the join into the tick read it
    on EVERY tick, so the shared reader cost more walks over an interval than
    the four duplicates it replaced (one per tick against four per decision
    interval). RED before the join became lazy; GREEN after.
    """
    swarm["settings"](model_caps={}, autoscale=dict(ON), capacity=dict(ON))
    for run in RUNS:
        swarm["members"](run=run, specs=[(f"m{i}", M_A) for i in range(2)])
        swarm["turn"](member_="m0", model=M_A, run=run, tool_calls=3)
    swarm["advance"](3600)
    first = guard.tick()                    # decides, and records when
    assert first["autoscale"]["decision"] != "waiting", first["autoscale"]
    swarm["advance"](1)                     # well inside interval_s
    seen: collections.Counter = collections.Counter()
    real_index, real_capindex = autoscale.member_index, capacity._index

    def count_index(*a, **kw):
        seen["index"] += 1
        return real_index(*a, **kw)

    def count_capindex(*a, **kw):
        seen["capacity"] += 1
        return real_capindex(*a, **kw)

    autoscale.member_index, capacity._index = count_index, count_capindex
    try:
        did = guard.tick()
    finally:
        autoscale.member_index, capacity._index = real_index, real_capindex
    assert did["autoscale"]["decision"] == "waiting", did["autoscale"]
    assert did["capacity"]["decision"] == "waiting", did["capacity"]
    assert sum(seen.values()) == 0, (
        f"a tick where both decisions wait resolved the join {dict(seen)}")
