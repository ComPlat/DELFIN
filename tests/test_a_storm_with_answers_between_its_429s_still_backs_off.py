"""A sustained storm backs off even when answers arrive between its 429s.

A per-minute limit (KIT: 60 requests/min) refuses the requests above the rate
and serves the rest, so answers and 429s interleave for as long as the storm
lasts. The climb must not outpace the one halving per burst window, or the
limit never comes down and the swarm keeps sending several times the
provider's rate (measured in the closed loop below on 40d6f6fa0: 144 429s/min
and 205 requests/min against a limit of 60). Also: a round that ended without
an answer -- the round loop's ``finally`` reports ``exception=None,
first_byte_s=None`` after a 7/7 ladder, a Retry-After it would not wait out, a
stop or a cut stream -- earns no credit.

The closed loop drives the REAL ``report_result`` / ``current_limit`` on a
virtual clock against a provider that refuses every request beyond its rate in
a rolling 60 s; members react to the limit (they queue for a headless slot),
so more concurrency produces more 429s -- which an open-loop replay cannot
show. Nothing reaches an endpoint; the gate state lives in the test's runtime
dir.
"""
from __future__ import annotations

import collections
import heapq
import json
import random
import time
from types import SimpleNamespace

import pytest

from delfin.agent import endpoint_gate as G

URL = "https://kit.example.test/v1"

#: The closed loop on main (dc0de0e20) for the same scenarios, 60 simulated
#: minutes, seed 7: 429s per minute. The bound is twice this.
MAIN_429_PER_MIN = {"kit_fast": 6.1}

#: Scenarios where no turn may run its retry ladder to 7/7 (main: none does;
#: 78e89f129: 4 in kit_fast, with the credit hold at 60 s).
NO_SPENT_LADDER = {"kit_fast"}

#: name: members, provider requests/min, first byte s, answer s, tool s
SCENARIOS = {
    "kit_fast": dict(M=40, RPM=60, FB=2.0, D=4.0, TOOL=8.0),
    "kit_median": dict(M=40, RPM=60, FB=18.5, D=25.0, TOOL=8.0),
    "glm_thinking": dict(M=45, RPM=20, FB=40.0, D=60.0, TOOL=8.0),
}

#: The client's retry ladder (seconds before attempt n+1); 7 attempts.
LADDER = (1.5, 3.0, 6.0, 30.0, 60.0, 120.0, 240.0)


@pytest.fixture
def gate(monkeypatch, tmp_path):
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "28")
    monkeypatch.delenv("DELFIN_ENDPOINT_HEADLESS_FLOOR", raising=False)
    monkeypatch.delenv("DELFIN_ENDPOINT_PER_MODEL_LIMIT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    clock = [10_000.0]
    monkeypatch.setattr(G, "time", SimpleNamespace(
        monotonic=lambda: clock[0], sleep=time.sleep, time=time.time))
    g = G.EndpointGate(URL, "m")
    return g, g._dir(), clock


def _429():
    return RuntimeError("Error code: 429 - Too Many Requests")


def test_interleaved_429s_and_quick_answers_back_off_to_the_floor(gate):
    """RED ON 40d6f6fa0: two quick answers per second bought +1 per second,
    one halving per minute could not keep up, and the limit stayed high."""
    g, d, clock = gate
    for _ in range(600):              # 10 minutes: 429, answer, answer, ...
        clock[0] += 0.5
        G.report_result(g, exception=_429())
        clock[0] += 0.25
        G.report_result(g, first_byte_s=1.0)
        clock[0] += 0.25
        G.report_result(g, first_byte_s=1.0)
    assert g.current_limit(d) == G.halving_floor(28)


def test_a_round_without_an_answer_earns_no_credit(gate):
    """RED ON 40d6f6fa0: the round loop's report for a round that raised
    (no exception passed, no first byte) counted as a slow success."""
    g, d, clock = gate
    start = g.current_limit(d)
    G.report_result(g, exception=_429())
    low = g.current_limit(d)
    assert low < start
    clock[0] += G._CREDIT_HOLD_S + 1             # out of the credit hold
    for _ in range(G._SUCCESS_RUN * 4):
        G.report_result(g, exception=None, first_byte_s=None)
    # Past the hold the quiet period is over as well: its one time-based step
    # (+1, re-anchored) is all there is. Sixteen unanswered rounds bought no
    # credit -- with credit they were four more steps.
    assert g.current_limit(d) == low + 1
    assert json.loads((d / "state.json").read_text())["success_run"] == 0


def _closed_loop(g, d, clock, sc, minutes=60, seed=7):
    """What the provider saw over ``minutes``: 429s/min, median sent/min,
    answers/min, turns that ran their ladder to 7/7."""
    rng = random.Random(seed)
    t0 = clock[0]
    t_end = t0 + 60.0 * minutes
    ev: list = []
    seq = [0]

    def push(t, kind, m):
        seq[0] += 1
        heapq.heappush(ev, (t, seq[0], kind, m))

    accepted: collections.deque = collections.deque()
    queue: collections.deque = collections.deque()
    inflight = [0]
    attempt = [0] * sc["M"]
    stats: collections.Counter = collections.Counter()
    sent: collections.Counter = collections.Counter()

    def start_ready():
        # Headless members never take slot-0: they have limit - 1 slots.
        while queue and inflight[0] < max(1, g.current_limit(d) - 1):
            m = queue.popleft()
            inflight[0] += 1
            now = clock[0]
            while accepted and accepted[0] <= now - 60:
                accepted.popleft()
            sent[int((now - t0) // 60)] += 1
            if len(accepted) >= sc["RPM"]:
                push(now + 0.3, "r429", m)
            else:
                accepted.append(now)
                push(now + sc["D"], "ok", m)

    for m in range(sc["M"]):
        push(t0 + rng.uniform(0, 10), "want", m)
    while ev:
        t, _, kind, m = heapq.heappop(ev)
        if t > t_end:
            break
        clock[0] = t
        if kind == "want":
            queue.append(m)
        elif kind == "ok":
            inflight[0] -= 1
            stats["ok"] += 1
            attempt[m] = 0
            G.report_result(g, first_byte_s=sc["FB"])
            push(t + sc["TOOL"] * rng.uniform(0.5, 1.5), "want", m)
        else:                                          # a 429
            inflight[0] -= 1
            stats["429"] += 1
            attempt[m] += 1
            if attempt[m] < 7:
                G.report_result(g, exception=_429())
                jitter = rng.uniform(0.8, 1.2) if attempt[m] > 3 else 1.0
                push(t + LADDER[attempt[m] - 1] * jitter, "want", m)
            else:
                # The ladder is spent: the round loop's ``finally`` reports the
                # round with no exception and no first byte, as it does today.
                stats["turn_failed"] += 1
                attempt[m] = 0
                G.report_result(g, exception=None, first_byte_s=None)
                push(t + 5.0, "want", m)
        start_ready()
    per_min = sorted(sent.values())
    return {"429_per_min": stats["429"] / minutes,
            "sent_per_min_median": per_min[len(per_min) // 2],
            "ok_per_min": stats["ok"] / minutes,
            "turns_failed": stats["turn_failed"]}


@pytest.mark.parametrize("name", sorted(SCENARIOS))
def test_the_closed_loop_keeps_to_the_providers_rate(gate, name):
    """RED ON 40d6f6fa0 for kit_fast: 144 429s/min, 205 sent/min; RED ON
    78e89f129 for kit_fast: 4 turns ran the ladder to 7/7.

    The swarm as a whole sends at most 10 % above the provider's rate; in the
    storm scenario its 429s stay within twice what main produces and no turn
    spends its whole retry ladder."""
    g, d, clock = gate
    sc = SCENARIOS[name]
    got = _closed_loop(g, d, clock, sc)
    assert got["sent_per_min_median"] <= 1.1 * sc["RPM"], got
    if name in MAIN_429_PER_MIN:
        assert got["429_per_min"] <= 2.0 * MAIN_429_PER_MIN[name], got
    if name in NO_SPENT_LADDER:
        assert got["turns_failed"] == 0, got
