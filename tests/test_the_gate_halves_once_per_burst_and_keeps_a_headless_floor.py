"""One halving per 429 burst, recovery on any answer, and a headless floor.

Measured 2027-01-02 on one model behind Blablador: every 429 halved the
model's shared limit (28 -> 14 -> 7 -> 3 -> 2), so one burst of retried 429s
left headless members ONE slot (slot-0 is the person's), they queued for it up
to 900 s, and the limit climbed back only by time (+1 per 120 s), because a
thinking model never gives the "quick" first byte the run-based climb asked
for. These cases pin the three rules that replace that:

* a burst of congestion signals inside ``_HALVE_COOLDOWN_S`` halves ONCE;
* every successful answer earns climb credit, a quick one twice;
* a halving never takes a model below :func:`halving_floor` -- headless
  members keep ``agent.endpoint_headless_floor`` slots (default 4) beside the
  person's -- and a storm that outlasts the window still backs off to it.

Every case drives the real ``report_result`` / ``acquire`` against a gate
directory under the test's own runtime dir; nothing reaches an endpoint.
"""
from __future__ import annotations

import json
import time

import pytest

from delfin.agent import endpoint_gate as G

URL = "https://api.example.test/v1"


@pytest.fixture
def runtime(monkeypatch, tmp_path):
    """A private runtime directory, as rundir resolves it, and the cap the
    shared host runs Blablador at (28)."""
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "28")
    monkeypatch.delenv("DELFIN_ENDPOINT_HEADLESS_FLOOR", raising=False)
    monkeypatch.delenv("DELFIN_ENDPOINT_PER_MODEL_LIMIT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    return rt


def _gate(limit=28, model="glm"):
    g = G.EndpointGate(URL, model)
    d = g._dir()
    (d / "state.json").write_text(json.dumps({"limit": limit}))
    return g, d


def _state(d):
    return json.loads((d / "state.json").read_text())


def _age_the_last_halving(d, seconds):
    """Move the burst window's stamps into the past: the clock the gate reads
    is the host's monotonic one, so a test ages the stamps instead."""
    st = _state(d)
    st["last_halve_ts"] = time.monotonic() - seconds
    st["last_signal_ts"] = time.monotonic() - seconds
    (d / "state.json").write_text(json.dumps(st))


def _429():
    return RuntimeError("Error code: 429 - Too Many Requests")


def test_a_burst_of_ten_429s_halves_once_not_ten_times(runtime):
    """RED ON BASE: 28 -> 14 -> 7 -> 3 -> 2 -> 2 ... ends at 2."""
    g, d = _gate(28)
    for _ in range(10):
        G.report_result(g, exception=_429())
    assert g.current_limit(d) == 14


def test_a_signal_inside_the_window_still_resets_the_climb(runtime):
    """The burst's later 429s do not halve, but they are still congestion:
    the success credits start over and the quiet baseline is re-stamped."""
    g, d = _gate(28)
    G.report_result(g, exception=_429())
    G.report_result(g, first_byte_s=1.0)          # 2 credits
    G.report_result(g, exception=_429())          # same burst
    assert g.current_limit(d) == 14
    assert _state(d)["success_run"] == 0


def test_successes_recover_the_limit_slow_ones_too(runtime):
    """RED ON BASE: a slow answer never climbed, and a quick one needed 8.

    Once the burst window has closed, four answers of any speed buy +1, two
    quick ones as well; inside the window nothing climbs."""
    g, d = _gate(28)
    G.report_result(g, exception=_429())
    assert g.current_limit(d) == 14
    for _ in range(G._SUCCESS_RUN):              # inside the burst window
        G.report_result(g, first_byte_s=1.0)
    assert g.current_limit(d) == 14               # ...no climb yet
    _age_the_last_halving(d, G._HALVE_COOLDOWN_S + 1.0)
    for _ in range(G._SUCCESS_RUN):
        G.report_result(g, first_byte_s=60.0)     # a thinking model's first byte
    assert g.current_limit(d) == 15
    for _ in range(G._SUCCESS_RUN // 2):
        G.report_result(g, first_byte_s=1.0)
    assert g.current_limit(d) == 16


def test_the_climb_never_passes_the_configured_maximum(runtime):
    g, d = _gate(27)
    for _ in range(G._SUCCESS_RUN * 20):
        G.report_result(g, first_byte_s=1.0)
    assert g.current_limit(d) == 28
    assert _state(d)["success_run"] <= G._SUCCESS_RUN


def test_the_headless_floor_holds(runtime):
    """RED ON BASE: at the old floor 2 the second headless request waited.

    A limit left at 2 (a state written by the old floor) is lifted to the
    floor by the next result, and four headless requests then run at once
    while slot-0 stays free for the person."""
    g, d = _gate(2)
    G.report_result(g, exception=_429())
    assert g.current_limit(d) == G.halving_floor() == 5
    held = []
    try:
        for _ in range(G.DEFAULT_HEADLESS_FLOOR):
            h = G.EndpointGate(URL, "glm", interactive=False)
            assert h.acquire(timeout_s=0.3) is not None
            held.append(h)
        person = G.EndpointGate(URL, "glm", interactive=True)
        assert person.acquire(timeout_s=0.3) == 0
        held.append(person)
    finally:
        for h in held:
            h.release()


def test_the_floor_is_a_setting_and_never_above_half_the_cap(runtime, monkeypatch):
    """The floor never takes the backoff away: at most half the configured
    maximum (a cap of 4 still halves to 2), never under 2, and the setting
    moves it."""
    assert G.halving_floor(28) == 5
    assert G.halving_floor(4) == 2
    assert G.halving_floor(8) == 4
    monkeypatch.setenv("DELFIN_ENDPOINT_HEADLESS_FLOOR", "8")
    assert G.halving_floor(28) == 9
    monkeypatch.setenv("DELFIN_ENDPOINT_HEADLESS_FLOOR", "1")
    assert G.halving_floor(28) == 2           # the old floor
    monkeypatch.setenv("DELFIN_ENDPOINT_HEADLESS_FLOOR", "0")
    assert G.halving_floor(28) == 2


def test_the_floor_never_lifts_the_endpoint_total_cap(runtime, monkeypatch):
    """The per-model floor bounds only the model's own limit: every request
    also takes a slot in the endpoint's total-cap gate, which stays at the
    configured maximum. With the cap at 2, two models at their floor still
    put only two requests on the endpoint."""
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "2")
    a = G.EndpointGate(URL, "a", interactive=True)
    b = G.EndpointGate(URL, "b", interactive=True)
    c = G.EndpointGate(URL, "c", interactive=True)
    try:
        assert a.acquire(timeout_s=0.3) is not None
        assert b.acquire(timeout_s=0.3) is not None
        with pytest.raises(G.SlotWaitTimeout):
            c.acquire(timeout_s=0.3)
    finally:
        for g in (a, b, c):
            g.release()


def test_a_sustained_429_storm_still_backs_off_to_the_floor(runtime):
    """AIMD stays safe: a storm that outlasts each window halves once per
    window, 28 -> 14 -> 7 -> 5, and stays at the floor."""
    g, d = _gate(28)
    seen = []
    for _ in range(8):
        for _ in range(5):                       # a burst
            G.report_result(g, exception=_429())
        seen.append(g.current_limit(d))
        _age_the_last_halving(d, G._HALVE_COOLDOWN_S + 1.0)
    assert seen[:3] == [14, 7, 5]
    assert seen[-1] == G.halving_floor() == 5


def test_a_stall_counts_as_congestion_like_a_429(runtime):
    """A request that saw no first byte is the endpoint's overload as well:
    it halves (once per burst) like a 429."""
    g, d = _gate(28)
    for _ in range(3):
        G.report_result(g, exception=TimeoutError(
            "no byte from the endpoint in 600s"))
    assert g.current_limit(d) == 14
