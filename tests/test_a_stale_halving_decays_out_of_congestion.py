"""A halved gate limit decays out of "congested" once the endpoint went idle.

``endpoint_gate.is_congested`` is what ``silent_turn`` asks before it adds a
retry request (package kq1, 2026-12). #1323 pinned the two readings: a shared
limit below the configured maximum is congestion, and a congestion stamp
younger than one quiet period is congestion. What it did NOT pin is HOW LONG
the first reading lasts: the limit only climbs again when requests come back
(``_note_result``'s quick-run / quiet-period climb), so an endpoint that
answered a 429 burst and then went idle kept its halved limit forever, and
every later ``is_congested`` read it as still congested -- holding the
silent-round recovery off indefinitely on an endpoint that had answered
nothing for hours (measured 2026-12-20 while fixing #1323).

The fix is a stated decay window (``_CONGESTION_DECAY_S``): the stamp that
proves the signal exists now also says when it happened, and a halved limit
whose stamp is OLDER than the window reads as not congested. These tests pin
all four corners so neither direction can regress:

  * fresh stamp + halved limit  -> congested  (the #1323 reading, kept);
  * stamp inside the window     -> still congested (decay must not fire early);
  * stamp past the window       -> NOT congested (the idle-endpoint fix);
  * fresh stamp at the ceiling  -> congested for the quiet period (unchanged).

The stamps are written the way the gate itself writes them (``time.monotonic``
clock, same state file), through the real gate directory and the real
``for_client`` lookup, as in #1323's suite.
"""

from __future__ import annotations

import json
import time

import pytest

from delfin.agent import endpoint_gate as G

URL = "https://kit.example.org/api/v1"


@pytest.fixture
def runtime(monkeypatch, tmp_path):
    """A private runtime directory, as rundir resolves it."""
    rt = tmp_path / "rt"
    rt.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(rt))
    monkeypatch.delenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", raising=False)
    monkeypatch.delenv("DELFIN_ENDPOINT_PER_MODEL_LIMIT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {})
    return rt


@pytest.fixture
def state_dir(runtime):
    """The per-(endpoint, model) gate directory the read looks in."""
    d = G.EndpointGate(URL, "m")._dir()
    assert d is not None, "the gate directory must exist under the temp runtime"
    return d


def _write(d, state):
    (d / "state.json").write_text(json.dumps(state))
    return d


def _decay_s():
    """The module's decay window, or the value the fix states for a build
    that has none yet (this file's base copy): the tests then fail on the
    BEHAVIOUR -- the stale halving still reading congested -- not on a
    missing name."""
    return getattr(G, "_CONGESTION_DECAY_S", 2 * G._QUIET_RECOVER_S)


def test_a_halved_limit_with_a_fresh_signal_still_reads_as_congested(state_dir):
    """#1323's reading kept: a halving nobody has refreshed YET is congestion."""
    _write(state_dir, {"limit": 4, "last_congestion_ts": time.monotonic()})
    assert G.is_congested(URL, "m") is True


def test_a_halved_limit_inside_the_decay_window_reads_as_congested(state_dir):
    """The window is stated, and decay must not fire one second early."""
    _write(state_dir, {"limit": 4,
                       "last_congestion_ts":
                           time.monotonic() - _decay_s() + 30.0})
    assert G.is_congested(URL, "m") is True


def test_a_halved_limit_past_the_decay_window_is_not_congested(state_dir):
    """The defect: an idle endpoint's old halving is not a live signal.

    On the base this reads True forever -- the stamp was never consulted for
    the halved branch -- and silent_turn therefore never retried.
    """
    _write(state_dir, {"limit": 4,
                       "last_congestion_ts":
                           time.monotonic() - _decay_s() - 5.0})
    assert G.is_congested(URL, "m") is False


def test_a_fresh_signal_at_the_ceiling_is_congested_for_one_quiet_period(state_dir):
    """Unchanged: at the full limit, a fresh signal congests for _QUIET_RECOVER_S."""
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts": time.monotonic()})
    assert G.is_congested(URL, "m") is True
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts":
                           time.monotonic() - G._QUIET_RECOVER_S - 5.0})
    assert G.is_congested(URL, "m") is False


def test_a_signal_exactly_one_quiet_period_old_has_expired(state_dir,
                                                           monkeypatch):
    """The quiet-window edge, on a frozen clock: a signal EXACTLY one quiet
    period old is no longer fresh (the fresh return is ``age <``, not
    ``age <=``). At the full limit a fresh stamp congests, so the same read
    that answers True at age 0 must answer False at age == _QUIET_RECOVER_S
    -- an off-by-one on the comparison shows up nowhere else.

    The clock is monkeypatched (not slept on): the stamp and "now" are two
    exact numbers, so this asserts a boundary, not a timing.
    """
    import time as _clock
    now = 1_000_000.0
    monkeypatch.setattr(_clock, "monotonic", lambda: now)
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts": now})
    assert G.is_congested(URL, "m") is True, (
        "frozen clock did not reach the read -- the fixture broke")
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts": now - G._QUIET_RECOVER_S})
    assert G.is_congested(URL, "m") is False


def test_a_halved_limit_without_any_stamp_still_reads_as_congested(state_dir):
    """No stamp to prove it old: the halving itself stands as the evidence.

    A state file the gate wrote always carries the stamp (_note_result sets
    it on every halve); a hand-written halving with none reads on the safe
    side -- the held retry costs one round, adding one to a congested
    endpoint is the failure this module exists to prevent. This is #1323's
    original fixture kept green.
    """
    _write(state_dir, {"limit": 4})
    assert G.is_congested(URL, "m") is True


def test_a_halved_limit_with_an_unreadable_stamp_still_reads_as_congested(state_dir):
    """A stamp that cannot be parsed cannot PROVE the halving old: the
    halving itself stands and the read stays congested (safe side).

    The input that kills the "treat an unreadable stamp as ancient"
    shortcut: it would let a corrupt stamp erase the congestion evidence.
    (#1323's non-numeric-stamp test kept the ceiling case; this is its
    halved-limit sibling.)
    """
    _write(state_dir, {"limit": 4, "last_congestion_ts": "not-a-number"})
    assert G.is_congested(URL, "m") is True


def test_a_busy_endpoint_never_decays_out(runtime):
    """The decay fires only on an IDLE endpoint: every halve and every +1
    recovery re-stamps the window, so a running one stays congested.

    Drives the real ``_note_result``: halve once, then one slow success per
    quiet period -- each walks the limit +1 and re-anchors the stamp -- so
    the climb back takes LONGER than the decay window, and the read must
    stay True across all of it. It is a control (green on the base too): the
    point is the fix must not decay a busy endpoint out either.
    """
    gate = G.EndpointGate(URL, "m")
    d = gate._dir()
    assert d is not None
    cfg = G._config_limit()                      # default 16 with settings mocked
    gate._note_result(d, halve=True, quick=False)
    assert int(json.loads((d / "state.json").read_text())["limit"]) < cfg
    assert G.is_congested(URL, "m") is True
    steps = 0
    while int(json.loads((d / "state.json").read_text())["limit"]) < cfg:
        st = json.loads((d / "state.json").read_text())
        st["last_congestion_ts"] = time.monotonic() - G._QUIET_RECOVER_S - 0.5
        (d / "state.json").write_text(json.dumps(st))
        gate._note_result(d, halve=False, quick=False)
        steps += 1
        assert steps <= cfg + 4, "the climb does not converge"
        assert G.is_congested(URL, "m") is True, (
            "a climbing (busy) endpoint decayed out of congestion")
    # The walk back spanned more than the decay window, and stayed congested
    # the whole way -- every step re-stamped it.
    assert steps * G._QUIET_RECOVER_S > _decay_s()
    # At the ceiling with a stamp younger than one quiet period the fresh
    # reading still applies; aged out, the endpoint is simply not congested.
    assert G.is_congested(URL, "m") is True
    st = json.loads((d / "state.json").read_text())
    st["last_congestion_ts"] = time.monotonic() - G._QUIET_RECOVER_S - 5.0
    (d / "state.json").write_text(json.dumps(st))
    assert G.is_congested(URL, "m") is False
