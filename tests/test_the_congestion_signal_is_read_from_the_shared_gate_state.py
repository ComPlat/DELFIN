"""Whether an endpoint is congested is read from the gate's own shared state.

``endpoint_gate.is_congested`` is what ``silent_turn`` asks before it adds a
retry request.  A wrong answer there either hammers an endpoint that has just
signalled 429/503 or silences a recovery that would work, so each boundary of
the read is pinned here against the state file the gate's own ``_note_result``
writes -- through the real gate directory and the real ``for_client`` lookup,
not a stand-in for either.

  * a limit below the configured maximum is congestion (a peer halved it);
  * a congestion signal less than one quiet period old is congestion;
  * a quiet period since the last signal, with the limit at the ceiling, is
    not;
  * a disabled gate (limit 0), a missing gate directory, an absent state file,
    a non-numeric stamp, a zero limit and any failure to read the gate all
    answer False, never True and never an exception.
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


def test_a_halved_shared_limit_reads_as_congested(state_dir):
    """The limit a peer halved is below the configured maximum -> congested."""
    _write(state_dir, {"limit": 4})
    assert G.is_congested(URL, "m") is True


def test_a_recent_congestion_signal_reads_as_congested(state_dir):
    """A 429/503/stall younger than the quiet period -> congested."""
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts": time.monotonic()})
    assert G.is_congested(URL, "m") is True


def test_a_quiet_signal_at_the_full_limit_is_not_congested(state_dir):
    """After a quiet period at the ceiling the endpoint is not congested."""
    _write(state_dir, {
        "limit": G._config_limit(),
        "last_congestion_ts": time.monotonic() - G._QUIET_RECOVER_S - 5.0})
    assert G.is_congested(URL, "m") is False


def test_a_disabled_gate_is_never_congested(state_dir, monkeypatch):
    """Concurrency 0 disables the gate: the answer is False, not an error."""
    monkeypatch.setenv("DELFIN_ENDPOINT_MAX_CONCURRENCY", "0")
    _write(state_dir, {"limit": 4})
    assert G.is_congested(URL, "m") is False


def test_a_missing_state_file_is_not_congested(state_dir):
    """No state file yet: the endpoint has not signalled anything."""
    assert not (state_dir / "state.json").exists()
    assert G.is_congested(URL, "m") is False


def test_a_missing_gate_directory_is_not_congested(runtime, monkeypatch):
    """No directory to read is not a congestion verdict."""
    monkeypatch.setattr(G.EndpointGate, "_dir", lambda self: None)
    assert G.is_congested(URL, "m") is False


def test_a_zero_limit_is_not_congested(state_dir):
    """0 is not a limit below the maximum; it reads as disabled, not crowded."""
    _write(state_dir, {"limit": 0})
    assert G.is_congested(URL, "m") is False


def test_a_non_numeric_congestion_stamp_is_not_congested(state_dir):
    """An unreadable stamp answers False rather than the opposite."""
    _write(state_dir, {"limit": G._config_limit(),
                       "last_congestion_ts": "not-a-number"})
    assert G.is_congested(URL, "m") is False


def test_an_unreadable_gate_is_not_congested(runtime, monkeypatch):
    """Any failure while resolving the gate answers False, never True."""
    def boom(*a, **k):
        raise RuntimeError("gate lookup failed")
    monkeypatch.setattr(G, "for_client", boom)
    assert G.is_congested(URL, "m") is False
