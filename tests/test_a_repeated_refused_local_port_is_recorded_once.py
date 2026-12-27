"""A refused local port is recorded once per session; every repeat is still refused.

Measured over every swarm run to 2026-12-27 (``swarm wave friction``):
92,162 denial records "blocked by DELFIN's egress proxy: port 11434 is not
allowed" from 511 members. The members' logs show where they came from:
DELFIN's own code probing a local model server inside a command the member
ran (one render check refused the probe up to eight times), each refusal a
security event and a ``permission_denied`` in the member's stream.

Input: real requests driven through the proxy's Unix socket, the way a caged
command reaches it. Output: every request for a refused port gets its 403
with the whole reason, which now opens by saying that no local model server
is available; the refusal callback (the security record, and through it the
turn's denial) fires once per local host and port in a session. A port
refusal of a host outside the machine and its local network is recorded
every time (the control).
"""
from __future__ import annotations

import contextlib

import pytest

from delfin.agent import bash_jobs as BJ
from delfin.agent import egress_proxy as EP
from tests.test_a_refused_loopback_port_names_the_route_that_exists import _through


@pytest.fixture(autouse=True)
def _quiet_ownership(monkeypatch):
    """No session listener and no registered model endpoint (the same seams
    the loopback-note test patches), so the verdicts are the rules' own."""
    monkeypatch.setattr(BJ, "own_listening_sockets", lambda sid: set())
    monkeypatch.setattr(EP, "_ENDPOINT_HOSTS", set())
    monkeypatch.setattr(EP, "_ENDPOINT_ADDRESSES", set(), raising=False)


@contextlib.contextmanager
def _proxy(recorded: list, repeats: list | None = None):
    p = EP.EgressProxy(allowed_domains=[], allowed_ports=(80, 443),
                       on_refusal=recorded.append,
                       on_repeats=(repeats if repeats is not None else []).append)
    try:
        yield p
    finally:
        p.close()


def test_eight_refusals_are_one_record_and_one_count_of_seven():
    """The trail stays complete: the 7 repeats are written once, as a count,
    when the proxy closes (and when the session ends, below)."""
    recorded: list = []
    repeats: list = []
    with _proxy(recorded, repeats) as p:
        for _ in range(8):
            assert _through(p, "http://127.0.0.1:11434/").startswith("HTTP/1.1 403")
        assert repeats == []                      # counted, not yet written
    assert len(recorded) == 1, recorded
    assert len(repeats) == 1, repeats
    row = repeats[0]
    assert (row["host"], row["port"], row["count"]) == ("127.0.0.1", 11434, 7)
    assert row["first"] <= row["last"]


def test_the_count_is_written_when_the_session_ends():
    repeats: list = []
    with _proxy([], repeats) as p:
        for _ in range(3):
            _through(p, "http://127.0.0.1:11434/")
        p._forget(id(None), "")                   # the process token's session
        assert [r["count"] for r in repeats] == [2]
    assert len(repeats) == 1                      # flushed once, not again at close


def test_the_count_reaches_the_security_log_and_not_the_turns_denials(monkeypatch):
    from delfin.agent import egress_repeats as ER
    from delfin.agent import security_events as SE
    from delfin.agent import turn_outcome
    denied: list = []
    monkeypatch.setattr(turn_outcome, "denied", lambda *a: denied.append(a))
    ER.record({"host": "127.0.0.1", "port": 11434, "count": 7,
               "first": 0.0, "last": 60.0})
    ev = next(e for e in SE.recent(20) if e.kind == "egress_denied_repeats")
    assert "127.0.0.1:11434 refused 7 more time(s)" in ev.detail
    assert not ev.blocked and denied == []


def test_a_repeated_loopback_model_port_is_refused_every_time_and_recorded_once():
    recorded: list = []
    with _proxy(recorded) as p:
        answers = [_through(p, "http://127.0.0.1:11434/api/tags"),
                   _through(p, "http://localhost:11434/api/show"),
                   _through(p, "http://127.0.0.1:11434/v1/models")]
    for raw in answers:
        assert raw.startswith("HTTP/1.1 403"), raw[:120]
        assert "No local model server is available" in raw
        assert "port 11434 is not allowed" in raw
    assert len(recorded) == 1, recorded
    assert "port 11434 is not allowed" in recorded[0]


def test_another_local_port_is_recorded_on_its_own():
    """Dedup is per port: a second refused port is a new fact."""
    recorded: list = []
    with _proxy(recorded) as p:
        _through(p, "http://127.0.0.1:11434/")
        _through(p, "http://127.0.0.1:5432/")
        _through(p, "http://10.1.2.3:11434/")
        _through(p, "http://10.1.2.3:11434/")
    assert [("11434" in r, "5432" in r) for r in recorded] == [
        (True, False), (False, True), (True, False)], recorded


def test_a_remote_host_port_refusal_is_recorded_every_time():
    """Control: only the local network is deduplicated."""
    recorded: list = []
    with _proxy(recorded) as p:
        for _ in range(2):
            raw = _through(p, "http://example.org:8080/")
            assert raw.startswith("HTTP/1.1 403"), raw[:120]
    assert len(recorded) == 2, recorded
