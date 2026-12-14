"""Two logs rotated into one week name still verify as one chain.

``_rotate_if_needed`` names a rotated log by the ISO week of its first
record and adds ``-2`` when that name is taken. A clock that steps back
produces exactly that: ``audit-W.log`` and later ``audit-W-2.log``, with
the next week's log rotated in between. A name sort then picks the wrong
predecessor, ``verify`` reported a ``link`` problem, and since the tamper
check refuses unattended starts on such a problem, the swarm could not
start again. The predecessor is the log that ends on the first record's
signed ``prev``, whatever its name. A really broken link stays a problem.
"""
from datetime import datetime, timedelta, timezone

import pytest

from delfin.agent import audit_log as AL

MARKER = "DELFIN_AGENT_SESSION"


@pytest.fixture(autouse=True)
def store(tmp_path, monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir", lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    yield
    trust_store.forget_cached_keys()


def _write_at(monkeypatch, log, when, n=2):
    monkeypatch.setattr(AL, "_now", lambda: when)
    for i in range(n):
        AL.append(AL.make_record(tool="bash", decision="auto", command=f"echo {when:%F} {i}"),
                  log_path=log)


def _clock_steps_back(tmp_path, monkeypatch):
    log = tmp_path / "audit.log"
    w = datetime(2026, 12, 7, 12, tzinfo=timezone.utc)            # ISO week 50
    _write_at(monkeypatch, log, w)
    _write_at(monkeypatch, log, w + timedelta(days=7))            # rotates audit-2026-W50.log
    _write_at(monkeypatch, log, w)                                # clock back: rotates audit-2026-W51.log
    _write_at(monkeypatch, log, w + timedelta(days=7))            # rotates audit-2026-W50-2.log
    names = sorted(p.name for p in tmp_path.glob("audit-*.log"))
    assert names == ["audit-2026-W50-2.log", "audit-2026-W50.log", "audit-2026-W51.log"], names
    return log


def test_the_active_log_after_a_clock_step_back_verifies(tmp_path, monkeypatch):
    log = _clock_steps_back(tmp_path, monkeypatch)
    rep = AL.verify(log)
    kinds = [p["kind"] for p in rep["problems"]]
    assert "link" not in kinds, rep["problems"]


def test_a_first_record_that_continues_no_log_is_still_a_link_problem(tmp_path, monkeypatch):
    log = _clock_steps_back(tmp_path, monkeypatch)
    newest = tmp_path / "audit-2026-W50-2.log"
    data = newest.read_bytes().rstrip(b"\n").rsplit(b"\n", 1)[0] + b"\n"
    newest.write_bytes(data)                                      # its last record removed
    rep = AL.verify(log)
    assert "link" in [p["kind"] for p in rep["problems"]], rep["problems"]
