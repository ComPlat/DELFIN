"""Two apply_patch calls that finish in one second are two calls.

The audit gate writes one record PER FILE for a successful ``apply_patch``
(they share the call's timestamp, session, mode and decision), and
``friction_report`` collapses them back to one call per ``apply_patch``
call before counting calls per permission mode. Its key was
``(session, second, mode, decision)`` -- and two DISTINCT calls finishing
in the same second carry all four, so the second call vanished from the
count (2026-12-19 log). The gate now stamps a per-call id (``call_id``,
api_client's fan-out) into every record of one call's fan-out, and the
report dedups on it when present.

Records are written with ``audit_log.append`` -- the product writer, hash
chain and all -- into a temporary home, exactly shaped like the fan-out
writes, and read through ``friction_report.collect``. The per-mode call
count is the number this test pins:

  * one call, three files -> 1 call (the dedup still works);
  * two calls, same second, different ids -> 2 calls (the defect);
  * pre-id records (no ``call_id``) -> still 1 call per (session, second)
    fan-out: the old key keeps dedupping history it cannot see the id of.
"""
from __future__ import annotations

import time

import pytest

from delfin.agent import audit_log, friction_report


def _iso(ts: float) -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(ts))


@pytest.fixture
def home(tmp_path):
    h = tmp_path / "home"
    (h / ".delfin").mkdir(parents=True)
    return h


def _fanout(log, *, ts, call_id=None, files=("a.py", "b.py"), mode="default",
            session="s1"):
    """One apply_patch call's worth of records, shaped exactly like the
    gate's fan-out: same ts/session/mode/decision, one record per file.
    ``call_id=None`` writes the pre-id shape the gate wrote before the fix.
    """
    for f in files:
        rec = audit_log.make_record(
            tool="apply_patch", decision="ok", mode=mode,
            path=f"/ws/{f}", session_id=session,
            extra=({"cwd": "/ws", "call_id": call_id} if call_id
                   else {"cwd": "/ws"}))
        rec["ts"] = _iso(ts)
        audit_log.append(rec, log_path=log)


def _calls(collected, mode="default"):
    return collected["per_mode"][mode]["calls"]


def test_the_fanout_of_one_call_counts_as_one_call(home):
    log = home / ".delfin" / "audit.log"
    now = time.time()
    _fanout(log, ts=now - 600, call_id="aaaaaaaaaaaa",
            files=("a.py", "b.py", "c.py"))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 1
    # The straddle: one call whose records land a second apart is STILL
    # one call -- the id-keyed dedup ignores the clock (red on base, where
    # the (session, second, ...) key split one slow call into two).
    _fanout(log, ts=now - 595, call_id="aaaaaaaaaaaa", files=("d.py",))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 1


def test_two_calls_in_the_same_second_count_as_two(home):
    """The defect: same second, same session, same decision -- the old key
    cannot tell them apart, and the second call vanished from the count.

    On the base this answers 1: the report never reads ``call_id``.
    """
    log = home / ".delfin" / "audit.log"
    now = time.time()
    _fanout(log, ts=now - 600, call_id="aaaaaaaaaaaa", files=("a.py",))
    _fanout(log, ts=now - 600, call_id="bbbbbbbbbbbb", files=("b.py", "c.py"))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 2


def test_records_without_a_call_id_still_dedup_on_the_old_key(home):
    """History written before the id exists keeps collapsing per
    (session, second, mode, decision) fan-out -- the report must not start
    counting per-file records as calls for old logs. Red on base for the
    second half: the legacy key must not ABSORB a new id-bearing call in
    the same second -- the two keys do not cross, while on base one key
    collapsed them and the id-bearing call vanished."""
    log = home / ".delfin" / "audit.log"
    now = time.time()
    _fanout(log, ts=now - 600, files=("a.py", "b.py"))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 1
    _fanout(log, ts=now - 600, call_id="cccccccccccc", files=("z.py",))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 2, (
        "an id-bearing call collapsed onto a legacy (session, second) key "
        "-- the axes must stay separate")


def test_two_legacy_fanouts_in_different_seconds_count_as_two(home):
    """Pre-id fan-outs in DIFFERENT seconds were always two calls (the old
    key carries the ts) -- an id-only dedup that treats every empty id as
    one key would silently merge them across the whole window."""
    log = home / ".delfin" / "audit.log"
    now = time.time()
    _fanout(log, ts=now - 600, files=("a.py",))
    _fanout(log, ts=now - 500, files=("b.py",))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 2
    # And the id rule reaches across seconds: ONE id-bearing call whose
    # own records straddle a second is one call on top of the two legacy
    # ones (red on base, where each straddle half is its own
    # (session, second) key and the total comes out 4).
    _fanout(log, ts=now - 400, call_id="bbbbbbbbbbbb", files=("c.py",))
    _fanout(log, ts=now - 395, call_id="bbbbbbbbbbbb", files=("d.py",))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 3


def test_a_mixed_log_counts_ids_by_id_and_history_by_the_old_key(home):
    """One pre-id fan-out and one post-id call in the same second: the
    id-bearing call counts once for itself and does not dedup against the
    id-less one (they are different calls), and the id-less fan-out still
    collapses to one."""
    log = home / ".delfin" / "audit.log"
    now = time.time()
    _fanout(log, ts=now - 600, files=("old.py", "old2.py"))
    _fanout(log, ts=now - 600, call_id="cccccccccccc", files=("new.py",))
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 2


# ---------------------------------------------------------------------------
# The writer half: the product's audit gate stamps the id
# ---------------------------------------------------------------------------

def _gate_two_patch_calls(monkeypatch, tmp_path):
    """Drive the real ``_DocToolExecutor._audit_call`` for two successful
    apply_patch calls into a temporary home, with the audit clock held on
    one second (the collision the defect needs)."""
    from pathlib import Path
    from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor
    home = tmp_path / "gate-home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setattr(Path, "home", lambda: home)
    one_second = audit_log._now().replace(microsecond=0)
    monkeypatch.setattr(audit_log, "_now", lambda: one_second)
    ws = tmp_path / "ws"
    ws.mkdir()
    perms = KitToolPermissions(workspace=ws, mode="default")
    perms.task_session_id = "s-gate"
    ex = _DocToolExecutor()
    ex._audit_call("apply_patch", {}, perms,
                   '{"ok": true, "files_touched": ["a.py", "b.py"]}')
    ex._audit_call("apply_patch", {}, perms,
                   '{"ok": true, "files_touched": ["c.py"]}')
    return home


def test_the_gate_stamps_one_id_per_call_and_the_report_counts_two(
        monkeypatch, tmp_path):
    """Two calls through the product writer in the same second: the three
    records carry two ids (one per call, shared by that call's files), and
    friction_report counts two calls. On the base the gate writes no id, the
    records share (session, second, mode, decision), and the count is 1."""
    import json as _json
    now = time.time()
    home = _gate_two_patch_calls(monkeypatch, tmp_path)
    recs = [_json.loads(line) for line in
            (home / ".delfin" / "audit.log").read_text().splitlines()
            if '"apply_patch"' in line]
    assert len(recs) == 3
    assert len({r["ts"] for r in recs}) == 1, "the premise: one second"
    ids = [r.get("call_id") for r in recs]
    assert ids[0] and ids[0] == ids[1] and ids[2] and ids[2] != ids[0], ids
    got = friction_report.collect(since_s=now - 3600, home=home)
    assert _calls(got) == 2
