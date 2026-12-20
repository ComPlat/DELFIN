"""The audit log is signed only with the key of the store that owns it.

Input: a "real" home of the test's own, with its audit log and its trust
store; a scratch home entered with ``state_paths.KEPT_BY_A_LIVE_RUN``, which
is what a benchmark attempt and ``DELFIN_SCRATCH_STATE`` use. Output: one
log appended before, during and after that redirect, ``audit_log.verify``
on it, and the refusal when the log's own store cannot be read.

Semantics (measured 2026-12-14): the keep-list kept the REAL audit log --
the bench counts its denials from it after the attempt -- and did not keep
the trust store, so the append inside the redirect signed the real log with
a freshly created SCRATCH key. ``verify`` read every one of those records
as ``mac``; on the user's machine the archived weeks W46-W50 carry 1,970 of
them, with the hash chain itself intact.

The rule (FOUNDATION 2026-12-14): a writer that does not hold the account
key of the log it is writing never writes into that log -- the record goes
to its own log beside its own trust store, or the append is refused. One
place decides: ``audit_log`` itself, through ``trust_store.store_for_log``
(the store that owns a log path) and ``trust_store.key_id`` (which key a
record was signed with).

The last two tests are the reader: a record whose ``kid`` names another key
is reported as ``foreign_key`` ("signed with another key"), and a record
whose bytes were edited stays ``mac`` -- the control that says the new kind
did not swallow the old one. The record is not ground truth: a log may not
be re-signed, so the archived weeks are documented rather than rewritten.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import audit_log as AL
from delfin.agent import security_events
from delfin.agent import state_paths
from delfin.agent import trust_store

MARKER = "DELFIN_AGENT_SESSION"


@pytest.fixture(autouse=True)
def own_home(tmp_path, monkeypatch):
    """A home of our own: its log, its store, nothing of anybody's."""
    monkeypatch.delenv(MARKER, raising=False)
    root = tmp_path / "real"
    state = root / ".delfin"
    state.mkdir(parents=True)
    monkeypatch.setattr(AL, "_default_log_path", lambda: state / "audit.log")
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: state / "trust_store")
    trust_store.forget_cached_keys()
    security_events.clear()
    yield root
    trust_store.forget_cached_keys()
    security_events.clear()


def _append(command: str) -> None:
    AL.append(AL.make_record(tool="bash", decision="auto", command=command))


def _records(own_home):
    path = own_home / ".delfin" / "audit.log"
    return [json.loads(raw) for raw in
            path.read_bytes().rstrip(b"\n").split(b"\n")]


def test_a_kept_log_is_signed_with_its_own_key_through_a_redirect(tmp_path,
                                                                  own_home):
    """The defect: the middle record was signed with the scratch key.

    Red on the base: ``verify`` reports the record appended inside the
    redirect with kind ``mac`` ("the signature does not match"), because it
    was signed by the store the redirect created -- the real log's own
    store held no key and the append created one in the scratch home.
    """
    _append("echo before")
    scratch = tmp_path / "scratch"
    with state_paths.RedirectedUserState(scratch,
                                         keep=state_paths.KEPT_BY_A_LIVE_RUN):
        _append("echo during")
    _append("echo after")

    log = own_home / ".delfin" / "audit.log"
    report = AL.verify(log)
    assert report["ok"], [
        (p["line"], p["kind"], p["detail"]) for p in report["problems"]]
    # And the record really is the one written inside the redirect: the
    # refusal path would leave two records, which is also not ok -- it is a
    # record that vanished.
    assert report["records"] == 3, report
    assert [r.get("command") for r in _records(own_home)] == [
        "echo before", "echo during", "echo after"]


def test_every_record_of_a_kept_log_names_the_same_key(own_home, tmp_path):
    """All three records carry one ``kid``: the log's own key signed them."""
    _append("echo before")
    with state_paths.RedirectedUserState(tmp_path / "scratch",
                                         keep=state_paths.KEPT_BY_A_LIVE_RUN):
        _append("echo during")
    _append("echo after")
    kids = {r.get("kid") for r in _records(own_home)}
    assert len(kids) == 1 and None not in kids, kids
    assert trust_store.key_id(
        trust_store.derived_key("audit_log", create=False)) in kids


def test_a_refusal_is_recorded_when_no_key_of_the_log_is_reachable(own_home,
                                                                  tmp_path,
                                                                  monkeypatch):
    """A log whose own store cannot be reached is not signed by another key.

    The device: the log's own store is made unreadable while the process's
    store (the redirected one) still holds a key -- the exact pair that
    produced the 1,970 records. The append is refused, nothing is written
    under a foreign key, and the refusal is a blocked ``audit_write_failed``
    event rather than silence.
    """
    _append("echo before")
    real_store = own_home / ".delfin" / "trust_store"

    with state_paths.RedirectedUserState(tmp_path / "scratch",
                                         keep=state_paths.KEPT_BY_A_LIVE_RUN):
        # The kept log, but its store cannot be read: a cage that hides it,
        # a mode that forbids it, a home that was unmounted.
        monkeypatch.setattr(trust_store, "store_for_log",
                            lambda path: tmp_path / "unreachable" / "store")
        _append("echo during")

    assert [r.get("command") for r in _records(own_home)] == ["echo before"]
    kinds = [e.kind for e in security_events.recent(50)]
    assert "audit_write_failed" in kinds, kinds
    # The real log is untouched: still one record, still intact.
    assert AL.verify(own_home / ".delfin" / "audit.log")["ok"] is True
    assert real_store.exists()


def _sign_with_a_foreign_key(log, commands_seen):
    """Rewrite ``log`` signed by a store of its own: the shape of a record a
    redirect wrote before this change, without touching the real store."""
    outer, tag = [], None
    prev = AL.GENESIS
    for i, raw in enumerate(log.read_bytes().rstrip(b"\n").split(b"\n")):
        rec = json.loads(raw)
        rec["prev"] = prev
        rec["kid"] = "0" * 16              # not this log's key
        body = json.dumps(rec, ensure_ascii=False)
        tag = "0" * 64
        line = (body[:-1] + f', "kid": "{"0" * 16}", "mac": "{tag}"}}')
        encoded = line.encode()
        outer.append(encoded)
        prev = AL._line_hash(encoded)
        commands_seen.append(rec.get("command"))
    data = b"\n".join(outer) + b"\n"
    log.write_bytes(data)
    AL._write_head(log, prev, len(data))


def test_a_record_signed_with_another_key_is_a_foreign_key(own_home):
    """Red on the base: the same record is reported there as ``mac``.

    ``kid`` is what tells the two apart: a record signed by a DIFFERENT key
    (the shape a redirect used to produce) is ``foreign_key`` -- "signed with
    another key" -- and one whose bytes were changed is still ``mac``. Both
    keep the log not ok; the difference is what the person is told to do.
    """
    _append("echo one")
    log = own_home / ".delfin" / "audit.log"
    seen = []
    _sign_with_a_foreign_key(log, seen)

    report = AL.verify(log)
    assert not report["ok"]
    kinds = [(p["line"], p["kind"]) for p in report["problems"]]
    assert (1, "foreign_key") in kinds, kinds


def test_an_edited_record_is_still_a_mac_problem(own_home):
    """Control: the new kind did not swallow the old one.

    Passes on both trees: the record is edited in place, under THIS log's
    own key, and the tag no longer matches -- ``mac``, never ``foreign_key``.
    """
    _append("echo one")
    _append("echo two")
    log = own_home / ".delfin" / "audit.log"
    data = log.read_bytes()
    assert b"echo two" in data
    log.write_bytes(data.replace(b"echo two", b"echo TWO"))
    report = AL.verify(log)
    assert not report["ok"]
    kinds = [(p["line"], p["kind"]) for p in report["problems"]]
    assert (2, "mac") in kinds, kinds
    assert not any(k == "foreign_key" for _, k in kinds), kinds


def test_signing_key_refuses_a_store_that_is_not_the_logs_own(own_home,
                                                              monkeypatch):
    """Red on the base: ``signing_key`` answers the ownership question itself.

    The mutant drops the own-store check and returns a key from anywhere;
    this test kills it: when the process resolves a store that is not the
    log's own, ``signing_key`` returns None -- no key of another store ever
    signs this log. The control (the log's own store) returns a real key
    on both trees.
    """
    from delfin.agent import audit_ownership as AO

    log = own_home / ".delfin" / "audit.log"
    # Control: the log's own store yields a key on either tree.
    assert AO.signing_key(log, "audit_log") is not None
    # The defect pair: the process holds another store than the log's own.
    monkeypatch.setattr(trust_store, "store_for_log",
                        lambda path: own_home / "elsewhere")
    assert AO.signing_key(log, "audit_log") is None
