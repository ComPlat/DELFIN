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


# ---- Mutation proof, round 2: each surviving mutant negates one
# condition; the test naming it fails when that flip happens. ----

def test_refused_records_the_event_and_none_keeps_it_silent(
        own_home, monkeypatch):
    """Kills the mutant at ``audit_ownership`` line 81 (``if note:`` negated).

    Negated, ``refused`` skips ``security_events_record`` when a refusal
    fires -- a refusal with no blocked ``audit_write_failed`` event. The
    assertion is the event's presence with its exact fields, so the flip
    leaves ``kinds`` empty and fails. The control half calls ``refused``
    with the log's own store: no note, and no event -- the negation also
    fires there (an event on every clean call), so both flips fail.
    """
    from delfin.agent import audit_ownership as AO

    log = own_home / ".delfin" / "audit.log"
    # Refusal half: another store, so ``refusal_note`` answers a note.
    monkeypatch.setattr(trust_store, "store_for_log",
                        lambda p: own_home / "elsewhere")
    note = AO.refused(log)
    assert note is not None
    kinds = [e.kind for e in security_events.recent(50)]
    assert kinds == ["audit_write_failed"], kinds
    events = security_events.recent(50)
    assert events[0].blocked is True
    # ``detail`` carries a truncated view of the note, so the assertion is
    # on the stable head of the note (the path) -- present in both.
    assert events[0].detail.startswith(str(log)), (note, events[0].detail)

    # Clean half: the log's own store -- no note, no event at all. The
    # ring is cleared first so the assertion reads only this call's
    # doing: negated, the clean call records an event and fails here.
    monkeypatch.setattr(trust_store, "store_for_log",
                        lambda p: own_home / ".delfin" / "trust_store")
    trust_store.forget_cached_keys()
    security_events.clear()
    assert AO.refused(log) is None
    assert security_events.recent(50) == []


def test_mac_problem_kind_is_not_foreign_without_a_kid_or_key(own_home):
    """Kills the mutant at ``audit_ownership`` line 115 (kid check negated).

    Negated, ``mac_problem_kind`` answers ``foreign_key`` for exactly the
    records that do NOT carry a kid -- and for a record whose kid MATCHES
    the reader's key. Both are ``mac``: the edited-record control asserts
    ``mac`` on both trees, so the flip breaks it. These assert the exact
    answer for each input the negation flips.
    """
    from delfin.agent import audit_ownership as AO

    # No kid at all: not foreign -- there is no key id to compare.
    assert AO.mac_problem_kind({"command": "x"}, b"a-key") == "mac"
    # Empty kid: falsy, same answer.
    assert AO.mac_problem_kind({"command": "x", "kid": ""}, b"a-key") == "mac"
    # No key to compare against: cannot name a foreign key.
    assert AO.mac_problem_kind({"command": "x"}, None) == "mac"


def test_mac_problem_kind_is_mac_when_the_kid_matches_the_key(own_home):
    """Kills the mutant at ``audit_ownership`` line 115, other half.

    Negated, a record signed with THIS log's own key is reported
    ``foreign_key`` -- the opposite of the truth. ``key_id`` derives the
    same ``kid`` the writer stamped, so the exact comparison decides:
    a record whose kid is the reader's own key id is ``mac``.
    """
    from delfin.agent import audit_ownership as AO

    key = trust_store.key_for_store(own_home / ".delfin" / "trust_store",
                                    "audit_log")
    kid = trust_store.key_id(key)
    assert AO.mac_problem_kind({"command": "x", "kid": kid}, key) == "mac"


def test_key_id_none_is_empty_and_a_key_is_its_hash_prefix(own_home):
    """Kills the mutant at ``trust_store`` line 428 (``key is None`` negated).

    Negated, ``key_id(None)`` hashes ``None`` -- a constant kid any record
    can carry instead of naming no key. Asserting BOTH sides of the branch
    kills it: None answers the empty string, and a real key answers the
    16-hex-digit SHA-256 prefix, which None does not produce.
    """
    import hashlib

    assert trust_store.key_id(None) == ""
    key = trust_store.key_for_store(own_home / ".delfin" / "trust_store",
                                    "audit_log")
    kid = trust_store.key_id(key)
    assert len(kid) == 16
    assert kid == hashlib.sha256(key).hexdigest()[:16]


def test_restart_refuses_when_the_log_has_no_key(own_home, monkeypatch):
    """Kills the mutant at ``audit_restart`` line 149 (``is None`` negated).

    Negated, ``restart`` raises when the key EXISTS and writes an unsigned
    restart record when it is None -- an unsigned record is one any process
    of the account can write, the exact defect the guard names. The
    observable: with no reachable key, ``restart`` refuses and the message
    names the trust store (``account key is not available``).
    """
    import pytest

    from delfin.agent import audit_restart as audit_restart

    monkeypatch.setattr(trust_store, "store_for_log",
                        lambda p: own_home / "unreachable-store")
    monkeypatch.setattr(AL, "_default_log_path",
                        lambda: own_home / ".delfin" / "audit.log")
    with pytest.raises(audit_restart.RestartRefused) as exc:
        audit_restart.restart("the chain is broken")
    assert "account key is not available" in str(exc.value)


def test_mac_problem_note_names_the_other_key_when_the_kid_differs():
    """The note names the scratch key: negating the kid comparison in
    mac_problem_note flips a foreign-key record to the tamper note (or
    the tamper note to the foreign note) -- both exact texts are pinned."""
    from delfin.agent import audit_ownership as AO
    key = b"k" * 32
    rec = {"kid": trust_store.key_id(b"another store's key" * 2)}
    assert AO.mac_problem_note(rec, key) == (
        "signed with another key: the record was written by a "
        "process that did not hold this log's key")
    own = {"kid": trust_store.key_id(key)}
    assert AO.mac_problem_note(own, key) == (
        "the signature does not match: the record was changed by a "
        "process without the account key")


def test_mac_problem_note_without_kid_is_the_tamper_note():
    """No kid in the record: the tamper note, never the foreign one --
    the negation makes the empty-kid branch answer the foreign note."""
    from delfin.agent import audit_ownership as AO
    assert AO.mac_problem_note({"kid": None}, b"k" * 32) == (
        "the signature does not match: the record was changed by a "
        "process without the account key")
    assert AO.mac_problem_note({"kid": ""}, b"k" * 32) == (
        "the signature does not match: the record was changed by a "
        "process without the account key")
