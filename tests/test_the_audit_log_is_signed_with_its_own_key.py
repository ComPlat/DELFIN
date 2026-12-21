"""The audit log is signed only with the key of the store that owns it.

Input: a "real" home of the test's own, with its audit log and its trust
store; a scratch home entered with ``state_paths.KEPT_BY_A_LIVE_RUN``, which
is what a benchmark attempt and ``DELFIN_SCRATCH_STATE`` use. Output: one
log appended before, during and after that redirect, and ``audit_log.verify``
on it.

Semantics (measured 2026-12-14): the keep-list kept the REAL audit log --
the bench counts its denials from it after the attempt -- and did not keep
the trust store, so the append inside the redirect signed the real log with
a freshly created SCRATCH key. ``verify`` read every one of those records as
``mac``; on the user's machine the archived weeks W46-W50 carry 1,970 of
them, with the hash chain itself intact.

The three records here are the same defect in miniature:

* the one before the redirect and the one after it are signed with the real
  store's key;
* the one inside it either is too (the redirect keeps the log's store with
  the log) or is refused outright -- what must never happen is a record
  signed by another key.

The last two tests are the reader: a record whose ``kid`` names another key
is reported as ``foreign_key`` ("signed with another key"), and a record
whose bytes were edited stays ``mac`` -- the control that says the new kind
did not swallow the old one. The record is not ground truth: a log may not
be re-signed, so the archived weeks are documented in docs/SECURITY_MODEL.md
rather than rewritten.
"""
from __future__ import annotations

import json
from pathlib import Path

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
    was signed by the store the redirect created -- the real log's own store
    held no key and the append created one in the scratch home.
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
        # a mode that forbids it, a home that was unmounted. The redirected
        # store (the process's own) does hold a key -- the pair that once
        # produced the foreign signatures.
        trust_store.derived_key("audit_log", create=True)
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
        rec.pop("kid", None)               # the signature appends its own
        rec.pop("mac", None)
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


def test_an_unsigned_anchor_and_checkpoint_are_refused(own_home, monkeypatch):
    """No key: ``write_anchor``/``write_checkpoint`` return False and write
    nothing. Red on the base: the module they moved to does not exist there.
    """
    from delfin.agent import audit_anchor as AA
    log = own_home / ".delfin" / "audit.log"
    monkeypatch.setattr(trust_store, "mac", lambda *a, **k: "")
    assert AA.write_anchor(log, "0" * 64, 10) is False
    assert AA.write_checkpoint(log, "0" * 64, 10) is False
    other = own_home / ".delfin" / "trust_store"
    assert trust_store.read_record(AA.anchor_name(log), store=other) is None
    assert trust_store.read_record(AA.checkpoint_name(log),
                                   store=other) is None


def test_foreign_key_would_sign_only_when_the_process_store_has_the_key(
        own_home, monkeypatch):
    """A log in this process's store is never 'foreign'; an unreadable store
    is fail-closed (True). Red on the base: no such module there."""
    from delfin.agent import audit_anchor as AA
    log = own_home / ".delfin" / "audit.log"
    assert AA.foreign_key_would_sign(log) is False
    monkeypatch.setattr(trust_store, "store_for_log",
                        lambda path: own_home / "another" / "trust_store")

    def _boom(*a, **k):
        raise RuntimeError("unreadable")

    monkeypatch.setattr(trust_store, "derived_key", _boom)
    assert AA.foreign_key_would_sign(log) is True


def test_an_existing_log_in_the_own_store_mints_the_key_on_append(
        own_home):
    """``create=None`` on a log that already exists: in this process's own
    store a key is still minted. Red on the base: its ``_audit_key`` takes
    no path."""
    state = own_home / ".delfin"
    log = state / "audit.log"
    log.write_text("", encoding="utf-8")
    key = AL._audit_key(log, create=None)
    assert key, "an existing log in the own store must get its key minted"
    assert (state / "trust_store" / trust_store.KEY_FILE).exists()
    trust_store.forget_cached_keys()


def test_write_record_reaches_a_named_store(own_home):
    """``write_record(..., store=...)`` writes into THAT store and reads back.
    Red on the base: ``write_record`` takes no store argument there."""
    other = own_home / "other_store"
    assert trust_store.write_record("probe.json", {"a": 1},
                                    store=other) is True
    assert trust_store.read_record("probe.json", store=other) == {"a": 1}


def test_the_reexported_public_names_are_star_importable(own_home):
    """``from ... import *`` still yields ``store_for_log`` on audit_anchor
    and ``write_record`` on trust_store. Red on the base: no audit_anchor."""
    from delfin.agent import audit_anchor as AA
    ns_anchor: dict = {}
    exec("from delfin.agent.audit_anchor import *", ns_anchor)
    assert "store_for_log" in ns_anchor
    assert ns_anchor["store_for_log"] is AA.store_for_log
    ns_store: dict = {}
    exec("from delfin.agent.trust_store import *", ns_store)
    assert "write_record" in ns_store
    assert ns_store["write_record"] is trust_store.write_record


def test_a_kid_out_of_its_signed_place_is_a_mac_problem(own_home):
    """Red on the base: there is no kid to displace, so the check does not exist.

    ``kid`` must be the field directly before ``mac``: anything else is a
    line rewritten after it was signed. Whether the reader called this
    ``foreign_key`` or ``mac``, the record must not verify -- and it must
    say the kid is not where the signature put it.
    """
    _append("echo one")
    log = own_home / ".delfin" / "audit.log"
    raw = log.read_bytes().rstrip(b"\n")
    rec = json.loads(raw)
    kid = rec.pop("kid")
    mac = rec.pop("mac")
    body = json.dumps({"kid": kid, **rec}, ensure_ascii=False)
    line = (body[:-1] + f', "mac": "{mac}"}}').encode()
    log.write_bytes(line + b"\n")
    AL._write_head(log, AL._line_hash(line), len(line) + 1)

    report = AL.verify(log)
    assert not report["ok"]
    kinds = [(p["line"], p["kind"]) for p in report["problems"]]
    assert (1, "mac") in kinds, kinds
    assert any("kid is not in its signed place" in p.get("detail", "")
               for p in report["problems"]), report["problems"]


def test_a_payload_kid_does_not_become_a_second_kid_field(own_home):
    """Red on the base: no kid exists there for the record to be signed with.

    The signature owns the ``kid`` field; a caller's payload that carries one
    must not leave two in the line (json.loads would keep the last, and the
    reader would check a field the signature did not cover).
    """
    rec = AL.make_record(tool="bash", decision="auto", command="echo one")
    rec["kid"] = "0" * 16
    AL.append(rec)
    raw = (own_home / ".delfin" / "audit.log").read_bytes().rstrip(b"\n")
    assert raw.count(b'"kid"') == 1, raw
    parsed = json.loads(raw)
    assert parsed["kid"] == trust_store.key_id(
        trust_store.derived_key("audit_log", create=False))
    assert AL.verify(own_home / ".delfin" / "audit.log")["ok"] is True


def test_verify_does_not_raise_when_the_logs_store_lookup_fails(own_home,
                                                                monkeypatch):
    """Red on the base: ``store_for_log`` does not exist there to fail.

    On the branch the key comes from the log's own store; a lookup that
    raises must be reported as 'signatures not checked', never escape a
    reader whose contract is 'Never raises'.
    """
    _append("echo one")

    def _boom(path):
        raise ValueError("the store resolution failed")

    monkeypatch.setattr(trust_store, "store_for_log", _boom)
    report = AL.verify(own_home / ".delfin" / "audit.log")
    assert isinstance(report, dict)
    assert any("signatures were not checked" in n
               for n in report.get("notes", [])), report


def test_a_log_under_the_delfin_home_uses_that_homes_store(tmp_path):
    """Red on the base: ``store_for_log`` does not exist there.

    The lab log sits at ``<home>/.delfin/lab/audit.log``. It belongs to the
    same store as the home log, not to the process's own resolver.
    """
    home_log = tmp_path / ".delfin" / "audit.log"
    lab_log = tmp_path / ".delfin" / "lab" / "audit.log"
    assert trust_store.store_for_log(home_log) == (
        tmp_path / ".delfin" / trust_store.STORE_NAME)
    assert trust_store.store_for_log(lab_log) == (
        tmp_path / ".delfin" / trust_store.STORE_NAME)


def test_the_module_docstring_names_the_logs_own_key():
    """Red on the base: its docstring still names the process's derived_key."""
    doc = AL.__doc__ or ""
    assert "store_for_log" in doc, doc
    assert "kid" in doc, doc


def test_the_key_module_is_in_the_guarded_zone_and_the_census():
    """Red on the base: the module does not exist there.

    ``audit_anchor`` owns the key decision split out of ``audit_log``, so it
    is a guard: the protected zone and the fail-open census must both name
    it, or a silent broad handler added to it goes uncounted.
    """
    from delfin.agent import auto_guard

    assert auto_guard.protected_reason("delfin/agent/audit_anchor.py")
    assert "audit_anchor" in auto_guard._GUARD_MODULES
    pin = json.loads((Path(__file__).resolve().parent / "fixtures"
                      / "fail_open_census.json").read_text(encoding="utf-8"))
    assert "delfin/agent/audit_anchor.py" in pin["modules"]
