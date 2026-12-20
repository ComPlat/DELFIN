"""One place decides where an audit record is written and how it is signed.

The rule (FOUNDATION 2026-12-14): a writer that does not hold the account
key of the log it is writing never writes into that log -- the record goes
to its own log beside its own trust store, or the append is refused.

Measured defect (archived weeks W46-W50): a process under
``state_paths.RedirectedUserState(keep=KEPT_BY_A_LIVE_RUN)`` kept the real
audit log (``_default_log_path``) but redirected ``trust_store.store_dir``
to a scratch store, so ``append`` signed the real log with a scratch key --
1,870 benchmark records plus ~7 pytest-leak records per run, every one
reported ``mac`` by ``verify``, with the hash chain itself intact.

The decision lives here, not in the callers: ``signing_key`` answers "which
key signs this log" -- the key of the store that OWNS the log, the one
beside it -- ``own_store`` names that store, and ``refusal_note`` says why
an append must be refused when the process holds a different store than the
log's own.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from . import trust_store


def own_store(log_path: Path) -> Path:
    """The trust store that owns ``log_path``: the one beside it."""
    return log_path.parent / "trust_store"


def signing_key(log_path: Path, purpose: str) -> Optional[bytes]:
    """The key that signs records for ``log_path``, or None.

    None means "the writer does not hold this log's key": the caller
    refuses the append (``refusal_note``) rather than writing a foreign-
    signed or unsigned record into a log it cannot prove it owns.
    """
    store = trust_store.store_for_log(log_path)
    if store != own_store(log_path):
        # The process holds a store that is not the log's own: a redirect
        # moved it while the log stayed real. Any key it holds belongs to
        # another store -- signing this log with it is the archived defect.
        return None
    # The log's own store: the redirect moved the process's store, never
    # the log's own, so the key is derived from the store beside the log.
    # key_for_store already fail-closes its documented failure modes
    # (unreadable store, agent session) by returning None -- the caller
    # refuses; anything else raising here is a bug and propagates loudly,
    # never disguised as "no key".
    return trust_store.key_for_store(own_store(log_path), purpose)


def _process_key(purpose: str) -> Optional[bytes]:
    """The key of the store the process resolves (anchors, checkpoints).

    derived_key returns None for its documented failures (no account key,
    agent session); anything raising is a bug and propagates -- never
    silenced into an answer.
    """
    return trust_store.derived_key(purpose, create=False)


def stamp_kid(rec: dict, key: Optional[bytes]) -> None:
    """Stamp which key signed the record: ``kid`` for the reader."""
    rec["kid"] = trust_store.key_id(key)


def security_events_record(path: Path, note: str) -> None:
    """One blocked ``audit_write_failed`` event per (path, reason)."""
    from . import security_events
    security_events.record_once((str(path), "refused"),
                                "audit_write_failed", "audit", note,
                                blocked=True)


def refused(path: Path) -> Optional[str]:
    """The refusal note for ``path``, recorded as a blocked event."""
    note = refusal_note(path)
    if note:
        security_events_record(path, note)
    return note


def verify_keys(path: Path, purpose: str) -> "tuple[Optional[bytes], Optional[bytes]]":
    """The reader's two keys, one rule each (audit_ownership decides):

    ``key`` checks the anchor and the checkpoint, which the writer
    signed with the store it resolved; ``rec_key`` -- the LOG's own
    store's key -- checks record macs and ``kid``: a redirect moved
    the process's store, never the log's own.
    """
    key = _process_key(purpose)
    rec_key = signing_key(path, purpose)
    return key, rec_key


def mac_problem_kind(rec: dict, key: Optional[bytes]) -> str:
    """``foreign_key`` when the record names another key, else ``mac``.

    ``kid`` is what tells "signed with another key" apart from "the bytes
    were changed": a redirect signed the account log with a scratch key and
    the reader could only say the tag did not match. A record carrying
    another key's id -- the shape the archived weeks W46-W50 hold -- is
    named as foreign, not tampered; the person reads what to do.
    """
    if rec.get("kid") and key is not None and rec["kid"] != trust_store.key_id(key):
        return "foreign_key"
    return "mac"


def mac_problem_note(rec: dict, key: Optional[bytes]) -> str:
    """The detail line for a signature mismatch, named by ``mac_problem_kind``."""
    if rec.get("kid") and key is not None and rec["kid"] != trust_store.key_id(key):
        return ("signed with another key: the record was written by a "
                "process that did not hold this log's key")
    return ("the signature does not match: the record was changed by a "
            "process without the account key")


def refusal_note(log_path: Path) -> Optional[str]:
    """Why ``append`` must refuse ``log_path``, or None to write.

    Refusal (not an unsigned write) when the store the process resolves is
    not the log's own: a redirected state kept the real log and moved the
    trust store -- exactly the pair that signed the archived weeks with a
    foreign key. Nothing is written: not a foreign-signed record, and not
    an unsigned one either, because the writer cannot prove it holds the
    key of the log it is writing.
    """
    if trust_store.store_for_log(log_path) != own_store(log_path):
        return (f"{log_path}: the trust store beside this log could not "
                "be reached while the process holds another store; the "
                "record is not written, because it could not be signed "
                "with the log's own key.")
    return None
