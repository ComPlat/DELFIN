"""The audit log's end markers: the anchor and the checkpoints, signed.

Input: the path of an audit log, the hash and size its chain ends at.
Output: a signed record in the trust store that OWNNS that log
(``trust_store.store_for_log``), or the answer that the store holds none.

Split out of ``audit_log`` for one reason and kept in one place for another:
the log's own store must sign the log's records, its anchor and its
checkpoints, so that one rule decides the key (``store_for_log``) rather
than three call sites each asking the process's store. Measured 2026-12-14:
a benchmark attempt kept the real log and redirected the store, so every
record it appended to the real log was signed with the scratch key, and
``audit verify`` has read the archived weeks W46-W50 as 1,970 ``mac``
problems ever since, with the hash chain intact.

Both records answer two things, never one: ``(record, "")`` is "the store
holds none" (a legacy log, or one written before the markers existed) and
``(None, why)`` is "the marker exists but cannot be used". A checker that
read the second as the first reported a cut log as intact.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
from typing import Optional

#: The trust_store purpose of the record, anchor and checkpoint signatures.
PURPOSE = "audit_log"


def _store(path: Path) -> Path:
    """The store that owns ``path`` -- never the process's own."""
    from . import trust_store
    return trust_store.store_for_log(path)


def anchor_name(path: Path) -> str:
    """The store's record name for ``path``'s anchor."""
    try:
        real = os.path.realpath(str(path))
    except Exception:
        real = str(path)
    digest = hashlib.sha256(real.encode("utf-8", "surrogateescape"))
    return f"audit-anchor-{digest.hexdigest()[:24]}.json"


def anchor_bytes(path: Path, last: str, size: int) -> bytes:
    """The bytes the anchor's signature covers."""
    return "\0".join((os.path.realpath(str(path)), str(last),
                      str(int(size)))).encode("utf-8", "surrogateescape")


def write_anchor(path: Path, last: str, size: int) -> bool:
    """Record in the log's own store where ``path`` ends now. Needs the key."""
    from . import trust_store
    tag = trust_store.mac(PURPOSE, anchor_bytes(path, last, size),
                          store=_store(path))
    if not tag:
        return False
    return trust_store.write_record(anchor_name(path), {
        "path": os.path.realpath(str(path)), "last": last,
        "size": int(size), "mac": tag}, store=_store(path))


def read_anchor(path: Path) -> "tuple[Optional[dict], str]":
    """The log's own store's anchor record for ``path``, and why it could
    not be read ("" when it could, never a raise)."""
    from .state_file import StateFileUnreadable
    try:
        from . import trust_store
        return trust_store.read_record(anchor_name(path), strict=True,
                                       store=_store(path)), ""
    except StateFileUnreadable as exc:
        return None, str(exc)     # the record path and the reason, no data
    except Exception as exc:
        return None, type(exc).__name__


def checkpoint_name(path: Path) -> str:
    """The store's checkpoint record for ``path``.

    A different record from the anchor, not a second field in it: the anchor
    is rewritten on EVERY append (it says where the chain ends now), and a
    checkpoint is a point the reader may start from later. Keeping it beside
    the anchor rather than in the log keeps it out of the bytes it vouches
    for -- a checkpoint inside the log would move the very offsets it names.
    """
    return anchor_name(path).replace("audit-anchor-", "audit-checkpoint-", 1)


def checkpoint_bytes(path: Path, last: str, size: int) -> bytes:
    """The bytes a checkpoint's signature covers."""
    return "\0".join(("checkpoint", os.path.realpath(str(path)), str(last),
                      str(int(size)))).encode("utf-8", "surrogateescape")


def write_checkpoint(path: Path, last: str, size: int) -> bool:
    """Record in the log's own store a point ``verify(bounded=True)`` may
    start from. Needs the key; False when there is none (the log is then
    still written, and a start falls back to the full scan).

    Refused -- not written unverified -- when the key is missing, for the
    reason the anchor is: an unsigned checkpoint is an attacker's to write,
    and a reader that trusted one would verify nothing at all.
    """
    from . import trust_store
    tag = trust_store.mac(PURPOSE, checkpoint_bytes(path, last, size),
                          store=_store(path))
    if not tag:
        return False
    return trust_store.write_record(checkpoint_name(path), {
        "path": os.path.realpath(str(path)), "last": last,
        "size": int(size), "mac": tag}, store=_store(path))


def read_checkpoint(path: Path) -> "tuple[Optional[dict], str]":
    """The log's own store's checkpoint for ``path``, and why it could not
    be read.

    Same two answers as :func:`read_anchor`, and for the same reason:
    ``(None, "")`` is "this log carries no checkpoint" (a log written before
    checkpoints existed, or by a process without the key) and
    ``(None, "<why>")`` is "the checkpoint exists but could not be used".
    A caller must not treat the second as the first: it is the difference
    between "verify everything" and "verify everything because the cheap
    path is broken, and say so".
    """
    from .state_file import StateFileUnreadable
    try:
        from . import trust_store
        return trust_store.read_record(checkpoint_name(path), strict=True,
                                       store=_store(path)), ""
    except StateFileUnreadable as exc:
        return None, str(exc)
    except Exception as exc:
        return None, type(exc).__name__


def checkpointed_at(path: Path) -> int:
    """The size the last checkpoint covers, or 0 when there is none yet.

    Read per append rather than cached in the process: two processes append
    to one log, and each must see the other's checkpoint or both write one.
    The read is a few hundred bytes; :func:`write_anchor` beside it already
    rewrites a record on every append, so this is the cheap half.
    """
    record, _why = read_checkpoint(path)
    try:
        return int(record.get("size") or 0) if record else 0
    except (TypeError, ValueError):
        return 0


# -- signing a record ---------------------------------------------------------

class NoKeyForLog(Exception):
    """An append that would have to borrow ANOTHER store's key to sign a log.

    Raised by the writer and caught by ``audit_log.append``, which records one
    ``audit_write_failed`` event and writes the record to no log -- never to
    that log under a foreign key (see :func:`foreign_key_would_sign`).
    """


def key_id(key: Optional[bytes]) -> str:
    """The short fingerprint (``kid``) of a derived key; "" without one."""
    from . import trust_store
    return trust_store.key_id(key)


def sign_line(line: str, key: Optional[bytes], kid: str = "") -> str:
    """``line`` (one JSON object) signed: ``kid`` inside the signed bytes,
    ``mac`` appended last; unchanged without a key.

    ``kid`` names which key signed the record without revealing it, so a
    reader can report a record signed by ANOTHER store's key as
    ``foreign_key`` rather than a tag that merely does not match. It is added
    to the record BEFORE the tag is computed, so the signature covers it: a
    changed kid is a changed line, and the tag says so.

    A record written before ``kid`` existed has neither field and keeps
    verifying exactly as it did -- its tag was computed over the line with no
    kid, which is the same prefix.
    """
    import hashlib
    import hmac
    if key is None or not line.endswith("}"):
        return line
    body = line[:-1] + (f', "kid": "{kid}"' if kid else "") + "}"
    tag = hmac.new(key, body.encode("utf-8"), hashlib.sha256).hexdigest()
    return body[:-1] + f', "mac": "{tag}"}}'


def foreign_key_would_sign(path: Path) -> bool:
    """Whether signing ``path`` meant borrowing the PROCESS's key.

    True exactly when this log's own store holds no key while the process's
    own store does. That pair is the defect: a benchmark attempt or a probe
    kept the real log and redirected the store, so the log had no key of its
    own and the scratch key happened to be at hand. Signing it there is what
    made 1,970 records of the archived weeks W46-W50 unverifiable.

    False when no key exists anywhere (an agent session, a home with no
    store): the record is then written unsigned, which verify reports as
    ``unkeyed`` -- the documented state. A record that is not written at all
    is not an audit record, so that case is never a refusal.
    """
    try:
        from . import trust_store
        if store_for_log(path) == trust_store.store_dir():
            return False        # the log's store IS this process's store
        return bool(trust_store.derived_key(PURPOSE, create=False))
    except Exception:      # fail-closed: an unreadable store is not a licence to borrow a key
        return True


def store_for_log(path: Path) -> Path:
    """:func:`trust_store.store_for_log`, re-exported for callers here."""
    from . import trust_store
    return trust_store.store_for_log(path)


__all__ = ["PURPOSE", "anchor_name", "anchor_bytes", "write_anchor",
           "read_anchor", "checkpoint_name", "checkpoint_bytes",
           "write_checkpoint", "read_checkpoint", "checkpointed_at",
           "NoKeyForLog", "key_id", "sign_line",
           "foreign_key_would_sign", "store_for_log"]
