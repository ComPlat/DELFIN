"""Whether a process may write an audit log, and what a record's key id says.

Measured defect (archived weeks W46-W50): a process under
``state_paths.RedirectedUserState(keep=KEPT_BY_A_LIVE_RUN)`` kept the real
audit log (``audit_log._default_log_path``) but redirected
``trust_store.store_dir`` to a scratch store, so ``append`` signed the
account's log with a scratch key -- 1,870 benchmark records, every one
reported ``mac`` by ``verify``, with the hash chain itself intact.

The key. One place holds it: ``trust_store.derived_key("audit_log")`` of
the store the process resolves (``trust_store.store_dir``). The writer
signs with it and the reader checks with it (``create=False``: the reader
creates nothing). Neither ever looks for a key beside the log: a key file
next to a log is something anyone who can write the directory can put
there.

The refusal. A process whose store is redirected away from the account's
store (``trust_store.home_store_dir``) does not write into a log inside the
account's state tree (``~/.delfin``): the key it holds is not the account's,
and reading the account's key past the redirect would undo the redirect.
The rule is decided from paths alone, before any key is opened.

The key id. A signed record carries ``kid`` (``trust_store.key_id``) inside
the signed bytes. On a record whose signature fails, the ``kid`` is the
tamperer's to write, so it never changes the problem kind (``mac``); the
note names it as an unchecked hint (for example: the account key was
replaced since the record was written).
"""
from __future__ import annotations

import errno
import os
from pathlib import Path
from typing import Optional

from delfin.common.paths import is_within

from . import trust_store


def _real(path: Path) -> str:
    return os.path.realpath(str(path))


def _unresolvable(path: Path) -> bool:
    """True when ``path`` cannot be resolved: a NUL byte or a link loop.

    ``resolve(strict=True)`` raises RuntimeError (3.10-3.12) or OSError
    ELOOP (3.13) on a loop; a path that merely does not exist yet (a log
    about to be created) is not unresolvable.
    """
    try:
        Path(path).resolve(strict=True)
    except FileNotFoundError:
        return False
    except RuntimeError:
        return True
    except OSError as exc:
        return exc.errno == errno.ELOOP
    except ValueError:
        return True
    return False


def _inside(path: Path, root: Path) -> bool:
    # Inside means REFUSE here, so the one check's safe answer (False for
    # what it cannot answer) is the unsafe one: an unresolvable log path
    # (a link loop, a NUL byte) counts as inside and the write is refused,
    # as the realpath reading did before. Every other path goes through
    # the one check in delfin.common.paths.
    if _unresolvable(path):
        return True
    return is_within(path, root)


def refusal_note(log_path: Path) -> Optional[str]:
    """Why a write to ``log_path`` must be refused, or None to write.

    Refused when the process's trust store is not the account's store and
    the log lies inside the account's state tree. Paths only: no key file
    is opened and nothing is created.
    """
    home_store = trust_store.home_store_dir()
    if _real(trust_store.store_dir()) == _real(home_store):
        return None
    if not _inside(Path(log_path), home_store.parent):
        return None
    return (f"{log_path}: this process's trust store is redirected "
            f"({trust_store.store_dir()}), and the log belongs to the "
            "account's store; the record is not written, because only the "
            "account key may sign this log.")


def reader_key(purpose: str) -> Optional[bytes]:
    """The key ``verify`` checks records, anchors and checkpoints with: the
    process's own, read-only (``create=False``: no key, no directory is
    made). None when there is none (agent session, refused store)."""
    try:
        return trust_store.derived_key(purpose, create=False)
    except Exception:  # fail-closed: verify then says the signatures were not checked
        return None


def stamp_kid(rec: dict, key: Optional[bytes]) -> None:
    """Stamp ``kid`` (which key signs the record); none when unsigned, so a
    caller's own ``kid`` field never rides on an unsigned record."""
    rec.pop("kid", None)
    if key is not None:
        rec["kid"] = trust_store.key_id(key)


def mac_problem_note(rec: dict, key: Optional[bytes]) -> str:
    """The detail line of a ``mac`` problem: the kind is always ``mac``."""
    note = ("the signature does not match: the record was changed by a "
            "process without the account key")
    kid = rec.get("kid")
    if kid and key is not None and kid != trust_store.key_id(key):
        note += (f"; the record names key {str(kid)[:16]}, this store holds "
                 f"{trust_store.key_id(key)} (the name is not checked: a "
                 "changed record can carry any name)")
    return note
