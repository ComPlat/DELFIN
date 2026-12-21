"""The account's trust store: a key and pins that no agent route reaches.

Input: a purpose name (``session_messages``, ``audit_log``) or a record
name. Output: a 32-byte key derived for that purpose, an HMAC under it,
or a JSON record kept beside the key. Location: ``~/.delfin/trust_store``
(0700), resolved per call (``store_dir``; the suite and a benchmark
attempt redirect it like every user-state sink).

What is kept here:

* ``account.key`` -- 32 bytes from ``secrets``, 0600, created once with
  ``O_CREAT | O_EXCL`` by the first DELFIN process that needs it. Every
  key DELFIN uses is derived from it per purpose
  (``HMAC-SHA256(account key, "delfin:" + purpose)``), so a key that
  leaks for one purpose does not sign for another;
* ``mcp_pins.json`` -- the hash each MCP tool's description had when it
  was first seen (``mcp_client.pin_verdict``);
* ``audit-anchor-*.json`` -- where each audit log ended at its last write
  (``audit_log``).

Who can reach it. It is a protected location on every agent route: the
path deny globs of the file tools and of the bash read scan
(``api_client._DEFAULT_PATH_DENY_GLOBS``, by the name ``trust_store``),
the CLI backend's deny rules, and the cages (``sandbox._HOME_SECRET_DIRS``
and ``sandbox.runtime_masked_dirs``: a bubblewrap tmpfs after the binds, a
Seatbelt hide, a Landlock hide unless a write root contains it). A process
that carries the agent-session marker (``approval_guard.ENV_MARKER``) gets
no key from here and creates none, so DELFIN code an agent's command
imports cannot sign as the account.

A key file is used only when it is a regular file of this account, not a
link, with no group or other permission bits and exactly 32 bytes; any
other file in its place is refused (recorded once per process as
``trust_store_refused``) and the callers fall back to their unkeyed form,
which they report as unverified.

Limits. A same-account process outside every cage that reads the file
directly has the key: the account is outside the boundary
(docs/SECURITY_MODEL.md, "Against whom"). Where no isolation holds, the
protection is the read gates, the same level as the approval-code
directory. Deleting the key makes every earlier signature unverifiable;
a new key is created at the next use and the earlier records then read
as not verified.

Rejected: the OS keyring (not present on most cluster nodes, and a
keyring item is readable by the same interpreter without a prompt on
macOS); a key per purpose in separate files (more files to protect, same
boundary); a key in the environment (every child process inherits it).
Cost: one ``open``/``read`` of 32 bytes per process and purpose (cached),
one HMAC-SHA256 per signed or verified item (about 1 us for 300 bytes).
"""

from __future__ import annotations

import hashlib
import hmac
import json
import os
import secrets
import stat as _stat
import threading
from pathlib import Path
from typing import Any, Optional

#: The directory name, also the name the path deny globs match.
STORE_NAME = "trust_store"
KEY_FILE = "account.key"
KEY_BYTES = 32

_NOFOLLOW = getattr(os, "O_NOFOLLOW", 0)
_LOCK = threading.Lock()
#: {(key path, purpose): derived key}; keyed by path so a redirected store
#: (a test, a benchmark attempt) never reuses another store's key.
_DERIVED: "dict[tuple[str, str], bytes]" = {}
_REFUSAL_NOTED = False


def home_store_dir() -> Path:
    """``~/.delfin/trust_store``, never redirected: the canonical location
    the cages mask as well."""
    return Path.home() / ".delfin" / STORE_NAME


def store_dir() -> Path:
    """The store directory. Resolved per call (tests move HOME), and a
    user-state resolver (``state_paths.USER_STATE_RESOLVERS``)."""
    return home_store_dir()


def store_for_log(log_path: "Path | str") -> Path:
    """The store that OWNS ``log_path``: the one beside the log's own home.

    Input: the path of an audit log. Output: the store the log is signed
    with -- ``<home>/.delfin/trust_store`` when the log sits anywhere under
    a ``.delfin`` directory (the nearest such ancestor: the lab log at
    ``<home>/.delfin/lab/audit.log`` belongs to the same store), and
    :func:`store_dir` otherwise (a log placed anywhere else, which is a
    caller or a test saying which store it means).

    Why the log's location decides, and not the process's: the store is a
    redirectable user-state resolver, so a benchmark attempt or a probe moved
    its store while KEEPING the real log (``state_paths.KEPT_BY_A_LIVE_RUN``,
    because the bench reads its denials from that log afterwards). The append
    then signed the REAL log with the SCRATCH key, and every later verify
    read the record as ``mac`` -- measured 2026-12-14 on the archived weeks
    W46-W50: 1,970 ``mac`` findings with an intact hash chain. A log's key
    belongs to the log, so signing, the anchor and the checkpoint all follow
    the log's own home; a redirect can no longer pair one log with another
    store's key.
    """
    path = Path(log_path)
    for parent in (path.parent, *path.parent.parents):
        if parent.name == ".delfin":
            return parent / STORE_NAME
    return store_dir()


def ensure_store_dir(store: Optional[Path] = None) -> Optional[Path]:
    """Create the directory 0700 so a cage built now masks it. None when
    it cannot be made or is not a private directory of this account."""
    d = Path(store) if store is not None else store_dir()
    try:
        d.mkdir(parents=True, exist_ok=True, mode=0o700)
        info = os.lstat(d)
        if not _stat.S_ISDIR(info.st_mode) or (
                hasattr(os, "getuid") and info.st_uid != os.getuid()):
            return None
        if _stat.S_IMODE(info.st_mode) != 0o700:
            os.chmod(d, 0o700)
        return d
    except OSError:
        return None


def _inside_agent_session() -> bool:
    try:
        from .approval_guard import inside_agent_session
        return inside_agent_session()
    except Exception:
        return bool(os.environ.get("DELFIN_AGENT_SESSION"))


def _note_refusal(detail: str) -> None:
    global _REFUSAL_NOTED
    if _REFUSAL_NOTED:
        return
    _REFUSAL_NOTED = True
    try:
        from . import security_events
        security_events.record("trust_store_refused", "trust_store",
                               detail[:300], blocked=True)
    except Exception:
        pass


def _read_key(path: Path) -> Optional[bytes]:
    """The key in ``path``, or None (absent). Raises ValueError for a file
    that is there and must not be used."""
    try:
        fd = os.open(str(path), os.O_RDONLY | _NOFOLLOW)
    except FileNotFoundError:
        return None
    except OSError as exc:
        raise ValueError(f"{path} cannot be opened: {exc}") from exc
    try:
        info = os.fstat(fd)
        if (not _stat.S_ISREG(info.st_mode) or info.st_nlink != 1
                or (hasattr(os, "getuid") and info.st_uid != os.getuid())
                or info.st_mode & 0o077):
            raise ValueError(f"{path} is not a private regular file of "
                             "this account")
        data = os.read(fd, KEY_BYTES + 1)
    finally:
        os.close(fd)
    if len(data) != KEY_BYTES:
        raise ValueError(f"{path} does not hold a {KEY_BYTES}-byte key")
    return data


def _create_key(path: Path) -> Optional[bytes]:
    """Write a new key with O_EXCL; the loser of a race reads the winner's."""
    data = secrets.token_bytes(KEY_BYTES)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.partial")
    try:
        fd = os.open(str(tmp), os.O_WRONLY | os.O_CREAT | os.O_EXCL
                     | _NOFOLLOW, 0o600)
    except OSError:
        return None
    try:
        view = memoryview(data)
        while view:
            view = view[os.write(fd, view):]
        os.fsync(fd)
    finally:
        os.close(fd)
    try:
        os.link(str(tmp), str(path))      # fails if a key appeared meanwhile
    except FileExistsError:
        pass
    except OSError:
        try:
            os.unlink(str(tmp))
        except OSError:
            pass
        return None
    try:
        os.unlink(str(tmp))
    except OSError:
        pass
    return _read_key(path)


def account_key(*, create: bool = True,
                store: Optional[Path] = None) -> Optional[bytes]:
    """The account key, or None: inside an agent session, where the store
    cannot be made, or where the file in its place is refused.

    ``store`` names the store to read; without it the process's own
    (:func:`store_dir`). An audit log passes its own (:func:`store_for_log`).
    """
    if _inside_agent_session():
        return None
    d = ensure_store_dir(store) if create else (
        Path(store) if store is not None else store_dir())
    if d is None:
        _note_refusal(f"{store if store is not None else store_dir()} is not "
                      "a private directory of this account; nothing is "
                      "signed with the account key")
        return None
    path = d / KEY_FILE
    try:
        key = _read_key(path)
        if key is None and create:
            key = _create_key(path)
        return key
    except ValueError as exc:
        _note_refusal(f"{exc}; nothing is signed with the account key")
        return None


def derived_key(purpose: str, *, create: bool = True,
                store: Optional[Path] = None) -> Optional[bytes]:
    """The key for ``purpose``, derived from the account key, or None.

    ``store`` names the store; without it the process's own. The cache is
    keyed by the store's key path, so two stores never share a derived key.
    """
    if _inside_agent_session():
        return None
    base_dir = Path(store) if store is not None else store_dir()
    cache = (str(base_dir / KEY_FILE), str(purpose))
    with _LOCK:
        got = _DERIVED.get(cache)
    if got is not None:
        return got
    base = account_key(create=create, store=store)
    if base is None:
        return None
    got = hmac.new(base, b"delfin:" + str(purpose).encode("utf-8"),
                   hashlib.sha256).digest()
    with _LOCK:
        _DERIVED[cache] = got
    return got


def key_id(key: Optional[bytes], *, width: int = 16) -> str:
    """A short fingerprint of a derived key (hex), or "" without one.

    It names WHICH key signed a record without revealing it: SHA-256 is
    one-way, and ``width`` hex characters (64 bits) separate two keys with
    no useful collision for a log. An audit record carries it as ``kid``, so
    a record signed by another store's key is reported as ``foreign_key``
    instead of as a tag mismatch.
    """
    if not key:
        return ""
    return hashlib.sha256(b"delfin:kid:" + key).hexdigest()[:width]


def mac(purpose: str, data: bytes, *, create: bool = True,
        store: Optional[Path] = None) -> str:
    """HMAC-SHA256 of ``data`` under the key for ``purpose`` (hex), or ""
    when there is no key."""
    key = derived_key(purpose, create=create, store=store)
    if key is None:
        return ""
    return hmac.new(key, data, hashlib.sha256).hexdigest()


def check_mac(purpose: str, data: bytes, tag: Any, *,
              key: Optional[bytes] = None,
              store: Optional[Path] = None) -> Optional[bool]:
    """True when ``tag`` is the HMAC of ``data`` for ``purpose``, False when
    it is not, None when there is no key to check it with."""
    if key is None:
        key = derived_key(purpose, create=False, store=store)
    if key is None:
        return None
    want = hmac.new(key, data, hashlib.sha256).hexdigest()
    return hmac.compare_digest(want, str(tag or ""))


def forget_cached_keys() -> None:
    """Drop the derived keys this process holds (tests; a deleted key)."""
    with _LOCK:
        _DERIVED.clear()


# -- records beside the key ---------------------------------------------------

def _record_path(name: str, store: Optional[Path] = None) -> Optional[Path]:
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)[:120]
    if not safe or safe.startswith(".") or safe == KEY_FILE:
        return None
    return (Path(store) if store is not None else store_dir()) / safe


def read_record(name: str, *, strict: bool = False,
                store: Optional[Path] = None) -> Optional[dict]:
    """A JSON record of the store, or None (absent, unreadable, not a
    private regular file of this account, not an object).

    ``strict`` keeps None for "absent" only and raises
    :class:`state_file.StateFileUnreadable` for a record that exists but
    cannot be used -- the same split ``state_file.read_json(strict=True)``
    makes. A checker needs it: measured 2026-12-06, ``audit_log`` read an
    anchor at mode 000, and one holding ``{garbage``, as "no anchor" and
    reported the log intact.
    """
    from .state_file import StateFileUnreadable

    def _unusable(why: str) -> None:
        if strict:
            raise StateFileUnreadable(f"{path.name} {why}")
        return None

    path = _record_path(name, store)
    if path is None:
        return None
    try:
        fd = os.open(str(path), os.O_RDONLY | _NOFOLLOW)
    except FileNotFoundError:
        return None
    except OSError as exc:
        return _unusable(f"cannot be read ({type(exc).__name__})")
    try:
        info = os.fstat(fd)
        if not _stat.S_ISREG(info.st_mode):
            return _unusable("is not a regular file")
        if hasattr(os, "getuid") and info.st_uid != os.getuid():
            return _unusable("is not owned by this account")
        if info.st_mode & 0o077:
            return _unusable("is not private to this account (mode "
                             f"{_stat.S_IMODE(info.st_mode):o})")
        if info.st_size > 8 << 20:
            return _unusable("is larger than a record can be")
        chunks = []
        while True:
            chunk = os.read(fd, 1 << 20)
            if not chunk:
                break
            chunks.append(chunk)
    except StateFileUnreadable:
        raise
    except OSError as exc:
        return _unusable(f"cannot be read ({type(exc).__name__})")
    finally:
        os.close(fd)
    try:
        data = json.loads(b"".join(chunks).decode("utf-8"))
    except ValueError as exc:
        return _unusable(f"is not readable JSON: {exc}")
    if not isinstance(data, dict):
        return _unusable("is not a JSON object")
    return data


def write_record(name: str, data: dict, *,
                 store: Optional[Path] = None) -> bool:
    """Write a JSON record whole (temp file 0600, then rename). Refused
    inside an agent session, like the key. True when written.

    A record that the writer itself could not read is never silently
    replaced. Measured 2026-11-19 (``mcp_client``'s pin writes): a record
    truncated the way a kill mid-write truncates it read as None -- "no
    restriction is recorded" -- and the next write replaced it, retiring
    every previously-pinned hash with no copy anywhere. A damaged target
    is moved aside (kept for the person) and the write refused, so the
    loss is never silent. An absent record is not a refusal: nothing was
    ever stored, so nothing is lost by writing.
    """
    if _inside_agent_session():
        return False
    path = _record_path(name, store)
    if path is None or ensure_store_dir(store) is None:
        return False
    if path.exists():
        try:
            from . import state_file
            state_file.read_json(path, strict=True)
        except ImportError:
            pass
        except state_file.StateFileUnreadable as exc:
            moved = state_file.quarantine(path)
            detail = f"not replaced: {path} is unreadable ({exc})" \
                + (f"; kept aside as {moved.name}" if moved else "")
            _note_refusal(detail)
            return False
    import tempfile
    try:
        fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp",
                                   dir=str(path.parent))
    except OSError:
        return False
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, sort_keys=True)
        os.chmod(tmp, 0o600)
        os.replace(tmp, str(path))
        return True
    except (OSError, TypeError, ValueError):
        try:
            os.unlink(tmp)
        except OSError:
            pass
        return False


__all__ = ["STORE_NAME", "home_store_dir", "store_dir", "store_for_log",
           "ensure_store_dir", "account_key", "derived_key", "key_id",
           "mac", "check_mac", "forget_cached_keys", "read_record",
           "write_record"]
