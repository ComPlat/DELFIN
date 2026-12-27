"""Reading and writing a JSON state file so a damaged one is not replaced.

Input: a path, and for a write the object to store. Output: the parsed
object, or for a write nothing; a damaged file is moved aside and its
new location returned.

The problem this exists for was measured on 2026-11-17 in two stores
independently. Each had one read that answered two different questions
with the same value:

    except (FileNotFoundError, json.JSONDecodeError):
        return {}          # "absent" and "unreadable" are not the same

A reader may conflate them -- a damaged store must not stop the agent
when its value can come from somewhere else. A WRITER may not: it
builds the new file from that empty answer and the old contents are
gone. Measured in ``memory_store``: two remembered facts, a file
truncated the way a full disk or a kill mid-write truncates it, one
``save_memory`` call, and the two facts were gone with no copy
anywhere. ``credentials`` lost two API keys the same way.

So the read here distinguishes the two cases and the caller chooses,
and the write never lands on top of something it could not read.

Rejected alternatives:

* A writer that simply refuses on a damaged file. The person then has no
  way forward that does not involve a terminal and a text editor, which
  a standing rule of this project rules out.
* Keeping one ``.bak`` slot. The second damage overwrites the evidence of
  the first, which is how a neighbouring store in this codebase loses the
  original. The quarantine name carries the date and is reserved with
  O_EXCL.
* Repairing the file's contents (salvaging the parsable prefix). A
  truncated JSON prefix is not a document, and guessing where a record
  ended invents data. The bytes are kept untouched for a person or a
  later tool to look at.
"""

from __future__ import annotations

import datetime as _dt
import json
import logging
import os
import tempfile
from pathlib import Path
from typing import Any, Callable


class StateFileUnreadable(OSError):
    """The file exists but cannot be parsed, so a writer must not replace it."""


def read_json(path: str | Path, *, default: Any = None,
              strict: bool = False) -> Any:
    """The parsed file, or *default* where it is absent or unreadable.

    ``strict`` raises :class:`StateFileUnreadable` instead of returning
    *default* for a file that exists but cannot be read or parsed. An
    absent file is NOT an error in either mode: nothing was ever stored,
    so there is nothing to lose by writing.
    """
    p = Path(path)
    if not p.exists():
        return default
    try:
        text = p.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        # Bytes that are not UTF-8 are as unreadable as a file that cannot
        # be opened: a caller that catches StateFileUnreadable must not be
        # crashed by a different exception for the same damage.
        if strict:
            raise StateFileUnreadable(
                f"{p} cannot be read ({exc.__class__.__name__})") from None
        return default
    try:
        return json.loads(text)
    except RecursionError:
        # Nesting deeper than the parser's recursion limit: valid JSON in
        # principle, unreadable in practice, and no state this package writes.
        if strict:
            raise StateFileUnreadable(f"{p} is nested too deeply to read") \
                from None
        return default
    except json.JSONDecodeError as exc:
        if strict:
            raise StateFileUnreadable(f"{p} is not readable JSON: {exc}") \
                from None
        return default


def quarantine(path: str | Path) -> Path | None:
    """Move a file aside, keeping its bytes and its mode; return where.

    None when there was nothing to move. A rename, so the contents are
    never rewritten and the mode travels with the file -- whatever is in
    it stays as readable, or as private, as it was.

    The destination is reserved with O_EXCL before the rename because
    ``os.replace`` overwrites its destination without a word: two
    corruptions inside one second would otherwise leave only the second
    rescue, which is the single-slot loss the dated name exists to avoid.
    """
    p = Path(path)
    if not p.exists():
        return None
    stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    for n in range(100):
        suffix = f".unreadable-{stamp}" + (f"-{n}" if n else "")
        aside = p.with_name(p.name + suffix)
        try:
            fd = os.open(aside, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        except FileExistsError:
            continue
        except OSError:
            return None
        os.close(fd)
        try:
            os.replace(p, aside)
        except OSError:
            try:
                aside.unlink()
            except OSError:
                pass
            return None
        return aside
    return None


def read_json_for_write(path: str | Path, *, default: Any = None,
                        valid: Callable[[Any], bool] | None = None,
                        ) -> tuple[Any, Path | None]:
    """What to modify, and where a damaged file was moved to.

    One place decides what a writer does about a damaged file, so several
    writers of one store cannot drift apart on it.

    *valid*, when given, says whether a parsed document has the shape the
    writer stores. A document that parses but fails it (a list where an
    object belongs, ``{"servers": []}``) is damage the parser cannot see:
    building the next file from *default* would overwrite it just the
    same, so it is moved aside like a file that does not parse. An absent
    file is still not damage: there is nothing to move aside.
    """
    try:
        data = read_json(path, default=default, strict=True)
    except StateFileUnreadable:
        return default, quarantine(path)
    if valid is not None and not valid(data):
        return default, quarantine(path)
    return data, None


def write_json_atomic(path: str | Path, data: Any, *,
                      mode: int = 0o600, indent: int = 2,
                      default: Any = None, sort_keys: bool = False,
                      newline: bool = False, fsync_dir: bool = False,
                      chmod_after: int | None = None,
                      preserve_mode: bool = False,
                      mode_best_effort: bool = False,
                      require_existing: bool = False,
                      ensure_ascii: bool = False) -> bool:
    """Write *data* as JSON so the file is never seen half-written.

    A temporary file in the same directory, then a rename: a reader
    either sees the previous file or the new one. The plain
    ``path.write_text`` this replaces truncates first, so a crash or a
    full disk between the truncation and the last byte leaves exactly
    the damaged file the rest of this module is about.

    *mode* is applied to the temporary file before any content is
    written, so a store holding secrets is never briefly world-readable.
    *default* is passed through to ``json.dumps`` for values JSON cannot
    represent (e.g. ``datetime`` objects); ``str`` is the usual choice.

    The rest exists so that the writers copied around this package can
    move here without changing what they write:

    * *sort_keys*, *indent* and *newline* reproduce a caller's exact
      serialisation (a store that always ended its file with a newline
      keeps ending it with one). ``newline`` is off by default because
      that is what the three writers already on this helper wrote; a
      caller migrating in from ``json.dump`` plus ``write("\\n")`` asks
      for it explicitly rather than silently changing its file;
    * *chmod_after* is the mode a caller tightens the DESTINATION to once
      the rename has happened, for a caller that worried about an
      ``os.replace`` landing on a file some other process created with a
      wider mode; ``None`` (the default) means the temporary file's mode
      is the only mode the write sets, which is what ``os.replace``
      inherits;
    * *ensure_ascii* is ``json.dumps``' own flag: a writer that used
      ``json.dump`` with its default (True) keeps writing ``\\u00e4`` for
      ``ä``, so a reader that decodes with the locale still reads the file
      (13 of the migrated writers, review of #1114);
    * *fsync_dir* makes the rename itself durable, for a caller whose
      readers are on another host sharing the home directory;
    * *preserve_mode*, *mode_best_effort* and *require_existing* are
      passed through to ``write_bytes_atomic``: a restored file keeps its
      permission bits, a caller whose mode is only belt-and-braces over
      what ``mkstemp`` already set survives a filesystem that refuses
      chmod, and a renewed record is left dropped when another process
      dropped it while this one was being written.

    The temporary name is unique per call (``mkstemp``) and it is removed
    if the write fails. The fixed ``<name>.tmp`` this used before is not:
    two writers of the same store in one process -- a dashboard thread
    and a watchdog, say -- took the same name, so one of them raised
    ``FileExistsError`` or renamed the other's half-written file into
    place. The ``write_json_atomic`` this was measured against left that
    window open; every copy it replaces already used ``mkstemp``.
    """
    payload = (json.dumps(data, indent=indent, ensure_ascii=ensure_ascii,
                          default=default, sort_keys=sort_keys)
               + ("\n" if newline else "")).encode("utf-8")
    return write_bytes_atomic(path, payload, mode=mode, fsync_dir=fsync_dir,
                              chmod_after=chmod_after,
                              preserve_mode=preserve_mode,
                              mode_best_effort=mode_best_effort,
                              require_existing=require_existing)


#: Highest mode a NEW file gets from ``write_bytes_atomic``: owner rwx,
#: group and world read/execute; never group/world write, never
#: setuid/setgid/sticky.
_NEW_FILE_MODE_CAP = 0o755

#: Highest mode a PRESERVED destination mode is copied as: everything but
#: world write and setuid/setgid/sticky.
_PRESERVED_MODE_CAP = 0o775


def _cap_preserved_mode(path: Path, mode: int) -> int:
    """*mode* without the bits ``_PRESERVED_MODE_CAP`` excludes; a bit that
    is logged with both modes (not the path: callers pass credential files)."""
    capped = mode & _PRESERVED_MODE_CAP
    if capped != mode:
        logging.getLogger(__name__).warning(
            "a file with mode %o was rewritten as %o (world write and "
            "setuid/setgid/sticky are not carried over)", mode, capped)
    return capped


def write_bytes_atomic(path: str | Path, payload: bytes, *,
                       mode: int = 0o600, fsync_dir: bool = False,
                       chmod_after: int | None = None,
                       preserve_mode: bool = False,
                       mode_best_effort: bool = False,
                       require_existing: bool = False) -> bool:
    """Write *payload* so a reader sees the old file or the new one, never
    a part: a temporary file in the same directory (``mkstemp``, unique per
    call), then ``os.replace``. This is the keeper of that mechanism --
    the writers that used to hand-roll it here and in the dashboard call
    this. Two helpers keep their own shape on purpose and are not
    renamings of this one: ``state_paths.write_text_atomic`` writes text
    under the state root, and ``spreadsheet_view.write_text_atomic``
    shares the name but takes a ``newline`` argument for spreadsheet
    files; both are separate mechanisms the duplication audit recorded.

    *preserve_mode* copies the DESTINATION's current permission bits onto
    the temporary file before the rename, so a caller restoring a user
    file does not silently turn it 0600; a destination that does not
    exist yet keeps *mode*. *require_existing* renames only while the
    destination still exists: a caller renewing a record another process
    may have dropped in the meantime must leave it dropped, and gets
    False instead of a file it never meant to create. *mode_best_effort*
    tolerates a chmod that raises: for a caller whose mode duplicates what
    ``mkstemp`` already set at creation, a filesystem that refuses chmod
    must still get its record, while for the default the chmod staying
    fatal is what guarantees the store is never briefly left wider.

    Both modes are capped before the chmod. A *mode* for a new file loses
    any group or world write bit and the setuid/setgid/sticky bits
    (``_NEW_FILE_MODE_CAP``): the callers pass 0600, or 0644 for result
    files and workspace files other users of a shared directory read, and
    none of them may hand out write access. A preserved mode keeps the
    owner, group and read bits -- group write included, which a shared
    group project directory relies on -- but not world write and not
    setuid/setgid/sticky (``_PRESERVED_MODE_CAP``): a rewrite by the agent
    must not recreate a file anyone on the host can change, and a bit
    dropped that way is logged, not dropped silently. No caller loses
    read access through either cap.
    The return is True
    when the rename happened, False when *require_existing* skipped it.
    """
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    keep_mode: int | None = None
    if preserve_mode:
        try:
            keep_mode = _cap_preserved_mode(p, os.stat(p).st_mode & 0o7777)
        except OSError:
            keep_mode = None
    fd, tmp_name = tempfile.mkstemp(prefix=f".{p.name}.", suffix=".tmp",
                                    dir=str(p.parent))
    tmp = Path(tmp_name)
    try:
        if keep_mode is not None:
            try:
                os.chmod(tmp, keep_mode)
            except OSError:
                pass
        elif mode_best_effort:
            try:
                os.chmod(tmp, mode & _NEW_FILE_MODE_CAP)
            except OSError:
                pass
        else:
            os.chmod(tmp, mode & _NEW_FILE_MODE_CAP)
        view = memoryview(payload)
        while view:
            written = os.write(fd, view)
            view = view[written:]
        os.fsync(fd)
    except BaseException:
        os.close(fd)
        _unlink_quietly(tmp)
        raise
    os.close(fd)
    try:
        if require_existing and not p.exists():
            _unlink_quietly(tmp)
            return False
        os.replace(tmp, p)
    except BaseException:
        _unlink_quietly(tmp)
        raise
    if chmod_after is not None:
        try:
            os.chmod(p, chmod_after)
        except OSError:
            pass
    if fsync_dir:
        _fsync_dir(p.parent)
    return True


def copytree_atomic(src: str | Path, dst: str | Path) -> None:
    """Copy the directory *src* to *dst* so *dst* appears whole or not at
    all: the copy is staged in a sibling temp directory and renamed into
    place. A failed copy leaves no partial *dst* and never touches *src*;
    symlinks are copied as links. *dst* must not exist."""
    import shutil
    d = Path(dst)
    d.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{d.name}.", suffix=".tmp",
                                  dir=str(d.parent)))
    try:
        stage.rmdir()               # copytree creates it
        shutil.copytree(src, stage, symlinks=True)
        os.replace(stage, d)
    except BaseException:
        shutil.rmtree(stage, ignore_errors=True)
        raise


def _unlink_quietly(path: Path) -> None:
    """Remove *path*, never raising: it is a temp file on a failure path."""
    try:
        path.unlink()
    except OSError:
        pass


def _fsync_dir(directory: Path) -> None:
    """Make a rename inside *directory* durable where the OS allows it.

    Opening a directory read-only and fsyncing it is POSIX but not
    universal (Windows raises ``PermissionError``); a directory that
    cannot be synced still holds the rename, it is only not yet guaranteed
    to survive a power loss, so this never raises.
    """
    try:
        fd = os.open(str(directory), os.O_RDONLY)
    except OSError:
        return
    try:
        os.fsync(fd)
    except OSError:
        pass
    finally:
        os.close(fd)
