"""Where a workspace root's trash, undo store and overlay layers live.

The one definition of these paths; ``unrestorable``, ``overlay_workspace``,
``shell_changes``, ``irreversible`` and the cages in ``api_client`` import
it. Input: a workspace root R. Output, under R's state directory
S = ``state_paths.workspace_state_dir(R)``
(``~/.delfin/workspace_state/<name>-<sha16>/``), outside R unless a
session root contains ``~/.delfin`` itself (:func:`exposed`):

* ``S/trash/<UTC date>[.N]/`` -- the day folders the trash refusal
  (``unrestorable``) tells the agent to move a file into. A command may
  write only the day folders that are empty when it starts
  (:func:`writable`, :func:`drop_dir`); see below.
* ``S/undo/<UTC date>/cmd-<id>/`` -- the originals a command replaced
  (the undo store, ``overlay_workspace``).
* ``S/layers/<id>/{u,w}`` -- a running command's overlay layers.

Decisions, each with the reason:

* Outside the root. DELFIN's runtime state does not belong in a
  repository: inside R the trash was an untracked directory of the
  worktree, needed an entry in ``.git/info/exclude`` and a ``.gitignore``
  of its own to stay out of ``git add -A``, and a repository a command
  deleted lay in the undo store as a second repository inside the first.
* Store and layers are siblings of the trash, not children. The writable
  directory (``S/trash``) then holds nothing that must stay read-only, so
  no cage has to carve a read-only subtree out of a writable one --
  which Landlock cannot do. Bubblewrap and Seatbelt still name the store
  read-only (:func:`cage_binds`, :func:`denied`).
* A session with a root that contains the state root (a granted
  ``~/.delfin``; such a root is accepted, sessions that administer the
  agent's own state work in it). Every S then lies in a directory the
  command may write. Refusing such a root was rejected for that reason.
  Instead (:func:`exposed`): the whole state root is bound read-only in
  every bubblewrap cage and denied in the Seatbelt profile, no trash is
  offered or counted to a root in that session (the refusal then names
  another name beside the file), and such a root is never overlaid.
  Under Landlock alone, which cannot take a subtree back out of a
  granted directory, store and layers are then guarded only by the
  file-tool gate and the reading of the command's text.
* No link is followed. S and S/trash are used only when neither is a
  symbolic link and S/trash resolves to where it is expected
  (:func:`_sound`); the in-workspace trash is only ever reached through
  directory descriptors opened ``O_NOFOLLOW`` component by component
  (:func:`open_dir`), because a command can plant links there.
* The trash takes, it does not give back. It holds exactly the files
  nothing else could restore, and it lies outside the overlay, so a
  deletion there would be neither journalled nor undoable. A cage
  therefore gets, as writable, only the day folders that are EMPTY when
  the command starts; ``S/trash`` itself and every folder that holds
  something stay read-only (bubblewrap binds "/" read-only, Landlock and
  Seatbelt are not granted them). The refusal names an empty folder,
  making the next one (``<day>.1``, ``<day>.2``, ...) once the last is
  used: a command adds to the trash and can neither delete, replace nor
  truncate what an earlier command put there. Rejected: overlaying the
  trash like a root -- that journals only where an overlay runs
  (foreground bypass over bubblewrap), leaves background commands and
  the other cages with a trash they can empty, and needs the undo to map
  a trash path back to its root. Not covered, said rather than implied:
  two commands running at once that were both given the same empty
  folder; what one adds, the other can still remove.
* One filesystem. The overlay apply and the undo are renames, so S must
  be on R's filesystem; ``overlay_workspace`` checks it per root and
  leaves a root on another filesystem to the change journal and the
  trash refusal, with the reason said. The move into a day folder is a
  plain ``mv`` and works across filesystems.

The in-workspace location used before (``R/.delfin-trash`` with ``.undo``
and ``.layers`` beneath, :data:`LEGACY`) is never written again. What it
holds is not moved: journal records name the originals by absolute path,
so they stay where an undo finds them, stay read-only to every command
and tool (:func:`protected`, :func:`is_protected`), and age out under
the retention they were stored with (``unrestorable.prepare_trash``),
after which the empty directory is removed.
"""

from __future__ import annotations

import contextlib
import errno
import os
import re
import stat
from datetime import datetime, timezone
from pathlib import Path

from delfin.common.paths import is_within, is_within_or_unknown, resolve_links

from . import state_paths as _sp

TRASH = "trash"
UNDO = "undo"
LAYERS = "layers"
#: The trash directory inside a root, as written before the state moved
#: out of the workspace, and its two protected subdirectories.
LEGACY = ".delfin-trash"
LEGACY_STORES = (".undo", ".layers")


def _state(root) -> str:
    """S of ``root``: the resolved state root and, beneath it, the key of
    ``state_paths.workspace_state_dir``. Resolved, because a home or a
    ``~/.delfin`` that is a symbolic link (cluster homes) is legitimate
    and a cage binds by real path; the key itself is not resolved, so a
    link in ITS place is seen (:func:`_sound`) instead of followed."""
    return os.path.join(os.path.realpath(str(_sp.workspace_state_root())),
                        _sp.workspace_state_dir(root).name)


def trash_dir(root) -> str:
    return os.path.join(_state(root), TRASH)


def undo_dir(root) -> str:
    return os.path.join(_state(root), UNDO)


def layers_dir(root) -> str:
    return os.path.join(_state(root), LAYERS)


def today() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d")


def day_dir(root) -> Path:
    """Today's day folder of ``root``'s trash (not made)."""
    return Path(trash_dir(root)) / today()


def make(root) -> None:
    """The three directories of ``root``, private to the user. A state
    directory, or one of the three, that is a symbolic link or resolves
    elsewhere is refused: originals would be moved wherever it points."""
    state = _state(root)
    for d in (state, trash_dir(root), undo_dir(root), layers_dir(root)):
        if os.path.islink(d):
            raise OSError(errno.ELOOP, f"{d} is a symbolic link")
        _sp.ensure_dir_strict(d)
    if not _sound(root):
        raise OSError(errno.ELOOP, f"{state} does not resolve to itself")


def _sound(root) -> bool:
    """S and S/trash of ``root`` are no symbolic links, and S/trash
    resolves to ``<state root>/<key>/trash`` and nowhere else."""
    state, trash = _state(root), trash_dir(root)
    want = os.path.join(os.path.realpath(str(_sp.workspace_state_root())),
                        os.path.basename(state), TRASH)
    return (not os.path.islink(state) and not os.path.islink(trash)
            and os.path.realpath(trash) == want)


#: A directory opened for reading, never through a symbolic link.
DIR_FLAGS = (os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_NONBLOCK
             | getattr(os, "O_CLOEXEC", 0))


def open_dir(name, dir_fd=None) -> int:
    """A descriptor of the directory ``name`` (beneath ``dir_fd``);
    OSError when it is a symbolic link, missing or no directory."""
    return os.open(name, DIR_FLAGS, dir_fd=dir_fd)


@contextlib.contextmanager
def legacy_fds(root, *names):
    """Descriptors of ``root``, its in-workspace trash and then each of
    ``names`` beneath that, every one opened without following a link;
    OSError when one cannot be. Closed on exit."""
    with contextlib.ExitStack() as stack:
        fds = []
        for name in (os.path.realpath(str(root)), LEGACY, *names):
            fd = open_dir(name, fds[-1] if fds else None)
            stack.callback(os.close, fd)
            fds.append(fd)
        yield fds


def make_day(parent: str, name: str) -> str:
    """The directory ``name`` in ``parent``, made, and its path. Never
    through a link: made with mkdir beneath a descriptor of ``parent``
    and looked at with lstat; OSError where the name is taken by
    something that is no directory."""
    fd = open_dir(parent)
    try:
        with contextlib.suppress(FileExistsError):
            os.mkdir(name, 0o700, dir_fd=fd)
        if stat.S_ISDIR(os.stat(name, dir_fd=fd,
                                follow_symlinks=False).st_mode):
            return os.path.join(parent, name)
    finally:
        os.close(fd)
    raise OSError(errno.ELOOP, f"{parent}/{name} is not a directory")


#: A day folder's name: a UTC day, or a later folder of that day.
DAY_NAME = re.compile(r"\d{4}-\d{2}-\d{2}(\.\d+)?\Z")
#: How many folders one day may get (one per refusal that found the last
#: one used).
MAX_DAY_FOLDERS = 1000


def _empty_dir(name: str, dir_fd: int) -> bool:
    """``name`` beneath ``dir_fd`` is a directory, no link, and empty."""
    try:
        fd = open_dir(name, dir_fd)
    except OSError:
        return False
    try:
        return not os.listdir(fd)
    finally:
        os.close(fd)


def drop_dir(root) -> str:
    """The folder of ``root``'s trash a file may be moved into now, made:
    the first of ``<today>``, ``<today>.1``, ... that is an empty
    directory, the next free name where none is. What sits under one of
    these names without being a directory (a link, a file) is unlinked,
    never followed: the names at the top of the trash are DELFIN's own.
    OSError when the trash or the folder cannot be made."""
    make(root)
    trash = trash_dir(root)
    fd = open_dir(trash)
    try:
        for n in range(MAX_DAY_FOLDERS):
            name = today() if not n else f"{today()}.{n}"
            try:
                kind = os.stat(name, dir_fd=fd, follow_symlinks=False).st_mode
            except FileNotFoundError:
                kind = None
            if kind is not None and not stat.S_ISDIR(kind):
                os.unlink(name, dir_fd=fd)
                kind = None
            if kind is None:
                os.mkdir(name, 0o700, dir_fd=fd)
                return os.path.join(trash, name)
            if _empty_dir(name, fd):
                return os.path.join(trash, name)
    finally:
        os.close(fd)
    raise OSError(errno.ENOSPC, f"{trash} has no free folder left for today")


def drops(root) -> list[str]:
    """The day folders of ``root``'s trash that are empty directories
    now (none is made): what a command starting now may write. [] where
    the trash is not :func:`_sound` or cannot be read."""
    trash = trash_dir(root)
    try:
        if not _sound(root):
            return []
        fd = open_dir(trash)
    except OSError:
        return []
    try:
        return [os.path.join(trash, name) for name in sorted(os.listdir(fd))
                if DAY_NAME.match(name) and _empty_dir(name, fd)]
    finally:
        os.close(fd)


def remove_at(name: str, dir_fd: int) -> None:
    """Remove ``name`` beneath the open directory ``dir_fd``, whatever it
    is, without following a link at any depth: a link, a file, a FIFO is
    unlinked; a directory is walked by descriptor (``O_NOFOLLOW``) and
    removed. A directory that cannot be entered (the mode-000 entries the
    kernel leaves in an overlay work directory) is made accessible first,
    through a descriptor of the directory itself, never by its name.
    OSError when something could not be removed."""
    st = os.stat(name, dir_fd=dir_fd, follow_symlinks=False)
    if not stat.S_ISDIR(st.st_mode):
        os.unlink(name, dir_fd=dir_fd)
        return
    try:
        fd = open_dir(name, dir_fd)
    except PermissionError:
        _unlock(name, dir_fd)
        fd = open_dir(name, dir_fd)
    try:
        if stat.S_IMODE(os.fstat(fd).st_mode) & 0o700 != 0o700:
            os.fchmod(fd, 0o700)
        for child in os.listdir(fd):
            remove_at(child, fd)
    finally:
        os.close(fd)
    os.rmdir(name, dir_fd=dir_fd)


def _unlock(name: str, dir_fd: int) -> None:
    """Mode 0700 for the directory ``name`` beneath ``dir_fd`` that
    cannot be opened for reading: through an ``O_PATH`` descriptor of it
    (Linux; the kernel's work entries exist only there), so a link put
    under the name is not what gets the mode."""
    flag = getattr(os, "O_PATH", None)
    if flag is None:
        raise PermissionError(errno.EACCES, f"{name} cannot be entered")
    fd = os.open(name, flag | os.O_NOFOLLOW, dir_fd=dir_fd)
    try:
        if stat.S_ISDIR(os.fstat(fd).st_mode):
            os.chmod(f"/proc/self/fd/{fd}", 0o700)
    finally:
        os.close(fd)


def legacy_dir(root) -> str:
    return os.path.join(str(root), LEGACY)


def protected(root) -> list[str]:
    """The undo store and the layers of ``root``, and those of the
    in-workspace trash it may still hold: read-only in every cage,
    refused to every file tool."""
    return [undo_dir(root), layers_dir(root),
            *(os.path.join(legacy_dir(root), s) for s in LEGACY_STORES)]


def _kind(path) -> str:
    """``trash``, ``undo`` or ``layers`` for a path in some workspace's
    state directory, the same for the in-workspace trash, else "".

    Inside refuses here (:func:`is_protected` refuses a write): a path
    whose place cannot be told (a link loop, a component past PATH_MAX)
    may lie in an undo store, so it reads as one."""
    text = os.path.realpath(str(path))
    state = str(_sp.workspace_state_root())
    if is_within_or_unknown(str(path) or ".", state, include_root=False):
        try:
            parts = resolve_links(str(path) or ".").relative_to(
                resolve_links(state)).parts
        except (OSError, RuntimeError, ValueError):
            return UNDO
        if len(parts) > 1 and parts[1] in (TRASH, UNDO, LAYERS):
            return parts[1]
    parts = Path(text).parts
    for i, name in enumerate(parts):
        if name == LEGACY:
            nxt = parts[i + 1] if i + 1 < len(parts) else ""
            return (UNDO if nxt == LEGACY_STORES[0]
                    else LAYERS if nxt == LEGACY_STORES[1] else TRASH)
    return ""


def in_trash(path) -> bool:
    """``path`` lies in a trash, an undo store or the layers."""
    return bool(_kind(path))


def is_protected(path) -> bool:
    """``path`` lies in an undo store or in the layers."""
    return _kind(path) in (UNDO, LAYERS)


def _roots(perms) -> list[str]:
    """The session's roots, resolved; of a permission object without a
    root list, its workspace (as the cages read it)."""
    try:
        roots = perms.all_workspace_roots()
    except (AttributeError, TypeError):
        roots = [getattr(perms, "workspace", ".")]
    return [str(Path(r).resolve()) for r in roots]


def exposed(perms) -> str:
    """The state root when one of the session's roots contains it, is it
    or lies in it (every S is then inside a directory the command may
    write), else "". Inside refuses (the trash grants go): a root or a
    state root whose place cannot be told may hold the other."""
    state = str(_sp.workspace_state_root())
    base = os.path.realpath(state)
    for r in _roots(perms):
        if is_within_or_unknown(state, r) or is_within_or_unknown(r, state):
            return base
    return ""


def writable(perms) -> list[str]:
    """What a cage lets a command write besides the roots: the day
    folders of each root's trash that are empty now (:func:`drops`).
    Nothing that already holds a file, and not the trash directory
    itself. None where the state root is :func:`exposed`; never raises."""
    try:
        if exposed(perms):
            return []
        return [d for r in _roots(perms) for d in drops(r)]
    except Exception:
        return []            # fail closed: nothing beyond the roots


def drop_roots(perms) -> list[Path]:
    """:func:`writable` as the permission checks read it: the folders
    counted to a root for WRITING. Never raises."""
    return [Path(d) for d in writable(perms)]


def of(perms) -> list[Path]:
    """The trash directory (the day folders, not the store) of each of
    the session's roots, resolved, made or not. The permission checks
    count it to the root it belongs to for READING (a file is copied
    back out of it like out of a workspace directory); for writing only
    :func:`drop_roots` counts. Only a trash
    that is :func:`_sound`, and none where the state root is
    :func:`exposed`: a link there would make its target a root. Never
    raises."""
    try:
        if exposed(perms):
            return []
        return [Path(os.path.realpath(trash_dir(r))) for r in _roots(perms)
                if _sound(r)]
    except Exception:
        return []            # fail closed: no directory counts as a trash


def is_own_trash(path, perms) -> bool:
    """``path`` is, or lies in, the trash of one of the session's roots."""
    try:
        text = os.path.expanduser(str(path))
        return any(is_within(text, t) for t in of(perms))
    except Exception:
        return False


def cage_binds(perms) -> list[str]:
    """bwrap options binding each root's undo store and layers read-only,
    where they exist, and the whole state root where it is
    :func:`exposed`. An error is the caller's: a cage that could not name
    the store is not built without it."""
    base = exposed(perms)
    out: list[str] = ["--ro-bind-try", base, base] if base else []
    for r in _roots(perms):
        for p in protected(r):
            if os.path.isdir(p) and not os.path.islink(p) and \
                    not os.path.islink(os.path.dirname(p)):
                out += ["--ro-bind-try", p, p]
    return out


def denied(perms) -> list[str]:
    """What a Seatbelt profile denies writes to: each root's undo store
    and layers, made or not yet, and the state root where it is
    :func:`exposed`. An error is the caller's, as for the binds."""
    base = exposed(perms)
    return ([base] if base else []) + [p for r in _roots(perms)
                                       for p in protected(r)]


def store_refusal(path) -> str:
    """What a write tool is told about a path in a store or the layers."""
    return ("error: the undo store and the overlay layers hold what "
            "undo_changes restores from; no tool writes there "
            f"({path}). To take a change back, call undo_changes. To put "
            "a file aside, move it into the trash's day folder with the "
            "shell (the refusal of a deletion names it).")


__all__ = ["TRASH", "UNDO", "LAYERS", "LEGACY", "LEGACY_STORES", "trash_dir",
           "undo_dir", "layers_dir", "day_dir", "today", "make",
           "legacy_dir", "protected", "is_protected", "in_trash", "of", "is_own_trash", "writable",
           "cage_binds", "denied", "exposed", "open_dir", "legacy_fds",
           "make_day", "remove_at", "drop_dir", "drops", "drop_roots",
           "DAY_NAME", "DIR_FLAGS", "store_refusal"]
