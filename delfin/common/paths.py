"""Path utilities for DELFIN."""
from __future__ import annotations

import errno
import os
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Optional, Union

SCRATCH_ENV = "DELFIN_SCRATCH"

# Process-global CWD guard.
#
# ``os.chdir`` mutates the working directory of the WHOLE process, not just the
# calling thread. DELFIN runs OCCUPIER/FoB jobs concurrently in a single-process
# ThreadPoolExecutor, so any thread that ``chdir``s while another thread does
# CWD-relative file I/O can make that I/O land in the wrong directory. This is a
# real defect: it leaked OCCUPIER ``CONTROL.txt`` writes from a sub-folder into
# the main run directory. Every thread that must ``chdir`` has to serialize on
# THIS single re-entrant lock (RLock — nested chdir helpers occur) and hold it
# for the entire chdir → work → restore span. Use ``pushd`` for that.
GLOBAL_CWD_LOCK = threading.RLock()


@contextmanager
def pushd(path: Union[str, Path]) -> Iterator[Path]:
    """Temporarily ``chdir`` into *path*, serialized on :data:`GLOBAL_CWD_LOCK`.

    The process-global lock is held for the whole ``with`` block, so no other
    thread can change the working directory underneath the caller. The previous
    working directory is always restored on exit.
    """
    target = resolve_path(path)
    with GLOBAL_CWD_LOCK:
        prev = os.getcwd()
        os.chdir(target)
        try:
            yield target
        finally:
            try:
                os.chdir(prev)
            except OSError:
                pass


def resolve_path(path: Union[str, Path]) -> Path:
    """Return absolute, user-expanded path without altering unresolved behaviour."""
    candidate = Path(path).expanduser()
    try:
        return candidate.resolve()
    except FileNotFoundError:
        return candidate


#: Symlinks one resolution may follow before it is a loop (Linux MAXSYMLINKS).
_MAX_LINK_HOPS = 40

#: readlink() errors that prove a component is no link: kept lexically.
_NOT_A_LINK = frozenset({errno.EINVAL, errno.ENOENT, errno.ENOTDIR})


def resolve_links(path: Union[str, Path]) -> Path:
    """``Path(path).resolve(strict=False)`` that raises on a symlink loop.

    ``Path.resolve`` raises ``RuntimeError`` on a loop up to Python 3.12;
    from 3.13 it delegates to ``os.path.realpath``, which returns the loop
    lexically, where it sits. A containment check cannot rest on either, so
    the walk is done here, one component at a time: ``..`` pops an already
    resolved prefix, a link is replaced by its target, and more than
    :data:`_MAX_LINK_HOPS` links raise ``OSError(ELOOP)`` -- the same answer
    the kernel gives on an open. A component that is not a link (or does
    not exist) is kept as written, as ``strict=False`` does; one that cannot
    be inspected (``ENAMETOOLONG``, ``EACCES``) raises, because it may be a
    link. A relative path is anchored at the process cwd.
    """
    text = os.fspath(path)  # a NUL byte: os.readlink raises ValueError
    if not os.path.isabs(text):
        text = os.path.join(os.getcwd(), text)
    todo = [c for c in text.split(os.sep) if c][::-1]
    parts: list[str] = []
    hops = 0
    while todo:
        name = todo.pop()
        if name == ".":
            continue
        if name == "..":
            if parts:
                parts.pop()
            continue
        here = os.sep + os.sep.join(parts + [name])
        try:
            target = os.readlink(here)
        except OSError as exc:
            if exc.errno not in _NOT_A_LINK:
                # Cannot be inspected (ENAMETOOLONG past PATH_MAX, EACCES):
                # it may be a link, so no answer -- fail closed.
                raise
            # Not a link (EINVAL), or nothing there: keep it lexically.
            parts.append(name)
            continue
        hops += 1
        if hops > _MAX_LINK_HOPS:
            raise OSError(errno.ELOOP, os.strerror(errno.ELOOP), text)
        if os.path.isabs(target):
            parts = []
        todo.extend([c for c in target.split(os.sep) if c][::-1])
    return Path(os.sep + os.sep.join(parts))


def is_within(path: Union[str, Path], root: Union[str, Path], *,
              include_root: bool = True) -> bool:
    """Whether ``path`` lies inside ``root``, links followed — one check.

    * the root itself counts as inside, unless ``include_root=False`` (a
      write-target gate that must refuse a target AT the workspace root);
    * a question that cannot be answered is answered ``False``: an empty
      path or root (an empty path would resolve to the process cwd), a NUL
      byte, and a symlink loop -- on every Python, because the links are
      followed by :func:`resolve_links`, not by the version-dependent
      ``Path.resolve`` (3.10-3.12 raise on a loop, 3.13+ do not);
    * ``False`` is the safe answer for a gate where inside GRANTS something
      (an exemption, a containment check before a read). A gate where inside
      REFUSES (``audit_ownership``) must treat an unresolvable path itself,
      as inside, before asking here.

    A caller whose relative words mean "relative to the workspace, not the
    cwd" joins them onto the root BEFORE calling, as ``workspace_selfservice``
    and ``read_only_shapes`` do. ``~`` is expanded by the caller.
    """
    if not path or not root:
        return False
    try:
        p = resolve_links(path)
        base = resolve_links(root)
    except (OSError, RuntimeError, ValueError):
        return False
    # One expression, so the containment idiom is the answer itself (the
    # structural test reads this shape as the mechanism living here).
    return include_root if p == base else base in p.parents


def resolved_within(path: Union[str, Path], root: Union[str, Path], *,
                    include_root: bool = True) -> Optional[Path]:
    """``path`` with its links followed when :func:`is_within` grants it,
    else ``None`` -- for a gate that checks a path and then USES it.

    The answer is the path the check judged, resolved once. A gate that
    resolves the candidate again after the check (``Path.resolve``,
    ``os.path.realpath``) asks a second resolver at a later moment, and a
    link the check followed may lead elsewhere by then. The answer holds
    no link of its own, so a later change to one the check followed does
    not move it. ``None`` covers every case :func:`is_within` answers
    ``False``.
    """
    if not path or not root:
        return None
    try:
        p = resolve_links(path)
    except (OSError, RuntimeError, ValueError):
        return None
    return p if is_within(p, root, include_root=include_root) else None


def is_within_or_unknown(path: Union[str, Path], root: Union[str, Path], *,
                         include_root: bool = True) -> bool:
    """:func:`is_within` for a gate where inside REFUSES something.

    The question :func:`is_within` cannot answer (an empty path or root, a
    NUL byte, a symlink loop, a component past PATH_MAX or behind EACCES)
    is answered ``True`` here: a path whose place is unknown may lie inside,
    so the refusal stands.

    The text comparison is case-sensitive, and on a case-insensitive file
    system (macOS APFS by default, Windows NTFS) ``~/.DELFIN`` names the
    same directory as ``~/.delfin`` while it reads outside -- the unsafe
    answer here (``os.path.normcase`` does not fold case on macOS). So a
    path the text puts outside is asked once more by identity: when the
    root's ``(st_dev, st_ino)`` is the path's own or an existing
    ancestor's, it is inside. That holds whatever the file system folds
    (case, Unicode normalisation) and for a bind mount of the root too. A
    component that cannot be inspected answers ``True``.
    """
    if not path or not root:
        return True
    try:
        p = resolve_links(path)
        base = resolve_links(root)
    except (OSError, RuntimeError, ValueError):
        return True
    if is_within(path, root, include_root=include_root):
        return True
    try:
        top = os.stat(base)
    except FileNotFoundError:
        return False  # no root on disk: nothing can alias it
    except OSError:
        return True
    want = (top.st_dev, top.st_ino)
    for i, here in enumerate((p, *p.parents)):
        try:
            st = os.stat(here)
        except (FileNotFoundError, NotADirectoryError):
            continue  # not there (yet): its first existing ancestor decides
        except OSError:
            return True
        if (st.st_dev, st.st_ino) == want:
            return include_root or i > 0
    return False


def get_runtime_dir() -> Path:
    """Return the working directory for DELFIN runs (respects DELFIN_SCRATCH)."""
    env_path = os.getenv(SCRATCH_ENV)
    if env_path:
        candidate = Path(env_path).expanduser()
        candidate.mkdir(parents=True, exist_ok=True)
        try:
            return candidate.resolve()
        except FileNotFoundError:
            return candidate
    return Path.cwd()


def scratch_path(*parts: Union[str, Path], create: bool = False) -> Path:
    """Build a path relative to the runtime directory (scratch-aware)."""
    base = get_runtime_dir()
    if not parts:
        path = base
    else:
        path = base.joinpath(*(Path(p) for p in parts))
    if create:
        path.parent.mkdir(parents=True, exist_ok=True)
    return path


def contained_path(root: Union[str, Path], relative: Union[str, Path]) -> Optional[Path]:
    """``root / relative`` when it stays strictly inside *root*, else ``None``.

    The single containment check for a caller-supplied name or relative path
    that is joined under a fixed directory before a read or a write. Both
    sides are resolved before the comparison, so a ``..`` segment, an
    absolute *relative* (which ``pathlib`` lets replace *root*) and a
    symlink inside *root* that points elsewhere are all refused. An
    absolute path that does lie inside *root* is accepted. *root* itself is
    not "inside". A path that cannot be resolved (an embedded NUL byte, a
    symlink loop) counts as outside.

    The unresolved join is returned, so a caller that displays the path or
    compares it with other paths under *root* sees the spelling it chose.
    """
    text = str(relative) if relative is not None else ""
    if not text.strip():
        return None
    base = Path(root)
    candidate = base / text
    try:
        top = resolve_links(base)
        resolved = resolve_links(candidate)
    except (OSError, RuntimeError, ValueError):
        return None
    if resolved == top or top not in resolved.parents:
        return None
    return candidate


def ensure_relative_link(src: Union[str, Path], dest: Union[str, Path]) -> bool:
    """Create a relative symlink (or hardlink fallback) at dest pointing to src.

    Returns True if dest already exists or the link was created successfully.
    """
    src_path = Path(src)
    dest_path = Path(dest)

    if dest_path.exists() or dest_path.is_symlink():
        return True
    if not src_path.exists():
        return False

    try:
        rel = os.path.relpath(src_path, start=dest_path.parent)
        dest_path.symlink_to(rel)
        return True
    except OSError:
        pass

    try:
        os.link(src_path, dest_path)
        return True
    except OSError:
        return False

__all__ = [
    "SCRATCH_ENV",
    "GLOBAL_CWD_LOCK",
    "pushd",
    "resolve_path",
    "is_within",
    "resolve_links",
    "get_runtime_dir",
    "scratch_path",
    "ensure_relative_link",
    "contained_path",
]


def search_path(*own: str | os.PathLike[str] | None,
                inherited: str | None = None) -> str:
    """A PATH-style value: DELFIN's own folders *own* in front, then the
    *inherited* value (an ``os.pathsep``-joined PATH or LD_LIBRARY_PATH).

    An own folder is DELFIN's choice (a setting, the folder of a found
    program): ``~`` is expanded and a relative one is made absolute against
    the current directory, so it is kept, as the directory meant when it
    was set. From the inherited value, empty entries, ``.`` and every other
    relative entry are dropped. A repeated directory is kept at its first
    place only.

    Why: ``prefix + os.pathsep + os.environ.get("LD_LIBRARY_PATH", "")``
    ends in ``:`` when the variable is unset or empty, and the loader and
    the shell read an empty entry as the current directory. ORCA, xtb and
    CREST run in the calculation folder, so a shared library or a program
    named like one of theirs placed there (an unpacked bundle, a copied
    run) would be loaded or started instead (orca-pi 2.x add_to_env did the
    same; fixed upstream in OPI 3.0). Every place DELFIN builds such a
    value for a program it starts goes through here.
    """
    out: list[str] = []
    for folder in own:
        if folder is None or not os.fspath(folder):
            continue
        entry = os.path.abspath(os.path.expanduser(os.fspath(folder)))
        if entry not in out:
            out.append(entry)
    for entry in (inherited or "").split(os.pathsep):
        if entry and os.path.isabs(entry) and entry not in out:
            out.append(entry)
    return os.pathsep.join(out)
