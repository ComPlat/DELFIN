"""Files inside a member's worktree, read and written by the harness.

A member's worktree is the member's: every path in it, ``scratch/`` and
its contents included, is something the member's code could have made,
and a symbolic link is one of the things it can make. The harness reads
``scratch/PR.md`` and ``scratch/realrun.json`` from there and writes
``scratch/LANDING.txt``, ``scratch/REVIEW.json``, the real-run logs and
the attached files into it. Through ``Path.read_text`` and
``Path.write_text`` a link at any of those names was followed: a
``LANDING.txt`` that was a link overwrote the file it pointed to -- any
file the person can write, in a dry run too -- with text the member had
partly chosen, and a linked ``PR.md`` made a file of the harness's into a
PR body (reproduced 2026-11-29).

This module is the one way the harness touches a path below a member's
worktree. Every operation walks the path from the worktree root one
component at a time on directory descriptors, each opened ``O_NOFOLLOW``
(a link anywhere below the root, ``scratch`` itself included, refuses the
operation -- :class:`MemberPathRefused`, an ``OSError``), and the final
component is opened ``O_NOFOLLOW`` and checked on the descriptor to be a
regular file; a read is capped in size. Walking on descriptors rather
than checking paths and then opening them leaves no moment between the
check and the open in which a component could be swapped for a link.

The root itself is taken as the harness gave it (``state.json`` names it;
the harness made it). ``..`` and absolute relative paths are refused.
Callers catch ``OSError``: a refused path reads like a missing or
unreadable file, which is what it is to the harness.
"""
from __future__ import annotations

import errno
import fnmatch
import os
import stat
from pathlib import PurePosixPath

#: Reads above this size are refused: no file the harness reads from a
#: worktree is this large. Measured 2026-11-29 over the 800 real-run logs
#: of every run under the waves root: the largest is 451 KB, so this cap
#: is about 140 times what an honest run has produced; a PR body and a
#: request are smaller still (their callers pass 1 MiB).
DEFAULT_LIMIT = 64 * 1024 * 1024


class MemberPathRefused(OSError):
    """A path below a member's worktree that the harness will not follow:
    a link on it, a component that is not a directory, a final component
    that is not a regular file, ``..``, or a read above the size cap."""


class DirectoryUnreadable(MemberPathRefused):
    """A directory in a member's tree the harness was not allowed to look in.

    Separate from :class:`MemberPathRefused` (which is also what a link on
    the path raises, and which callers read as "no such file") because the
    two answer different questions. A refused path is the harness's own
    rule; an unreadable directory is the walk being BLIND, and a walk that
    could not look must never report the tree clean. ``nested_repo_roots``
    holds a member for it.

    Measured 2026-12-07 on a throwaway tree: a clone under a parent
    ``chmod 000`` or ``chmod 100`` answered ``nested_repo_roots() == []``
    and ``uncommitted() == []`` -- the second repository was on disk, the
    walk read the parent as an empty directory, and the member was called
    clean. Fail closed: a permission failure is not an empty directory.
    """


#: The ``errno`` values that mean "there is nothing here to look at", as
#: opposed to "the harness was not allowed to look". Only these answer an
#: empty result; every other failure is a walk that did not finish.
#:
#: ``ELOOP`` is in the set because a link is a shape the harness REFUSES to
#: follow by its own rule (the module docstring's rule, and what
#: ``is_regular`` documents: a link reads as "no such file"); it is not a
#: directory the walk was prevented from reading.
_NOTHING_THERE = (errno.ENOENT, errno.ENOTDIR, errno.ELOOP)


def _nothing_there(exc: BaseException) -> bool:
    """Whether *exc*, or a cause of it, says that the name holds nothing.

    The cause chain is followed because :class:`_Walk` wraps the ``OSError``
    its ``open`` raised; the errno survives only in the cause. A failure
    whose chain names no such errno is NOT "nothing there" -- it is a walk
    the harness cannot classify, which fails closed like the rest.
    """
    seen: set[int] = set()
    while exc is not None and id(exc) not in seen:
        seen.add(id(exc))
        if isinstance(exc, OSError) and exc.errno in _NOTHING_THERE:
            return True
        exc = exc.__cause__ or exc.__context__
    return False


def _parts(rel) -> list[str]:
    text = str(rel)
    if "\x00" in text:
        raise MemberPathRefused("the path carries a NUL byte")
    p = PurePosixPath(text)
    if p.is_absolute() or any(part in ("..", "") for part in p.parts):
        raise MemberPathRefused(f"{rel!r} is not a plain relative path")
    return list(p.parts)


class _Walk:
    """Directory descriptors from the worktree root down to the parent of
    the final component, each opened ``O_NOFOLLOW``; closed on exit."""

    def __init__(self, worktree, rel, *, make_dirs: bool = False) -> None:
        self.root = str(worktree)
        self.parts = _parts(rel)
        if not self.parts:
            raise MemberPathRefused("the worktree root itself is not a file")
        self.make_dirs = make_dirs
        self.fds: list[int] = []

    def __enter__(self) -> "_Walk":
        flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC | getattr(os, "O_DIRECTORY", 0)
        try:
            fd = os.open(self.root, flags)
        except OSError as exc:
            raise MemberPathRefused(f"the worktree {self.root} cannot be opened: {exc}")
        self.fds.append(fd)
        try:
            for name in self.parts[:-1]:
                try:
                    nfd = os.open(name, flags, dir_fd=fd)
                except FileNotFoundError:
                    if not self.make_dirs:
                        raise
                    os.mkdir(name, 0o755, dir_fd=fd)
                    nfd = os.open(name, flags, dir_fd=fd)
                except OSError as exc:
                    # ELOOP: a link where a directory was expected; ENOTDIR:
                    # a file. Either way not a path the harness follows.
                    raise MemberPathRefused(
                        f"{'/'.join(self.parts)} below {self.root}: {name} is not a "
                        f"directory the harness follows ({exc.strerror or exc})")
                self.fds.append(nfd)
                fd = nfd
        except BaseException:
            self.close()
            raise
        return self

    @property
    def dir_fd(self) -> int:
        return self.fds[-1]

    @property
    def name(self) -> str:
        return self.parts[-1]

    def close(self) -> None:
        for fd in self.fds:
            try:
                os.close(fd)
            except OSError:
                pass
        self.fds = []

    def __exit__(self, *exc) -> None:
        self.close()


def _open_regular(walk: _Walk, flags: int, mode: int = 0o600, *,
                  for_write: bool = False, truncate: bool = False,
                  one_name: bool = False) -> int:
    """The final component opened ``O_NOFOLLOW|O_NONBLOCK`` relative to its
    parent and checked on the descriptor; the descriptor, blocking again.

    ``O_NONBLOCK`` because a FIFO at the name blocked the open itself until
    a peer appeared -- a FIFO at ``scratch/LANDING.txt`` hung every landing
    pass (reproduced 2026-11-29); with it the open returns (a FIFO opened
    for writing with no reader fails outright) and ``fstat`` refuses what
    is not a regular file. A write (``for_write``) also requires a link
    count of one: a hard link to a file of the harness's is a regular file
    whose content is that file's, and a write through it would reach it.
    A whole-file read (``one_name``) requires the same: through a hard link
    a member could have the harness read, and publish in a pull request
    body, a file of the account's that it cannot name by path.
    ``O_TRUNC`` is never passed to the open; ``truncate`` empties the file
    only after every check passed. A file it creates is the owner's alone
    (0600): the member runs as the same account, and nobody else needs it."""
    try:
        fd = os.open(walk.name, flags | os.O_NOFOLLOW | os.O_NONBLOCK | os.O_CLOEXEC, mode,
                     dir_fd=walk.dir_fd)
    except FileNotFoundError:
        raise
    except OSError as exc:
        raise MemberPathRefused(f"{'/'.join(walk.parts)} below {walk.root} is not a file "
                                f"the harness follows ({exc.strerror or exc})")
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise MemberPathRefused(f"{'/'.join(walk.parts)} below {walk.root} is not a "
                                    "regular file")
        if (for_write or one_name) and st.st_nlink != 1:
            raise MemberPathRefused(f"{'/'.join(walk.parts)} below {walk.root} has "
                                    f"{st.st_nlink} links; the harness "
                                    f"{'writes' if for_write else 'reads'} only a file "
                                    "with one name")
        import fcntl
        fcntl.fcntl(fd, fcntl.F_SETFL, fcntl.fcntl(fd, fcntl.F_GETFL) & ~os.O_NONBLOCK)
        if truncate:
            os.ftruncate(fd, 0)
    except BaseException:
        os.close(fd)
        raise
    return fd


def open_read(worktree, rel) -> int:
    """A descriptor on the regular file ``rel`` below ``worktree``, opened
    for reading with every check of this module; the caller closes it. For
    a reader that needs to seek (an incremental sweep of a log). Raises
    ``FileNotFoundError`` or :class:`MemberPathRefused`."""
    with _Walk(worktree, rel) as w:
        return _open_regular(w, os.O_RDONLY)


def read_bytes(worktree, rel, *, limit: int = DEFAULT_LIMIT) -> bytes:
    """The bytes of ``rel`` below ``worktree``. Raises ``FileNotFoundError``
    when there is no such file and :class:`MemberPathRefused` (an
    ``OSError``) for a link on the path, a non-regular file, a file with
    more than one name (a hard link), or a file above ``limit`` bytes."""
    with _Walk(worktree, rel) as w:
        fd = _open_regular(w, os.O_RDONLY, one_name=True)
        try:
            size = os.fstat(fd).st_size
            if size > limit:
                raise MemberPathRefused(f"{'/'.join(w.parts)} below {w.root} is {size} bytes, "
                                        f"above the {limit}-byte cap")
            chunks: list[bytes] = []
            total = 0
            while total <= limit:
                b = os.read(fd, 1 << 20)
                if not b:
                    break
                chunks.append(b)
                total += len(b)
            if total > limit:
                raise MemberPathRefused(f"{'/'.join(w.parts)} below {w.root} grew past the cap")
            return b"".join(chunks)
        finally:
            os.close(fd)


def read_text(worktree, rel, *, limit: int = DEFAULT_LIMIT, errors: str = "replace") -> str:
    """:func:`read_bytes` decoded as UTF-8 (``errors`` as for ``bytes.decode``)."""
    return read_bytes(worktree, rel, limit=limit).decode("utf-8", errors)


def write_bytes(worktree, rel, data: bytes, *, make_dirs: bool = False) -> None:
    """Write ``data`` to ``rel`` below ``worktree``, creating or truncating a
    regular file with one name; never through a link, soft or hard, and
    never into a FIFO. ``make_dirs`` creates missing parent directories
    (never over a link)."""
    with _Walk(worktree, rel, make_dirs=make_dirs) as w:
        fd = _open_regular(w, os.O_WRONLY | os.O_CREAT, for_write=True, truncate=True)
        try:
            view = memoryview(data)
            while view:
                n = os.write(fd, view)
                view = view[n:]
        finally:
            os.close(fd)


def write_text(worktree, rel, text: str, *, make_dirs: bool = False) -> None:
    write_bytes(worktree, rel, text.encode("utf-8"), make_dirs=make_dirs)


def is_regular(worktree, rel) -> bool:
    """Whether ``rel`` below ``worktree`` is a regular file reached through
    no link. False for a link, a directory, a missing file, a refused path:
    the harness treats each of those as "no such file"."""
    try:
        with _Walk(worktree, rel) as w:
            st = os.stat(w.name, dir_fd=w.dir_fd, follow_symlinks=False)
            return stat.S_ISREG(st.st_mode)
    except OSError:
        return False


def entry_kind(worktree, rel) -> str:
    """What is AT ``rel`` below ``worktree``, whatever its type: ``"file"``,
    ``"dir"``, ``"link"``, or ``""`` for nothing there (or a path the harness
    will not walk -- a link on the way to it, a component that is not a
    directory).

    ``lstat``, not ``stat``: a symbolic link is reported as a link, never
    followed. This is the question ``nested_repo_roots`` has to ask of a
    ``.git`` entry, because git itself accepts every one of these shapes --
    a ``.git`` directory, the ``gitdir:`` file a linked worktree and a
    submodule write, and a ``.git`` SYMLINK (``GIT_DIR=meta git init`` makes
    one, and a bare clone may be reached through one). Asking ``is_regular``
    answered only the file shape and asking ``list_dirs`` only the real
    directory shape, so the other two were invisible. ``is_checkout``
    (``safe_git``) is the opposite question -- "does git work HERE" -- and
    does not answer this one: it reads ``path/.git`` itself and would report
    the root of the walk, not the entries below it. Measured 2026-12-07:
    ``is_checkout`` answers True for a clone and False for a BARE repository
    and for an empty ``.git``, which is the guard every other reader of a
    checkout already uses (``rework``, ``forge_watch``, ``knowledge_share``,
    ``shared_checkout``, ``build_up_complex``, the dashboard). It is left
    unchanged; what a member's tree needs in addition is the TYPE of the
    entry, which is what this function answers.

    Prior art reused rather than reinvented: ``member_files`` (this module)
    for every read below the worktree root -- link-refusing, ``O_NOFOLLOW``;
    ``safe_git.is_checkout`` for "does git work here" where a boolean will
    do; ``wave._git`` for the gitlink query in
    ``stages._committed_gitlinks``. The one thing new is the ``lstat`` type
    read, because no existing helper answered "what is AT this name, whatever
    its type".
    """
    try:
        with _Walk(worktree, rel) as w:
            st = os.lstat(w.name, dir_fd=w.dir_fd)
    except OSError as exc:
        if _nothing_there(exc):
            return ""
        # A directory on the way that the harness may not look in is not
        # "nothing there": the caller must hold, not read the tree as clean.
        raise DirectoryUnreadable(
            f"{rel} below {worktree} could not be reached: the walk failed "
            f"({exc.strerror or exc})") from exc
    if stat.S_ISLNK(st.st_mode):
        return "link"
    if stat.S_ISDIR(st.st_mode):
        return "dir"
    if stat.S_ISREG(st.st_mode):
        return "file"
    return "other"


def list_entries(worktree, rel_dir) -> list[tuple[str, str]]:
    """Every entry directly in ``rel_dir`` below ``worktree`` as
    ``(relative path, kind)``, where kind is what :func:`entry_kind` answers;
    sorted by path. A link is reported as a link and never followed, so a
    directory link is not walked into. Nothing for an absent directory.

    An ``OSError`` that is not "nothing there" raises
    :class:`DirectoryUnreadable` instead of answering ``[]``: measured
    2026-12-07, a directory the harness could not read (``chmod 000`` on a
    parent) was reported as an EMPTY directory, so a clone on the other side
    of it left the member clean. A walk that could not look is not a walk
    that found nothing.

    The walk of a member's tree needs one call per directory that answers
    names AND types together: ``list_dirs`` drops a file and a link, and
    asking ``entry_kind`` for every name it did return still leaves a bare
    repository (which has no ``.git`` at all) and a ``.git`` symlink
    unreadable from one call.
    """
    try:
        parts = _parts(rel_dir)
        with _Walk(worktree, str(PurePosixPath(*parts, "x")) if parts else "x") as w:
            dfd = os.dup(w.dir_fd)
            try:
                out = []
                for n in sorted(os.listdir(dfd)):
                    st = os.lstat(n, dir_fd=dfd)
                    if stat.S_ISLNK(st.st_mode):
                        kind = "link"
                    elif stat.S_ISDIR(st.st_mode):
                        kind = "dir"
                    elif stat.S_ISREG(st.st_mode):
                        kind = "file"
                    else:
                        kind = "other"
                    out.append((str(PurePosixPath(*parts, n)), kind))
                return out
            finally:
                os.close(dfd)
    except OSError as exc:
        if _nothing_there(exc):
            return []
        raise DirectoryUnreadable(
            f"{rel_dir} below {worktree} could not be read: "
            f"{exc.strerror or exc}") from exc



def mkdir(worktree, rel) -> None:
    """Make the directory ``rel`` below ``worktree`` (parents too), each
    component a real directory. An existing link or file in its place
    refuses (``MemberPathRefused``)."""
    with _Walk(worktree, rel, make_dirs=True) as w:
        try:
            os.mkdir(w.name, 0o755, dir_fd=w.dir_fd)
        except FileExistsError:
            st = os.stat(w.name, dir_fd=w.dir_fd, follow_symlinks=False)
            if not stat.S_ISDIR(st.st_mode):
                raise MemberPathRefused(f"{'/'.join(w.parts)} below {w.root} exists and is "
                                        "not a directory")


def rename(worktree, rel_from, rel_to) -> None:
    """Rename a regular file below ``worktree`` to another name below it; a
    link at either name refuses, and an existing regular file at the
    destination is replaced."""
    with _Walk(worktree, rel_from) as src, _Walk(worktree, rel_to) as dst:
        st = os.stat(src.name, dir_fd=src.dir_fd, follow_symlinks=False)
        if not stat.S_ISREG(st.st_mode):
            raise MemberPathRefused(f"{'/'.join(src.parts)} below {src.root} is not a "
                                    "regular file")
        try:
            dt = os.stat(dst.name, dir_fd=dst.dir_fd, follow_symlinks=False)
            if not stat.S_ISREG(dt.st_mode):
                raise MemberPathRefused(f"{'/'.join(dst.parts)} below {dst.root} exists and "
                                        "is not a regular file")
        except FileNotFoundError:
            pass
        os.rename(src.name, dst.name, src_dir_fd=src.dir_fd, dst_dir_fd=dst.dir_fd)


def rename_dir(worktree, rel_from, rel_to) -> None:
    """Rename the DIRECTORY ``rel_from`` below ``worktree`` to ``rel_to``
    below the same worktree; a link at either name, a non-directory source,
    or anything already at the destination refuses (``MemberPathRefused``).

    :func:`rename` moves one regular file, which is all the harness needed
    until a member's worktree could carry a copy of the whole tree beside
    its own (a ``.green-1/`` made for a red/green comparison). Moving that
    is the same operation on a directory, so it lives here with the same
    discipline -- both components walked from the worktree root on
    ``O_NOFOLLOW`` descriptors, the final one checked on the descriptor
    rather than on a path checked a moment earlier -- instead of a second
    walk in the stage that needs it.

    A destination that exists is REFUSED rather than replaced: this is a
    move that must never lose a file, and the caller picks a name nothing
    is at yet. Renaming across filesystems fails the same way ``rename(2)``
    does; the caller keeps the copy where it was and says so.
    """
    with _Walk(worktree, rel_from) as src, _Walk(worktree, rel_to) as dst:
        st = os.stat(src.name, dir_fd=src.dir_fd, follow_symlinks=False)
        if not stat.S_ISDIR(st.st_mode):
            raise MemberPathRefused(f"{'/'.join(src.parts)} below {src.root} is not a "
                                    "directory")
        try:
            os.stat(dst.name, dir_fd=dst.dir_fd, follow_symlinks=False)
        except FileNotFoundError:
            pass
        else:
            raise MemberPathRefused(f"{'/'.join(dst.parts)} below {dst.root} already "
                                    "exists")
        os.rename(src.name, dst.name, src_dir_fd=src.dir_fd, dst_dir_fd=dst.dir_fd)


def list_files(worktree, rel_dir, pattern: str = "*") -> list[str]:
    """The regular files (no link followed) directly in the directory
    ``rel_dir`` below ``worktree`` whose names match ``pattern``, as paths
    relative to the worktree, sorted. An absent or refused directory lists
    nothing."""
    try:
        parts = _parts(rel_dir)
        # With a sentinel last component the walk's last descriptor is the
        # listed directory itself, opened like every other component.
        with _Walk(worktree, str(PurePosixPath(*parts, "x")) if parts else "x") as w:
            dfd = os.dup(w.dir_fd)
            try:
                names = sorted(n for n in os.listdir(dfd) if fnmatch.fnmatch(n, pattern))
                out = []
                for n in names:
                    st = os.stat(n, dir_fd=dfd, follow_symlinks=False)
                    if stat.S_ISREG(st.st_mode):
                        out.append(str(PurePosixPath(*parts, n)))
                return out
            finally:
                os.close(dfd)
    except OSError:
        return []


def list_dirs(worktree, rel_dir) -> list[str]:
    """The real directories (no link followed) directly in ``rel_dir`` below
    ``worktree``, as paths relative to the worktree, sorted; nothing for an
    absent or refused directory."""
    try:
        parts = _parts(rel_dir)
        with _Walk(worktree, str(PurePosixPath(*parts, "x")) if parts else "x") as w:
            dfd = os.dup(w.dir_fd)
            try:
                out = []
                for n in sorted(os.listdir(dfd)):
                    st = os.stat(n, dir_fd=dfd, follow_symlinks=False)
                    if stat.S_ISDIR(st.st_mode):
                        out.append(str(PurePosixPath(*parts, n)))
                return out
            finally:
                os.close(dfd)
    except OSError:
        return []


