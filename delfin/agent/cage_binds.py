"""Ensure every bind target of a cage argv exists before bwrap runs it.

The cage argv builders (``api_client``: ``_bash_isolation_argv``,
``_test_run_argv``) bind or mask absolute paths. A mount target under the
read-only ``--ro-bind / /`` root must exist on the host when bwrap sets the
mount up: for a plain mount bwrap creates the missing leaf INSIDE the new
root, and under a read-only parent that mkdir fails with
``bwrap: Can't mkdir parents for <path>: Read-only file system`` -- the
command dies before it runs. Whether a target exists depends on what the
session did earlier (first approval code, first HOME refresh), which made
the failure look random (measured, wave 31).

Rule: before an argv is handed to bwrap, every target that a mask or bind
names and that the session may create is made to exist, with the owner's
mode -- 0700 for a directory, 0600 for a file. Nothing is degraded to a
``-try`` mount: a skipped ``--tmpfs-try`` mask would re-expose the very
path the mask hides. A target the session must not create keeps its plain
mount only when it exists; the builders already skip such targets at build
time (``sandbox`` helpers check ``os.path.isdir/isfile``), and this module
re-checks them at the exec boundary -- a target that vanished between build
and exec is re-created where creation is right.

Public entry points:

* :func:`ensure_argv_bind_targets` -- walk a finished argv, create what is
  missing. Called by the argv builders right before they return; never
  raises (a cage that cannot be prepared is not made better by a traceback).

Tested by ``tests/test_bw1_cage_binds.py`` (unit, runs everywhere) and
``tests/test_bw1_missing_bind_targets.py`` (real bwrap, operator run)."""

from __future__ import annotations

import os
from pathlib import Path

from delfin.common.paths import is_within, is_within_or_unknown

__all__ = ["ensure_argv_bind_targets", "BIND_FLAGS", "MASK_FLAGS"]

#: Mount flags whose first operand (the HOST source / target) must exist
#: when bwrap sets the mount up.
BIND_FLAGS = ("--tmpfs", "--ro-bind", "--bind", "--dev-bind", "--ro-bind-try",
              "--bind-try")

#: Mount flags that MASK a path (hide it). A mask is never skipped and
#: never weakens: its target is created, never degraded.
MASK_FLAGS = ("--tmpfs",)

def _owner_mode(target: str) -> int:
    """Mode a created mask target gets: always 0700. A mask target exists only
    so bwrap can mount over it; nobody but the owner has a reason to open
    it, inside HOME or not (CodeQL py/overly-permissive-file on 0755)."""
    return 0o700


#: Mode of a created file-mask destination (``--ro-bind /dev/null <file>``).
_FILE_MODE = 0o600


def _mkdir_parents(target: str, mode: int) -> bool:
    """Create the target's missing parents and the target itself. True when
    the target exists afterwards (it did before, or was just made)."""
    try:
        p = Path(target)
        if p.exists():
            return True
        p.mkdir(parents=True, exist_ok=True, mode=mode)
        # mkdir's mode is masked by umask; state the mode explicitly.
        os.chmod(p, mode)
        return True
    except OSError:
        return False


def ensure_argv_bind_targets(argv: list[str]) -> list[str]:
    """Make every createable bind target in ``argv`` exist; return ``argv``.

    Walks the mount flags and, for each target that does not exist, creates
    it with the owner's mode (0700 under ``~/.delfin``). Never raises and
    never changes the argv: a target that cannot be created is left to
    bwrap's own refusal (which names the path and is diagnosable), and a
    mask is never skipped. Safe to call on any argv: only mount-flag
    operands are read, the command tail is untouched."""
    for i, tok in enumerate(argv):
        if tok == "--":
            break  # the command tail is never a mount
        if tok in BIND_FLAGS:
            _ensure_flag_target(argv, i, tok)
    return argv


def _ensure_flag_target(argv: list[str], i: int, flag: str) -> None:
    """Create ONLY mask targets, if missing.

    ``--tmpfs <target>``: create the operand (operator ruling, round 2).
    ``--ro-bind /dev/null <file>`` (any file-type bind source): create the
    DESTINATION as a file -- bwrap refuses a dir for a file mask.

    For a plain ``--bind``/``--ro-bind``/``--dev-bind`` create NOTHING:
    a missing SOURCE is bwrap's own diagnosable refusal, and an empty dir
    made in its place would silently run the command against an empty
    workspace/undo store. The builders bind paths at themselves, so a
    created "destination" would be that same host path.

    ``--*-bind-try``: bwrap skips a missing source by contract; creating
    it would turn the skip into a bind of a fresh empty dir. Nothing is
    created for them here either (masks have no -try form)."""
    rest = argv[i + 1:]
    if not rest:
        return
    if flag == "--tmpfs":
        if os.path.isabs(rest[0]):
            _mkdir_parents(rest[0], _owner_mode(rest[0]))
        return
    src = rest[0] if os.path.isabs(rest[0]) else None
    dst = rest[1] if len(rest) > 1 and os.path.isabs(rest[1]) else None
    if src and dst and _is_filelike(src):
        # A file-type mask (--ro-bind /dev/null <file>): the destination
        # must be a regular file too, or bwrap refuses the type mismatch.
        _ensure_file(dst)
        return
    # Plain and -try binds: never create -- see the docstring.


def _is_filelike(path: str) -> bool:
    """A regular file or a device node: the bind source is file-type, so
    its destination must be a file (bwrap refuses a dir for /dev/null)."""
    try:
        if os.path.isfile(path):
            return True
        return Path(path).is_char_device()
    except OSError:
        return False


def _ensure_file(path: str) -> bool:
    """Create ``path``'s parents and an empty regular file at the leaf."""
    try:
        p = Path(path)
        if p.is_file():
            return True
        if p.is_dir():
            # A directory at a file-mask destination: creating a file over
            # it is not possible, so leave it to bwrap's diagnosable
            # refusal (a file-over-dir bind is refused) -- nothing is
            # silently weakened.
            return True
        p.parent.mkdir(parents=True, exist_ok=True)
        p.touch(exist_ok=True)
        os.chmod(p, _FILE_MODE)
        return True
    except OSError:
        return False


def mount_pins(paths, mount_roots) -> tuple[list[str], list[str]]:
    """(Moved from ``api_client._mount_pins``, which still names it.)

    The directories to bind onto themselves so that a read-only bind of
    each of ``paths`` holds as a path, not only as the inode it covers.

    Input: the paths a bubblewrap argv binds read-only, and the paths that
    are mount points in that namespace (the write roots, the extra write
    directories and the git metadata roots). Output: ``(pins, unpinned)``.
    ``pins`` lists, shallow first and once each, every directory strictly
    between a path and the deepest mount root that holds it; bound onto
    itself (``--bind-try d d``) each is a mount point, which rename(2) and
    rmdir(2) refuse with EBUSY. Without it a read-only file two levels
    deep is replaced by renaming its parent away and recreating the path
    (measured: ``mv .delfin x; mkdir .delfin`` gave a writable
    ``.delfin/settings.json``). ``unpinned`` lists the paths whose chain
    holds something that is not a plain directory (a symlink, a vanished
    entry): a caller keeps those carved out of the Landlock write grant.
    A path under no mount root is in neither list -- nothing beneath a
    read-only mount is writable there; a path whose place cannot be told
    (a link loop, a component past PATH_MAX) may lie under one, so it is
    ``unpinned``. Real paths. Never raises.

    Cost: a rename between a pinned directory and its parent crosses a
    mount and answers EXDEV (``mv`` copies instead); removing a pinned
    directory answers EBUSY. Only directories on the way to a protected
    path are pinned.

    Rejected: carving each path out of the Landlock write grant (what was
    done): Landlock only grants, so the write root and every directory on
    the way were granted entry by entry and could take no new entry --
    no file could be created at the top of a git workspace.
    """
    pins: list[str] = []
    unpinned: list[str] = []
    try:
        roots = sorted({os.path.realpath(str(r)) for r in mount_roots if r},
                       key=len, reverse=True)
    except Exception:
        roots = []
    seen: set[str] = set()
    for p in paths:
        try:
            rp = os.path.realpath(str(p))
            if not any(is_within_or_unknown(str(p), r, include_root=False)
                       for r in roots):
                continue
            enclosing = next((r for r in roots if is_within(
                str(p), r, include_root=False)), None)
            if enclosing is None:
                raise OSError(str(p))      # its place is not known
            chain: list[str] = []
            d = os.path.dirname(rp)
            while d != enclosing:
                if os.path.islink(d) or not os.path.isdir(d) \
                        or d == os.path.dirname(d):
                    raise OSError(d)
                chain.append(d)
                d = os.path.dirname(d)
        except Exception:
            unpinned.append(str(p))
            continue
        for c in reversed(chain):
            if c not in seen:
                seen.add(c)
                pins.append(c)
    return pins, unpinned
