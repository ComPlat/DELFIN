"""Folder listing for the working-directory picker of the session form.

The form browses folders the way a file manager's folder dialog does: it
opens in the home directory, lists the sub-folders of the folder it is in,
has a path bar, an "up" button and an "Open" button, and goes into a
folder on double-click (or Enter, or Open). This module is the part that
touches the file system; the widgets live in ``agent_sessions``.

Two layers, one rule each:

``Boundary`` -- where a session of this person may work at all. The same
check answers the folder browser, the Tab completion under the box and the
Start button (a typed path is checked again at Start). Refused, each with
everything below it:

- another account's home directory (the password database's homes that
  their account owns, and folders beside this account's home that another
  account owns);
- in the launcher's people mode (``~/.config/delfin/launcher-people.conf``
  in the account's home, delfin.messenger.people): ``<account>/people``,
  except, for a person, their own ``<account>/people/<name>``. The account
  owner is the person with the empty name (delfin.messenger.people.OWNER),
  whose home is the account's own; no entry under ``people`` is the
  owner's, so the owner's browser leaves the whole folder out;
- for a person of people mode: the account's own folders outside their
  home, except DELFIN's own directories the dashboard names (``known``:
  the shared checkout, the calculations folder, the agent workspace);
- a folder that holds any of the above or the directory of the home
  directories (``/``, ``/home``, for a person ``<account>``), and that
  directory itself.

``Browser`` -- what the folder browser shows, inside the boundary: the
home directory and the quick-access roots (each a folder inside the home
or inside one of ``known``; never ``/`` or a folder holding a home), with
everything below them. A folder this account cannot read and enter is
left out, and so is a symbolic link whose target lies outside the roots
(a click never lands somewhere the path bar did not lead). Hidden folders
(a leading dot) are not listed and are not reached by clicking: the person
reaches one only by typing its path, and only inside their own home. Only
folder names are read: no file is opened.

Same Unix user in people mode: the boundary is what the dashboard offers
and accepts, not a separation the kernel enforces between people
(delfin.messenger.people says the same of the messenger).
"""

from __future__ import annotations

import os
import stat
from pathlib import Path
from typing import Iterable, Optional

#: Folders listed at most for one folder (a listing is read on every
#: navigation; a directory with thousands of entries stays cheap).
MAX_LISTED = 500

OTHER_HOME = "This folder is in another account's home directory."
OTHER_PERSON = "This folder belongs to another person on this account."
OWNER_FOLDER = ("This folder belongs to the account, not to your own "
                "home directory.")
HOLDS_HOMES = "This folder holds the home directories of others."


def _real(path) -> Optional[Path]:
    try:
        return Path(os.path.realpath(os.path.expanduser(str(path))))
    except (OSError, ValueError):
        return None


def _within(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def _readable(path: Path) -> bool:
    """Whether this account may list and enter *path*."""
    try:
        return path.is_dir() and os.access(path, os.R_OK | os.X_OK)
    except OSError:
        return False


def _people_mode(account: Path) -> bool:
    from delfin.messenger.people import mode_on
    try:
        return mode_on(account)
    except OSError:
        return False


def _other_homes(account: Path) -> list[Path]:
    """The home directories of the other accounts of this host, resolved:
    each home the password database names that is a directory its account
    owns (a system account's "home" such as ``/bin`` or ``/nonexistent``
    is none), and each folder beside *account* that another account owns
    (homes the password database does not enumerate, e.g. from a
    directory service). Never raises."""
    uid = os.getuid()
    out: list[Path] = []

    def add(raw: str, owner: Optional[int]) -> None:
        try:
            info = os.stat(raw)
        except (OSError, ValueError):
            return
        if not stat.S_ISDIR(info.st_mode) or info.st_uid == uid:
            return
        if owner is not None and info.st_uid != owner:
            return
        rp = _real(raw)
        if rp is not None and rp != Path(rp.anchor) and rp not in out:
            out.append(rp)

    try:
        import pwd
        for entry in pwd.getpwall():
            if entry.pw_uid != uid and os.path.isabs(entry.pw_dir or ""):
                add(entry.pw_dir, entry.pw_uid)
    except Exception:
        pass
    parent = account.parent
    if parent != Path(parent.anchor):
        try:
            with os.scandir(parent) as it:
                for entry in it:
                    if entry.path != str(account):
                        add(entry.path, None)
        except OSError:
            pass
    return out


class Boundary:
    """Where a session of this person may work (see the module docstring).

    ``home``: the person's home directory (``Path.home()`` by default).
    ``known``: DELFIN's own directories (checkout, calculations, agent
    workspace) a person of people mode may use in the account's home.
    """

    def __init__(self, home=None, *, known: Iterable = ()):
        self.home = _real(home if home is not None else Path.home()) or Path.home()
        parent = self.home.parent
        self.is_person = parent.name == "people" and _people_mode(parent.parent)
        self.account = parent.parent if self.is_person else self.home
        self.people: Optional[Path] = (
            self.account / "people"
            if self.is_person or _people_mode(self.account) else None)
        up = self.account.parent
        self.homes_dir: Optional[Path] = up if up != Path(up.anchor) else None
        self.other_homes = [h for h in _other_homes(self.account)
                            if not _within(self.account, h)]
        self.known = [k for k in (_real(x) for x in known if x) if k is not None]
        # Folders a working directory may not hold (the owner's home holds
        # the people folder: it is left out of the owner's listings).
        self._fences = list(self.other_homes)
        if self.homes_dir is not None:
            self._fences.append(self.homes_dir)
        if self.is_person:
            self._fences.append(self.people)

    def refusal(self, path) -> str:
        """Why *path* may not be worked in or browsed; ``""`` when it may."""
        rp = _real(path)
        if rp is None:
            return "This path cannot be read."
        if rp == Path(rp.anchor):
            return HOLDS_HOMES
        if self.people is not None and _within(rp, self.people):
            if not (self.is_person and _within(rp, self.home)):
                return OTHER_PERSON
        for h in self.other_homes:
            if _within(rp, h):
                return OTHER_HOME
        if rp == self.homes_dir or any(rp in f.parents for f in self._fences):
            return HOLDS_HOMES
        if (self.is_person and _within(rp, self.account)
                and not _within(rp, self.home)
                and not any(_within(rp, k) for k in self.known)):
            return OWNER_FOLDER
        return ""

    def allows(self, path) -> bool:
        return not self.refusal(path)

    def may_root(self, path: Path) -> bool:
        """Whether *path* may be a quick-access root: inside the boundary
        and inside the home or one of DELFIN's own directories."""
        return self.allows(path) and (
            _within(path, self.home) or any(_within(path, k) for k in self.known))


def _fd_path(fd: int, expected: Path) -> Optional[Path]:
    """The folder *fd* really is: its ``/proc`` link, else the system's
    answer (macOS ``F_GETPATH``), else *expected* when it still resolves
    to itself and is the same file as the descriptor. None when it cannot
    be told."""
    try:
        link = os.readlink(f"/proc/self/fd/{fd}")
        if link.startswith("/"):
            return Path(link)
    except OSError:
        pass
    try:
        import fcntl
        if hasattr(fcntl, "F_GETPATH"):
            raw = fcntl.fcntl(fd, fcntl.F_GETPATH, bytes(1024))
            return Path(os.fsdecode(raw.split(b"\0", 1)[0]))
    except (ImportError, OSError, ValueError):
        pass
    try:
        if os.path.realpath(expected) != str(expected):
            return None
        have, want = os.fstat(fd), os.stat(expected)
    except OSError:
        return None
    if (have.st_dev, have.st_ino) == (want.st_dev, want.st_ino):
        return expected
    return None


class Browser:
    """Which folders may be shown, and their listings.

    ``home``: the account's home directory (``Path.home()`` by default).
    ``roots``: further folders that may be browsed from (each with its
    sub-tree); kept only inside the home or inside one of ``known``, and
    inside the boundary. ``known``: DELFIN's own directories (see
    ``Boundary``).
    """

    def __init__(self, home=None, roots: Iterable = (), known: Iterable = (),
                 *, boundary: Optional[Boundary] = None):
        self.boundary = boundary or Boundary(home, known=known)
        self.home = self.boundary.home
        self.roots: list[Path] = [self.home]
        for r in roots:
            rp = _real(r) if r else None
            if rp is None or not _readable(rp) or not self.boundary.may_root(rp):
                continue
            # A root inside another one is kept only when it lies in a
            # hidden folder there: as its own root it is reached without
            # going through the hidden folder.
            if not any(_within(rp, have) and not self._hidden(rp, have)
                       for have in self.roots):
                self.roots.append(rp)

    # -- rules ----------------------------------------------------------------

    @staticmethod
    def _hidden(path: Path, root: Path) -> bool:
        return any(p.startswith(".") for p in path.relative_to(root).parts)

    def root_of(self, path) -> Optional[Path]:
        """The root *path* lies in (the innermost), or None when it may not
        be browsed."""
        rp = _real(path)
        if rp is None or not self.boundary.allows(rp):
            return None
        inside = [r for r in self.roots if _within(rp, r)]
        return max(inside, key=lambda r: len(r.parts)) if inside else None

    def refusal(self, path, *, typed: bool = False) -> str:
        """Why *path* may not be shown; ``""`` when it may. ``typed``: the
        person typed this path (or a folder above it inside a hidden one);
        only then is a hidden folder inside their own home shown."""
        rp = _real(path)
        if rp is None:
            return "This path cannot be read."
        why = self.boundary.refusal(rp)
        if why:
            return why
        root = self.root_of(rp)
        if root is None:
            return "This folder is outside the folders that can be browsed here."
        if self._hidden(rp, root) and not (typed and _within(rp, self.home)):
            return ("Hidden folders are opened by typing their path, and "
                    "only in your own home directory.")
        if not _readable(rp):
            return "This folder cannot be opened with your account."
        return ""

    def allowed(self, path, *, typed: bool = False) -> bool:
        """Whether *path* may be shown: inside the boundary and a root,
        not hidden unless typed in the home, readable, a folder."""
        return not self.refusal(path, typed=typed)

    def hidden_top(self, path) -> Optional[Path]:
        """The outermost hidden folder *path* lies in below its root."""
        rp = _real(path)
        root = self.root_of(rp) if rp is not None else None
        if root is None:
            return None
        cur = root
        for part in rp.relative_to(root).parts:
            cur = cur / part
            if part.startswith("."):
                return cur
        return None

    # -- views ----------------------------------------------------------------

    def label(self, path: Path) -> str:
        """``~`` and ``~/x`` for the home tree, the full path otherwise."""
        if _within(path, self.home):
            rel = path.relative_to(self.home)
            return "~" if str(rel) == "." else "~/" + rel.as_posix()
        return path.as_posix()

    def crumbs(self, path) -> list[tuple[str, str]]:
        """The path bar for *path*: ``(label, path)`` from its root down."""
        rp = _real(path)
        root = self.root_of(rp) if rp is not None else None
        if root is None:
            return []
        out = [(self.label(root), str(root))]
        cur = root
        for part in rp.relative_to(root).parts:
            cur = cur / part
            out.append((part, str(cur)))
        return out

    def up(self, path) -> Optional[str]:
        """The folder above *path*, or None at the top of its root."""
        rp = _real(path)
        root = self.root_of(rp) if rp is not None else None
        if root is None or rp == root:
            return None
        return str(rp.parent)

    def _entries(self, rp: Path) -> Optional[list[tuple[str, bool, bool]]]:
        """``(name, is_dir, is_link)`` of the entries of *rp*, read through
        a descriptor whose real path is checked to be *rp*: a folder
        swapped for a link after the checks is not listed. None when it
        cannot be read or is no longer *rp*."""
        if os.scandir not in os.supports_fd:
            try:
                with os.scandir(rp) as it:
                    return [(e.name, e.is_dir(), e.is_symlink()) for e in it]
            except OSError:
                return None
        flags = (os.O_RDONLY | getattr(os, "O_DIRECTORY", 0)
                 | getattr(os, "O_NOFOLLOW", 0))
        try:
            fd = os.open(str(rp), flags)
        except OSError:
            return None
        try:
            if _fd_path(fd, rp) != rp:
                return None
            out = []
            with os.scandir(fd) as it:
                for e in it:
                    try:
                        out.append((e.name, e.is_dir(), e.is_symlink()))
                    except OSError:
                        continue
            return out
        except OSError:
            return None
        finally:
            os.close(fd)

    def listing(self, path, *, typed: bool = False) -> dict:
        """What the browser shows for *path*.

        Returns ``{"path", "crumbs", "up", "folders", "more", "error"}``:
        ``folders`` the visible sub-folders as ``(name, path)``, sorted by
        name, case ignored; ``more`` whether some were left out at
        ``MAX_LISTED``; ``error`` a sentence when *path* may not be shown
        (then nothing else is filled in). ``typed`` as for ``refusal``.
        Never raises.
        """
        empty = {"path": "", "crumbs": [], "up": None, "folders": [],
                 "more": False, "error": ""}
        rp = _real(path)
        why = (self.refusal(rp, typed=typed) if rp is not None
               else "This path cannot be read.")
        if why:
            return {**empty, "error": why}
        entries = self._entries(rp)
        if entries is None:
            return {**empty, "error": "This folder cannot be read with your "
                    "account."}
        folders: list[tuple[str, str]] = []
        more = False
        for name, is_dir, is_link in sorted(entries, key=lambda e: e[0].lower()):
            if name.startswith(".") or not is_dir:
                continue
            child = rp / name
            if is_link:
                # A link is shown only when it leads to a folder that may be
                # browsed anyway; it is opened at its target, so the path
                # bar always says where one really is.
                target = _real(child)
                if target is None or self.root_of(target) is None:
                    continue
                child = target
            elif not self.boundary.allows(child):
                continue
            if not _readable(child):
                continue
            if len(folders) >= MAX_LISTED:
                more = True
                break
            folders.append((name, str(child)))
        return {"path": str(rp), "crumbs": self.crumbs(rp), "up": self.up(rp),
                "folders": folders, "more": more, "error": ""}
