"""Folder listing for the working-directory picker of the session form.

The form browses folders the way a file manager's folder dialog does: it
opens in the home directory, lists the sub-folders of the folder it is in,
has a path bar and an "up" button, and goes into a folder on double-click.
This module is the part that touches the file system; the widgets live in
``agent_sessions``.

What may be browsed (``Browser``):

- the home directory of the account the dashboard runs as, and everything
  below it;
- the extra roots the form passes in (the quick-access folders, such as a
  shared DELFIN checkout), and everything below them.

Never: a folder outside those roots, the directory that holds the home
directories (``/home``) or another account's home directory below it, a
folder this account cannot read and enter, or a symbolic link whose target
lies outside the roots (it is left out of the listing, so a click never
lands somewhere the path bar did not lead). Hidden folders (a leading dot)
are not listed. Only folder names are read: no file is opened.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable, Optional

#: Folders listed at most for one folder (a listing is read on every
#: navigation; a directory with thousands of entries stays cheap).
MAX_LISTED = 500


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


class Browser:
    """Which folders may be shown, and their listings.

    ``home``: the account's home directory (``Path.home()`` by default).
    ``roots``: further folders that may be browsed from (each with its
    sub-tree); one inside another account's home is dropped.
    """

    def __init__(self, home=None, roots: Iterable = ()):
        self.home = _real(home if home is not None else Path.home()) or Path.home()
        # The directory holding the home directories: neither it nor any
        # other home below it is browsed. A home directly below the file
        # system root (/root) has no such directory: the root is no home.
        parent = self.home.parent
        self.homes_dir: Optional[Path] = (
            parent if parent != Path(parent.anchor) else None)
        self.roots: list[Path] = [self.home]
        for r in roots:
            rp = _real(r) if r else None
            if rp is None or not _readable(rp) or self._other_home(rp):
                continue
            if not any(_within(rp, have) for have in self.roots):
                self.roots.append(rp)

    # -- rules ----------------------------------------------------------------

    def _other_home(self, path: Path) -> bool:
        """``/home`` itself, or a path in a home directory not this one."""
        if self.homes_dir is None:
            return False
        if path == self.homes_dir:
            return True
        return _within(path, self.homes_dir) and not _within(path, self.home)

    def root_of(self, path) -> Optional[Path]:
        """The root *path* lies in (the innermost), or None when it may not
        be browsed."""
        rp = _real(path)
        if rp is None or self._other_home(rp):
            return None
        inside = [r for r in self.roots if _within(rp, r)]
        return max(inside, key=lambda r: len(r.parts)) if inside else None

    def allowed(self, path) -> bool:
        """Whether *path* may be shown: inside a root, readable, a folder."""
        rp = _real(path)
        return rp is not None and self.root_of(rp) is not None and _readable(rp)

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

    def listing(self, path) -> dict:
        """What the browser shows for *path*.

        Returns ``{"path", "crumbs", "up", "folders", "more", "error"}``:
        ``folders`` the visible sub-folders as ``(name, path)``, sorted by
        name, case ignored; ``more`` whether some were left out at
        ``MAX_LISTED``; ``error`` a sentence when *path* may not be shown
        (then nothing else is filled in). Never raises.
        """
        empty = {"path": "", "crumbs": [], "up": None, "folders": [],
                 "more": False, "error": ""}
        rp = _real(path)
        if rp is None or self.root_of(rp) is None:
            return {**empty, "error": "This folder is outside the folders "
                    "that can be browsed here."}
        if not _readable(rp):
            return {**empty, "error": "This folder cannot be opened with "
                    "your account."}
        folders: list[tuple[str, str]] = []
        more = False
        try:
            entries = sorted(os.scandir(rp), key=lambda e: e.name.lower())
        except OSError:
            return {**empty, "error": "This folder cannot be read with your "
                    "account."}
        for entry in entries:
            name = entry.name
            if name.startswith("."):
                continue
            try:
                if not entry.is_dir():
                    continue
            except OSError:
                continue
            child = Path(entry.path)
            if entry.is_symlink():
                # A link is shown only when it leads to a folder that may be
                # browsed anyway; it is opened at its target, so the path
                # bar always says where one really is.
                target = _real(child)
                if target is None or self.root_of(target) is None:
                    continue
                child = target
            if not _readable(child):
                continue
            if len(folders) >= MAX_LISTED:
                more = True
                break
            folders.append((name, str(child)))
        return {"path": str(rp), "crumbs": self.crumbs(rp), "up": self.up(rp),
                "folders": folders, "more": more, "error": ""}
