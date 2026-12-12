"""An ``rm`` inside the roots, as bypassPermissions lets it run unasked.

:func:`rest_without_proven_rm` takes the ``rm`` commands out of a shell command
when the text alone proves where each of them deletes, and returns the rest
for the deny patterns and the classifier to judge. Anything the text cannot
prove keeps the refusal of every other mode. What it must prove:

* **Where the shell is.** A ``cd`` is followed only when it is literal, its
  target exists as a directory now, bash's logical reading of it (``..``
  taken off the path as written) and the filesystem's (``..`` of where a
  link points) name the same directory -- the start included -- CDPATH
  cannot redirect it, everything
  before it only looked at files, it opens the command or follows ``;`` or
  ``&&``, and every operator after it up to the last ``rm`` is ``&&`` -- a
  cd that fails stops the rest. ``pushd``, ``popd``, a subshell, a group, a
  loop, a condition, a here-document, a backslash-newline, a function or
  alias, ``shopt``/``setopt``, ``hash``, ``trap``, ``eval`` and any
  mention of PATH, IFS, CDPATH or GLOBIGNORE give up.
* **What the target is.** A literal path whose every directory component
  exists now as a real directory (no link), and whose last component is no
  link; a glob only in the last component, with at least one match, each
  of them a non-link strictly inside a writable root (no ``[^...]`` or
  ``[[:class:]]``, which Python's glob reads otherwise). A target that is or
  holds a root, lies outside every root, is or holds a ``.git``, or lies in
  DELFIN's trash keeps the refusal.
* **That nothing changed it before the ``rm``.** When a command other than
  a mere look (``ls``, ``cat``, ``test`` ...) runs before an ``rm``, that
  ``rm`` may name only bare entries of the directory the shell is in (no
  ``/``): such a program could turn a directory component into a link,
  but not the shell's directory itself, and ``rm -rf`` of a link removes
  the link. A command before it that names the target and is neither a
  look nor ``mkdir``/``touch`` (``mv ~/data build/ && rm -rf build``),
  or holds a glob that may name it (``mv vendor bu?ld``), gives up.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Any, Optional

_UNSAFE_CHARS = set("$~`\\{}'\"")
_GLOB_CHARS = set("*?[]")
#: Constructs after which the directory, the order of the line, or what a
#: name runs is not what a flat reading says.
_GIVES_UP = re.compile(r"""(?x)
    \\\r?\n | <<
  | \b(?:CDPATH|GLOBIGNORE|IFS|PATH|BASH_ENV|ENV|BASHOPTS|SHELLOPTS)\b
  | (?:^|[\s;&|])(?:shopt|setopt|alias|unalias|function|hash|enable
                  |declare|typeset|source|eval|exec|trap)(?=\s|$|;)
  | \w\s*\(\s*\)""")
_STRUCTURE = frozenset({"if", "then", "elif", "else", "fi", "case", "esac",
                        "for", "while", "until", "do", "done", "select",
                        "!", "(", ")", "{", "}", "[[", "]]", "."})
#: Commands that only look: run before an ``rm`` they leave every path as
#: it was.
_ONLY_LOOK = frozenset({"ls", "echo", "printf", "test", "[", "stat", "du",
                        "wc", "head", "tail", "cat", "true", ":", "pwd",
                        "set"})
#: Entries a target may hold before the ``.git`` search stops and refuses.
_WALK_LIMIT = 5000


def _under(path: Path, root: Path) -> bool:
    return path == root or root in path.parents


def _roots(perms: Any) -> list[Path]:
    out = []
    for root in perms.all_workspace_roots():
        try:
            out.append(Path(root).resolve())
        except (OSError, RuntimeError):
            continue
    return out


def _holds_git(path: Path) -> bool:
    """Whether *path* is or holds a ``.git`` entry; True past the limit."""
    if path.name == ".git":
        return True
    if os.path.islink(path) or not os.path.isdir(path):
        return False
    seen = 0
    for _dir, dirs, files in os.walk(path, followlinks=False):
        seen += len(dirs) + len(files)
        if ".git" in dirs or ".git" in files or seen > _WALK_LIMIT:
            return True
    return False


def _inside(full: Path, roots: list[Path]) -> bool:
    """*full* lies strictly inside a root, holds none, and is neither git's
    data nor DELFIN's trash or undo store."""
    from . import trash_paths as _tp
    if any(_under(r, full) for r in roots):
        return False
    for root in roots:
        if full != root and _under(full, root):
            rel = full.relative_to(root).parts
            return ".git" not in rel and not _tp.in_trash(full)
    return False


def _real_dir(target: str, cwd: Path) -> Optional[Path]:
    """The directory *target*'s last component lives in, walked component
    by component from *cwd* (or ``/``); None unless every component exists
    now as a real directory."""
    cur = Path("/") if target.startswith("/") else cwd
    for comp in target.split("/")[:-1]:
        if comp in ("", "."):
            continue
        if comp == "..":
            cur = cur.parent
            continue
        cur = cur / comp
        if set(comp) & _GLOB_CHARS or os.path.islink(cur) or not os.path.isdir(cur):
            return None
    return cur


def safe_target(target: str, cwd: Path, roots: list[Path], bare: bool) -> bool:
    """Whether ``rm -rf`` of *target*, run in *cwd* (real), stays strictly
    inside a root. *bare*: only an entry of *cwd* itself is accepted."""
    if (not target or target.startswith("-") or set(target) & _UNSAFE_CHARS
            or (bare and "/" in target)):
        return False
    last = target.rstrip("/").rpartition("/")[2]
    if last in ("", ".", ".."):
        return False
    parent = _real_dir(target.rstrip("/"), cwd)
    if parent is None:
        return False
    if set(last) & _GLOB_CHARS:
        import glob as _glob
        if "[^" in last or "[[:" in last:
            return False        # bash and Python read these classes apart
        if not _inside(parent, roots):
            return False
        found = [Path(m) for m in _glob.glob(
            os.path.join(_glob.escape(str(parent)), last))]
    else:
        found = [parent / last]
    return bool(found) and all(
        not os.path.islink(f) and _inside(f, roots) and not _holds_git(f)
        for f in found)


def _rm_targets(words: list[str]) -> list[str]:
    targets, opts = [], True
    for w in words[1:]:
        if opts and w == "--":
            opts = False
        elif opts and w.startswith("-") and len(w) > 1:
            if w == "--no-preserve-root":
                return []
        else:
            targets.append(w)
    return targets


def _cd_dest(words: list[str], base: Path) -> Optional[Path]:
    """The real directory a literal ``cd`` leads to, or None."""
    if len(words) != 2:
        return None
    arg = words[1]
    if (arg.startswith("-") or set(arg) & (_UNSAFE_CHARS | _GLOB_CHARS)
            or not (arg.startswith(("/", "./", "../")) or arg in (".", "..")
                    or not os.environ.get("CDPATH"))):
        return None
    return _same_both_ways(str(base / arg))


def _same_both_ways(path: str) -> Optional[Path]:
    """*path* as a directory when bash's cd (logical: ``..`` taken off the
    path as written) and the filesystem (``..`` of where a link points)
    reach the same one; else None. ``cd l/../..`` through a link ``l ->
    a/b/c`` lands two levels above the workspace in bash and inside it on
    disk: such a cd is not followed. Absolute paths only, so the answer
    never depends on the process's own directory."""
    if not os.path.isabs(path):
        return None
    logical = os.path.normpath(path)
    if os.path.realpath(path) != logical or not os.path.isdir(logical):
        return None
    return Path(logical)


def rest_without_proven_rm(cmd: str, cwd: Any, perms: Any) -> Optional[str]:
    """The command with its in-root ``rm`` commands taken out, or None.

    Input: a shell command, the directory it starts in and the session's
    permissions (the caller has checked the mode). Output: the rest of the
    command (operators kept, every proven ``rm`` removed), which the caller
    judges again; None when the command has no ``rm`` or the module
    docstring's proof fails for any of them. Never raises."""
    if cwd is None or _GIVES_UP.search(cmd):
        return None
    try:
        import shlex
        from . import long_runs as _lr
        segs = _lr._segments(cmd)
        base: Optional[Path] = _same_both_ways(str(cwd))
        if base is None:
            return None
        roots = _roots(perms)
        if any(set(w) & set("(){}`") or w in _STRUCTURE
               for seg in segs for w in seg):
            return None
        kept: list[str] = []
        removed: list[str] = []
        before: list[list[str]] = []   # non-look commands before an rm
        pending: list[list[str]] = []
        looked, cd_seen, prev_op = True, False, ";"
        ops_after_cd: list[str] = []
        for seg in segs:
            if len(seg) == 1 and seg[0] in _lr._OPERATORS:
                kept.append(seg[0])
                prev_op = seg[0]
                if cd_seen:
                    ops_after_cd.append(seg[0])
                continue
            words = _lr._strip_words(seg)
            prefix = seg[:len(seg) - len(words)]
            head = words[0] if words else ""
            if head in ("cd", "pushd", "popd"):
                # A cd the text cannot follow leaves the directory unknown:
                # only an rm after it gives up.
                base = (_cd_dest(words, base) if head == "cd" and looked
                        and base is not None and prev_op in (";", "&&")
                        and all(p in ("builtin", "command") for p in prefix)
                        else None)
                cd_seen = True
                kept.append(shlex.join(seg))
                continue
            if head == "rm":
                targets = _rm_targets(words)
                if (base is None or (prefix and prefix != ["command"])
                        or not targets
                        or any(op != "&&" for op in ops_after_cd) or not all(
                        safe_target(t, base, roots, bare=not looked)
                        for t in targets)):
                    return None
                removed.extend(targets)
                before.extend(pending)
                pending = []
                continue
            if head not in _ONLY_LOOK or prefix:
                looked = False
                if head not in ("mkdir", "touch") or prefix:
                    pending.append(words)
            kept.append(shlex.join(seg))
        if not removed:
            return None
        names = {Path(t.rstrip("/")).name for t in removed}
        for words in before:
            for tok in words:
                if set(tok) & _GLOB_CHARS:     # `mv vendor bu?ld; rm -rf build`
                    return None
                if any(re.search(r"(?:^|/)" + re.escape(n) + r"(?:/|$)", tok)
                       for n in names):
                    return None
        return " ".join(kept)
    except Exception:
        return None
