"""What bypassPermissions runs without a question, and what it still refuses.

Bypass is the mode in which nobody is asked. Its gates are those of a careful
engineer working in their own checkout: work inside the session's roots runs,
and what reaches outside them -- a secret, a write beyond the roots, the
network, an act nothing can take back -- is still refused. Each rule below
replaces a refusal that, in the audit log of bypass sessions, stopped
ordinary work inside the roots:

* :func:`reads_anywhere` -- a READ outside the roots needs no grant. Secrets,
  the user's own refusals, process files, DELFIN's state directory and the
  home secrets the cage masks stay refused; they are checked first by the
  caller or here. A swarm member keeps its cage (``DELFIN_SWARM_RUN``), and a
  locked scope keeps its folder.
* :func:`shell_write_needs_read` -- the read-before-write contract stays a
  rule of the edit tools (write_file, edit_file, apply_patch). A shell
  command that overwrites a file inside the roots does not need a prior
  read_file: the overlay, the shell change journal and the trash refusal
  (``unrestorable``) keep what it replaces restorable, or refuse it.
* :func:`in_root_delete_rest` -- an ``rm`` whose every target lies strictly
  inside a writable root is workspace work: the deny pattern and the
  classifier's high-risk class judge the rest of the command. A target that
  is a root, an ancestor of one, outside every root, inside ``.git`` or the
  trash, a variable, a ``~`` or a substitution keeps the refusal.
* :func:`unknown_dir_is_made_here` -- ``cd "$D" && python -m pytest`` where
  ``D=$(mktemp -d)`` was made by the same command (or ``cd "$(git rev-parse
  --show-toplevel)"`` of a repository inside the roots) runs a module the
  gate could not read beforehand. Under a cage, for a module run or an
  inline payload's imports only, that is not asked.

Rejected: widening any of these for a swarm member, whose cage decides what
it sees; relaxing the edit tools' read-before-write; and relaxing a delete
that the trash refusal cannot see (``find -delete``, ``git clean``, ``git
checkout --``), which stays in the classifier's high-risk class.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Any, Optional

BYPASS = "bypassPermissions"


def is_bypass(perms: Any) -> bool:
    """True for a bypassPermissions session whose scope is not locked."""
    return (str(getattr(perms, "mode", "") or "") == BYPASS
            and not getattr(perms, "scope_locked", False))


def _swarm_member() -> bool:
    return bool(os.environ.get("DELFIN_SWARM_RUN"))


def _under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def _kept_from_every_read(resolved: Path) -> bool:
    """DELFIN's state directory and the home secrets a cage masks."""
    try:
        from . import sandbox as _sandbox
        from . import state_paths as _sp
        guarded = [Path(_sp.state_root()).expanduser().resolve()]
        guarded += [Path(p) for p in _sandbox.home_secret_paths()]
    except Exception:
        return True
    return any(resolved == g or _under(resolved, g) for g in guarded)


def reads_anywhere(perms: Any, resolved: Path) -> bool:
    """Whether a read of *resolved*, outside every root, needs no grant.

    Called by the read gate after the secret globs, the process files, the
    masked directories, the user's deny rules and the user's refusals of
    this session have been checked. True only under :func:`is_bypass`, for
    a session that is not a swarm member, and for a path that is neither in
    DELFIN's state directory nor a home secret the cage masks."""
    if not is_bypass(perms) or _swarm_member():
        return False
    try:
        return not _kept_from_every_read(Path(resolved).resolve())
    except Exception:
        return False


def shell_write_needs_read(perms: Any) -> bool:
    """Whether a shell write inside the roots needs a prior read_file."""
    return not is_bypass(perms)


# --- deletes inside the roots ----------------------------------------------

_UNSAFE_CHARS = set("$~`\\{}")
_GLOB_CHARS = set("*?[]")
_LOOP_HEADS = frozenset({"for", "while", "until", "do", "select"})
#: Words after which the directory or the order of the line is not what a
#: flat reading says: no delete is taken out of such a command.
_SHELL_WORDS = frozenset({"if", "then", "elif", "else", "fi", "case",
                          "esac", "function", "eval", "exec", "source", ".",
                          "!", "(", "{"})
#: Commands that may name the delete's target before it without taking
#: anything from elsewhere: they look at it, make it, or copy into it (the
#: source stays). A move (``mv``), an unknown program or a script does not
#: qualify.
_ONLY_LOOK = frozenset({"ls", "echo", "printf", "test", "[", "stat", "du",
                        "wc", "head", "tail", "cat", "true", ":", "cp",
                        "mkdir", "touch"})


def _writable_roots(perms: Any) -> list[Path]:
    out = []
    for root in perms.all_workspace_roots():
        try:
            out.append(Path(root).resolve())
        except (OSError, RuntimeError):
            continue
    return out


def _safe_path(full: Path, roots: list[Path]) -> bool:
    """*full* (resolved) lies strictly inside a root, holds no root, and is
    neither git's own data nor DELFIN's trash or undo store."""
    from . import trash_paths as _tp
    if any(full == r or _under(r, full) for r in roots):
        return False
    for root in roots:
        if _under(full, root):
            rel = full.relative_to(root).parts
            return ".git" not in rel and not _tp.in_trash(full)
    return False


def _safe_target(target: str, cwd: Path, roots: list[Path]) -> bool:
    """Whether ``rm`` of *target*, run in *cwd*, stays strictly in a root.

    Literal names only; a glob is accepted in the last component alone,
    when its directory is strictly inside a root and every match is too.
    A link as the target refuses; links in its directory are resolved
    before the root check."""
    if not target or target.startswith("-") or set(target) & _UNSAFE_CHARS:
        return False
    head, _, last = target.rstrip("/").rpartition("/")
    if set(head) & _GLOB_CHARS:
        return False
    lexical = Path(os.path.normpath(
        target if os.path.isabs(target) else str(cwd / target)))
    if not set(last) & _GLOB_CHARS:
        return _safe_lexical(lexical, roots)
    import glob as _glob
    parent = Path(os.path.realpath(str(lexical.parent)))
    if not _safe_path(parent, roots):
        return False
    return all(_safe_lexical(Path(os.path.normpath(m)), roots)
               for m in _glob.glob(str(lexical)))


def _safe_lexical(lexical: Path, roots: list[Path]) -> bool:
    """A named path: not itself a link (``rm -rf link/`` empties what it
    names), and safe once the links of its directory are resolved."""
    if os.path.islink(str(lexical)):
        return False
    parent = Path(os.path.realpath(str(lexical.parent)))
    return _safe_path(parent / lexical.name, roots)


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


def in_root_delete_rest(cmd: str, perms: Any, cwd: Any) -> Optional[str]:
    """The command with its in-root ``rm`` commands taken out, or None.

    Input: a shell command, the session's permissions and the directory it
    starts in. Output, under :func:`is_bypass` only: the rest of the
    command (operators kept, every ``rm`` whose targets all pass
    :func:`_safe_target` removed), which the caller judges again; None
    when the command has no such ``rm``, when any ``rm`` names a target
    that is not safe, when a directory change other than ``cd <literal>``
    comes first (the directory is then not known from the text), or when
    a part of the command that runs before the delete -- anywhere, inside
    a loop -- names a target in a command that is not a mere look
    (``mv data d/ && rm -rf d`` moves files into it first). A wrapped
    ``rm`` (``sudo rm``, ``xargs rm``) is not taken out.
    """
    if not is_bypass(perms) or cwd is None:
        return None
    try:
        import shlex
        from . import long_runs as _lr
        segs = _lr._segments(cmd)
        base = Path(cwd).resolve()
        roots = _writable_roots(perms)
        if any(set(w) & set("(){}") or w in ("cd", "pushd", "popd")
               for seg in segs for w in seg[1:]) or any(
                   seg and seg[0] in _SHELL_WORDS for seg in segs):
            return None          # a subshell, a group, a cd not at the head
        kept: list = []
        removed: list[str] = []
        parts: list[list[str]] = []
        judged_upto = 0
        loop = False
        for seg in segs:
            if len(seg) == 1 and seg[0] in _lr._OPERATORS:
                kept.append(seg[0])
                continue
            words = _lr._strip_words(seg)
            head = words[0] if words else ""
            loop = loop or head in _LOOP_HEADS
            if any(w in ("-C", "-D") or w.startswith("--chdir")
                   for w in seg[:len(seg) - len(words)]):
                return None      # env -C DIR rm ...: not where it looks
            if head in ("cd", "pushd", "popd"):
                if (head != "cd" or len(words) != 2 or loop
                        or set(words[1]) & (_UNSAFE_CHARS | _GLOB_CHARS)
                        or words[1].startswith("-")):
                    return None
                base = Path(os.path.realpath(str(base / words[1])))
                kept.append(shlex.join(seg))
                continue
            if head == "rm":
                targets = _rm_targets(words)
                if not targets or not all(
                        _safe_target(t, base, roots) for t in targets):
                    return None
                removed.extend(targets)
                judged_upto = len(parts)
                continue
            kept.append(shlex.join(seg))
            parts.append(words)
        if not removed:
            return None
        names = {Path(t.rstrip("/")).name for t in removed}
        judged = parts if loop else parts[:judged_upto]
        for words in judged:
            if words and words[0] in _ONLY_LOOK:
                continue
            for tok in words:
                if any(re.search(r"(?:^|/)" + re.escape(n) + r"(?:/|$)", tok)
                       for n in names):
                    return None
        return " ".join(kept)
    except Exception:
        return None


# --- a directory the command made itself ------------------------------------

_CD_TARGET = re.compile(
    r"(?:^|[;&|(\n{]|\bthen|\bdo|\belse)\s*(?:cd|pushd)\s+"
    r"(\"(?:[^\"\\]|\\.)*\"|'[^']*'|[^\s;&|)]+)")
_MKTEMP_SUB = r"\$\(\s*mktemp\s+-d\b[^()`;&|]*\)"
_TOPLEVEL_SUB = re.compile(r"^\$\(\s*git\s+rev-parse\s+--show-toplevel\s*\)$")


def _made_by_mktemp(name: str, cmd: str) -> bool:
    """*name* is assigned exactly once in *cmd*, from ``$(mktemp -d ...)``."""
    assigns = re.findall(rf"(?<![\w$]){re.escape(name)}=(\"?)([^\s;&|]*)", cmd)
    if len(assigns) != 1:
        return False
    if re.search(rf"\b(?:read|for|declare|local|export|printf\s+-v)\b[^;&|\n]*"
                 rf"\b{re.escape(name)}\b", cmd):
        return False
    m = re.search(rf"(?<![\w$]){re.escape(name)}=\"?({_MKTEMP_SUB})", cmd)
    return m is not None


def _toplevel_inside(perms: Any) -> bool:
    try:
        here = Path(perms.workspace).resolve()
        roots = _writable_roots(perms)
        for d in (here, *here.parents):
            if (d / ".git").exists():
                return any(d == r or _under(d, r) for r in roots)
    except Exception:
        return False
    return False


def unknown_dir_is_made_here(cmd: str, perms: Any, unknown: list) -> bool:
    """Whether the unknown directories of *cmd* are ones it made itself.

    Input: the command, the permissions and the gate's list of what runs
    from a directory it could not resolve. True only under
    :func:`is_bypass`, when the shell runs in the filesystem cage, when
    each unknown item is a module run (``python -m``) or an inline
    payload's imports -- never a script file named in the command -- and
    when every ``cd``/``pushd`` into a non-literal directory leads into
    ``$(mktemp -d ...)``, a variable assigned once from it, or, as the
    first directory change, ``$(git rev-parse --show-toplevel)`` of a
    repository inside the roots. ``cd -``, ``$OLDPWD`` and ``popd`` keep
    the question.
    """
    if not is_bypass(perms) or not unknown:
        return False
    if not all(str(u).startswith(("module ", "the modules the inline"))
               for u in unknown):
        return False
    try:
        from .api_client import _bash_runs_caged
        if not _bash_runs_caged(perms):
            return False
        if re.search(r"\bpopd\b|\$\{?OLDPWD\b|(?:^|[;&|\s])cd\s+-(?:\s|$)",
                     cmd):
            return False
        targets = [m.group(1) for m in _CD_TARGET.finditer(cmd)]
        for i, raw in enumerate(targets):
            t = raw[1:-1] if raw[:1] in "\"'" and raw[-1:] == raw[:1] else raw
            if raw[:1] == "'" or not ("$" in t or "`" in t):
                continue                     # literal: the gate followed it
            if re.fullmatch(_MKTEMP_SUB, t):
                continue
            m = re.fullmatch(r"\$\{?([A-Za-z_][A-Za-z0-9_]*)\}?(/[\w./-]*)?", t)
            if m and ".." not in (m.group(2) or "") and _made_by_mktemp(
                    m.group(1), cmd):
                continue
            if i == 0 and _TOPLEVEL_SUB.match(t) and _toplevel_inside(perms):
                continue
            return False
        return bool(targets)
    except Exception:
        return False
