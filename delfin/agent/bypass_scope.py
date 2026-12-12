"""What bypassPermissions runs without a question, and what it still refuses.

Bypass is the mode in which nobody is asked. Its gates are those of a careful
engineer working in their own checkout: work inside the session's roots runs,
and what reaches outside them -- a secret, a write beyond the roots, the
network, an act nothing can take back -- is still refused. Each rule below
replaces a refusal that, in the audit log of bypass sessions, stopped
ordinary work inside the roots. None of them applies to a swarm member
(``DELFIN_SWARM_RUN``), whose cage decides, or to a locked scope.

* :func:`reads_anywhere` -- a READ outside the roots needs no grant. Secrets,
  the user's own refusals, process files and the home secrets the cage
  masks are refused before it; :mod:`unasked_read_kept` lists what else
  stays out (shell rc files and histories, tool tokens, browser and chat
  profiles, system key material, DELFIN's state, other accounts' homes),
  also inside a directory or behind a glob. A shell command reads this way
  only when it is a :func:`plain_read` -- every program in it only reads.
  A file sent outward (ELN, e-mail, skill import) keeps the boundary, and
  one with a second hard link is not sent (:func:`linked_from_outside`).
* :func:`shell_write_needs_read` -- the read-before-write contract stays a
  rule of the edit tools (write_file, edit_file, apply_patch). A shell
  command that overwrites a file inside the roots does not need a prior
  read_file: the overlay, the shell change journal and the trash refusal
  (``unrestorable``) keep what it replaces restorable, or refuse it.
* :func:`in_root_delete_rest` -- an ``rm`` the text proves to delete only
  strictly inside a writable root is workspace work (``bypass_delete``):
  the deny pattern and the classifier's high-risk class judge the rest.
* :func:`unknown_dir_is_made_here` -- ``D=$(mktemp -d) ... cd "$D" &&
  python -m pytest`` (or ``cd "$(git rev-parse --show-toplevel)" &&`` of a
  repository inside the roots) runs a module the gate could not read
  beforehand. Under a cage, for a module run or an inline payload's
  imports only, that is not asked.

Rejected: relaxing the edit tools' read-before-write, and relaxing a delete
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
    """True for a bypassPermissions session whose scope is not locked and
    that is not a swarm member: no relaxation here reaches a member, whose
    cage decides what it does."""
    return (str(getattr(perms, "mode", "") or "") == BYPASS
            and not getattr(perms, "scope_locked", False)
            and not _swarm_member())


def _swarm_member() -> bool:
    return bool(os.environ.get("DELFIN_SWARM_RUN"))


def _under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


#: ``/proc/<pid>/...`` in any spelling: a process's files hold its
#: environment and arguments.
_PROC_PROCESS = re.compile(r"^/proc/(?:\d+|self|thread-self|[^/]*\$)(?:/|$)")


def _kept_from_every_read(resolved: Path) -> bool:
    """DELFIN's state directory, the home secrets a cage masks, a process's
    files, and :mod:`unasked_read_kept`'s list."""
    try:
        from . import sandbox as _sandbox
        from . import state_paths as _sp
        from . import unasked_read_kept as _kept
        guarded = [Path(_sp.state_root()).expanduser().resolve()]
        guarded += [Path(p) for p in _sandbox.home_secret_paths()]
    except Exception:
        return True
    return (any(resolved == g or _under(resolved, g) for g in guarded)
            or bool(_PROC_PROCESS.match(str(resolved)))
            or _kept.kept(resolved))


def reads_anywhere(perms: Any, resolved: Path) -> bool:
    """Whether a read of *resolved*, outside every root, needs no grant.

    Called by the read gate after the secret globs, the process files, the
    masked directories, the user's deny rules and the user's refusals of
    this session have been checked. True only under :func:`is_bypass`, for
    a path written with no unexpanded ``$`` or backtick that is neither
    kept (:func:`_kept_from_every_read`) nor a directory holding something
    kept (``unasked_read_kept.holds_kept``: ``grep -r KEY ~/.config``). A
    glob is expanded first: every match must pass the same checks and the
    secret deny list."""
    if not is_bypass(perms):
        return False
    try:
        from . import unasked_read_kept as _kept
        text = str(resolved)
        if "$" in text or "`" in text:
            return False
        names = tuple(g for g in getattr(perms, "path_deny_globs", ()) or ()
                      if "/" not in g)
        found = [Path(text)]
        if set(text) & set("*?["):
            import glob as _glob
            from .api_client import _is_secret_path
            found += [Path(m).resolve() for m in _glob.glob(text)]
            if any(_is_secret_path(perms, f) for f in found[1:]):
                return False
        return not any(_kept_from_every_read(f) or _kept.holds_kept(f, names)
                       for f in found)
    except Exception:
        return False


def linked_from_outside(perms: Any, resolved: Path) -> bool:
    """Whether a file about to be sent outward may hold a file from outside
    the roots under an in-root name: under :func:`reads_anywhere`'s rule, a
    regular file with a second hard link. Where that link lies is not known
    without a search, so every such file is held. A copy (``cp``) is not
    seen; tracking what the session copied is a follow-up."""
    if not is_bypass(perms):
        return False
    try:
        st = os.stat(resolved, follow_symlinks=False)
        import stat as _stat
        return _stat.S_ISREG(st.st_mode) and st.st_nlink > 1
    except OSError:
        return False


# --- a command that only reads ----------------------------------------------

#: Programs that read files and write none, or write only targets the write
#: gate judges: a path outside the roots named by one of them is read
#: without a grant. Their options that write elsewhere, run a program,
#: delete or link are refused by :func:`_reader_args_ok`.
_PLAIN_READERS = frozenset({
    "cat", "head", "tail", "tac", "nl", "wc", "grep", "egrep", "fgrep", "rg",
    "zgrep", "zcat", "bzcat", "xzcat", "ls", "stat", "du", "df", "tree",
    "file", "find", "diff", "cmp", "comm", "join", "paste", "cut", "tr",
    "fold", "sort", "uniq", "column", "rev", "expand", "numfmt", "strings",
    "od", "hexdump", "md5sum", "sha1sum", "sha256sum", "sha512sum", "b2sum",
    "cksum", "readlink", "realpath", "basename", "dirname", "jq", "sed",
    "awk", "echo", "printf", "test", "[", "true", "false", "pwd", "which",
    "type", "date", "sleep", "id", "whoami", "uname", "cd", "pushd", "popd",
    # Writers whose every target the write gate judges (_bash_write_targets):
    # an outside target is refused there, an inside one is workspace work.
    "mkdir", "touch", "tee", "cp",
    "set", "nproc", "git",
})
#: git subcommands that write nothing but their output. git counts as a
#: reader only in the session's own roots (no ``-C``, ``--git-dir``,
#: ``--work-tree``, ``-c``, no directory change in the command): an
#: outside repository's configuration can run a program (core.fsmonitor,
#: a diff driver).
_GIT_READS = frozenset({
    "log", "show", "diff", "status", "rev-parse", "ls-files", "ls-tree",
    "grep", "blame", "cat-file", "describe", "shortlog", "rev-list",
    "merge-base", "name-rev", "for-each-ref", "show-ref", "diff-tree",
    "diff-files", "diff-index", "check-ignore", "count-objects", "archive",
})
_GIT_WRITES_OUT = ("-o", "--output", "-O", "--open-files-in-pager",
                   "--ext-diff", "--exec")
_FIND_ACTS = frozenset({"-delete", "-exec", "-execdir", "-ok", "-okdir",
                        "-fprint", "-fprint0", "-fprintf", "-fls"})
_SED_PRINT = re.compile(r"^\s*(?:(?:\d+|\$)(?:\s*,\s*(?:\d+|\$))?)?\s*[pq]?\s*$")
_AWK_ACTS = re.compile(r"system|getline|[>|]|@|close|fflush|ENVIRON")


def _reader_args_ok(head: str, args: list[str]) -> bool:
    """The options of a plain reader that keep it a plain read."""
    if head == "find":
        return not (set(args) & _FIND_ACTS)
    if head == "sort":
        return not any(a.startswith(("-o", "--o", "--comp")) for a in args)
    if head == "rg":
        return not any(a.startswith("--pre") for a in args)
    if head == "file":
        return "-C" not in args
    if head == "set":
        return all(a[:1] in "-+" or a in ("pipefail", "errexit", "nounset",
                                          "xtrace") for a in args)
    if head == "git":
        while args and args[0] in ("--no-pager", "-P", "--no-optional-locks"):
            args = args[1:]
        return (bool(args) and args[0] in _GIT_READS and not any(
            a.startswith(_GIT_WRITES_OUT) for a in args[1:]))
    if head == "cp":      # a link would let an in-root name write outside
        return not any(a in ("-l", "-s", "--link", "--symbolic-link") or (
            a[:1] == "-" and a[1:2] != "-" and set(a[1:]) & set("ls"))
            for a in args)
    if head == "tree":
        return not any(a.startswith(("-o", "--o")) for a in args)
    if head == "uniq":
        return len([a for a in args if not a.startswith("-")]) <= 1
    if head == "sed":
        opts = [a for a in args if a.startswith("-")]
        if not set(opts) <= {"-n", "-E", "-r", "-s", "-u", "-z", "-e",
                             "--quiet", "--silent"}:
            return False
        scripts = [args[i + 1] for i, a in enumerate(args[:-1]) if a == "-e"]
        if "-e" not in opts:
            scripts = [a for a in args if not a.startswith("-")][:1]
        return bool(scripts) and all(_SED_PRINT.match(x) for x in scripts)
    if head == "awk":
        i = 0
        while i < len(args) and args[i].startswith("-"):
            if args[i] not in ("-F", "-v") and not args[i].startswith(
                    ("-F", "-v")):
                return False
            i += 2 if args[i] in ("-F", "-v") else 1
        return i < len(args) and not _AWK_ACTS.search(args[i])
    return True


def plain_read(cmd: str, perms: Any = None, start: Any = None) -> bool:
    """Whether *cmd* only reads: every simple command runs a program of
    :data:`_PLAIN_READERS` by its bare name, with options that keep it a
    read, under no wrapper or assignment but ``time``/``command``/
    ``builtin``, and nothing runs in a substitution, a here-document, a
    group, a loop or a condition. Pipes, lists and output redirections
    (judged by the write gate) are allowed. ``git`` counts only when the
    command starts (*start*) inside a writable root of *perms* and changes
    no directory. Never raises."""
    if re.search(r"`|\$\(|<\(|>\(|<<|<>", cmd):
        return False
    try:
        from . import long_runs as _lr
        segs = _lr._segments(cmd)
        own_repo = (perms is not None and start is not None
                    and perms.find_root_for(Path(start).resolve()) is not None
                    and not any(w in ("cd", "pushd", "popd")
                                for seg in segs for w in seg))
    except Exception:
        return False
    for seg in segs:
        if len(seg) == 1 and seg[0] in _lr._OPERATORS:
            continue
        words = list(seg)
        while words and words[0] in ("time", "command", "builtin"):
            words = words[1:]
        if (not words or words[0] not in _PLAIN_READERS
                or (words[0] == "git" and not own_repo)
                or any(w in ("(", ")", "{", "}") for w in words)
                or not _reader_args_ok(words[0], words[1:])):
            return False
    return True


def shell_write_needs_read(perms: Any) -> bool:
    """Whether a shell write inside the roots needs a prior read_file."""
    return not is_bypass(perms)


# --- deletes inside the roots ----------------------------------------------

def in_root_delete_rest(cmd: str, perms: Any, cwd: Any) -> Optional[str]:
    """The command with its in-root ``rm`` commands taken out, or None:
    :func:`bypass_delete.rest_without_proven_rm` under :func:`is_bypass`."""
    if not is_bypass(perms):
        return None
    from .bypass_delete import rest_without_proven_rm
    return rest_without_proven_rm(cmd, cwd, perms)


# --- a directory the command made itself ------------------------------------

_CD_TARGET = re.compile(
    r"(?:^|[;&|(\n{]|\bthen|\bdo|\belse)\s*(?:cd|pushd)\s+"
    r"(\"(?:[^\"\\]|\\.)*\"|'[^']*'|[^\s;&|)]+)(?=[\s;&|)]|$)(?=(\s*&&)?)")
_MKTEMP_SUB = r"\$\(\s*mktemp\s+-d\b[^()`;&|]*\)"
_TOPLEVEL_SUB = re.compile(r"^\$\(\s*git\s+rev-parse\s+--show-toplevel\s*\)$")
#: What may change a name, a variable or a directory change the text
#: shows: a function or alias (``mktemp() {...}``), PATH, ``+=``, unset,
#: read/mapfile and the like, ``eval``. Any of these in the command keeps
#: the question.
_REDEFINES = re.compile(r"""(?x)
    \w\s*\(\s*\) | \+= | \b(?:PATH|CDPATH|GIT_DIR|GIT_WORK_TREE)\b
  | (?:^|[\s;&|(])(?:alias|function|hash|enable|unset|mapfile|readarray|read
                  |declare|typeset|local|export|let|eval|source|printf\s+-v
                  |for|select|trap)(?=\s|$|;)""")


def _real_mktemp(sub: str) -> bool:
    """``$(mktemp -d ...)`` that makes a directory: no ``-u``/``--dry-run``."""
    return bool(re.fullmatch(_MKTEMP_SUB, sub)) and not re.search(
        r"\s(?:-[a-zA-Z]*u|--dry-run)\b", sub)


def _made_by_mktemp(name: str, cmd: str) -> bool:
    """*name* is assigned exactly once in *cmd*, from ``$(mktemp -d ...)``."""
    assigns = re.findall(rf"(?<![\w$]){re.escape(name)}=(\"?)([^\s;&|]*)", cmd)
    if len(assigns) != 1:
        return False
    m = re.search(rf"(?<![\w$]){re.escape(name)}=\"?({_MKTEMP_SUB})", cmd)
    return m is not None and _real_mktemp(m.group(1))


def _toplevel_inside(perms: Any) -> bool:
    try:
        here = Path(perms.workspace).resolve()
        from .bypass_delete import _roots
        roots = _roots(perms)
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
                     cmd) or _REDEFINES.search(cmd):
            return False
        found = [(m.group(1), m.group(2)) for m in _CD_TARGET.finditer(cmd)]
        targets = [raw for raw, _ in found]
        for i, (raw, chained) in enumerate(found):
            t = raw[1:-1] if raw[:1] in "\"'" and raw[-1:] == raw[:1] else raw
            if raw[:1] == "'" or not ("$" in t or "`" in t):
                continue                     # literal: the gate followed it
            if not chained:
                return False                 # a failed cd must stop the rest
            if _real_mktemp(t):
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
