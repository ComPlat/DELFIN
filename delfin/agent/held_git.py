"""A git command that would rewrite a path the bypass cage holds, refused first.

Input: the paths a bypass command gets read-only
(``bypass_cage.readonly_protected``), the command text and the directory it
runs in. Output: "" (run it), or the sentence the refusal prints.

Why. git replaces a working-tree file by unlinking it and writing a new
one; under the cage a held file answers EBUSY ("unable to unlink old ...:
Device or resource busy"), and git does not undo what it already wrote.
Measured on a member-like linked worktree (bubblewrap, bypass, the text
gates on) whose ``main`` changed ``delfin/agent/api_client.py``:

* ``git checkout main``, ``git switch main``, ``git switch -c x main``
  exit 0 with HEAD moved and the old file shown as modified, so the next
  ``git commit -a`` reverts main's change;
* ``git rebase``, ``git pull --rebase``, ``git reset --merge|--keep``,
  a fast-forward ``git merge`` and ``git cherry-pick`` stop half-way: other
  files of the target are written, the member's own committed files are
  shown deleted, HEAD stays; ``git commit -a`` then commits that;
* a merge that makes a commit (``git merge``, ``--squash``, ``pull
  --no-rebase``) fails cleanly, with nothing changed.

Here such a command is not run when its target changes a held path, and
the member reads why and what to do instead. This is a guard for the
member's own tree, not a security layer: the mounts hold the files whatever
this decides, and a spelling it does not parse (``eval``, a script) still
meets only EBUSY. Any failure to tell answers "" (run it).

Which git commands: ``checkout``/``switch`` (against HEAD, restricted to
the paths after ``--`` or after the commit; ``-`` is ``@{-1}``),
``reset --hard|--merge|--keep``, ``rebase`` (against HEAD), ``merge``/``pull``
(what the other side changed since the merge base and HEAD does not already
have), ``cherry-pick``/``revert`` (what the commit or range itself changes),
``restore --source`` unless only the index is restored. A target that is
not named is the branch's upstream (``@{upstream}``); ``--abort``,
``--continue``, ``--skip`` and ``--quit`` name none and always run. Read
through: ``VAR=x``, the wrappers (``env``, ``timeout``, ``nice``, ...) with
their options, the shell's ``if``/``then``/``do``/``!``, ``sh -c`` and
``eval`` (three levels), backquotes, ``$( )``, and an alias given with
``-c alias.x=...``. An alias in a configuration file, ``xargs``, a script,
and ``bisect``/``am``/``apply``/``read-tree`` are not read: they meet
EBUSY. Read on the host through :mod:`safe_git` (no program the repository
names runs).

Cost: nothing for a command without one of these verbs; about 5 ms per
git call with one (3-5 calls for one target).
"""

from __future__ import annotations

import fnmatch
import os
import re
import shlex
from collections.abc import Iterable

#: The verbs that write the working tree from another commit.
_VERBS = frozenset({"checkout", "switch", "reset", "rebase", "merge", "pull",
                    "cherry-pick", "revert", "restore"})

#: git's global options that take the next word as their value.
_GLOBAL_WITH_VALUE = frozenset({"-C", "-c", "--git-dir", "--work-tree",
                                "--namespace", "--exec-path", "--config-env"})

#: Words that end one simple command.
_SEPARATORS = frozenset({";", "&&", "||", "|", "&", "(", ")", "{", "}",
                         "|&", ";;"})

#: What may stand before the program word of a simple command: an
#: assignment, a shell keyword, a wrapper; after a wrapper its options, and
#: the value of those in :data:`_WRAPPER_VALUE` (``timeout`` also takes its
#: duration).
_ASSIGN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*=")
_KEYWORDS = frozenset({"if", "then", "else", "elif", "do", "while", "until",
                       "!", "time"})
_WRAPPER_VALUE = {
    "command": frozenset(), "builtin": frozenset(), "nohup": frozenset(),
    "exec": frozenset({"-a"}),
    "env": frozenset({"-u", "--unset", "-C", "--chdir"}),
    "nice": frozenset({"-n", "--adjustment"}),
    "timeout": frozenset({"-k", "--kill-after", "-s", "--signal"}),
    "sudo": frozenset({"-u", "-g", "-C", "-D", "-h", "-p", "-r", "-t", "-U"}),
}

#: Shells whose ``-c`` argument is itself a command line, and how deep such
#: nesting (``sh -c``, ``eval``) is read.
_SHELLS = frozenset({"sh", "bash", "dash", "zsh", "ksh"})
_MAX_DEPTH = 3

#: Options that continue or end a stopped command: no target, no refusal.
_WAY_OUT = frozenset({"--abort", "--continue", "--skip", "--quit"})

#: Most target words looked up per command.
_MAX_TARGETS = 8


def _commands(cmd: str, depth: int = 0) -> list[list[str]]:
    """The simple commands of *cmd* as word lists ([] when it does not
    split), those inside ``sh -c`` and ``eval`` included. A backquote
    outside quotes ends a command as ``$(`` does."""
    try:
        lex = shlex.shlex(cmd.replace("\n", " ; ").replace("`", " ; "),
                          posix=True, punctuation_chars=True)
        lex.whitespace_split = True
        words = list(lex)
    except ValueError:
        return []
    out: list[list[str]] = [[]]
    redirect = False
    for w in words:
        if redirect:
            redirect = False                    # the redirection's target
        elif w in _SEPARATORS:
            out.append([])
        elif set(w) <= set("<>&") and set(w) & set("<>"):
            # `2>&1`, `> log`: the operator, its target and a file
            # descriptor before it are no words of the command.
            redirect = True
            if out[-1] and out[-1][-1].isdigit():
                out[-1].pop()
        else:
            out[-1].append(w)
    found: list[list[str]] = []
    for c in out:
        c = _program(c)
        if not c:
            continue
        inner = _nested(c)
        if inner is not None:
            if depth < _MAX_DEPTH:
                found += _commands(inner, depth + 1)
            continue
        found.append(c)
    return found


def _program(words: list[str]) -> list[str]:
    """*words* from the program word on: assignments, keywords and wrappers
    (with their options) dropped."""
    i = 0
    while i < len(words):
        w = words[i]
        if _ASSIGN.match(w) or w in _KEYWORDS:
            i += 1
            continue
        takes = _WRAPPER_VALUE.get(os.path.basename(w))
        if takes is None:
            break
        i += 1
        while i < len(words) and (words[i].startswith("-")
                                  or _ASSIGN.match(words[i])):
            i += 2 if words[i] in takes else 1
        if os.path.basename(w) == "timeout" and i < len(words):
            i += 1                                  # the duration
    return words[i:]


def _nested(words: list[str]) -> str | None:
    """The command line ``eval`` or ``sh -c`` runs, or None."""
    prog = os.path.basename(words[0])
    if prog == "eval":
        return " ".join(words[1:])
    if prog in _SHELLS:
        for k, w in enumerate(words[1:-1], 1):
            if not w.startswith("-") or w.startswith("--"):
                break
            if "c" in w[1:]:
                return words[k + 1]
    return None


def _git_call(words: list[str], cwd: str) -> tuple[str, str, list[str]] | None:
    """(directory, verb, arguments) of a ``git`` call: *words* from the
    program word on (:func:`_program`). An alias given with ``-c
    alias.<name>=<value>`` is expanded; one starting ``!`` is a command
    line, read for its own git call."""
    if not words or os.path.basename(words[0]) != "git":
        return None
    j, where = 1, cwd
    aliases: dict[str, str] = {}
    while j < len(words) and words[j].startswith("-"):
        opt = words[j]
        if opt in _GLOBAL_WITH_VALUE and j + 1 < len(words):
            if opt == "-C":
                where = os.path.join(where, words[j + 1])
            elif opt == "-c" and words[j + 1].lower().startswith("alias."):
                name, _, value = words[j + 1][6:].partition("=")
                aliases[name.lower()] = value
            j += 2
            continue
        j += 1
    if j >= len(words):
        return None
    verb, args = words[j], words[j + 1:]
    value = aliases.get(verb.lower())
    if value is not None:
        if value.startswith("!"):
            for c in _commands(value[1:] + " " + shlex.join(args), 1):
                call = _git_call(c, where)
                if call is not None:
                    return call
            return None
        try:
            parts = shlex.split(value)
        except ValueError:
            return None
        if not parts:
            return None
        verb, args = parts[0], parts[1:] + args
    if verb not in _VERBS:
        return None
    return where, verb, args


def _targets(verb: str, args: list[str]) -> tuple[list[str], list[str], bool]:
    """(target words, pathspecs, writes the tree) for one call."""
    paths: list[str] = []
    dashdash = "--" in args
    if dashdash:
        k = args.index("--")
        args, paths = args[:k], args[k + 1:]
    if _WAY_OUT & set(args):
        return [], [], False
    if verb == "reset" and not {"--hard", "--merge", "--keep"} & set(args):
        return [], [], False
    if verb == "restore":
        # Only --source names a commit; the other words are paths. Only
        # --staged (without --worktree) leaves the working tree alone.
        srcs = [args[i + 1] for i, a in enumerate(args[:-1])
                if a in ("-s", "--source")]
        srcs += [a.split("=", 1)[1] for a in args if a.startswith("--source=")]
        specs = [a for a in args if not a.startswith("-") and a not in srcs]
        short = "".join(a[1:] for a in args
                        if a.startswith("-") and not a.startswith("--"))
        staged = "S" in short or "--staged" in args
        tree = "W" in short or "--worktree" in args
        return srcs, paths + specs, bool(srcs) and (tree or not staged)
    words: list[str] = []
    skip = False
    for a in args:
        if skip:
            skip = False
        elif verb in ("checkout", "switch") and a in ("-b", "-B", "-c", "-C",
                                                      "--orphan"):
            skip = True
        elif verb in ("checkout", "switch") and a == "-":
            words.append("@{-1}")
        elif not a.startswith("-"):
            words.append(a)
    if verb == "checkout" and not dashdash and len(words) >= 2:
        # `checkout <commit> <path>...`: the paths follow the commit.
        words, paths = words[:1], words[1:]
    if verb == "pull" and len(words) >= 2:
        # `pull <remote> <branch>`: the remote's tracking ref, or the local
        # branch for the repository itself (`.`).
        words = [w if words[0] == "." else f"{words[0]}/{w}"
                 for w in words[1:]]
    return words[:_MAX_TARGETS], paths, True


def _run(args: list[str], cwd: str):
    from . import safe_git
    return safe_git.run(args, cwd, timeout=10.0)


def _commit(word: str, cwd: str) -> str:
    r = _run(["rev-parse", "-q", "--verify", "--end-of-options",
              f"{word}^{{commit}}"], cwd)
    return r.stdout.strip() if r.returncode == 0 else ""


def _changed(a: str, b: str, rels: list[str], cwd: str) -> list[str]:
    r = _run(["diff-tree", "-r", "--name-only", "--no-renames", a, b, "--",
              *rels], cwd)
    return r.stdout.split() if r.returncode == 0 else []


def _plain(spec: str) -> tuple[str, bool]:
    """(the path of a pathspec without its magic, whether it is relative
    to the top: ``:/``, ``:(top)``)."""
    if spec.startswith(":("):
        magic, _, rest = spec[2:].partition(")")
        return rest, "top" in magic.split(",")
    if spec.startswith(":/"):
        return spec[2:], True
    return spec, False


def _under(rel: str, specs: list[str]) -> bool:
    """Whether a pathspec of *specs* reaches *rel*: the path, a directory
    above or below it, or (a wildcard in it) the text before the first
    wildcard as a prefix of *rel* -- more than git's glob matches, never
    less."""
    for s in specs:
        cut = min((s.find(ch) for ch in "*?[" if ch in s), default=-1)
        if cut >= 0:
            if rel.startswith(s[:cut]) or fnmatch.fnmatchcase(rel, s):
                return True
            continue
        if (s in (".", "") or rel == s.rstrip("/")
                or rel.startswith(s.rstrip("/") + "/")
                or s.startswith(rel.rstrip("/") + "/")):
            return True
    return False


def refusal(held: Iterable[str], cmd: str, cwd) -> str:
    """The reason *cmd* is not run, or "" (module docstring). *held* are
    real paths. Never raises."""
    try:
        held = list(held)
        if not held or "git" not in cmd:
            return ""
        for words in _commands(cmd):
            call = _git_call(words, str(cwd))
            if call is None:
                continue
            where, verb, args = call
            why = _one(held, where, verb, args)
            if why:
                return why
        return ""
    except Exception:
        return ""


def _one(held: list[str], where: str, verb: str, args: list[str]) -> str:
    targets, specs, writes = _targets(verb, args)
    if not writes:
        return ""
    top = _run(["rev-parse", "--show-toplevel"], where)
    if top.returncode != 0:
        return ""
    top_real = os.path.realpath(top.stdout.strip())
    # Pathspecs below are relative to the top, and so are the paths after
    # `--` (relative to where git runs).
    specs = [os.path.relpath(os.path.join(top_real if top else where, s),
                             top_real) if s else "."
             for s, top in map(_plain, specs)]
    where = top_real
    rels = sorted({os.path.relpath(p, top_real) for p in held
                   if p.startswith(top_real.rstrip("/") + "/")})
    if specs:
        rels = [r for r in rels if _under(r, specs)]
    if not rels:
        return ""
    head = _commit("HEAD", where)
    if not head:
        return ""
    hit: list[str] = []
    if verb in ("cherry-pick", "revert"):
        # A range `a..b` (or `a...b`): what it changes, from its base.
        for t in targets:
            a, dots, b = t.partition("...") if "..." in t else t.partition("..")
            if not dots:
                continue
            a, b = _commit(a or "HEAD", where), _commit(b or "HEAD", where)
            base = (_run(["merge-base", a, b], where).stdout.strip()
                    if a and b else "")
            if base:
                hit += _changed(base, b, rels, where)
        targets = [t for t in targets if ".." not in t]
    commits = [c for c in (_commit(t, where) for t in targets) if c]
    if not targets and verb in ("merge", "pull", "rebase"):
        commits = [c for c in [_commit("@{upstream}", where)] if c]
    for c in commits:
        if verb in ("cherry-pick", "revert"):
            hit += _changed(f"{c}^", c, rels, where)
        elif verb in ("merge", "pull"):
            base = _run(["merge-base", head, c], where).stdout.strip()
            theirs = set(_changed(base, c, rels, where)) if base else set()
            hit += [r for r in _changed(head, c, rels, where) if r in theirs]
        else:
            hit += _changed(head, c, rels, where)
    if not hit:
        return ""
    names = ", ".join(sorted(set(hit))[:4])
    return (f"`git {verb}` would rewrite {names}, which bypassPermissions "
            "holds read-only in this worktree (a protected file). git cannot "
            "replace it here (EBUSY), and a checkout, switch, rebase or "
            "fast-forward then stops half-way: the old file stays and looks "
            "modified, other files of the target are written, and the next "
            "`git commit -a` would undo the target's change. Do not "
            "merge, rebase or switch onto it here; current main is merged "
            "into a copy of the branch at landing. If the work needs that "
            "change of the protected file, say so in PR.md")
