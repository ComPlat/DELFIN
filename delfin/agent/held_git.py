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
the paths after ``--``), ``reset --hard|--merge|--keep``, ``rebase``
(against HEAD), ``merge``/``pull`` (what the other side changed since the
merge base and HEAD does not already have), ``cherry-pick``/``revert``
(what the commit itself changes), ``restore --source``. A target that is
not named is the branch's upstream (``@{upstream}``). Read on the host
through :mod:`safe_git` (no program the repository names runs).

Cost: nothing for a command without one of these verbs; about 5 ms per
git call with one (3-5 calls for one target).
"""

from __future__ import annotations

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

#: What may stand before the program word of a simple command.
_ASSIGN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*=")
_WRAPPERS = frozenset({"command", "exec", "env", "nice", "nohup", "time",
                       "builtin"})

#: Most target words looked up per command.
_MAX_TARGETS = 8


def _commands(cmd: str) -> list[list[str]]:
    """The simple commands of *cmd* as word lists ([] when it does not
    split)."""
    try:
        lex = shlex.shlex(cmd.replace("\n", " ; "), posix=True,
                          punctuation_chars=True)
        lex.whitespace_split = True
        words = list(lex)
    except ValueError:
        return []
    out: list[list[str]] = [[]]
    for w in words:
        if w in _SEPARATORS:
            out.append([])
        else:
            out[-1].append(w)
    return [c for c in out if c]


def _git_call(words: list[str], cwd: str) -> tuple[str, str, list[str]] | None:
    """(directory, verb, arguments) of a ``git`` call among *words*."""
    i = 0
    while i < len(words) and (_ASSIGN.match(words[i])
                              or words[i] in _WRAPPERS):
        i += 1
    if i >= len(words) or os.path.basename(words[i]) != "git":
        return None
    j, where = i + 1, cwd
    while j < len(words) and words[j].startswith("-"):
        opt = words[j]
        if opt in _GLOBAL_WITH_VALUE and j + 1 < len(words):
            if opt == "-C":
                where = os.path.join(where, words[j + 1])
            j += 2
            continue
        j += 1
    if j >= len(words) or words[j] not in _VERBS:
        return None
    return where, words[j], words[j + 1:]


def _targets(verb: str, args: list[str]) -> tuple[list[str], list[str], bool]:
    """(target words, pathspecs, writes the tree) for one call."""
    paths: list[str] = []
    if "--" in args:
        k = args.index("--")
        args, paths = args[:k], args[k + 1:]
    if verb == "reset" and not {"--hard", "--merge", "--keep"} & set(args):
        return [], [], False
    if verb == "restore":
        # Only --source names a commit; the other words are paths.
        srcs = [args[i + 1] for i, a in enumerate(args[:-1])
                if a in ("-s", "--source")]
        srcs += [a.split("=", 1)[1] for a in args if a.startswith("--source=")]
        specs = [a for a in args if not a.startswith("-") and a not in srcs]
        return srcs, paths + specs, bool(srcs)
    words: list[str] = []
    skip = False
    for a in args:
        if skip:
            skip = False
        elif verb in ("checkout", "switch") and a in ("-b", "-B", "-c", "-C",
                                                      "--orphan"):
            skip = True
        elif not a.startswith("-"):
            words.append(a)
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


def _under(rel: str, specs: list[str]) -> bool:
    return any(s in (".", "") or rel == s.rstrip("/")
               or rel.startswith(s.rstrip("/") + "/")
               or s.startswith(rel.rstrip("/") + "/") for s in specs)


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
    specs = [os.path.relpath(os.path.join(where, s), top_real) for s in specs]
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
    commits = [c for c in (_commit(t, where) for t in targets) if c]
    if not targets and verb in ("merge", "pull", "rebase"):
        commits = [c for c in [_commit("@{upstream}", where)] if c]
    hit: list[str] = []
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
