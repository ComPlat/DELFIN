"""Refuse moving the branch of the shared checkout.

Input: a shell command and the directory it runs in. Output of
:func:`refusal`: "" when the command moves no branch of a shared checkout,
else the refusal text with the routes that work.

A *shared checkout* is the checkout this process imports DELFIN from
(``Path(delfin.__file__).parents[1]``) and the one the running dashboard
names in ``DELFIN_SHARED_CHECKOUT``. Everyone works from main there: a
``git switch`` / ``git checkout <branch>`` in it moves every person and
agent session on it at once, and a session that stays open keeps running
the modules it imported before the move. Testing a branch is a preview
(the dashboard header's ⎇ menu and ▶ Test: its own worktree and server);
work on a branch happens in a worktree (``enter_worktree``).

A *branch move* is a git invocation (``git [-C dir] ...``, after ``cd dir``
in the same command line) of ``switch`` (any form but ``--help``), or of
``checkout`` with ``-b``/``-B``/``--orphan``/``--detach``, or with exactly
one operand, no ``--``, that names a commit (``git rev-parse --verify``),
``-`` included. ``git checkout -- <file>`` and ``git checkout <ref> --
<file>`` restore files and are not moves.

Rejected: matching the command text only (``git checkout README.md`` is a
restore, ``git checkout feat`` a move -- only the repository can tell);
refusing every git write in the shared checkout (a commit on main by a
maintainer, a fetch, a status are unaffected by this rule).
"""

from __future__ import annotations

import os
import shlex
import subprocess
from pathlib import Path
from typing import Iterable, Optional

from . import safe_git

ENV = "DELFIN_SHARED_CHECKOUT"
_SEPARATORS = {";", "&&", "||", "|", "&", "\n"}


def _git(cwd, *args: str) -> subprocess.CompletedProcess:
    return safe_git.run(args, cwd, timeout=15)


def _toplevel(path) -> Optional[Path]:
    r = _git(path, "rev-parse", "--show-toplevel")
    if r.returncode != 0 or not r.stdout.strip():
        return None
    try:
        return Path(r.stdout.strip()).resolve()
    except OSError:
        return None


def shared_checkouts(env=None) -> list[Path]:
    env = os.environ if env is None else env
    out: list[Path] = []
    try:
        import delfin
        code = Path(delfin.__file__).resolve().parent.parent
        if safe_git.is_checkout(code):
            out.append(code)
    except Exception:
        pass
    named = str(env.get(ENV) or "").strip()
    if named:
        top = _toplevel(named)
        if top is not None:
            out.append(top)
    return out


def _segments(command: str) -> list[list[str]]:
    try:
        lex = shlex.shlex((command or "").replace("\n", " ; "), posix=True,
                          punctuation_chars=";&|")
        lex.whitespace_split = True
        toks = list(lex)
    except ValueError:
        return []
    segs: list[list[str]] = [[]]
    for t in toks:
        if t in _SEPARATORS or set(t) <= set(";&|"):
            segs.append([])
        else:
            segs[-1].append(t)
    return [s for s in segs if s]


#: The ``git worktree`` sub-commands that change or delete a worktree's
#: REGISTRATION under the shared ``<repo>/.git/worktrees/<name>``, or move
#: its administrative link. ``list`` and ``add`` are not here: the first
#: reads, the second creates a registration of its own.
_WORKTREE_ADMIN_SUBCOMMANDS = frozenset({"prune", "remove", "move", "repair",
                                        "unlock"})


def _worktree_admin(words: list[str]) -> str:
    """The ``worktree`` sub-command when *words* administers another
    worktree, else ""."""
    while words and "=" in words[0] and words[0].split("=", 1)[0].isidentifier():
        words = words[1:]
    if not words or os.path.basename(words[0]) != "git":
        return ""
    i = 1
    while i < len(words) and words[i].startswith("-"):
        # git's own options, with the value of the ones that take one.
        if words[i] in ("-C", "-c", "--git-dir", "--work-tree", "--namespace") \
                and i + 1 < len(words):
            i += 2
            continue
        i += 1
    if i >= len(words) or words[i] != "worktree":
        return ""
    rest = words[i + 1:]
    sub = next((w for w in rest if not w.startswith("-")), "")
    return sub if sub in _WORKTREE_ADMIN_SUBCOMMANDS else ""


def worktree_admin_refusal(command: str) -> str:
    """Why *command* would change a worktree's shared administration, or "".

    A worktree's administrative entry lives under ``<repo>/.git/worktrees/
    <name>``, which every checkout of that repository shares. ``prune``
    deletes the entry of every worktree whose directory it cannot see, and
    it is blind exactly where a swarm member runs: the cage's ``/tmp`` and
    the member's home are fresh tmpfs, so a sibling's checkout reads as gone
    and its registration goes with it -- the checkout then fails with
    "fatal: not a git repository ... .git/worktrees/<name>" mid-work
    (measured 2026-12-04: five members ran prune, two people's checkouts
    broke). ``remove``, ``move``, ``repair`` and ``unlock`` act on the same
    entries just as directly, so they are refused with it.

    This is the text tier only: the mount keeps the other entries read-only
    inside the cage, and the harness locks what it creates, so a spelling
    this function has not thought of is still held.
    """
    for words in _segments(command):
        if words and words[0] == "cd" and len(words) >= 2:
            continue
        sub = _worktree_admin(words)
        if sub:
            return (
                f"`git worktree {sub}` changes a worktree's shared "
                "registration under .git/worktrees/, and the harness owns "
                "those: a prune cannot see a sibling's directory inside a "
                "cage (its /tmp is a fresh tmpfs) and deletes the live "
                "entry, which breaks that checkout mid-work. The harness "
                "locks the worktrees it creates and removes them itself. "
                "HINT: `git worktree list` reads them; to work on a branch "
                "of your own, enter_worktree(base_ref=\"origin/main\") and "
                "leave the removal to exit_worktree.")
    return ""


#: ``git config`` options that WRITE the file, including the ones that
#: name which file. A plain ``git config <key> <value>`` writes too, and is
#: matched separately (see :func:`repository_config_write_refusal`).
_CONFIG_WRITE_LONG = ("--unset", "--unset-all", "--replace-all", "--add",
                      "--rename-section", "--remove-section", "--edit")
_CONFIG_FILE_OPTS = ("--local", "--worktree", "--file", "-f",
                     "--global", "--system")


def _config_write(words: list[str]) -> Optional[str]:
    """The sub-command of a ``git config`` that writes the repository's
    configuration, else None. Reads (``--get``, ``--list``, ``--get-all``)
    and ``--unset-all``'s read-shaped cousins are left alone."""
    while words and "=" in words[0] and words[0].split("=", 1)[0].isidentifier():
        words = words[1:]
    if not words or os.path.basename(words[0]) != "git":
        return None
    i = 1
    while i < len(words) and words[i] in ("-C", "-c") and i + 1 < len(words):
        i += 2
    while i < len(words) and words[i].startswith("-") and words[i] not in ("config",):
        i += 1
    if i >= len(words) or words[i] != "config":
        return None
    rest = words[i + 1:]
    if any(a in ("-l", "--list", "--get", "--get-all", "--get-regexp",
                 "--get-urlmatch", "-e") and a != "-e" for a in rest):
        return None
    for a in rest:
        if a in _CONFIG_WRITE_LONG:
            return a
    # `git config <key> [<value>]` -- a write when no read option was
    # named and at least one non-option operand is present.
    operands = [a for a in rest if not a.startswith("-")]
    if operands and not any(a in _CONFIG_FILE_OPTS or a.startswith("--")
                            for a in rest):
        return operands[0]
    return None


def repository_config_write_refusal(command: str) -> str:
    """Why *command* would rewrite a repository's git configuration, or "".

    ``<repo>/.git/config`` is the same file for every worktree of the
    repository. ``gc.worktreePruneExpire``, ``gc.pruneExpire``,
    ``core.logAllRefUpdates``, a ``core.hooksPath`` -- one write there
    applies to every checkout at once, including the ones other sessions
    and the dashboard are running from, and it outlives the command that
    made it. That is how one session turned the worktree prune back on for
    everyone after it had been switched off (2026-12-04).

    A read stays a read: ``--get``, ``--list`` and ``--get-regexp`` name no
    write, and ``git config --get core.bare`` is not this rule's.

    Two narrower rules answer first, and are left to do so. The keys a
    command runs as a program are ``_git_program_config_write``'s, which
    asks in every mode. A key whose VALUE removes the way back (a reflog
    switch, a mirror push, a prune expiry) is ``reversibility``'s: it names
    the specific consequence and, with it, the route that works, and a
    generic "the harness owns the file" answer would replace that with
    less. So this rule is the last one asked about a config write, and it
    catches the writes those two do not consider dangerous -- which are
    still shared state nobody but the harness should set.
    """
    try:
        from . import reversibility as _reversibility
    except Exception:
        _reversibility = None
    for words in _segments(command):
        if words and words[0] == "cd" and len(words) >= 2:
            continue
        wrote = _config_write(words)
        if wrote and _reversibility is not None:
            if _reversibility.git_history_refusal(command):
                return ""
        if wrote:
            return (
                f"`git config {wrote}` writes the repository's configuration, "
                "which every worktree of it shares: gc.worktreePruneExpire, "
                "gc.pruneExpire and core.logAllRefUpdates there change what "
                "happens to every member's checkout at once, and the write "
                "outlives this command. The harness owns that file. HINT: "
                "`git config --get <key>` and `git config --list` read it; "
                "a setting that should change for one command goes in `git "
                "-c <key>=<value> <command>`.")
    return ""


def _moves(words: list[str], cwd: Path) -> Optional[tuple[Path, str]]:
    """``(directory, sub-command text)`` when *words* is a branch move."""
    while words and "=" in words[0] and words[0].split("=", 1)[0].isidentifier():
        words = words[1:]
    if not words or os.path.basename(words[0]) != "git":
        return None
    i, where = 1, cwd
    while i < len(words) and words[i].startswith("-"):
        w = words[i]
        if w == "-C" and i + 1 < len(words):
            p = Path(os.path.expanduser(words[i + 1]))
            where = p if p.is_absolute() else where / p
            i += 2
            continue
        if w in ("-c", "--git-dir", "--work-tree", "--namespace") and i + 1 < len(words):
            i += 2
            continue
        i += 1
    if i >= len(words):
        return None
    sub, rest = words[i], words[i + 1:]
    if sub == "switch":
        if any(a in ("-h", "--help") for a in rest):
            return None
        return where, " ".join(words[i:])
    if sub != "checkout":
        return None
    if "--" in rest:
        return None
    if any(a in ("-b", "-B", "--orphan", "--detach") or a.startswith("--orphan=")
           for a in rest):
        return where, " ".join(words[i:])
    operands = [a for a in rest if not a.startswith("-") or a == "-"]
    if len(operands) != 1:
        return None
    op = operands[0]
    if op == "-":
        return where, " ".join(words[i:])
    if _git(where, "rev-parse", "--verify", "--quiet",
            f"{op}^{{commit}}").returncode == 0:
        return where, " ".join(words[i:])
    return None


def refusal(command: str, cwd, *, shared: Optional[Iterable] = None) -> str:
    """The refusal for *command* run in *cwd*, or "".

    Two rules, and the worktree one does not depend on *cwd* being a shared
    checkout: a worktree's registration under ``.git/worktrees/`` is shared
    by every checkout of ONE repository, whether or not that repository is
    the one DELFIN runs from (a swarm works in the harness's repository, a
    session in a user's). The branch-move rule does depend on it and is
    answered second, so the message a caller gets is the one that applies
    to what it asked.
    """
    if "git" not in (command or ""):
        return ""
    other = worktree_admin_refusal(command) or repository_config_write_refusal(command)
    if other:
        return other
    try:
        shared_tops = [Path(p).resolve() for p in
                       (shared if shared is not None else shared_checkouts())]
    except OSError:
        return ""
    if not shared_tops:
        return ""
    here = Path(cwd or ".")
    for words in _segments(command):
        if words and words[0] == "cd" and len(words) >= 2:
            p = Path(os.path.expanduser(words[1]))
            here = p if p.is_absolute() else here / p
            continue
        hit = _moves(words, here)
        if hit is None:
            continue
        where, text = hit
        top = _toplevel(where)
        if top is None or top not in shared_tops:
            continue
        return (
            f"blocked: `git {text}` would move the branch of the shared "
            f"checkout {top}, which everyone works from and which stays on "
            "main (other sessions and the dashboard run its code). "
            "HINT: for a change and its pull request, "
            "enter_worktree(base_ref=\"origin/main\"), commit there, "
            "`git push -u origin HEAD:<user>/<topic>`, then "
            "`gh pr create --head <user>/<topic>`; to run or test an existing "
            "branch, enter_worktree(base_ref=\"<branch>\"); to only create "
            "one, `git branch <name> origin/main` (no switch). For the user "
            "to try a branch in the dashboard: pick it in the header's ⎇ "
            "menu; ▶ Test opens it in its own worktree and server.")
    return ""
