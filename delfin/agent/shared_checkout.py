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


def member_session(env=None) -> bool:
    """Whether this process is a swarm MEMBER, not a person's session.

    ``wave._launch`` hands a member its two markers and nothing else
    (``DELFIN_SWARM_RUN`` and ``DELFIN_AGENT_LABEL`` ``"<run>/<member>"``);
    the same pair is what ``attribution.from_env`` reads to attribute a
    member's own model calls to its run. An ordinary session -- the person's
    terminal, the dashboard, an operator's ``delfin-agent ops`` -- sets
    neither, and none of the worktree rules below are about it.

    The distinction is not cosmetic. The rule below exists because a member
    runs UNATTENDED: nobody approves its commands, so a text rule is the only
    thing between it and another checkout's registration. A person's session
    has a confirmation dialog, and there the same rule turned an approved
    ``git config user.name`` and ``git worktree prune`` into a hard refusal
    nobody could lift -- including DELFIN's own ops output recommending the
    latter.
    """
    env = os.environ if env is None else env
    return bool(str(env.get("DELFIN_SWARM_RUN") or "").strip()
                or str(env.get("DELFIN_AGENT_LABEL") or "").strip())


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

    A person's own session is NOT this rule's. It exists because a swarm
    member runs with nobody to approve anything; an operator's ``git worktree
    prune`` is the documented repair and DELFIN's own ops output recommends
    it (see :func:`member_session`).

    This is the text tier only, and only a friendly refusal on top: the MOUNT
    is the control. Inside a member's cage the shared git directory is
    read-only except the member's own objects, its own ``worktrees/`` entry,
    its own branch refs and the lock files a commit needs
    (:func:`cage_write_grants`), so a spelling this function has not thought
    of still cannot write there.
    """
    if not member_session():
        return ""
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
                "entry, which breaks that checkout mid-work. This refusal is "
                "the friendly one; the cage keeps the shared git directory "
                "read-only either way. HINT: `git worktree list` reads them; "
                "to work on a branch of your own, "
                "enter_worktree(base_ref=\"origin/main\") and leave the "
                "removal to exit_worktree.")
    return ""


#: ``git config`` options that WRITE the file, including the ones that
#: name which file. A plain ``git config <key> <value>`` writes too, and is
#: matched separately (see :func:`repository_config_write_refusal`).
_CONFIG_WRITE_LONG = ("--unset", "--unset-all", "--replace-all", "--add",
                      "--rename-section", "--remove-section", "--edit", "-e")
#: ``git config`` options that name the file (and take a value).
_CONFIG_FILE_OPTS = ("--local", "--worktree", "--file", "-f",
                     "--global", "--system", "--blob")
#: ... of which these name a file that is NOT this repository's: the user's
#: own ``~/.gitconfig`` (``--global``), the machine's (``--system``), or one
#: this command names (``--file``/``-f``/``--blob``). A write there does not
#: reach ``<repo>/.git/config``, so this rule is not about it -- and a member
#: has a confirmation dialog for its own files, which a hard refusal removed
#: even after the person said yes (measured: ``git config --global
#: user.email``). ``--local`` and ``--worktree`` STAY writes: both land in the
#: repository's shared git directory, which is exactly what this rule guards.
_CONFIG_OTHER_FILE_OPTS = ("--global", "--system", "--file", "-f", "--blob")
#: Options that consume the next word, so it is not an operand. The bare
#: TYPE selectors (``--bool``, ``--int``, ``--path``, ``--expiry-date``) are
#: NOT here: git reads ``git config --bool core.bare false`` as key and
#: value, and consuming ``core.bare`` there would hide a real write.
_CONFIG_VALUE_OPTS = ("--type", "--default", "--comment",
                      "--file", "-f", "--blob", "-C", "--worktree",
                      "--value", "--url")
#: ``git config`` sub-commands that write. git 2.46 added the verb forms;
#: ``get``, ``list`` and ``describe`` are reads and none of their own.
_CONFIG_WRITE_VERBS = ("set", "unset", "rename-section", "remove-section", "edit")
#: ``git config`` sub-commands that only read.
_CONFIG_READ_VERBS = ("get", "list", "describe")


def _config_write(words: list[str]) -> Optional[str]:
    """The sub-command of a ``git config`` that writes the repository's
    configuration, else None.

    Only a WRITE counts, and it is named by the command, not inferred from
    the presence of an operand. Three shapes write: an explicit write option
    (``--unset``, ``--add``, ``--edit`` ...), an explicit write verb (git
    2.46's ``set``/``unset``), or the positional form ``git config <key>
    <value>`` -- exactly two operands after the options.

    Everything else is a read, which matters because the gate asks "is this
    a WRITE?" and answers a read with a hard refusal. Measured on the
    branch this replaces: ``git config core.pager`` (the documented way to
    read one key) and ``git config get <key>`` were refused as writes, and
    ``--bool``/``--local``/``-f`` were read as the key itself, so every
    ``git config --local <key> <value>`` slipped through as a read.

    Rejected: treating any operand as a write (it refuses reads), and
    treating any ``--``-prefixed token as a write (it refuses ``--bool``,
    which is a read shape, and lets ``--file=`` writes through).
    """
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
                 "--get-urlmatch") for a in rest):
        return None
    for a in rest:
        if a in _CONFIG_WRITE_LONG:
            return a
    # Split the options from the operands. An option that takes a value
    # consumes the next word; --opt=value carries its own. -C is git's
    # "run there" option and may stand after the sub-command too.
    operands: list[str] = []
    other_file = False
    j = 0
    while j < len(rest):
        a = rest[j]
        if a.startswith("-"):
            if a in _CONFIG_OTHER_FILE_OPTS or a.split("=", 1)[0] in _CONFIG_OTHER_FILE_OPTS:
                other_file = True
            if a in _CONFIG_VALUE_OPTS and j + 1 < len(rest):
                j += 2
                continue
            j += 1
            continue
        operands.append(a)
        j += 1
    if not operands:
        return None
    if operands[0] in _CONFIG_READ_VERBS:
        return None
    if operands[0] in _CONFIG_WRITE_VERBS:
        return operands[0] if not other_file else None
    # ``git config <key> <value>``: two operands, the second the value.
    if len(operands) >= 2:
        return operands[0] if not other_file else None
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
    try:
        from .api_client import _git_program_config_write as _program_key
    except Exception:
        _program_key = None
    for words in _segments(command):
        if words and words[0] == "cd" and len(words) >= 2:
            continue
        wrote = _config_write(words)
        if not wrote:
            continue
        # NOT for a person's session. This rule answers for a member that runs
        # with nobody to approve anything; an operator's git has its own
        # confirmation dialog, and a hard refusal there could not be lifted
        # even after the person said yes (measured: `git config user.name`,
        # `git worktree prune` -- the second one DELFIN's own ops output
        # recommends).
        if not member_session():
            continue
        if _reversibility is not None:
            if _reversibility.git_history_refusal(command):
                return ""
        # The key that makes git RUN a program (a pager, an editor, a hook, an
        # alias starting with "!") is the program-key tier's: it ASKS, in
        # every mode, and names the program. Answering it here first turned
        # that question into a refusal nobody could answer (measured:
        # credential.helper, core.hooksPath, `git config --edit`).
        if _program_key is not None and _program_key(command):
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

    Three rules, and they answer for different populations:

    * the worktree and the config rule belong to a MEMBER session
      (:func:`member_session`): nobody approves a member's commands, so the
      text is the only thing between it and another checkout's registration;
    * the branch-move rule applies to every session, because a session that
      switches the shared checkout's branch moves every other session and the
      dashboard running on it, whoever asked.

    The worktree rule does not depend on *cwd* being a shared checkout: a
    worktree's registration under ``.git/worktrees/`` is shared by every
    checkout of ONE repository, whether or not that repository is the one
    DELFIN runs from (a swarm works in the harness's repository, a session in
    a user's). The branch-move rule does depend on it and is answered last, so
    the message a caller gets is the one that applies to what it asked.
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


# ---------------------------------------------------------------------------
# What a member's cage may write inside the SHARED git directory
# ---------------------------------------------------------------------------
# A member's shell runs with nobody to approve anything, and the command it
# runs chooses what to write. A rule that reads the command can only know the
# spellings somebody thought of -- measured 2026-12-05 on the text rule this
# replaces: an alias, ``git -c`` with a config key, ``GIT_CONFIG_*``,
# ``env``/``command``/``time``/``nice``, ``bash -c``, ``eval``, ``$G``,
# ``$(echo git)``, ``xargs``, a Python ``subprocess.run``, and every
# ``--local``/``--bool``/``-f`` config write reached the shared repository. A
# path that is not writable is not writable however it is named, so the MOUNT
# below is the control and the text rules above are only a friendly refusal on
# top.
#
# What a member's own work needs, and nothing else:
#
# * ``<common>/objects/`` -- a commit writes loose objects; ``objects/info/``
#   holds the commit-graph's lock and ``objects/pack/`` the packs git may add;
# * its OWN ``<common>/worktrees/<admin>/`` -- the gitdir of the linked
#   worktree it stands in (index, HEAD, ORIG_HEAD, MERGE_MSG);
# * its own branch: ``refs/heads/wave/<run>/<tid>`` and the matching
#   ``logs/refs/heads/...``. git writes a ref by renaming ``<ref>.lock`` onto
#   ``<ref>``, so it is the parent DIRECTORY that must be writable;
# * ``packed-refs`` and ``info/refs`` -- only when the file itself exists, so
#   packing refs and ``update-server-info`` keep working. A file is judged by
#   its own inode, so granting one file leaves every other name in
#   ``<common>/`` read-only;
# * ``gc.log.lock`` -- only when it exists. ``git gc --auto`` runs at the END
#   of a successful commit and writes that one lock. Everything else ``gc``
#   would rewrite (``config`` included) stays read-only, so a plain ``git gc``
#   still fails closed.
#
# ``config``, ``hooks/``, ``info/`` as a whole, every other
# ``worktrees/<name>`` and every other ref stay read-only.
#
# Rejected: granting ``<common>/`` and carving the rest out. Landlock only
# grants, and each carve-out costs one path-beneath rule per directory entry
# (:func:`landlock_exec._grant_except`), while the member's branch name is the
# only ref whose path is known in advance -- two rules. Rejected too: leaving
# ``config`` writable, as it was on 2026-12-04 when a member set
# ``gc.worktreePruneExpire`` for the whole repository.


def own_git_dir(worktree) -> Optional[Path]:
    """``<common>/worktrees/<admin>`` of the linked worktree at *worktree*,
    or None.

    Resolved by git, never by ``.git/worktrees/<tid>``: a task id is reused
    between waves and git then picks ``a1`` for the second registration, so
    the directory named after the id belongs to an earlier run. This is the
    same mistake the harness made when it looked for the lock at
    ``<repo>/.git/worktrees/<tid>/locked``.
    """
    r = _git(worktree, "rev-parse", "--path-format=absolute", "--absolute-git-dir")
    if r.returncode != 0 or not r.stdout.strip():
        return None
    try:
        return Path(r.stdout.strip()).resolve()
    except OSError:
        return None


def own_branch(worktree) -> str:
    """The branch checked out at *worktree*, or "" for a detached HEAD."""
    r = _git(worktree, "rev-parse", "--abbrev-ref", "HEAD")
    name = r.stdout.strip() if r.returncode == 0 else ""
    return "" if name in ("", "HEAD") else name


def cage_write_grants(worktree) -> tuple[Optional[Path], str, list[str]]:
    """What a member's cage may write in the shared git directory (see the
    module docstring). Never raises: a workspace that is no worktree answers
    ``(None, "", [])`` and the caller grants nothing extra."""
    own = own_git_dir(worktree)
    if own is None:
        return None, "", []
    common = own.parent.parent if own.parent.name == "worktrees" else own
    branch = own_branch(worktree)
    grants: list[str] = [str(Path(worktree).resolve())]
    grants.append(str(own))
    for name in ("objects", "objects/info", "objects/pack"):
        p = common / name
        if p.is_dir():
            grants.append(str(p))
    for name in ("packed-refs", "info/refs", "gc.log.lock"):
        p = common / name
        if p.exists():
            grants.append(str(p))
    if branch:
        ref = common / "refs" / "heads" / branch
        # git writes a ref by renaming <ref>.lock onto <ref>, so the
        # DIRECTORY is what must be writable; a file grant cannot be
        # replaced. Both are added: the file keeps the path open should the
        # directory be refused (a looser layer), the directory is what git
        # actually needs.
        if ref.parent.is_dir():
            grants.append(str(ref.parent))
        if ref.exists():
            grants.append(str(ref))
        log = common / "logs" / "refs" / "heads" / branch
        if log.parent.is_dir():
            grants.append(str(log.parent))
    out: list[str] = []
    for g in grants:
        if g not in out:
            out.append(g)
    return own, branch, out


def overlapping(grants, roots) -> list[str]:
    """The paths in *grants* that a write ROOT would already make writable.

    ``roots`` are the coarse write directories a cage grants anyway (the
    session's workspace roots). A grant beneath one of them needs no rule of
    its own -- and, more importantly, ``--read-only`` must NOT be applied to
    such a path: it would refuse the member's own checkout.
    """
    out: list[str] = []
    for g in grants:
        g = str(g).rstrip("/") or "/"
        for r in roots:
            r = str(r).rstrip("/") or "/"
            if g == r or g.startswith(r + "/"):
                out.append(g)
                break
    return out


def read_only_paths(worktree, already_writable=()) -> list[str]:
    """Paths under the shared git directory a member's cage must NOT write.

    Everything the shared directory holds that is not in
    :func:`cage_write_grants`: ``config``, ``hooks/``, ``info/``, every other
    ``worktrees/<name>`` and every other ref. The list is built from entries
    that EXIST, because a Landlock rule for a missing path grants nothing and
    a stale name would only mislead. Paths in *already_writable* are left out:
    there the enclosing write root already decides, and a ``--read-only``
    carve-out of the member's own checkout would break it.
    """
    own, _branch, grants = cage_write_grants(worktree)
    if own is None:
        return []
    common = own.parent.parent if own.parent.name == "worktrees" else own
    granted = {str(g).rstrip("/") for g in grants}
    writable = {str(p).rstrip("/") for p in already_writable}
    cands: list[str] = []
    for name in ("config", "config.worktree", "hooks", "info"):
        cands.append(str(common / name))
    wt = common / "worktrees"
    try:
        for entry in sorted(os.listdir(wt)):
            cands.append(str(wt / entry))
    except OSError:
        pass
    for name in ("HEAD", "packed-refs", "index"):
        cands.append(str(common / name))
    refs = common / "refs"
    for sub in ("heads", "tags", "remotes", "notes"):
        p = refs / sub
        if not p.is_dir():
            continue
        for dirpath, dirnames, filenames in os.walk(p):
            for d in dirnames:
                cands.append(os.path.join(dirpath, d))
            for f in filenames:
                cands.append(os.path.join(dirpath, f))
    logs = common / "logs"
    if logs.is_dir():
        for dirpath, dirnames, filenames in os.walk(logs):
            for d in dirnames:
                cands.append(os.path.join(dirpath, d))
            for f in filenames:
                cands.append(os.path.join(dirpath, f))
    out: list[str] = []
    for c in cands:
        if not os.path.exists(c):
            continue
        key = str(c).rstrip("/")
        if key in granted or key in writable:
            continue
        # A path already beneath a read-only entry needs no second rule.
        if any(key.startswith(o.rstrip("/") + "/") for o in out):
            continue
        out.append(key)
    return out
def narrow_cage_grants(worktree, roots, git_roots=()):
    """The mount decision for a member's cage, in one place.

    Input: the directory the command runs in; the coarse write roots the cage
    grants anyway (the session's workspace roots and its ``--write`` extras);
    the git directories the builder would make writable (``<git dir>`` and
    ``<common dir>``, as ``rev-parse --git-dir/--git-common-dir`` names them).
    Output: ``(write_roots, dropped, read_only)``.

    ``write_roots`` is *roots* plus the member's own grants
    (:func:`cage_write_grants`); ``dropped`` are the entries of *git_roots*
    that must NOT stay writable -- the shared directory, unless a workspace
    root already covers it; ``read_only`` is everything under that directory
    which stays read-only (:func:`read_only_paths`).

    A person's session, or a workspace that is no git worktree, answers
    ``(roots, [], [])``: nothing to narrow, and nothing to carve out. The
    caller adds each ``read_only`` path with ``--read-only`` (Landlock) or
    ``--ro-bind-try`` (bwrap); both layers refuse a write there and neither
    can be spelled around from the command line.
    """
    roots = [str(r) for r in roots]
    git_roots = [str(g).rstrip("/") for g in git_roots]
    if not member_session():
        return roots, [], []
    own, _branch, grants = cage_write_grants(worktree)
    if own is None:
        return roots, [], []
    merged = list(roots)
    for g in grants:
        if g not in merged:
            merged.append(g)
    kept = {g.rstrip("/") for g in grants}

    def _covered(p: str) -> bool:
        return any(p == r.rstrip("/") or p.startswith(r.rstrip("/") + "/")
                   for r in merged)

    dropped = [g for g in git_roots if g not in kept and not _covered(g)]
    read_only = read_only_paths(worktree, already_writable=merged)
    return merged, dropped, read_only
