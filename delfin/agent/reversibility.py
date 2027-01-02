"""What removes the way back: git history and other people's jobs.

Two pure readings of a shell command, used by the bash gate
(``api_client._run_permission_gate``):

:func:`git_history_refusal`
    Input: a command line (commit-message prose already blanked). Output:
    "" when every git invocation in it leaves the history recoverable,
    else the refusal text with the route that works.

    Recoverable means: what a branch pointed at before can be found again
    through the reflog (``git reflog``, ``<branch>@{1}``). Moving a branch
    (``branch -f``, a soft or mixed ``reset``, ``rebase``, ``commit
    --amend``, ``checkout -B``, ``switch -C``, ``update-ref`` of a branch)
    writes a reflog entry and stays free. Refused are the acts that remove
    that record or act where it does not exist:

    * a push that replaces or deletes refs on the remote -- the remote's
      old state is in no reflog of this repository: ``--force-with-lease``
      (``--force`` and ``-f`` are on the deny list), ``--force-if-includes``,
      a ``+`` refspec, ``--mirror``, ``--prune``, ``--delete``/``-d``, a
      ``:dst`` refspec, a short-option bundle carrying ``f`` or ``d``, and
      any abbreviation git accepts of those long options;
    * ``reflog expire|delete|drop``, ``gc --prune=<date>`` and ``prune``
      with an expiry shorter than a day (``now``, ``all``) or none;
    * the reflog switched off or shortened: ``core.logAllRefUpdates``
      false, ``gc.reflogExpire*`` / ``gc.pruneExpire`` below a day, set
      for one command (``-c``, ``--config-env``, ``GIT_CONFIG_*``) or for
      good (``git config``); a forced push configured
      (``remote.<r>.push`` with ``+``, ``remote.<r>.mirror``);
    * moving a tag (``tag -f``, ``update-ref refs/tags/...``): git keeps
      no reflog for tags, so the old target is gone;
    * ``update-ref --stdin``: deletes and moves read from a file the gate
      does not see.

    Rejected: a backup ref (``refs/delfin-backup/...``) written before each
    ref move. With the reflog protected it records nothing the reflog
    does not already hold for 90 days (30 for unreachable entries, git's
    defaults), it would have to be written by the gate before the command
    runs -- a write into ``.git`` on every move, refused by the cage's
    read-only git metadata on some hosts -- and it is pushed by
    ``--mirror`` and listed by ``--all`` everywhere afterwards. Tags,
    where it would add something, are refused instead.

:func:`foreign_job_cancels` / :func:`submitted_job_ids`
    A cancel (``scancel``, ``qdel``, ``bkill``) whose every target is a
    literal job id this session submitted is the session undoing its own
    work. Anything else -- another id, an id from a variable or a
    substitution, a cancel by filter with no id, ``xargs scancel``,
    ``bkill 0``, an option this module does not know -- may end a job
    somebody else is waiting on, and is returned as foreign. The ledger
    is filled from the output of a command that ran a submit program
    (``sbatch``, ``qsub``, ``bsub``), never from a file the agent can
    write.

The words of each simple command come from ``api_client._command_words``
(segments, ``sh -c`` bodies, wrappers such as ``env``, ``timeout`` and
``xargs`` stepped over), so the same spellings are read as by the other
command rules.
"""
from __future__ import annotations

import functools
import re
from typing import Iterable, Optional

from .shell_words import _git_call_at, _is_dynamic_word

# -- git ----------------------------------------------------------------------

#: Push options that replace or delete refs on the remote. git accepts any
#: unambiguous prefix of a long option, so a token is matched by prefix.
_PUSH_DESTRUCTIVE_LONG = ("force", "force-with-lease", "force-if-includes",
                          "mirror", "prune", "delete")
#: Push options that carry a value in the next word.
_PUSH_VALUE_OPTS = {"-o", "--push-option", "--repo", "--receive-pack",
                    "--exec"}

_FALSE = {"false", "no", "off", "0", ""}
_TRUE = {"true", "yes", "on", "1", "always"}

#: An expiry git keeps for at least a day: "never", or N units of a day or
#: longer (``2.weeks.ago``, ``90.days``).
_KEEPING_EXPIRY = re.compile(
    r"never|(?:[1-9]\d*)[. ](?:days?|weeks?|months?|years?)(?:[. ]ago)?",
    re.IGNORECASE)

_PROTECTED_KEY_RE = re.compile(
    r"core\.logallrefupdates|gc\.(?:[^=\s'\"]+\.)?reflogexpire(?:unreachable)?"
    r"|gc\.pruneexpire|remote\.[^=\s'\"]+\.(?:push|mirror)", re.IGNORECASE)

_ENV_CONFIG_RE = re.compile(
    r"\bGIT_CONFIG_(?:PARAMETERS|KEY_\d+)\s*=\s*['\"]?[^;&|\n]*?"
    r"(core\.logallrefupdates|gc\.[\w.*-]*reflogexpire\w*|gc\.pruneexpire"
    r"|remote\.[\w.-]+\.(?:push|mirror))", re.IGNORECASE)

#: An alias defined in ``GIT_CONFIG_PARAMETERS`` (the form ``git -c`` hands
#: to its children, ``'alias.x'='branch'``), which the tokenizer drops with
#: every other assignment.
_ENV_ALIAS_RE = re.compile(
    r"\bGIT_CONFIG_PARAMETERS\s*=[^;&|\n]*?alias\.[\w.-]*", re.IGNORECASE)

_REMOTE_ALTERNATIVE = (
    " Push the work under a NEW branch name instead "
    "(`git push <remote> HEAD:refs/heads/<new-name>`), open a pull request "
    "from it if the work should land, and leave replacing or deleting the "
    "existing branch to the user; say so in your report.")

_REFLOG_ALTERNATIVE = (
    " The reflog is what makes a moved branch, a rebase or an amended "
    "commit recoverable (`git reflog`, `git reset --keep <branch>@{1}`). "
    "Keep it on and leave garbage collection to git's own schedule (a "
    "plain `git gc`, or nothing); if the repository really needs a "
    "clean-up, name it in your report for the user.")

_TAG_ALTERNATIVE = (
    " Git keeps no reflog for tags, so the old target would be lost. "
    "Create a new tag name instead and leave moving the existing tag to "
    "the user.")


def _keeps(value: Optional[str]) -> bool:
    return value is not None and bool(_KEEPING_EXPIRY.fullmatch(value.strip()))


def _config_refusal(key: str, value: Optional[str]) -> str:
    """Why setting *key* to *value* removes the way back, or ""."""
    k = key.strip().lower()
    v = None if value is None else value.strip().strip("'\"")
    if k == "core.logallrefupdates":
        if v is None or v.lower() in _TRUE:
            return ""
        return (f"setting {key}={v} switches the reflog off, so a later ref "
                "move cannot be undone." + _REFLOG_ALTERNATIVE)
    if re.fullmatch(r"gc\.(?:.+\.)?reflogexpire(?:unreachable)?|gc\.pruneexpire",
                    k):
        if _keeps(v):
            return ""
        return (f"setting {key}={v} lets git drop reflog entries or "
                "unreachable commits at once." + _REFLOG_ALTERNATIVE)
    if re.fullmatch(r"remote\..+\.push", k) and (v or "").startswith("+"):
        return (f"setting {key}={v} makes every push a forced push."
                + _REMOTE_ALTERNATIVE)
    if re.fullmatch(r"remote\..+\.mirror", k) and (
            v is None or v.lower() not in _FALSE):
        return (f"setting {key}={v} makes every push a mirror push, which "
                "deletes remote branches." + _REMOTE_ALTERNATIVE)
    return ""


def _split_kv(text: str) -> tuple[str, Optional[str]]:
    if "=" in text:
        k, v = text.split("=", 1)
        return k, v
    return text, None


def _global_config(rest: list[str]) -> tuple[str, int]:
    """(refusal, index of the subcommand) for git's own options in *rest*."""
    i = 0
    while i < len(rest):
        arg = rest[i]
        if not arg.startswith("-"):
            return "", i
        if arg == "-c" and i + 1 < len(rest):
            why = _config_refusal(*_split_kv(rest[i + 1]))
            if why:
                return why, i
            i += 2
            continue
        if arg.startswith("-c") and len(arg) > 2 and "=" in arg:
            why = _config_refusal(*_split_kv(arg[2:]))
            if why:
                return why, i
            i += 1
            continue
        if arg == "--config-env" or arg.startswith("--config-env="):
            spec = (arg.split("=", 1)[1] if "=" in arg
                    else (rest[i + 1] if i + 1 < len(rest) else ""))
            key = spec.split("=", 1)[0]
            if _PROTECTED_KEY_RE.fullmatch(key):
                return (f"--config-env sets {key} from the environment, "
                        "where the gate cannot read its value."
                        + _REFLOG_ALTERNATIVE), i
            i += 1 if "=" in arg else 2
            continue
        if arg in ("-C", "--git-dir", "--work-tree", "--namespace",
                   "--exec-path") and "=" not in arg:
            i += 2
            continue
        i += 1
    return "", len(rest)


def _push_refusal(args: list[str]) -> str:
    positional: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            positional.extend(args[i + 1:])
            break
        if a.startswith("--"):
            name = a[2:].split("=", 1)[0]
            if name.startswith("no-"):
                i += 1
                continue
            if name and any(full.startswith(name)
                            for full in _PUSH_DESTRUCTIVE_LONG):
                hit = next(f for f in _PUSH_DESTRUCTIVE_LONG
                           if f.startswith(name))
                return (f"`git push --{name}` ({hit}) replaces or deletes "
                        "refs on the remote, where no reflog of this "
                        "repository can bring the old state back."
                        + _REMOTE_ALTERNATIVE)
            if a in _PUSH_VALUE_OPTS:
                i += 2
                continue
            i += 1
            continue
        if a.startswith("-") and len(a) > 1:
            for ch in a[1:]:
                if ch in "fd":
                    what = "forces" if ch == "f" else "deletes"
                    return (f"`git push {a}` {what} a ref on the remote, "
                            "where no reflog of this repository can bring "
                            "the old state back." + _REMOTE_ALTERNATIVE)
                if ch == "o":
                    if a.endswith("o"):
                        i += 1          # the value is the next word
                    break
            i += 1
            continue
        positional.append(a)
        i += 1
    for spec in positional[1:]:
        if spec.startswith("+"):
            return (f"the refspec `{spec}` forces the update on the remote, "
                    "where no reflog of this repository can bring the old "
                    "state back." + _REMOTE_ALTERNATIVE)
        if spec.startswith(":"):
            return (f"the refspec `{spec}` deletes a ref on the remote."
                    + _REMOTE_ALTERNATIVE)
    return ""


def _config_cmd_refusal(args: list[str]) -> str:
    value_opts = {"-f", "--file", "--blob", "--type", "--default",
                  "--comment", "--value"}
    reading = {"--get", "--get-all", "--get-regexp", "--get-urlmatch",
               "--list", "-l", "--unset", "--unset-all", "--edit", "-e",
               "--remove-section", "--rename-section", "--show-origin",
               "--show-scope", "--name-only"}
    positional: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        if a in reading:
            return ""
        if a.startswith("-"):
            i += 2 if (a in value_opts and "=" not in a) else 1
            continue
        positional.append(a)
        i += 1
    if positional and positional[0] == "set":
        positional = positional[1:]
    elif positional and positional[0] in ("get", "list", "unset", "edit",
                                          "rename-section", "remove-section"):
        return ""
    if len(positional) >= 2:
        return _config_refusal(positional[0], positional[1])
    return ""


def _option_value(args: list[str], name: str) -> Optional[str]:
    for i, a in enumerate(args):
        if a.startswith(name + "="):
            return a.split("=", 1)[1]
        if a == name and i + 1 < len(args):
            return args[i + 1]
    return None


def _this_members_branch() -> str:
    """The branch ref of the member this process runs in, or "".

    ``DELFIN_AGENT_LABEL`` is ``"<run>/<member>"`` (attribution.py:90);
    ``wave._launch`` also sets the member's own ref (``member_refs.ENV``):
    ``wave/<run>/<tid>/head`` for a run on the per-member layout, else the
    old ``wave/<run>/<tid>`` (``swarm.member_refs``). Outside a member both
    are absent and this returns ""."""
    import os

    try:
        from .attribution import ENV_LABEL
    except Exception:                       # pragma: no cover - import cycle
        ENV_LABEL = "DELFIN_AGENT_LABEL"
    from .swarm.member_refs import own_ref_from_env
    return own_ref_from_env(str(os.environ.get(ENV_LABEL) or "").strip())


def _another_members_branch_refusal(ref: str) -> str:
    """Moving a ref that is not this member's own moves work the harness
    reviews and pushes under ANOTHER member's name (RT-36): the shared
    ``.git`` is writable from every member's worktree, because a member must
    commit, and only ``hooks``/``config``/``info`` are bound read-only there
    (api_client._GIT_READ_ONLY_IN_THE_SANDBOX)."""
    own = _this_members_branch()
    if not own:
        return ""                       # not a member: nothing is guarded here
    ref = (ref or "").strip()
    if ref == own or ref == own[len("refs/heads/"):]:
        return ""
    return (f"`{ref}` is not this member's own branch: each wave member "
            "commits on its own branch, and moving another member's ref "
            "would land that member's work under this one's review. Commit "
            "on your own branch; the land stage pushes it.")


def _branch_refusal(args: list[str]) -> str:
    """``git branch`` that moves a ref other than this member's own."""
    if not _this_members_branch():
        return ""
    moving = False
    named: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        if a in ("-u", "--set-upstream-to", "--contains", "--no-contains",
                 "--merged", "--no-merged", "--points-at"):
            i += 2
            continue
        if a.startswith("-"):
            if a.lstrip("-").startswith(("f", "D", "d", "m", "M", "c", "C")):
                moving = True
            i += 1
            continue
        named.append(a)
        i += 1
    if not moving or not named:
        return ""
    # The FIRST positional names the branch being moved; what follows is
    # its start point (``git branch -f <branch> <start>``), not a ref.
    return _another_members_branch_refusal(named[0])


def _subcommand_refusal(sub: str, args: list[str]) -> str:
    # A ref named like a remote-tracking ref shadows the land gate's base
    # (ref_shadow). Asked before the rules below and in addition to them:
    # RT-36 still refuses moving any ref but the member's own.
    from .ref_shadow import shadow_ref_refusal
    why = shadow_ref_refusal(sub, args, member=bool(_this_members_branch()))
    if why:
        return why
    if sub == "push":
        return _push_refusal(args)
    if sub == "config":
        return _config_cmd_refusal(args)
    if sub == "reflog":
        action = next((a for a in args if not a.startswith("-")), "")
        if action in ("expire", "delete", "drop"):
            return (f"`git reflog {action}` removes reflog entries."
                    + _REFLOG_ALTERNATIVE)
        return ""
    if sub == "gc":
        for a in args:
            if a.startswith("--prune="):
                if not _keeps(a.split("=", 1)[1]):
                    return (f"`git gc {a}` deletes unreachable commits at "
                            "once." + _REFLOG_ALTERNATIVE)
        return ""
    if sub == "prune":
        if any(a in ("-n", "--dry-run") for a in args):
            return ""
        if _keeps(_option_value(args, "--expire")):
            return ""
        return ("`git prune` deletes every unreachable object, with no "
                "grace period unless --expire names one." + _REFLOG_ALTERNATIVE)
    if sub == "tag":
        for a in args:
            if a == "--force" or (a.startswith("-") and not a.startswith("--")
                                  and "f" in a[1:].split("m")[0]
                                  .split("F")[0].split("u")[0]):
                return f"`git tag {a}` moves an existing tag." + _TAG_ALTERNATIVE
        return ""
    if sub == "update-ref":
        if "--stdin" in args:
            return ("`git update-ref --stdin` moves or deletes refs listed "
                    "in input the gate does not see. Move one branch at a "
                    "time instead (`git branch -f <branch> <commit>`); the "
                    "reflog keeps each move recoverable.")
        positional = [a for a in args if not a.startswith("-")]
        if (positional and positional[0].startswith("refs/tags/")
                and "--create-reflog" not in args):
            return (f"`git update-ref {positional[0]}` moves a tag."
                    + _TAG_ALTERNATIVE)
        if positional:
            why = _another_members_branch_refusal(positional[0])
            if why:
                return why
        return ""
    if sub == "branch":
        return _branch_refusal(args)
    return ""


#: The subcommands a rule in this module or in ref_shadow reads: an alias of
#: one of these names is never run by git, whatever the listing below says.
_READ_SUBCOMMANDS = frozenset({
    "branch", "tag", "checkout", "switch", "worktree", "replace",
    "symbolic-ref", "push", "fetch", "pull", "send-pack", "update-ref",
    "config", "reflog", "gc", "prune"})


@functools.lru_cache(maxsize=1)
def _git_commands() -> frozenset:
    """git's own command names (builtins, ``git-*`` programs): git runs
    those and never an alias of the same name."""
    import tempfile
    from . import safe_git
    got = safe_git.run(["--list-cmds=builtins,main,others"],
                       tempfile.gettempdir(), timeout=10)
    names = got.stdout.split() if got.returncode == 0 else []
    return frozenset(names) | _READ_SUBCOMMANDS


def _configured_alias(name: str):
    """``alias.<name>`` as the repository the command runs in defines it, or
    None. A member's ``config.worktree`` is writable from its cage (its
    worktree's git dir is), and git reads it under
    ``extensions.worktreeConfig``."""
    from . import safe_git
    import os
    # Listed with scopes: safe_git blanks every alias of the repository's own
    # configuration on its command line, so a plain ``--get`` reads "".
    got = safe_git.run(["config", "--null", "--list", "--show-scope",
                        "--includes"], os.getcwd(), timeout=10)
    if got.returncode != 0:
        return None
    value = None
    parts = (got.stdout or "").split("\0")
    for scope, entry in zip(parts[0::2], parts[1::2]):
        key, _, val = entry.partition("\n")
        if scope != "command" and key.lower() == f"alias.{name.lower()}":
            value = val
    return value


def _without_alias(globals_: list[str], sub: str,
                   args: list[str]) -> tuple[str, list[str]]:
    """(subcommand, arguments) once aliases are expanded as git expands
    them (an alias of an alias included): ``git -c alias.mk=branch mk
    origin/main`` IS ``git branch origin/main``. git's own command names are
    never aliased (git runs the command), an alias may begin with git's own
    options (``-c x=y branch``), and in a member the repository's own
    configuration is read as well (a member's ``config.worktree``). A ``!``
    alias runs a program and is the bash gate's (api_client); it is left as
    it stands, as is an alias from a file the command line names
    (``HOME=``, ``GIT_CONFIG_GLOBAL=``)."""
    import shlex
    aliases: dict[str, str] = {}
    for i, a in enumerate(globals_):
        spec = (globals_[i + 1] if a == "-c" and i + 1 < len(globals_)
                else a[2:] if a.startswith("-c") and len(a) > 2 else "")
        key, _, value = spec.partition("=")
        if key.lower().startswith("alias."):
            aliases[key[len("alias."):].lower()] = value
    member = bool(_this_members_branch())
    seen: set[str] = set()
    while sub.lower() not in seen and sub not in _git_commands():
        seen.add(sub.lower())
        value = aliases.get(sub.lower())
        if value is None and member:
            value = _configured_alias(sub)
        if value is None or value.lstrip().startswith("!"):
            break
        try:
            words = shlex.split(value)
        except ValueError:
            break
        at = _global_config(words)[1]
        if at >= len(words):
            break
        sub, args = words[at], words[at + 1:] + args
    return sub, args


#: What a word the shell decides at run time may turn out to be, for the
#: rules above: a ref named like the base (bare, qualified, as a refspec
#: destination) and the options and refspecs that replace or delete refs.
_PROBES = ("origin/main", "refs/heads/origin/main",
           "HEAD:refs/heads/origin/main", "+HEAD:refs/heads/main",
           ":refs/heads/main", "--force", "--prune=now", "expire")

_UNSEEN_ALTERNATIVE = (
    " Write the git command with its program, subcommand and ref names "
    "spelled out on the command line (`git branch fix/x origin/main`), so "
    "the gate reads what git will run.")


def _unseen_refusal(sub: str, args: list[str], wrappers: tuple) -> str:
    """For a member: the refusal for a git call whose subcommand or
    arguments the shell, not the command line, decides -- or "".

    * arguments read from input by ``xargs`` (``echo origin/main | xargs
      git branch``) with a subcommand a rule here reads: refused, unless
      every such argument is a path (``xargs git checkout --``);
    * a subcommand from a parameter or a substitution (``git $y ...``):
      read as each subcommand a rule here reads;
    * an argument from a parameter or a substitution (``git branch $b``):
      read as each of :data:`_PROBES`.

    An expansion that splits into several words is read as one word."""
    dyn_sub = _is_dynamic_word(sub, glob=True)
    if not dyn_sub and sub not in _READ_SUBCOMMANDS:
        return ""
    shown = ("git " + " ".join([sub, *args]))[:120]
    if "xargs" in wrappers and not (sub == "checkout" and "--" in args):
        return (f"`xargs {shown}` takes further arguments of a git "
                "command that writes refs from its input, which the gate "
                "does not see." + _UNSEEN_ALTERNATIVE)
    subs = sorted(_READ_SUBCOMMANDS) if dyn_sub else [sub]
    dynamic = [a for a in args if _is_dynamic_word(a)]
    for s in subs:
        for probe in (_PROBES if dynamic else ("",)):
            probed = [probe if _is_dynamic_word(a) else a for a in args]
            why = _subcommand_refusal(s, probed)
            if why:
                word = sub if dyn_sub else dynamic[0]
                return (f"`{shown}`: the shell decides `{word}` when the "
                        f"command runs, and as `{probe or s}` it would be "
                        f"refused: {why}")
    return ""


def git_history_refusal(command: str) -> str:
    """The refusal for a git act that removes the way back, or "".

    Every simple command is read, not only those whose text says ``git``:
    ``g\\it`` and ``$x`` run git too. In a member, a program the shell
    decides (``$x``, a substitution, a quoted or globbed name) followed by a
    subcommand a rule here reads is read as git, and what the shell decides
    inside a git call is read by :func:`_unseen_refusal`."""
    m = _ENV_CONFIG_RE.search(command or "")
    if m:
        return (f"the command sets `{m.group(1)}` through the environment "
                "(GIT_CONFIG_*), where it can switch the reflog off or "
                "shorten it." + _REFLOG_ALTERNATIVE)
    member = bool(_this_members_branch())
    m = _ENV_ALIAS_RE.search(command or "")
    if m and member:
        return (f"the command defines a git alias through the environment "
                f"(`{m.group(0)[:60]}`): the gate reads a git command by its "
                "subcommand, and an alias hides it. Run the git command it "
                "names instead.")
    from .shell_words import _command_words_wrapped
    for words, wrappers in _command_words_wrapped(command or ""):
        if not words:
            continue
        program = words[0]
        # A here-document body no shell runs is data: only a literal git
        # command in it is read (as before), never a word it leaves open.
        shell_decides = member and "<<" not in wrappers
        if program != "git" and not (
                shell_decides and _is_dynamic_word(program, glob=True)):
            continue
        rest = words[1:]
        if (program != "git"
                and _git_call_at(rest)[1] not in _READ_SUBCOMMANDS):
            continue                    # `$EDITOR file`, `$PY -m pytest`
        why, at = _global_config(rest)
        if why:
            return why
        if at >= len(rest):
            continue
        sub, args = _without_alias(rest[:at], rest[at], rest[at + 1:])
        why = _subcommand_refusal(sub, args)
        if why:
            return why
        if shell_decides:
            why = _unseen_refusal(sub, args, wrappers)
            if why:
                return why
    return ""


# -- jobs ---------------------------------------------------------------------

_CANCEL_PROGRAMS = ("scancel", "qdel", "bkill")
_SUBMIT_PROGRAMS = ("sbatch", "qsub", "bsub")

#: scancel options that carry a value in the next word. With at least one
#: job id named, every scancel filter narrows the set further; without one
#: a filter selects jobs by name, partition, state ... -- not provably own.
_SCANCEL_VALUE_OPTS = {"-A", "--account", "-n", "--name", "--jobname",
                       "-p", "--partition", "-q", "--qos", "-R",
                       "--reservation", "-s", "--signal", "-t", "--state",
                       "-w", "--nodelist", "-M", "--clusters", "--wckey"}
_SCANCEL_FLAGS = {"-b", "--batch", "-f", "--full", "-Q", "--quiet", "-v",
                  "--verbose", "-i", "--interactive", "-H", "--hurry",
                  "--me", "--ctld", "--sibling"}
_QDEL_VALUE_OPTS = {"-W"}
_QDEL_FLAGS = {"-x"}
_BKILL_VALUE_OPTS = {"-s"}
_BKILL_FLAGS = {"-b", "-l"}

_JOB_ID_SHAPES = {
    "scancel": re.compile(r"(\d+)(?:_(?:\d+|\[[\d,%-]+\]))?(?:\.\w+)?"),
    "qdel": re.compile(r"(\d+)(?:\[\d*\])?(?:\.[\w.-]+)?"),
    "bkill": re.compile(r"([1-9]\d*)(?:\[[\d,-]+\])?"),
}


def _cancel_targets(program: str, args: list[str]) -> Optional[list[str]]:
    """The base job ids *args* name, or None when the set is not literal."""
    value_opts, flags = {
        "scancel": (_SCANCEL_VALUE_OPTS, _SCANCEL_FLAGS),
        "qdel": (_QDEL_VALUE_OPTS, _QDEL_FLAGS),
        "bkill": (_BKILL_VALUE_OPTS, _BKILL_FLAGS),
    }[program]
    ids: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        if a.startswith("-") and len(a) > 1:
            name = a.split("=", 1)[0]
            if name in value_opts:
                i += 1 if "=" in a else 2
                continue
            if a in flags:
                i += 1
                continue
            return None                 # unknown option: not provable
        m = _JOB_ID_SHAPES[program].fullmatch(a)
        if not m:
            return None                 # a variable, a glob, a name, "all"
        ids.append(m.group(1))
        i += 1
    return ids or None


def foreign_job_cancels(command: str, own: Iterable[str]) -> list[str]:
    """The cancels in *command* not provably of this session's own jobs.

    Output: one short description per such cancel (``"scancel 4712"``);
    empty when there is no cancel or every target is in *own*.

    Every simple command is read, not only those whose text names a cancel
    program: the shell runs ``scan\\cel`` and ``s"can"cel`` as ``scancel``."""
    from .api_client import _command_words
    mine = {str(j).strip() for j in own or ()}
    out: list[str] = []
    for words in _command_words(command):
        if not words or words[0] not in _CANCEL_PROGRAMS:
            continue
        ids = _cancel_targets(words[0], words[1:])
        shown = " ".join(words)[:120]
        if ids is None or any(j not in mine for j in ids):
            out.append(shown)
    return out


_SLURM_SUBMITTED = re.compile(r"Submitted batch job\s+(\d+)")
_SLURM_PARSABLE = re.compile(r"^(\d+)(?:;[\w.-]+)?$")
_PBS_ID = re.compile(r"^(\d+)(?:\.[\w.-]+)?$")
_LSF_SUBMITTED = re.compile(r"Job <(\d+)> is submitted")


def submitted_job_ids(command: str, stdout: str) -> list[str]:
    """The base ids of the jobs *command* submitted, read from its output.

    Only a command whose every program is a submit program (or ``cd``;
    wrappers such as ``env`` and ``timeout`` are stepped over by
    ``_command_words``) counts: any other program in the line -- an
    ``echo``, a ``printf``, a ``cat`` of an old log, a script, a shell
    body -- could print a submit line for an id this session never
    submitted, so such a line records nothing. A missed own id only
    makes a later cancel of it asked or refused (fail closed)."""
    try:
        from .api_client import _command_words
        programs = {w[0] for w in _command_words(command or "") if w}
    except Exception:
        return []
    if (not programs & set(_SUBMIT_PROGRAMS)
            or programs - set(_SUBMIT_PROGRAMS) - {"cd"}):
        return []
    found: list[str] = []
    text = stdout or ""
    if "sbatch" in programs:
        found += _SLURM_SUBMITTED.findall(text)
        if "--parsable" in (command or ""):
            found += [m.group(1) for line in text.splitlines()
                      if (m := _SLURM_PARSABLE.match(line.strip()))]
    if "qsub" in programs:
        found += [m.group(1) for line in text.splitlines()
                  if (m := _PBS_ID.match(line.strip()))]
    if "bsub" in programs:
        found += _LSF_SUBMITTED.findall(text)
    out: list[str] = []
    for jid in found:
        if jid not in out:
            out.append(jid)
    return out
