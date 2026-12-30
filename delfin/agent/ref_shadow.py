"""A wave member must not write a ref whose name shadows the base.

The land gate compares a member's branch with its base, ``origin/main``. git
resolves a bare ``origin/main`` through ``refs/origin/main``,
``refs/tags/origin/main`` and ``refs/heads/origin/main`` BEFORE
``refs/remotes/origin/main`` (``git help revisions``), and the shared
repository's ``refs/`` is writable from every member's worktree (a member must
commit). So ``git branch origin/main HEAD~3`` in a member's worktree makes every
later bare ``origin/main`` -- a diff, an archive, a reviewer's range -- read the
member's own commit: the gate then reviews three commits and lands the rest
unreviewed.

:func:`shadow_ref_refusal` reads one git invocation and refuses it when it
CREATES, RENAMES or UPDATES such a ref. The names a remote "owns" are those of
:func:`delfin.agent.swarm.base_ref.configured_remotes` (one place: the land
gate's own list), plus ``origin``, the default base's remote, so a repository
whose remotes cannot be read is still guarded for the base every wave uses.
Refused, for a remote ``<r>``:

* a ref ``<r>``, ``<r>/...``, ``refs/<r>/...``, ``refs/heads/<r>/...`` or
  ``refs/tags/<r>/...`` written by ``branch`` (create, ``-f``, ``-m/-M``,
  ``-c/-C``), ``checkout -b/-B/--orphan``, ``switch -c/-C/--orphan``,
  ``worktree add -b/-B``, ``tag``, ``symbolic-ref`` (either name: a HEAD
  pointed at ``refs/heads/origin/main`` creates it on the next commit), and
  the destination of a ``push`` or ``fetch`` refspec (``push .
  HEAD:refs/heads/origin/main``);
* a ``push`` or ``fetch`` refspec whose destination is the remote-tracking
  ref itself (``refs/remotes/<r>/...``) and whose source is not that remote:
  ``git fetch . HEAD~3:refs/remotes/origin/main`` moves the base, not a
  shadow of it. ``git fetch origin`` and ``git fetch origin
  main:refs/remotes/origin/main`` stay free.

Read-only uses stay free: ``checkout --detach origin/main``, ``branch
--contains origin/main``, ``log origin/main``, ``branch --list 'origin/*'``,
a start point (``checkout -b fix origin/main``) and deleting a shadow
(``branch -d origin/main``). ``update-ref`` of any ref but the member's own is
refused by the RT-36 rule already (:mod:`delfin.agent.reversibility`), and
that rule is unchanged.

A command line is not the only way to write a ref -- a program can write
``.git/refs/heads/origin/main`` as a file -- so this is the first line, not the
last: the land gate resolves its base as the fully qualified
``refs/remotes/<base>`` (:func:`delfin.agent.swarm.base_ref.refresh_base`),
which no shadow reaches.
"""
from __future__ import annotations

import os

#: The remote every wave's default base names (``gitrefs.DEFAULT_BASE``).
DEFAULT_REMOTE = "origin"

#: ``git branch`` flags that only read or delete: with one of them no branch
#: is created or renamed, whatever the positionals are.
_BRANCH_READ_LONG = {"--list", "--all", "--remotes", "--show-current",
                     "--delete", "--verbose", "--unset-upstream",
                     "--edit-description", "--format", "--sort"}
_BRANCH_READ_SHORT = set("lardDv")
#: ``git branch`` flags that take the next word as a value (not a name).
_BRANCH_VALUE = {"-u", "--set-upstream-to", "--contains", "--no-contains",
                 "--merged", "--no-merged", "--points-at", "--format",
                 "--sort", "--color", "--column"}
#: ``git tag`` flags that only read or delete.
_TAG_READ_LONG = {"--list", "--delete", "--verify", "--contains",
                  "--no-contains", "--merged", "--no-merged", "--points-at",
                  "--column", "--sort", "--format"}
_TAG_READ_SHORT = set("ldvn")
_TAG_VALUE = {"-m", "--message", "-F", "--file", "-u", "--local-user",
              "--cleanup", "--sort", "--format", "--contains",
              "--no-contains", "--merged", "--no-merged", "--points-at",
              "--color", "--column", "-n"}
#: Options of ``fetch``/``push`` that take the next word as a value.
_TRANSFER_VALUE = {"--depth", "--deepen", "--shallow-since",
                   "--shallow-exclude", "--upload-pack", "-j", "--jobs",
                   "--negotiation-tip", "--refmap", "-o", "--server-option",
                   "--filter", "--submodule-prefix",
                   "--recurse-submodules-default", "--push-option", "--repo",
                   "--receive-pack", "--exec"}


def _remotes() -> set[str]:
    """The configured remotes of the repository the command runs in, and
    ``origin`` always (see the module docstring)."""
    from .swarm.base_ref import configured_remotes
    try:
        got = configured_remotes(os.getcwd(), timeout=10)
    except Exception:                       # a guard never raises
        got = []
    return set(got) | {DEFAULT_REMOTE}


def _shadowed(ref: str, remotes: set[str]) -> str:
    """The remote whose tracking refs ``ref`` would shadow, or ""."""
    name = (ref or "").strip().lstrip("+")
    for prefix in ("refs/heads/", "refs/tags/", "refs/"):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    for remote in sorted(remotes):
        if name == remote or name.startswith(remote + "/"):
            return remote
    return ""


def _tracking(ref: str, remotes: set[str]) -> str:
    """The remote whose tracking ref ``ref`` IS (``refs/remotes/<r>/...``)."""
    name = (ref or "").strip().lstrip("+")
    for remote in sorted(remotes):
        if name.startswith(f"refs/remotes/{remote}/"):
            return remote
    return ""


def _refusal(ref: str, remote: str) -> str:
    return (f"`{ref}` would shadow the remote-tracking refs of `{remote}`: git "
            f"reads a bare `{remote}/...` through refs/heads and refs/tags "
            f"before refs/remotes, so every later `{remote}/main` -- the land "
            "gate's base included -- would name this ref instead of the "
            "remote's. Name the branch after its work; to look at the base, "
            f"use `git checkout --detach {remote}/main` or `git log "
            f"{remote}/main`.")


def _positionals(args: list[str], value_opts: set[str]) -> tuple[list[str], list[str]]:
    """(positional words, option words) of ``args``; a value option's next
    word is neither, and everything after ``--`` is positional."""
    pos: list[str] = []
    opts: list[str] = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            pos.extend(args[i + 1:])
            break
        if a.startswith("-") and a != "-":
            opts.append(a)
            i += 2 if (a in value_opts and "=" not in a) else 1
            continue
        pos.append(a)
        i += 1
    return pos, opts


def _reads_only(opts: list[str], long_read: set[str], short_read: set[str]) -> bool:
    for o in opts:
        if o.startswith("--"):
            if o.split("=", 1)[0] in long_read:
                return True
        elif set(o[1:]) & short_read:
            return True
    return False


def _branch_names(args: list[str]) -> list[str]:
    """The names ``git branch`` would write."""
    pos, opts = _positionals(args, _BRANCH_VALUE)
    renaming = any(o in ("--move", "--copy") or (
        not o.startswith("--") and set(o[1:]) & set("mMcC")) for o in opts)
    if renaming:
        return pos[-1:]                 # -m [<old>] <new>: the new name
    if _reads_only(opts, _BRANCH_READ_LONG, _BRANCH_READ_SHORT):
        return []
    return pos[:1]                      # <name> [<start-point>]


def _created_by_flag(args: list[str], flags: set[str]) -> list[str]:
    """The names a branch-creating flag (``-b``, ``-c``, ``--orphan``) gives:
    the next word, the ``--flag=<name>`` and the stuck ``-b<name>`` forms,
    and a short bundle that ends in the flag (``-qb <name>``)."""
    out = []
    for i, a in enumerate(args):
        if a == "--":
            break
        nxt = args[i + 1] if i + 1 < len(args) else ""
        if a.startswith("--"):
            if "=" in a and a.split("=", 1)[0] in flags:
                out.append(a.split("=", 1)[1])
            elif a in flags and nxt:
                out.append(nxt)
        elif a.startswith("-") and len(a) > 1:
            if a in flags and nxt:
                out.append(nxt)
            elif a[:2] in flags:
                out.append(a[2:])               # -b<name>
            elif "-" + a[-1] in flags and nxt:
                out.append(nxt)                 # -qb <name>
    return out


def _refspec_dsts(args: list[str]) -> tuple[str, list[str]]:
    """(repository, destinations) of a ``push``/``fetch``/``pull`` command.

    Only a ``<src>:<dst>`` refspec names a destination the command chooses: a
    fetch without one writes no named ref, and a push without one writes the
    ref its source already is.
    """
    pos, _ = _positionals(args, _TRANSFER_VALUE)
    if not pos:
        return "", []
    dsts = [spec.split(":", 1)[1] for spec in pos[1:] if ":" in spec]
    return pos[0], [d for d in dsts if d]


def shadow_ref_refusal(sub: str, args: list[str], *, member: bool) -> str:
    """The refusal for git subcommand ``sub`` with ``args``, or "".

    ``member`` is whether the command runs in a wave member (only a member's
    refs are shared with the gate that judges it).
    """
    if not member:
        return ""
    if sub == "branch":
        names = _branch_names(args)
    elif sub in ("checkout", "switch"):
        names = _created_by_flag(args, {"-b", "-B", "-c", "-C", "--create",
                                        "--force-create", "--orphan"})
    elif sub == "worktree":
        names = _created_by_flag(args, {"-b", "-B"}) if args[:1] == ["add"] else []
    elif sub == "tag":
        pos, opts = _positionals(args, _TAG_VALUE)
        names = ([] if _reads_only(opts, _TAG_READ_LONG, _TAG_READ_SHORT)
                 else pos[:1])
    elif sub == "symbolic-ref":
        # ``symbolic-ref <name> <ref>`` writes; one positional only reads.
        pos, opts = _positionals(args, {"-m"})
        deleting = "-d" in opts or "--delete" in opts
        names = pos[:2] if len(pos) >= 2 and not deleting else []
    elif sub in ("push", "fetch", "pull", "send-pack"):
        repo, names = _refspec_dsts(args)
        if names:
            remotes = _remotes()
            for dst in names:
                remote = _tracking(dst, remotes)
                if remote and repo != remote:
                    return (f"`{dst}` is the remote-tracking ref of `{remote}`, "
                            f"and this {sub} would set it from `{repo}`: the "
                            "land gate's base would then be this commit, not "
                            f"the remote's. `git fetch {remote}` refreshes it.")
            for dst in names:
                remote = _shadowed(dst, remotes)
                if remote:
                    return _refusal(dst, remote)
        return ""
    else:
        return ""
    if not names:
        return ""
    remotes = _remotes()
    for name in names:
        remote = _shadowed(name, remotes)
        if remote:
            return _refusal(name, remote)
    return ""
