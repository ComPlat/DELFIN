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

* a ``git replace`` that writes ``refs/replace/<id>`` (``replace <id>
  <with>``, ``--edit``, ``--graft``): every reader then reads the base
  commit as another commit. The harness's own git reads ignore
  replacements altogether (``GIT_NO_REPLACE_OBJECTS``, :mod:`safe_git`).

A refspec PATTERN (``refs/heads/wave/r1/*:refs/*``) is refused when its
expansion can reach such a name, names are compared case-folded (a loose
ref on a case-insensitive file system), long options are read with git's
own prefix rule (``--sor`` is ``--sort``) against git's own option tables,
and ``git -c alias.<x>=<words> x`` is read as the words
(:func:`delfin.agent.reversibility._without_alias`).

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

#: git's own option tables (``git branch -h``, ``git tag -h``): long name ->
#: whether it takes the NEXT word as its value. An option whose value is
#: optional (``--color[=<when>]``, ``--column``, ``--track``, ``--abbrev``)
#: takes one only stuck, so it is False here. git accepts any unambiguous
#: prefix of a long name (``--sor`` is ``--sort``), and so does
#: :func:`_options`.
_BRANCH_LONG = {
    "verbose": False, "quiet": False, "track": False, "no-track": False,
    "set-upstream-to": True, "unset-upstream": False, "color": False,
    "remotes": False, "contains": True, "no-contains": True, "abbrev": False,
    "all": False, "delete": False, "move": False, "omit-empty": False,
    "copy": False, "list": False, "show-current": False,
    "create-reflog": False, "edit-description": False, "force": False,
    "merged": True, "no-merged": True, "column": False, "sort": True,
    "points-at": True, "ignore-case": False, "recurse-submodules": False,
    "format": True}
_TAG_LONG = {
    "list": False, "sort": True, "color": False, "contains": True,
    "no-contains": True, "merged": True, "no-merged": True,
    "points-at": True, "format": True, "ignore-case": False,
    "omit-empty": False, "annotate": False, "sign": False,
    "local-user": True, "force": False, "delete": False, "verify": False,
    "message": True, "file": True, "trailer": True, "edit": False,
    "cleanup": True, "create-reflog": False, "column": False}
#: Short options that take a value (the rest of the bundle, else the next
#: word), and those whose value is optional (only the rest of the bundle).
_BRANCH_SHORT_VALUE, _BRANCH_SHORT_OPTIONAL = set("u"), set("t")
_TAG_SHORT_VALUE, _TAG_SHORT_OPTIONAL = set("mFu"), set("n")
#: The options with which ``git branch`` / ``git tag`` list, verify or
#: delete and create nothing. ``--sort``, ``--format``, ``--column`` and
#: ``-v`` are NOT among them: ``git branch --sort=refname origin/main`` and
#: ``git tag --column origin/main`` create the ref (measured, git 2.43).
_BRANCH_READS = ({"list", "delete", "all", "remotes", "show-current",
                  "unset-upstream", "edit-description", "contains",
                  "no-contains", "merged", "no-merged", "points-at"},
                 set("ldDar"))
_BRANCH_RENAMES = ({"move", "copy"}, set("mMcC"))
_TAG_READS = ({"list", "delete", "verify", "contains", "no-contains",
               "merged", "no-merged", "points-at"}, set("ldvn"))
#: The short letters of a long mode option: ``--no-list`` switches ``-l``
#: off as well, and ``git branch -l --no-list x`` CREATES x (git 2.43).
_SHORT_OF = {"list": "l", "delete": "dD", "all": "a", "remotes": "r",
             "move": "mM", "copy": "cC", "verify": "v"}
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


def _pattern_reaches(name: str, roots: list[str]) -> bool:
    """Whether the refspec pattern ``name`` (one ``*``, which matches across
    ``/``) can expand to a name under one of ``roots``."""
    fixed = name.split("*", 1)[0]
    return any(root.startswith(fixed) or fixed.startswith(root)
               for root in roots)


def _shadowed(ref: str, remotes: set[str]) -> str:
    """The remote whose tracking refs ``ref`` would shadow, or "".

    Compared case-folded: on a case-insensitive file system (macOS,
    Windows) the loose ref ``refs/heads/ORIGIN/main`` is the file git opens
    for ``refs/heads/origin/main``."""
    name = (ref or "").strip().lstrip("+").casefold()
    if "*" in name:
        for remote in sorted(remotes):
            if _pattern_reaches(name, [f"{p}{remote.casefold()}" for p in (
                    "refs/heads/", "refs/tags/", "refs/", "")]):
                return remote
        return ""
    for prefix in ("refs/heads/", "refs/tags/", "refs/"):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    for remote in sorted(remotes):
        r = remote.casefold()
        if name == r or name.startswith(r + "/"):
            return remote
    return ""


def _tracking(ref: str, remotes: set[str]) -> str:
    """The remote whose tracking ref ``ref`` IS (``refs/remotes/<r>/...``),
    case-folded like :func:`_shadowed`."""
    name = (ref or "").strip().lstrip("+").casefold()
    for remote in sorted(remotes):
        root = f"refs/remotes/{remote.casefold()}/"
        if name.startswith(root) or ("*" in name
                                     and _pattern_reaches(name, [root])):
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


def _long_name(word: str, table: dict) -> str:
    """The full long option ``--word`` names: itself, the one entry it is an
    unambiguous prefix of, or a ``no-`` negation (which takes no value)."""
    name = word[2:].split("=", 1)[0]
    if name in table:
        return name
    hits = [full for full in table if full.startswith(name)]
    if len(hits) == 1:
        return hits[0]
    return name


def _options(args: list[str], long_table: dict, short_value: set[str],
             short_optional: set[str]) -> tuple[list[str], set[str], set[str]]:
    """(positionals, long names, short letters) of ``args`` as git's
    parse-options reads them: a value is the stuck rest of a short bundle
    (``-mnote``), else the next word when the bundle ends in a value letter
    (``-am note``), and the next word of a long option that takes one."""
    pos: list[str] = []
    longs: set[str] = set()
    shorts: set[str] = set()
    i = 0
    while i < len(args):
        a = args[i]
        i += 1
        if a == "--":
            pos.extend(args[i:])
            break
        if a.startswith("--"):
            name = _long_name(a, long_table)
            if name not in long_table and name.startswith("no-"):
                # ``--no-<mode>`` (any unambiguous prefix) turns the mode off
                # again, its short letters included; a later one turns it on.
                off = _long_name("--" + name[3:], long_table)
                longs.discard(off)
                shorts.difference_update(_SHORT_OF.get(off, ""))
                continue
            longs.add(name)
            if "=" not in a and long_table.get(name):
                i += 1
        elif a.startswith("-") and a != "-":
            for k, ch in enumerate(a[1:], start=1):
                shorts.add(ch)
                if ch in short_value:
                    if k == len(a) - 1:
                        i += 1
                    break
                if ch in short_optional:
                    break
        else:
            pos.append(a)
    return pos, longs, shorts


def _any(longs: set[str], shorts: set[str], which: tuple[set[str], set[str]]) -> bool:
    return bool(longs & which[0] or shorts & which[1])


def _branch_names(args: list[str]) -> list[str]:
    """The names ``git branch`` would write."""
    pos, longs, shorts = _options(args, _BRANCH_LONG, _BRANCH_SHORT_VALUE,
                                  _BRANCH_SHORT_OPTIONAL)
    if _any(longs, shorts, _BRANCH_RENAMES):
        return pos[-1:]                 # -m [<old>] <new>: the new name
    if _any(longs, shorts, _BRANCH_READS):
        return []
    return pos[:1]                      # <name> [<start-point>]


def _tag_names(args: list[str]) -> list[str]:
    """The name ``git tag`` would write."""
    pos, longs, shorts = _options(args, _TAG_LONG, _TAG_SHORT_VALUE,
                                  _TAG_SHORT_OPTIONAL)
    return [] if _any(longs, shorts, _TAG_READS) else pos[:1]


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


def _replace_refusal(args: list[str]) -> str:
    """``git replace`` that writes ``refs/replace/<id>``: every reader of the
    shared repository then reads that object as another one -- the base
    commit as a commit of the member's choosing. Listing stays free;
    deleting a replacement only restores what the object is."""
    pos, longs, shorts = _options(args, {"list": False, "delete": False,
                                         "edit": False, "graft": False,
                                         "convert-graft-file": False,
                                         "force": False, "raw": False,
                                         "format": True}, set(), set())
    if longs & {"list", "delete"} or shorts & set("ld"):
        return ""
    if not (pos or longs & {"edit", "graft", "convert-graft-file"}
            or shorts & set("eg")):
        return ""                       # a bare ``git replace`` lists
    return ("`git replace` makes every reader of the shared repository read "
            "one object as another -- the land gate's base commit as a "
            "commit of this member's choosing. Commit the change on your "
            "own branch instead.")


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
        names = _tag_names(args)
    elif sub == "replace":
        return _replace_refusal(args)
    elif sub == "symbolic-ref":
        # ``symbolic-ref <name> <ref>`` writes; one positional only reads.
        pos, opts = _positionals(args, {"-m"})
        deleting = "-d" in opts or "--delete" in opts
        names = pos[:2] if len(pos) >= 2 and not deleting else []
    elif sub in ("push", "fetch", "pull", "send-pack"):
        repo, names = _refspec_dsts(args)
        if names:
            for dst in names:
                low = dst.strip().lstrip("+").casefold()
                if low.startswith("refs/replace/") or (
                        "*" in low and _pattern_reaches(low, ["refs/replace/"])):
                    return (f"`{dst}` is a replacement ref: every reader of the "
                            "shared repository would then read one object as "
                            "another -- the land gate's base commit as a commit "
                            "of this member's choosing. Commit the change on "
                            "your own branch instead.")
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
