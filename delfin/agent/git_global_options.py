"""git's global options -- the words between ``git`` and its subcommand:
one spelling table and one word reader.

Every check that asks "which subcommand does this git call run" walks past
these words first. Before this module each check walked them with its own
list, and the lists differed (measured 2027-01-02 on main 93d247963):
``git --config-env core.pager=X switch main`` read as the subcommand
``core.pager=X`` in four of them, ``git --attr-source HEAD switch main`` as
``HEAD`` in all of them, and a branch switch hidden that way was not seen by
the shared-checkout guard or the held-path guard.

The table is git's own (``git help git``, OPTIONS, git 2.43; the parser is
``handle_options`` in git's ``git.c``), plus ``--shallow-file``, which that
parser reads without documenting it, and ``--super-prefix``, which git 2.40
dropped and older ones still read. Measured against git 2.43:

* ``-C``, ``-c``, ``--shallow-file`` take the NEXT word only; ``-Cdir``,
  ``-cname=value`` and ``--shallow-file=x`` are "unknown option". The reader
  still takes ``-cname=value`` as a configuration, so a check that refuses a
  configuration key refuses that spelling too.
* ``--git-dir``, ``--work-tree``, ``--namespace``, ``--config-env``,
  ``--attr-source`` (and ``--super-prefix``) take the next word or an
  attached ``=value``. The value may start with ``-``: git takes the next
  word whatever it is.
* ``--exec-path`` takes a value only attached (``--exec-path=dir``); bare it
  prints git's program directory and exits, as ``--html-path``,
  ``--man-path``, ``--info-path`` and ``--list-cmds=...`` do: such a call
  runs no subcommand at all.
* ``--help``/``-h`` and ``--version``/``-v`` end the options and become the
  ``help`` and ``version`` commands (``git --help stash`` is ``git help
  stash``).
* Every other word that starts with ``-`` is one word: a flag
  (:data:`FLAGS`) or an option git refuses.

A leaf (``typing`` only): the word reader in ``shell_words`` and the
regular-expression grammar of the deny list (``shell_deny``) can both read
:data:`LONG_VALUE_NAMES` without loading anything else.
"""

from __future__ import annotations

from typing import Optional

#: Options whose value is the NEXT word (the long ones also ``--name=value``).
VALUE_OPTIONS = frozenset({
    "-C", "-c", "--git-dir", "--work-tree", "--namespace", "--config-env",
    "--attr-source", "--shallow-file", "--super-prefix",
})

#: Long options that carry a value attached with ``=`` (``--exec-path`` only
#: that way).
ATTACHED_VALUE_OPTIONS = frozenset(
    {o for o in VALUE_OPTIONS if o.startswith("--")} | {"--exec-path"})

#: The long value options without their dashes, for a regular expression
#: that reads the same words (``shell_deny``'s git grammar).
LONG_VALUE_NAMES = tuple(sorted(o[2:] for o in ATTACHED_VALUE_OPTIONS))

#: Options after which git runs nothing: it prints and exits.
EXIT_OPTIONS = frozenset({"--exec-path", "--html-path", "--man-path",
                          "--info-path", "--list-cmds"})

#: Options that end the options and name the command git runs.
COMMAND_OPTIONS = {"--help": "help", "-h": "help",
                   "--version": "version", "-v": "version"}

#: git's documented flags (no value). Any other dash word is read the same
#: way: one word.
FLAGS = frozenset({
    "-p", "--paginate", "-P", "--no-pager", "--bare", "--no-replace-objects",
    "--literal-pathspecs", "--glob-pathspecs", "--noglob-pathspecs",
    "--icase-pathspecs", "--no-optional-locks", "--no-lazy-fetch",
    "--no-advice",
})

GitOption = tuple[str, Optional[str]]


def git_global_words(args: list) -> tuple[list[GitOption], int]:
    """``(options, index)`` of one git argument list (the words after
    ``git``): each global option as ``(name, value)`` -- *name* is the
    option without an attached value, *value* None for a flag or a missing
    value -- and the index of the subcommand word in *args*, ``len(args)``
    when git runs none. See the module docstring for the spellings."""
    opts: list[GitOption] = []
    i = 0
    while i < len(args):
        arg = args[i]
        if not arg.startswith("-") or arg in COMMAND_OPTIONS:
            return opts, i
        name, eq, value = arg.partition("=")
        if arg in VALUE_OPTIONS:
            opts.append((arg, args[i + 1] if i + 1 < len(args) else None))
            i += 2
            continue
        if eq and name in ATTACHED_VALUE_OPTIONS:
            opts.append((name, value))
        elif arg.startswith("-c") and len(arg) > 2:
            opts.append(("-c", arg[2:]))
        elif name in EXIT_OPTIONS:
            opts.append((name, value if eq else None))
            return opts, len(args)
        else:
            opts.append((arg, None))
        i += 1
    return opts, len(args)


def git_subcommand_at(args: list) -> tuple[str, int]:
    """``(subcommand, index)``: the command git runs for *args* (``help``
    for ``--help``) and the index of its word, ``("", len(args))`` when it
    runs none."""
    _, i = git_global_words(args)
    if i >= len(args):
        return "", i
    return COMMAND_OPTIONS.get(args[i], args[i]), i
