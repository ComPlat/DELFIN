"""The ``delfin tools`` subcommand: a thin front end to :mod:`delfin.installer`.

``delfin/installer.py`` is the one list of what DELFIN can install and the one
place that says how; until now it was reached only as
``python -m delfin.installer --list``.  This subcommand spells the same
operations with a verb and hands the argv to :func:`delfin.installer.main`
unchanged::

    delfin tools list
    delfin tools update [TOOL ...]
    delfin tools install TOOL ...
    delfin tools repair [TOOL ...]
    delfin tools profile NAME

No list, no installer command and no output of its own lives here: the
installer prints, and its exit code is returned.  ORCA is licensed and is
never installed - ``delfin tools list`` reports whether it was found where
DELFIN looks for it (``delfin.qm_runtime.find_orca_dir``, the same lookup
``delfin doctor`` uses) and nothing installs it.
"""

from __future__ import annotations

import argparse
from typing import Optional, Sequence

#: Each verb is the installer's own option, forwarded with its arguments.
_INSTALLER_FLAG = {
    "list": "--list",
    "update": "--update",
    "install": "--install",
    "repair": "--repair",
    "profile": "--profile",
}


def _build_parser() -> argparse.ArgumentParser:
    """The command's own parser: one verb, then the installer's own arguments.

    ``argparse.REMAINDER`` keeps options such as ``--help`` or ``--force``
    from being read here: ``delfin tools update --help`` must reach the
    installer, whose help describes what it does with them.
    """
    parser = argparse.ArgumentParser(
        prog="delfin tools",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=(
            "Install and update the tools DELFIN uses (the one list is "
            "delfin/installer.py; python -m delfin.installer does the same)."
        ),
        epilog=(
            "commands:\n"
            "  list            every installable tool, by group, and whether ORCA was found\n"
            "  update [TOOL..] update the named tools, or every installed one when none is named\n"
            "  install TOOL..  install these tools\n"
            "  repair [TOOL..] check the named tools, or every installed one, and fix what is broken\n"
            "  profile NAME    the tools a profile (core, standard, all) installs\n"
            "\n"
            "ORCA is licensed: it is reported as found or not found and never installed.\n"
            "Output and exit codes are delfin.installer's own."
        ),
    )
    parser.add_argument(
        "command",
        choices=tuple(_INSTALLER_FLAG),
        metavar="{list,update,install,repair,profile}",
        help="what to do (see the commands below)",
    )
    parser.add_argument(
        "arguments",
        nargs=argparse.REMAINDER,
        metavar="ARG",
        help="the installer's own arguments for this command",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run ``delfin tools`` with *argv* (default: ``sys.argv[1:]``)."""
    args = _build_parser().parse_args(list(argv) if argv is not None else None)
    from delfin import installer

    return installer.main([_INSTALLER_FLAG[args.command], *args.arguments])


if __name__ == "__main__":
    import sys

    sys.exit(main())
