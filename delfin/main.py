"""DELFIN main entry point."""

from __future__ import annotations

import sys

#: The extra that carries the chemistry stack. A bare
#: ``pip install delfin-complat`` is the agent (pyproject's core
#: ``dependencies``); the calculation, the dashboard and the reports need the
#: stack in ``[chem]``, and ``[full]`` is both plus the agent's own extras.
CHEM_EXTRA_HINT = 'pip install "delfin-complat[chem]"'

#: Top-level names a chemistry install resolves -- what the calculation, the
#: construction and the reports are built on. A ModuleNotFoundError naming
#: one of these is answered with the hint; anything else is a real bug and
#: keeps its traceback.
_CHEMISTRY_STACK = frozenset({
    "rdkit", "openbabel", "numpy", "ase", "scipy", "matplotlib", "mendeleev",
    "networkx", "stk", "cclib", "sklearn", "umap", "voila", "jupyter_server",
    "ipykernel", "ipywidgets", "tornado", "PIL", "docx", "mammoth", "openpyxl",
})


def _is_chemistry_missing(exc: ModuleNotFoundError) -> bool:
    """Is this failure the absent chemistry stack, or something else?

    ``ModuleNotFoundError`` is raised for a missing *transitive* import too
    (a package DELFIN imports that itself needs something absent), so the
    name tested is the top-level one the message names. Only a name from
    :data:`_CHEMISTRY_STACK` is answered with the install hint -- a typo or
    a bug keeps its traceback, which is what a developer needs to see.
    """
    name = (exc.name or "").split(".")[0]
    if not name:
        # ``from x.y import z`` on a name z that does not exist sets no .name.
        text = str(exc)
        name = next((n for n in _CHEMISTRY_STACK if f"'{n}" in text), "")
    return name in _CHEMISTRY_STACK


def main(argv: list[str] | None = None) -> int:
    """The ``delfin`` console script: ``delfin.cli.main`` with one safety net.

    ``delfin.cli`` imports its whole machinery eagerly the moment a real
    calculation is asked for (``_load_full_cli_dependencies``); almost every
    module it binds needs the chemistry stack. With the stack moved out of
    the core dependencies, an agent-only install would answer
    ``delfin --version`` or ``delfin --define`` with
    ``ModuleNotFoundError: No module named 'numpy'`` and a traceback that
    says nothing about how to get it. Here that is caught once and answered
    as an instruction; every other failure is re-raised unchanged, because
    the traceback is the right answer for a bug.

    ``delfin.cli.main`` is still the function that does the work -- imported
    lazily, after the failure is known not to have happened at import time,
    so this wrapper adds nothing to a healthy start.
    """
    try:
        from .cli import main as _main
        return _main(argv)
    except ModuleNotFoundError as exc:
        if not _is_chemistry_missing(exc):
            raise
        print(_hint(exc), file=sys.stderr)
        return 3


def _hint(exc: ModuleNotFoundError) -> str:
    missing = (exc.name or "").split(".")[0] or "a chemistry package"
    return (
        f"DELFIN's calculation needs its chemistry stack, and "
        f"{missing!r} is not installed.\n"
        f"  This is an agent-only install: a bare `pip install "
        f"delfin-complat` brings the agent, not the chemistry.\n"
        f"  Install it with:  {CHEM_EXTRA_HINT}\n"
        f"  ...or `pip install \"delfin-complat[full]\"` for the chemistry, "
        f"the dashboard and the office extras together.\n"
        f"  The agent itself (`delfin-agent`) needs none of this."
    )


if __name__ == "__main__":
    raise SystemExit(main())
