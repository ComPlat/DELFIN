"""Which trees of the host a comparison cage replaces, and tree removal.

The branch cage (``swarm.branch_cage``) replaces the account's home with an
empty one and binds ``/`` read-only. A host has more than the home: other
file systems with a copy of the home (a replica holding the same
credential files), the swarm's worktrees, the comparison's own hidden
store. :func:`hide_roots` names every top-level directory of ``/`` that is
not one of the system directories a program needs, so a cage built with
``hide=hide_roots()`` shows none of them; only what the caller binds
(the task workspace, the run's HOME, the agent's install) comes back.
"""
from __future__ import annotations

import os
from pathlib import Path

#: Top-level directories a program needs and that hold no one's data.
SYSTEM_DIRS = frozenset({"bin", "sbin", "lib", "lib32", "lib64", "libx32", "usr", "etc",
                         "proc", "sys", "dev", "run", "tmp", "var"})
#: Further directories replaced below the system ones.
EXTRA = ("/var/tmp",)


def hide_roots(root: str = "/") -> list[str]:
    """Every directory directly under *root* that is not a system directory
    (nor a merged-usr link target such as ``bin.usr-is-merged``), plus
    :data:`EXTRA`; resolved, existing directories only."""
    out: list[str] = []
    try:
        names = sorted(os.listdir(root))
    except OSError:
        names = []
    for name in names:
        if name in SYSTEM_DIRS or name.endswith(".usr-is-merged"):
            continue
        p = os.path.join(root, name)
        if os.path.isdir(p) and not os.path.islink(p):
            out.append(os.path.realpath(p))
    for p in EXTRA:
        if os.path.isdir(p):
            out.append(os.path.realpath(p))
    return list(dict.fromkeys(out))


def remove(path) -> None:
    """Remove *path* whatever the run left there (deep trees, read-only
    directories, links), never following a link: the cage's own remover."""
    from delfin.agent.swarm.branch_cage import remove_tree
    p = Path(path)
    if p.is_symlink() or p.is_file():
        p.unlink()
    elif p.exists():
        remove_tree(p)
