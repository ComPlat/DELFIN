"""Which swarm harness code a long-lived process runs, and whether the code
on disk is still that code.

THE DEFECT (measured 2027-01-01). The delfin-swarm MCP server is started
once by its client and lives for days: the servers measured had started
2026-12-21. It imports ``wave`` and the rest of this package once and never
again, so it kept ``wave._launch``/``wave.resume`` from before the
per-member ``.../<tid>/head`` branch refs, while every tick, cage and stage
around it ran the new code. It recorded the old flat branch name for members
whose worktree sat on the new one, and their cages then held their own
branch read-only.

THE IDENTITY. A SHA-256 over the relative path and the bytes of every
``*.py`` file of this package, read from where the package was imported
from. Not the git HEAD of the tree: an installed copy has no repository,
and a commit that touches no harness file would mark every server stale.
The bytes are what the process would import if it started now, on every
host and install; hashing them costs a few milliseconds.

A process records :func:`fingerprint` once at import and compares it
before it acts (``mcp_server``). Re-executing itself instead is not an
option for a stdio MCP server: the client already did the protocol's
opening exchange with this process, and a fresh one would wait for it again.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

#: The package whose code is fingerprinted: this one.
PACKAGE_DIR = Path(__file__).resolve().parent


def fingerprint(package_dir: Path | None = None) -> str:
    """The hex SHA-256 of ``package_dir``'s ``*.py`` files (paths and bytes,
    in sorted order). Raises OSError when a file cannot be read."""
    base = Path(package_dir or PACKAGE_DIR)
    h = hashlib.sha256()
    for p in sorted(base.rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        h.update(os.fsencode(p.relative_to(base).as_posix()) + b"\0")  # any name
        h.update(p.read_bytes() + b"\0")
    return h.hexdigest()


def changed_since(recorded: str, package_dir: Path | None = None) -> bool:
    """Whether the code on disk differs from the ``recorded`` fingerprint.
    Code that cannot be read counts as changed: the caller then refuses to
    act on code it cannot name."""
    try:
        return fingerprint(package_dir) != recorded
    except OSError:
        return True
