"""Session state outside the repositories (FOUNDATION B5).

Writers used to put files under ``<workspace>/.delfin/`` — the checkout the
agent works on. A session state file that lives in the repository shows up
in ``git status``, reaches a commit by accident and, under ``.gitignore``,
does the same invisibly. This module moves the writers' directories to
``state_paths.workspace_state_dir(workspace)``, keyed by workspace path so
two workspaces keep separate state.

One helper per shape, no per-writer copies:

- :func:`state_file` — a single file leaf (``session_tasks.json``, the
  session worktree sidecar).
- :func:`state_dir` — a directory (``loops``, ``handover``, ``uploads`,
  ``hpc_tests``).

Readers go through the same function, so writer and reader cannot disagree,
and :func:`migrate_once` moves a legacy ``<workspace>/.delfin/`` file to the
new place once — a MOVE, not a copy: the old path must stop existing, else
the writer keeps the repository dirty forever.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from . import state_paths

__all__ = ["state_file", "state_dir", "migrate_once"]


def migrate_once(old: Path, new: Path) -> None:
    """Move ``old`` to ``new`` exactly once. Best-effort, never raises.

    Same contract as ``memory_store._migrate_legacy_dir``: a MOVE (rename)
    when the old file or directory exists and the new one does not — the
    point is that the legacy path stops existing, so a writer that moved
    leaves no dirt behind in the repository. If ``new`` already exists, the
    content there wins and ``old`` stays (a second session may have
    written it already); moving onto a live store would delete work.
    """
    try:
        if old.exists() and not new.exists():
            new.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(old), str(new))
    except OSError:
        pass


def state_file(workspace: Any, leaf: str) -> Path:
    """The state file ``leaf`` for ``workspace``, outside that workspace.

    Where ``session_tasks.json`` and ``session_worktree.json`` live: the
    caller writes and reads through this one answer, so neither puts the
    file in the repository. ``workspace_state_dir`` resolves the workspace
    first (a link and its target share one state directory) and refuses a
    relative workspace the same way ``TaskStore`` refuses a relative base.
    """
    return state_paths.workspace_state_dir(workspace) / leaf


def state_dir(workspace: Any, leaf: str, *, create: bool = False) -> Path:
    """The state subdirectory ``leaf`` for ``workspace`` (``loops``, ...).

    ``create`` makes the directory on first use, for a caller about to
    write into it; a reader passes ``False`` and answers the location
    without touching the disk.
    """
    target = state_paths.workspace_state_dir(workspace) / leaf
    if create:
        target.mkdir(parents=True, exist_ok=True)
    return target


def _names_a_gone_tree(data: dict) -> bool:
    """Whether a state-dir sidecar record names a tree that is gone.

    The record lies outside the tree, so a tree removed by any path other
    than the release (``exit_worktree``, branch clean-up, a manual
    ``git worktree remove``) leaves it behind. A record whose named path
    is no checkout any more (``safe_git.is_checkout``: missing, or a plain
    folder made later at the same path) answers for nothing; a stricter
    form of ``session_worktree.referring_tree_exists``, which a plain
    folder passes. A record that names no path is not judged here.
    """
    named = str(data.get("path") or "").strip()
    if not named:
        return False
    from . import safe_git
    return not safe_git.is_checkout(named)


def read_sidecar(workspace: Any, legacy_dir: Path = None) -> dict | None:
    """Read the session worktree sidecar: the state dir FIRST, then the
    legacy in-tree walk (``<worktree>/.delfin/session_worktree.json``
    and its parents) that ``agent_sessions.read_worktree_sidecar`` used
    before the move.

    Both lookups walk UPWARDS: a session worktree's workspace may be a
    directory inside the tree, while the record is keyed to the tree's root
    (the path the writer used). The state directory is keyed by path, so the
    state file is looked for at each ancestor as well.

    The whole lookup lives here so the dashboard module stays within its
    size budget (the ratchet) and writer/reader share one place.
    Returns the parsed dict, or None when no sidecar is readable.
    """
    import json
    try:
        here = Path(workspace).expanduser().resolve()
    except (OSError, RuntimeError, ValueError):
        return None
    for candidate in (here, *here.parents):
        found = state_file(candidate, "session_worktree.json")
        try:
            if found.is_file():
                data = json.loads(found.read_text(encoding="utf-8"))
                if isinstance(data, dict) and _names_a_gone_tree(data):
                    continue
                return data if isinstance(data, dict) else None
        except (OSError, ValueError):
            return None
    for candidate in (here, *here.parents):
        side = candidate / ".delfin" / "session_worktree.json"
        try:
            if side.is_file():
                data = json.loads(side.read_text(encoding="utf-8"))
                return data if isinstance(data, dict) else None
        except (OSError, ValueError):
            return None
    return None
