"""Helpers used by the ``/hooks`` slash commands.

Wraps ``hooks.load_hooks`` for inspection and provides minimal
add/remove primitives that write to the user-global
``~/.delfin/settings.json`` so the user doesn't have to hand-edit JSON
to register a simple PreToolUse / PostToolUse hook.

All writers are best-effort and idempotent: failure to write surfaces
as a return value, never an exception.

One exception is deliberate: a settings file that exists but cannot be
parsed is NOT written over. These functions read-modify-write the file,
and reading a damaged file as ``{}`` used to make the next write replace
it with a file holding only the hook just added -- one trailing comma in
a hand-edit cost every other setting, with no copy kept (op05-6). The
write path reads through ``state_file``, this repository's one answer for
that: the damaged bytes are kept aside, and the caller is told what could
not be carried over. The listing path may stay lenient.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any

from . import hooks as _hooks
from . import state_file as _state_file


_USER_SETTINGS = Path.home() / ".delfin" / "settings.json"

# Resolved on CALL, not bound as a default argument. A module-level default
# is evaluated once at definition time, so pointing `_USER_SETTINGS`
# elsewhere -- a caller with its own config root, or a test -- left every
# function still writing the original file. The user's real settings held
# allow_patterns ["^.*$"] and default_mode "bypassPermissions" for exactly
# this reason: a test persisted an approval rule that could not be
# redirected, and this file decides which commands run without asking.
_VALID_EVENTS = ("PreToolUse", "PostToolUse", "UserPromptSubmit", "Stop")


def _holds_settings(data: Any) -> bool:
    """Whether a parsed settings file has the shape a hook is added to.

    Measured (op05-6): a settings.json carrying one trailing comma -- a
    hand-edit slip -- read as ``{}`` here, and the next ``/hooks add``
    wrote back a file holding only ``hooks`` and ``_meta``: every allow
    pattern, the default mode, every other setting, gone with no copy
    kept. A document that parses but is not a settings object (``[]``,
    ``null``, ``{"hooks": []}``) is the same damage; the writers hand this
    check to the owner, which moves such a file aside like one that does
    not parse.
    """
    return isinstance(data, dict) and isinstance(data.get("hooks") or {},
                                                 dict)


def _write_settings(data: dict[str, Any], path: Path | None = None) -> None:
    """Replace the settings file atomically, 0600.

    The fixed ``<name>.tmp`` this used is not safe for two writers
    of one file (one renames the other's half-written file into place);
    ``state_file.write_json_atomic`` is the repository's one atomic JSON
    writer, and with ``indent=2`` (no trailing newline -- the default,
    which is what this writer always wrote) it writes exactly the bytes
    this writer always wrote.
    """
    path = _USER_SETTINGS if path is None else path
    _state_file.write_json_atomic(path, data, mode=0o600, indent=2)


def list_hooks(workspace: Path | str | None = None) -> list[dict]:
    """Return one flat record per registered hook, across all settings
    layers, in event-order. Used by the ``/hooks`` slash command.

    ``source`` is part of the record. Without it the listing showed
    event, matcher and command, so a hook the user wrote themselves and
    a hook a checked-out repository shipped were indistinguishable in
    the only place they are ever displayed.
    """
    cfg = _hooks.load_hooks(workspace)
    out: list[dict] = []
    for event in _VALID_EVENTS:
        for i, cmd in enumerate(cfg.for_event(event)):
            out.append({
                "event": event,
                "index": i,
                "matcher": cmd.matcher,
                "command": cmd.command,
                "timeout_s": cmd.timeout_s,
                "type": cmd.type,
                "source": cmd.source,
            })
    return out


def hook_warnings(workspace: Path | str | None = None) -> list[str]:
    """Everything the load could not do: definitions withheld for lack of
    trust, entries dropped as malformed. Rendered by ``/hooks``.

    A guard the user cannot see is one they will work around, and a hook
    that silently stopped running looks exactly like a hook that found
    nothing to complain about."""
    return list(_hooks.load_hooks(workspace).warnings)


def trust_state(workspace: Path | str | None = None) -> str:
    """Human-readable trust state of *workspace* for hook definitions."""
    from . import workspace_trust as _trust
    return _trust.describe(workspace)


def trust_this_workspace(workspace: Path | str) -> dict:
    """Record that the USER trusts *workspace*'s hook definitions.

    Called only from the ``/hooks trust`` command -- i.e. only when the
    user typed it. The actor is passed explicitly so that no other
    caller can reach this by accident; ``workspace_trust`` refuses
    anything else.
    """
    from . import workspace_trust as _trust
    return _trust.trust_workspace(
        workspace, [_trust.KIND_HOOKS], actor=_trust.ACTOR_USER)


def untrust_this_workspace(workspace: Path | str) -> bool:
    """Withdraw hook trust for *workspace*. ``/hooks untrust``."""
    from . import workspace_trust as _trust
    return _trust.revoke_workspace(
        workspace, [_trust.KIND_HOOKS], actor=_trust.ACTOR_USER)


def add_hook(
    event: str,
    matcher: str,
    command: str,
    *,
    timeout_s: float | None = None,
    settings_path: Path | None = None,
) -> dict:
    """Append a hook to the user-global settings.json. Returns the
    persisted record so the caller can echo it back to the user.

    On a settings file that exists but cannot be parsed the hook is
    still stored (it is what the user asked for), the undamaged bytes are
    kept aside, and :class:`state_file.StateFileUnreadable` is raised
    after the write naming where they went -- every other setting that
    could not be carried over is in that file. The dashboard renders the
    message; ignoring it is a caller's choice, being silent is not.
    """
    if event not in _VALID_EVENTS:
        raise ValueError(
            f"unknown event {event!r}; valid: {list(_VALID_EVENTS)}"
        )
    if not (command or "").strip():
        raise ValueError("command must be non-empty")
    settings_path = (_USER_SETTINGS if settings_path is None
                     else settings_path)
    data, moved = _state_file.read_json_for_write(
        settings_path, default={}, valid=_holds_settings)
    hooks_obj = data["hooks"] = data.get("hooks") or {}
    bucket = hooks_obj.setdefault(event, [])
    entry = {
        "matcher": matcher or "",
        "hooks": [
            {
                "type": "command",
                "command": command,
                **({"timeout": timeout_s * 1000} if timeout_s else {}),
            }
        ],
    }
    bucket.append(entry)
    data.setdefault("_meta", {})["last_modified"] = int(time.time())
    _write_settings(data, settings_path)
    if moved is not None:
        # The new hook IS stored; what could not be carried over is every
        # OTHER setting in the kept file. Raised after the write so the
        # caller does not repeat it, and naming the file rather than its
        # contents -- the convention of memory_store.save_memory: the
        # loss is never silent.
        raise _state_file.StateFileUnreadable(
            f"the settings file could not be read and was moved aside "
            f"({moved.name}); the hook was stored, and the settings that "
            "file held are in it and are no longer in use")
    return {"event": event, "matcher": matcher, "command": command,
            "settings_path": str(settings_path)}


def remove_hook(
    event: str,
    index: int,
    *,
    settings_path: Path | None = None,
) -> dict | None:
    """Remove the ``index``-th hook entry for ``event`` from the user
    settings file. Returns the removed entry or ``None`` if no such
    record existed.

    A file that cannot be parsed is refused untouched
    (:class:`state_file.StateFileUnreadable`, the rule of
    ``memory_store.delete_memory``): removing one hook from a store that
    cannot be read would mean writing a settings file built from
    nothing, and deleting is not the moment to decide a file's fate.
    Nothing is quarantined here, so there is always a file left that a
    person can repair and retry.
    """
    if event not in _VALID_EVENTS:
        raise ValueError(
            f"unknown event {event!r}; valid: {list(_VALID_EVENTS)}"
        )
    settings_path = (_USER_SETTINGS if settings_path is None
                     else settings_path)
    try:
        data = _state_file.read_json(settings_path, default={}, strict=True)
    except _state_file.StateFileUnreadable as exc:
        raise _state_file.StateFileUnreadable(
            f"{settings_path}: {exc}; nothing was removed") from None
    if not _holds_settings(data):
        # Valid JSON of the wrong shape: same damage, same refusal, and
        # nothing written -- see _holds_settings for the reason.
        raise _state_file.StateFileUnreadable(
            f"{settings_path} holds no settings object; nothing was removed")
    hooks_obj = data.get("hooks") or {}
    bucket = hooks_obj.get(event) or []
    if not (0 <= index < len(bucket)):
        return None
    removed = bucket.pop(index)
    if not bucket:
        hooks_obj.pop(event, None)
    data["hooks"] = hooks_obj
    _write_settings(data, settings_path)
    return removed


def dry_run_hook(
    event: str,
    *,
    tool_name: str = "",
    tool_input: dict | None = None,
    workspace: Path | str | None = None,
) -> list[dict]:
    """Fire ``event`` through ``hooks.run_hooks`` with synthesised args
    and return a serialisable summary of every command that actually
    ran. Always exits cleanly so the user can probe broken hooks."""
    cfg = _hooks.load_hooks(workspace)
    results = _hooks.run_hooks(
        event,
        cfg,
        tool_name=tool_name,
        arguments=tool_input or {},
        workspace=Path(workspace) if workspace else None,
    )
    out: list[dict] = []
    for r in results or []:
        out.append({
            "matched": bool(getattr(r, "matched", False)),
            "command": getattr(r, "command", ""),
            "source": getattr(r, "source", ""),
            "decision": getattr(r, "decision", "") or "",
            "reason": getattr(r, "reason", "") or "",
            "exit_code": getattr(r, "exit_code", 0),
            "stderr_tail": (getattr(r, "stderr", "") or "")[-200:],
            "duration_s": round(getattr(r, "duration_s", 0.0), 3),
        })
    return out


__all__ = [
    "list_hooks", "add_hook", "remove_hook", "dry_run_hook",
    "hook_warnings", "trust_state", "trust_this_workspace",
    "untrust_this_workspace",
    "_VALID_EVENTS",
]
