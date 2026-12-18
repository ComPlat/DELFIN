"""The notes the request loop appends to the conversation mid-turn.

Moved out of ``api_client.py`` (2026-12-17, size ratchet) and extended
with the once-per-turn task-list reminder. ``api_client`` imports what
it uses; the definitions and their documentation live here.

Everything in this module is pure context text: it decides WHAT row the
loop appends and WHEN, and it never touches a gate. The bash gate, the
sandbox, plan mode and the permission layer decide whether anything the
note suggests may run.
"""
from __future__ import annotations

from typing import Any

from . import task_reminder as _tr


#: Per-turn latch for the task-list reminder, keyed per client and stamped
#: with the turn's identity. The engine drives correction turns through
#: the same client; a latch that only knows "already sent" would silently
#: become once-per-client, so a session whose first turn was a one-line
#: question would never be reminded again.
_reminder_latches: dict[int, Any] = {}


def task_reminder_note(client: Any, *, turn_calls: int,
                       tool_names: Any, turn_edits: int = 0,
                       turn_token: int) -> str:
    """The once-per-turn task-list reminder, or "" for silence.

    The loop calls this after a round's tool results, with the facts it
    already holds: how many tool calls the turn has made, which names,
    whether a file edit landed, and the turn's identity. Every condition
    (open list, plan mode, delegate, role without task_create, once per
    turn) is decided by :mod:`delfin.agent.task_reminder`, which owns the
    rules; this function only supplies the facts from the client.

    Never raises: a reminder the loop cannot compute is silence, not a
    broken turn.
    """
    try:
        perms = getattr(client, "_permissions", None)
        if perms is None:
            return ""
        state = _reminder_latches.get(id(client))
        if state is None or state.turn_token != turn_token:
            state = _tr.TaskReminderState(turn_token=turn_token)
            _reminder_latches[id(client)] = state
        from .api_client import _tool_denied_for_role, effective_mode
        try:
            from . import agent_tasks as _at
            summary = _at.open_task_summary(
                perms.workspace, getattr(perms, "task_session_id", ""))
            has_open = str(summary.get("state") or "") == "open"
        except Exception:
            # An unreadable task store must not nag: task_reminder's own
            # rule is that silence is the safe answer when a fact is
            # unreadable.
            has_open = True
        return _tr.maybe_remind(
            state,
            calls=turn_calls,
            tool_names=sorted(tool_names or ()),
            landed_edits=turn_edits,
            has_open_task=has_open,
            task_create_this_turn="task_create" in (tool_names or ()),
            plan_mode=effective_mode(perms) == "plan",
            subagent_depth=int(getattr(perms, "subagent_depth", 0) or 0),
            role_denied=_tool_denied_for_role(
                str(getattr(perms, "agent_role", "") or ""), "task_create"),
            role=str(getattr(perms, "agent_role", "") or ""))
    except Exception:
        return ""


def card_result_note(fn_name: str, result: Any) -> str:
    """The model-facing text for a DELFIN_CARD tool result, or "".

    show_molecule and make_plot both ship their card as
    ``DELFIN_CARD:<json>``; the model gets the card's plain summary line
    (wrapped as untrusted), while the path and title stay in the
    tool-result event the dashboard draws from. Keyed on the tool name:
    the same prefix in another tool's output is that tool's text.
    """
    if fn_name not in ("show_molecule", "make_plot"):
        return ""
    if not str(result).startswith("DELFIN_CARD:"):
        return ""
    try:
        from delfin.dashboard import chat_viewer as _cv
        text = _cv.card_model_text(
            str(result), "plot" if fn_name == "make_plot" else "molecule")
    except Exception:
        return ""
    if text is None:
        return ""
    from . import untrusted
    return untrusted.wrap("external", text)
