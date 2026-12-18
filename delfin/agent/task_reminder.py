"""The one-per-turn reminder that a multi-step turn has no task list.

THE MEASUREMENT. The task-planning rule is in the built prompt and the task
tools are hot (never deferred), yet sessions skip the list: counted from tool
traces, ~50% of server sessions call ``task_create`` while 0 of 11 sessions on
one dashboard did — a 30-call spreadsheet job ran with no plan the user could
follow. The rule is stated once, at session start, and by the sixth tool call
it is many thousand tokens behind the work. A prompt edit was the obvious
move and the wrong one: the text is already there and already ignored.

So the reminder is placed AT THE POINT OF USE instead: appended to the
request that follows the round in which the turn became multi-step. Same
channel as the identical-call guard and the mid-session memory nudge
(``api_messages`` only, no chat event), so the reader is not interrupted and
the model meets the rule while the work is still going.

WHY THIS IS A PURE FUNCTION. The conditions are the whole behaviour and they
are easy to get subtly wrong (a role that cannot reach the tool, a delegate
whose plan belongs to its parent, plan mode where creating a task is refused
outright). Stating them in one place, with the caller passing facts, is what
makes each one testable on its own.

Every refusal here is a case observed in the field: a reminder for a tool the
role may not call sends the model into a refusal loop; one inside plan mode
asks for a write the next check rejects; one in a delegate duplicates the
parent's list.
"""

from __future__ import annotations

from dataclasses import dataclass

# A turn is "multi-step" from this many tool calls on. Five is the stated
# threshold: at six calls the work has shape and is still going.
MULTI_STEP_CALLS = 5

# Tool names quoted back in the reminder. A list longer than this is cut with
# a count, so the note stays one line whatever the turn did.
MAX_NAMED_TOOLS = 6


@dataclass
class TaskReminderState:
    """The per-turn latch. Owned by the caller, reset at each turn's start.

    ``turn_token`` is the identity of the turn the latch belongs to. The
    caller stamps it when it creates the state and re-checks it in the loop,
    so a CORRECTION turn the engine drives through the same client does not
    inherit a spent latch — "once per turn" would otherwise silently become
    "once per client", and a session whose first turn was a one-line question
    would never be reminded again.
    """

    sent_this_turn: bool = False
    turn_token: int = 0


def compose_reminder(calls: int, tool_names: list[str]) -> str:
    """The reminder text for a turn that has made *calls* tool calls.

    ``tool_names`` are the bare names the turn has used, in a stable order
    (the loop keeps them in a set, so it passes them sorted); at most
    ``MAX_NAMED_TOOLS`` are quoted and the rest are counted, so the note
    names the steps without becoming a transcript.
    """
    names = sorted({n for n in tool_names if n})
    shown = names[:MAX_NAMED_TOOLS]
    label = ", ".join(shown)
    if len(names) > MAX_NAMED_TOOLS:
        label += f" and {len(names) - MAX_NAMED_TOOLS} more"
    did = f" ({label})" if label else ""
    return (
        f"[system] This turn has made {calls} tool calls{did} and the session "
        "still has no task list, so the user cannot see the steps it is "
        "taking. Call task_create once per step, in the order you will do "
        "them, then keep each task's status current as you go — "
        "task_create is the plan the user reads, not optional bookkeeping."
    )


def maybe_remind(
    state: TaskReminderState,
    *,
    calls: int = 0,
    tool_names: list[str] | None = None,
    landed_edits: int = 0,
    has_open_task: bool = False,
    task_create_this_turn: bool = False,
    plan_mode: bool = False,
    subagent_depth: int = 0,
    role_denied: bool = False,
    role: str = "",
) -> str:
    """The reminder to append, or "" for silence.

    Fires when this turn is multi-step (more than ``MULTI_STEP_CALLS`` tool
    calls, or a file change landed) AND none of the eight reasons to stay
    silent applies:

    ``has_open_task``          the session already has a list to follow
    ``task_create_this_turn``  the model has already answered this
    ``plan_mode``              creating a task is refused in plan mode
    ``subagent_depth``         a delegate's plan belongs to the parent
    ``role_denied``            the role's allow-list cannot reach task_create
    ``state.sent_this_turn``   once per turn, never a nag

    ``tool_names`` is used for the text only; the threshold reads ``calls``.
    """
    if state.sent_this_turn:
        return ""
    if has_open_task or task_create_this_turn:
        return ""
    if plan_mode or int(subagent_depth or 0) > 0 or role_denied:
        return ""
    if int(calls or 0) <= MULTI_STEP_CALLS and int(landed_edits or 0) <= 0:
        return ""
    state.sent_this_turn = True
    return compose_reminder(int(calls or 0), list(tool_names or []))


def tool_denied_for_role_factory(denier):
    """Adapter so the caller's role rule stays the single source of truth.

    The loop already owns "may this role call this tool"
    (``_tool_denied_for_role``: the role's allow-list, its deny-list and its
    spec). This module must not restate that rule — a second copy is how two
    statements of one permission surface start to disagree — so the caller
    injects it and the decision stays testable with a plain lambda.
    """
    def denied(role: str, name: str) -> bool:
        try:
            return bool(denier(role or "", name))
        except Exception:
            # An unreadable role rule must not turn into a reminder for a
            # tool the role may not call: silence is the safe answer.
            return True
    return denied


__all__ = [
    "MULTI_STEP_CALLS", "MAX_NAMED_TOOLS", "TaskReminderState",
    "compose_reminder", "maybe_remind", "tool_denied_for_role_factory",
]
