"""What the second window and the agent tab both say.

The owner's rule (2026-11-16, restated 2026-12-04) is that a running
session seen in another window is the agent tab itself: the same layout,
the same controls, the same words. `live_tab` was a second, slimmer
layout instead -- measured on 2026-12-04 as a different provider label, a
composer without the command toggle and the upload, a footer that never
said how full the context is, and no working line at all.

This module holds the words and the markup, so there is one copy of each
and a difference cannot creep back in quietly:

``PROVIDER_LABELS`` / ``provider_label``
    a provider as a picker names it. The tab's list already says
    "Helmholtz Blablador" (tab_agent.create_tab builds its picker from
    those pairs); this is the same list, so the two pickers agree.
``INPUT_HINT``
    the empty message box's own sentence.
``working_line_html``
    the line under the chat while a turn runs: spinner, activity icon and
    label, the text, and the slow-phase hint as a second row. Its markup
    and classes are the tab's own (tab_agent._set_working_now), character
    for character, which is what the page's chat scripts and stylesheet
    key on.
``fold_title``
    the folded footer's header -- "Context 41% · 3 tool calls", or
    "Details" on a quiet session.
``PARITY_ALLOWLIST``
    every control the second window cannot carry, each with the reason it
    cannot. A control missing from the live view and absent from this map
    is a defect, and `tests/test_the_second_window_is_the_agent_tab.py`
    fails on it.

  Why the markup is here and not imported from ``tab_agent``: that file is
on the self-modification guard (`api_client._DEFAULT_PATH_PROTECTED_GLOBS`),
so an agent cannot move the builder out of it. A person can: the move is
written as a unified diff beside this package's report. Until it is
applied, this module is the one copy the second window uses, and the test
pins it to the tab's output for the same state.

``activity_from_state``
    the line a running turn is in, read from a tab's ``state`` exactly as
    the tab reads it: ``state["engine"].activity`` and
    ``state["_activity_extra"]``, through ``delfin.agent.activity``'s own
    ``line`` / ``slow_hint``. The hosting tab sends that reading (the same
    text its own line shows) to the service, which puts it in the session's
    summary; the second window renders it with ``working_line_html``.
"""

from __future__ import annotations

import html as _html
from typing import Optional

__all__ = [
    "PROVIDER_LABELS", "provider_label", "INPUT_HINT", "COMMAND_TOGGLE_WORD",
    "FILES_DESCRIPTION", "FILES_TOOLTIP", "UPLOAD_CLASS",
    "working_line_html", "WORKING_SLOT_CLASS", "fold_title",
    "activity_from_state",
    "PARITY_ALLOWLIST", "allow_reason",
]

#: Provider ids as a picker words them. The tab's own list
#: (``_available_providers`` in tab_agent.create_tab) is built from these
#: pairs; a provider missing here falls back to its id, which is how the
#: second window came to say "blablador" where the tab said
#: "Helmholtz Blablador".
PROVIDER_LABELS = {
    "claude": "Anthropic",
    "anthropic": "Anthropic",
    "openai": "OpenAI",
    "kit": "KIT Toolbox",
    "blablador": "Helmholtz Blablador",
    "ollama": "Ollama (local)",
}


def provider_label(value: str) -> str:
    """A provider id as the tab's Provider picker shows it."""
    value = str(value or "")
    return PROVIDER_LABELS.get(value, value)


#: The empty message box's sentence (tab_agent.create_tab, ``_INPUT_HINT``).
INPUT_HINT = ("Ask anything, / for commands  "
              "(Enter sends, Shift+Enter starts a new line)")

#: The composer's command toggle: the character it shows, and the sentence
#: under it. Same control, same word, as the tab's.
COMMAND_TOGGLE_WORD = "/"

#: The upload control, as the tab's composer words it.
FILES_DESCRIPTION = "Files"
FILES_TOOLTIP = "Attach files (they land in the workspace's .delfin/uploads)"
UPLOAD_CLASS = "delfin-agent-upload"

#: The slot the working line is drawn into; the stylesheet places it over
#: the transcript's lower edge, so its coming and going never resizes it.
WORKING_SLOT_CLASS = "delfin-agent-working-slot"

_MODE_CLASSES = {
    "gated": "delfin-agent-working--gated",
    "queued": "delfin-agent-working--queued",
    "stale": "delfin-agent-working--stale",
}

_MODE_ICONS = {
    "gated": ("\u23f8\ufe0f", "gated"),
    "queued": ("\u23f3", "queued"),
    "stale": ("\u26a0\ufe0f", "stale"),
}

_PHASE_ICONS = {
    "model_wait": ("\u23f3", "wait"),
    "streaming": ("\U0001f4ad", "model"),
    "tool": ("\u25b8", "tool"),
    "person": ("\u23f8\ufe0f", "you"),
    "done": ("\u2713", "done"),
}

_SPINNER = ('<span class="delfin-spinner">'
            '<span class="delfin-spinner-dot"></span>'
            '<span class="delfin-spinner-dot"></span>'
            '<span class="delfin-spinner-dot"></span>'
            '</span>')


def _classify(text: str) -> tuple[str, str]:
    """The icon and the label for a streaming line, from its words.

    The same table tab_agent._set_working_now uses, so "running bash: …"
    reads with a "bash" label in both surfaces rather than in one.
    """
    lowered = text.lower()
    if lowered.startswith("thinking"):
        return "\U0001f4ad", "think"
    if "reading" in lowered:
        return "\U0001f4c4", "read"
    if "editing" in lowered:
        return "\u270f\ufe0f", "edit"
    if "writing" in lowered:
        return "\u270f\ufe0f", "write"
    if "searching" in lowered or "finding" in lowered:
        return "\U0001f50d", "grep"
    if lowered.startswith("$") or lowered.startswith("\u25b8"):
        return "\u25b8", "bash"
    if "sub-agent" in lowered:
        return "\U0001f916", "agent"
    return "\u26a1", "work"


def working_line_html(text: str, mode: str = "streaming", *,
                      hint: str = "", phase: str = "") -> str:
    """The line under the chat while a turn runs; "" for no line.

    Byte-identical to what the agent tab draws for the same state
    (``tab_agent._set_working_now``): the spinner, the activity icon and
    label, the text, and the slow-phase hint as its second row.
    """
    text = str(text or "")
    if not text:
        return ""
    esc = _html.escape
    if mode in _MODE_ICONS:
        icon, cat = _MODE_ICONS[mode]
        mode_cls = _MODE_CLASSES[mode]
        if phase in _PHASE_ICONS:
            icon, cat = _PHASE_ICONS[phase]
    elif phase in _PHASE_ICONS:
        mode_cls = ""
        icon, cat = _PHASE_ICONS[phase]
    else:
        mode_cls = ""
        icon, cat = _classify(text)
    classes = "delfin-agent-working" + (f" {mode_cls}" if mode_cls else "")
    line = (f'<div class="{classes}">'
            f'{_SPINNER}'
            f'<span class="delfin-activity-icon">{icon}</span>'
            f'<span class="delfin-activity-label">{esc(cat)}</span>'
            f'<span class="delfin-activity-text">{esc(text)}</span>'
            f'</div>')
    if hint:
        line += f'<div class="delfin-activity-hint">{esc(hint)}</div>'
    return line


def activity_from_state(state: dict) -> dict:
    """The line a running turn is in, as the agent tab itself reads it.

    Same inputs and the same ``delfin.agent.activity`` calls as
    ``tab_agent._paint_activity``: the engine's ``activity`` snapshot and
    ``state["_activity_extra"]`` for the reasoning snippet. Returns
    ``{"text", "mode", "hint", "phase"}`` -- the four things
    :func:`working_line_html` needs -- and an empty ``text`` when no turn
    is running, which is how the line is cleared.

    The hosting tab calls this to say what its own line says; the second
    window calls it on the same state to check the two agree. One reader,
    so a difference in wording cannot come from reading it twice.
    """
    from delfin.agent import activity as _act

    state = state or {}
    empty = {"text": "", "mode": "streaming", "hint": "", "phase": ""}
    target = _act.resolve_attr(state.get("engine"))
    if target is None:
        return empty
    try:
        snap = target.snapshot()
    except Exception:
        return empty
    if not snap.active:
        return empty
    text = _act.line(snap)
    extra = str(state.get("_activity_extra") or "")
    if extra and snap.phase in (_act.STREAMING, _act.TOOL):
        text = f"{text} \u00b7 {extra}"
    hint = _act.slow_hint(snap, "dashboard")
    mode = ("gated" if snap.phase == _act.PERSON
            else "stale" if (hint or state.get("_stale_seen"))
            else "streaming")
    return {"text": text, "mode": mode, "hint": hint, "phase": snap.phase}


def fold_title(context_pct: Optional[float] = None, tools: int = 0,
               blocked: int = 0) -> str:
    """The folded footer's header, as the tab words it.

    ``("Context 41%", "3 tool calls", "⚠ 1 blocked")`` joined; "Details"
    when there is nothing to say. The context fill leads because it is the
    one number that decides when the session compacts
    (``tab_agent._fold_title``).
    """
    parts = []
    if context_pct is not None:
        parts.append(f"Context {float(context_pct):.0f}%")
    if int(tools or 0):
        parts.append(f"{int(tools)} tool call{'s' if int(tools) != 1 else ''}")
    if int(blocked or 0):
        parts.append(f"\u26a0 {int(blocked)} blocked")
    return " \u00b7 ".join(parts) if parts else "Details"


#: Every control the second window does NOT carry, and why. A window of its
#: own opens exactly one session, and the service answers a turn; what the
#: two cannot do is written here rather than dropped in silence.
PARITY_ALLOWLIST: dict[str, str] = {
    # -- the tab's session management ---------------------------------------
    "session_dropdown": (
        "a window of its own opens ONE session -- the one its address names -- "
        "so a selector would offer conversations this window must not switch to"),
    "load_session_button": (
        "same reason as the Session selector: loading another conversation here "
        "would replace the session the window was opened for"),
    "fork_session_button": (
        "a fork is made in the tab that runs the session; this window attaches, "
        "it does not own the conversation"),
    "delete_session_button": (
        "deleting a saved session is the session list's, and it is destructive: "
        "not offered from a window that only watches the running one"),
    # -- tab-only surfaces ---------------------------------------------------
    "kit_mode_quick_button": (
        "the KIT quick-mode chip drives the in-kernel permission UI; a service "
        "session's posture changes through session.setMode, which the Mode "
        "picker already sends"),
    "model_refresh_button": (
        "re-reading the provider's model list is the tab's own engine call; the "
        "service session's list arrives with session.choices"),
    "git_group": (
        "the git buttons run in the tab's kernel against its repository; this "
        "window has no shell, and running them through the service would be a "
        "second way to act on the person's checkout"),
    "terminal_toggle": (
        "the terminal panel is the launcher's restricted shell beside the tab's "
        "chat (delfin-voila --agent-terminal); a detached window has none"),
    "messenger_pairing_row": (
        "pairing the phone belongs to the tab that runs the session; the phone "
        "reaches this session through the service already"),
    "auto_stop_button": (
        "Stop auto sits inside the tab's auto panel, whose ticker runs in the "
        "tab's kernel; Auto itself is in the row and sends the session's /auto"),
    "tool_calls_fold": (
        "the tool-call log is built from the tab's own event stream, which this "
        "window does not receive; the tool rows are in the mirrored chat"),
    "containment_fold": (
        "the containment report is the tab kernel's sandbox state, not the "
        "session's; the service publishes no such field"),
    "subagent_log": (
        "delegate logs are read from the tab kernel's sub-agent store (a local "
        "path on the hosting host), so a window cannot read them"),
    "context_bar": (
        "the usage bar is drawn from the tab engine's estimate; this window has "
        "the same number as a fill and says it in the footer title instead"),
    "plan_accept_button": (
        "a plan is approved where the turn runs, through the tab's own dialog; "
        "the service's approvals arrive as permission.asked, which this window "
        "does answer"),
    "palette_popup": (
        "the command list opens over the tab's own input; this window sends a "
        "slash command by typing it and the toggle prefixes it"),
}


def allow_reason(name: str) -> str:
    """Why the second window has no control ``name``; "" when it has it."""
    return PARITY_ALLOWLIST.get(str(name or ""), "")
