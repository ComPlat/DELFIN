"""Compaction between the rounds of one turn, and after a context overflow.

Moved out of ``api_client`` (the size ratchet: that module may not grow),
with two additions the measurement asked for:

* **Real tokens.** The whole-request guard summed characters and divided by
  ``_CHARS_PER_TOKEN``; on a code-heavy session four characters per token
  overstates what fits, and the endpoint's own count is the truth. Not one of
  6,262 member logs since 2026-12-10 shows a compaction notice, while six
  sessions ended on the endpoint's context-length error. The caller now
  passes the previous round's ``prompt_tokens`` (the provider's count of the
  last request, which the current one only extends): at or above
  ``compaction_policy.REAL_TOKENS_PCT`` of the planning window older rounds
  are summarised whatever the character estimate says.
* **Overflow.** A context-length error ended the turn with "compacted before
  the next one" -- a headless run has no next turn. :func:`compact_after_overflow`
  cuts the request to a fraction of its characters so the round can be sent
  once more.

Both cuts go through ``in_turn_compaction.compact`` (deterministic summary,
tool_call/result pairs never torn, the turn prefix kept) and never raise.
"""
from __future__ import annotations

from .compaction_policy import REAL_TOKENS_PCT, WHOLE_REQUEST_PCT

#: Whole-request compaction cliff (shared with the engine's auto-compact):
#: when the WHOLE request -- tool output + assistant reasoning + the system
#: prompt -- reaches this share of the planning window, older rounds are
#: summarised even if the tool-only budget is far from exhausted. The tool
#: elider and the in-turn compactor both only measure role=="tool" content;
#: this is the guard that keeps assistant-heavy turns over a model that
#: could not hold them before the tool budget ran out.
_WHOLE_REQUEST_COMPACT_PCT = WHOLE_REQUEST_PCT

#: Characters per token used to convert the token planning window into a
#: char budget, kept consistent with _tool_context_char_budget's 4 chars/token
#: so a whole-request comparison never mixes units (operator finding 1).
_CHARS_PER_TOKEN = 4

#: Where a cut on REAL tokens aims, as a share of the planning window. Below
#: the trigger on purpose: a cut rewrites old rows (a cold prefix cache), so
#: one deep cut is cheaper than one per round (``_ELIDE_TO_FRACTION``).
_REAL_TOKENS_TARGET_PCT = 0.6

#: Share of its characters a request keeps after a context-length error. The
#: endpoint said only "too long", not by how much: half is one deep cut.
_OVERFLOW_KEEP_FRACTION = 0.5


def _request_chars(api_messages: list, system_chars: int = 0,
                   schema_chars: int = 0) -> tuple[int, int]:
    """``(whole, tool)``: characters of the whole request and of its tool rows.

    Every row's content and tool-call arguments, ``schema_chars`` and
    ``system_chars`` -- the latter only when no system/developer row is in
    ``api_messages``, since the client carries the prompt as row 0.
    """
    whole = tool = 0
    has_system_row = False
    for m in api_messages:
        n = len(str(m.get("content") or ""))
        whole += n
        if m.get("role") == "tool":
            tool += n
        for tc in m.get("tool_calls") or []:
            try:
                whole += len(str(
                    (tc.get("function") or {}).get("arguments") or ""))
            except Exception:
                pass
        if m.get("role") in ("system", "developer"):
            has_system_row = True
    if not has_system_row:
        whole += int(system_chars or 0)
    return whole + int(schema_chars or 0), tool


def _cut_to(api_messages: list, whole_budget: int, whole: int, tool: int,
            *, kind: str, turn_rows_base: int, session_id: str,
            workspace=None) -> int | None:
    """Summarise older rounds until the whole request fits ``whole_budget``
    characters; the rounds compacted, None when nothing was cut."""
    from . import in_turn_compaction as _itc
    tool_room = max(int(whole_budget) - int(whole - tool), 1)
    new, rec = _itc.compact(
        api_messages, tool_room, turn_rows_base=turn_rows_base,
        session_id=str(session_id or ""), workspace=workspace)
    if not rec:
        return None
    api_messages[:] = new
    n = int(rec.get("rounds_compacted", 0) or 0)
    try:
        from .compaction_log import record_compaction
        record_compaction(session_id, kind=kind, messages_compacted=n,
                          note=str(rec.get("note", "") or ""))
    except Exception:
        pass
    return n


def _compact_between_rounds(api_messages: list, budget_chars: int,
                            turn_rows_base: int, session_id: str,
                            planning_window: int = 0,
                            system_chars: int = 0,
                            schema_chars: int = 0,
                            workspace=None,
                            prompt_tokens: int = 0) -> str:
    """Compact older rounds of the running turn in place when the tool
    output is still over budget after the elision; returns a one-line
    notice when it did, "" otherwise. Never raises: a failed compaction
    leaves the turn exactly as it was.

    ``planning_window`` (tokens) also guards the WHOLE request: assistant
    text and tool-call arguments can push a turn over the window while its
    tool output sits far under the tool budget. The request is summed in
    chars (``_CHARS_PER_TOKEN`` per token, :func:`_request_chars`). Above
    ``_WHOLE_REQUEST_COMPACT_PCT`` of the window the tool-only compactor is
    given ``budget - non_tool`` (at least 1) as its tool-char budget, which
    lies under the current tool chars, so it summarises old rounds.

    ``prompt_tokens`` is the endpoint's count of the previous round's request
    (0 = unknown). At or above ``REAL_TOKENS_PCT`` of the window the request
    is cut to ``_REAL_TOKENS_TARGET_PCT`` of it, measured in the characters
    per token THIS request really has, whatever the estimate says.
    """
    try:
        from . import in_turn_compaction as _itc
        new, record = _itc.compact(
            api_messages, budget_chars, turn_rows_base=turn_rows_base,
            session_id=str(session_id or ""), workspace=workspace)
    except Exception:
        return ""
    if record:
        api_messages[:] = new
        try:
            from .compaction_log import record_compaction
            record_compaction(
                session_id, kind="in_turn",
                messages_compacted=int(record.get("rounds_compacted", 0) or 0),
                note=str(record.get("note", "") or ""))
        except Exception:
            pass
        _note = (f"\n🗜️ Context compacted within the turn: "
                 f"{int(record.get('rounds_compacted', 0) or 0)} older "
                 "round(s) summarised; the working state and your goals are "
                 "kept.\n")
    else:
        # No tool-only compaction fired. Do NOT return: the whole-request
        # guard below still has to run -- an assistant-heavy turn can exceed
        # the window with its tool output sitting far under the tool budget,
        # and the tool compactor being silent is precisely that case.
        _note = ""
    try:
        if planning_window > 0:
            whole, tool = _request_chars(api_messages, system_chars,
                                         schema_chars)
            capacity = int(int(planning_window) * _CHARS_PER_TOKEN)
            budget = int(capacity * _WHOLE_REQUEST_COMPACT_PCT)
            real = int(prompt_tokens or 0)
            on_real = (real >= planning_window * REAL_TOKENS_PCT
                       and whole > 0)
            if on_real:
                # The request's own characters per token, from the count
                # the endpoint gave for (a prefix of) it.
                budget = min(budget, int(
                    whole * planning_window * _REAL_TOKENS_TARGET_PCT / real))
            if whole > budget:
                n = _cut_to(api_messages, budget, whole, tool,
                            kind=("in_turn_real_tokens" if on_real
                                  else "in_turn_whole_request"),
                            turn_rows_base=turn_rows_base,
                            session_id=session_id, workspace=workspace)
                if n is not None and on_real:
                    _note += (f"\n🗜️ Context compacted, the last request used "
                              f"{real} of {int(planning_window)} tokens: {n} "
                              "older round(s) summarised.\n")
                elif n is not None:
                    _note += (f"\n🗜️ Context compacted, the whole request was "
                              f"over the window: {n} older round(s) "
                              "summarised.\n")
    except Exception:
        # Never raises: a guard that broke leaves the turn as it was.
        pass
    return _note or ""


def compact_after_overflow(api_messages: list, turn_rows_base: int,
                           session_id: str, *, system_chars: int = 0,
                           schema_chars: int = 0, workspace=None) -> str:
    """After the endpoint refused the request as too long: cut it to
    ``_OVERFLOW_KEEP_FRACTION`` of its characters; the notice, or "" when
    nothing could be cut (only the running turn's rounds are, so the caller
    then ends the turn as before). Never raises."""
    try:
        whole, tool = _request_chars(api_messages, system_chars, schema_chars)
        n = _cut_to(api_messages, int(whole * _OVERFLOW_KEEP_FRACTION),
                    whole, tool, kind="in_turn_overflow",
                    turn_rows_base=turn_rows_base, session_id=session_id,
                    workspace=workspace)
    except Exception:  # best-effort: no cut, so the caller ends the turn as before (max_context)
        return ""
    if n is None:
        return ""
    return ("\n🗜️ The request exceeded the model's context window: "
            f"{n} older round(s) summarised and the round is sent again.\n")
