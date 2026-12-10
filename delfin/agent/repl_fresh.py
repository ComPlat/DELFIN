"""When a turn is over budget, what it starts from instead.

A long session re-sends its whole history every turn. Once the context is over
budget, the next turn starts from a small fresh block instead: the working
state, the session's open tasks, and a marker saying the history was cut on
purpose. ``prepare_fresh_turn`` is the entry the dashboard and the headless
path call; ``run_turn`` in ``repl.py`` runs the same decisions inline.

Out of ``repl.py`` unchanged: the definitions below are the verbatim bodies
that were there, and ``repl`` re-exports them as the same objects. The one
thing added is the note below about which global a moved body reads, because a
move changes that and the change is invisible.

**Two of these are patched by tests, and which module the patch must land on
depends on which module CALLS them** -- a patch reaches the code that resolves
the name, not the object the name points at. Six patches exist. The five that
drive ``run_turn`` (``tests/test_the_dashboard_gets_what_the_terminal_gets.py``,
``tests/test_a_harness_row_is_marked_where_it_is_written.py``) keep patching
``repl._archive_cut_history`` and ``repl.fresh_context_for_turn``, because
``run_turn`` stayed in ``repl.py`` and resolves those names there. The one test
that drives ``prepare_fresh_turn`` -- the entry that moved here -- patches this
module's ``_archive_cut_history`` instead, and that is the half of the pairing
that would otherwise have gone silently dead.
``tests/test_the_repl_split_kept_its_surface.py`` holds both directions.

Nothing here imports ``repl``: the direction is ``repl`` -> ``repl_fresh``,
and the import-time cycle ratchet depends on that direction.
"""

from __future__ import annotations

from .harness_rows import HarnessText

def _usage(engine) -> tuple[int, int]:
    usage = getattr(engine, "token_usage", {}) or {}
    return int(usage.get("input", 0) or 0), int(usage.get("output", 0) or 0)


# Context-budget restart: a long session re-sends the whole history every
# turn. Once the session's input-token usage is above the budget, the
# terminal starts the next turn from a small fresh context instead.
_FRESH_CONTEXT_MARKER = "[Fresh context — full history cut at the token budget]"


def _context_tokens(engine) -> int:
    """Size of the CURRENT/next request context, not the cumulative total.

    The engine's ``_estimate_context_tokens`` counts the messages that are
    about to be sent (plus the system prompt) — so it naturally shrinks after
    a fresh restart, and a following turn is judged on its own (now tiny)
    context, exactly what the budget must gate. Falling back to a char/4
    estimate over ``engine.messages`` keeps the hook duck-typed for fake
    engines that lack the estimate method.
    """
    # The current-context estimator appears under both a underscored and a
    # public spelling across engines and the fakes that drive this hook;
    # accept either so the budget is judged on the current context
    # regardless of which the engine exposes.
    for name in ("_estimate_context_tokens", "estimate_context_tokens"):
        est = getattr(engine, name, None)
        if callable(est):
            try:
                return int(est() or 0)
            except Exception:
                pass
    total = 0
    for m in getattr(engine, "messages", None) or []:
        if not isinstance(m, dict):
            continue
        content = m.get("content", "")
        total += len(content) if isinstance(content, str) else len(str(content))
    return max(1, total // 4)


class _OpenTasksBlock:
    """The session's open tasks, rendered for a fresh start.

    ``TaskState`` -- the object ``fresh_context_for_turn`` was written to
    render -- is constructed nowhere in the product: the terminal reads
    ``getattr(self, "_task_state", None)`` and gets None, and the dashboard
    passes nothing. So a fresh start carried the working-state block and no
    task at all, on both surfaces, while the engine kept a task store the
    auto-continue already consults. This renders that store, bounded, and
    is built where the fresh start is decided so both surfaces get it.
    """

    def __init__(self, summary: dict):
        self._summary = summary or {}

    def render(self) -> str:
        parts = []
        for status in ("in_progress", "pending", "blocked"):
            rows = self._summary.get(status) or []
            for row in rows[:6]:
                subject = str((row or {}).get("subject") or "").strip()
                if not subject:
                    continue
                reason = str((row or {}).get("blocked_reason") or "").strip()
                line = f"- [{status}] {subject[:160]}"
                if reason:
                    line += f" (blocked: {reason[:120]})"
                parts.append(line)
        if not parts:
            return ""
        return "Open tasks when the context was cut:\n" + "\n".join(parts)


def open_tasks_for_fresh_start(engine) -> "_OpenTasksBlock | None":
    """What the engine knows about its open tasks, or None. Never raises."""
    try:
        client = getattr(engine, "client", None)
        summary = client._open_task_state() if client is not None else None
    except Exception:
        return None
    if not isinstance(summary, dict) or summary.get("state") != "open":
        return None
    return _OpenTasksBlock(summary)


def fresh_context_for_turn(
    engine,
    task_state,
    *,
    token_budget: int,
    working_state_block: str = "",
) -> str:
    """One fresh, small turn context when the current context is over budget.

    Returns ``""`` while the CURRENT context is at or under ``token_budget``
    (the caller keeps the full history). Above it, returns a bounded block
    built from ``task_state.render()`` — which names the open phase — plus an
    optional ``working_state_block``, prefixed with a marker so the model
    knows history was deliberately cut. Deterministic, no model call, never
    raises: a broken engine/state degrades to ``""`` and the full history.

    The budget is judged on the current context (``engine._estimate_context_
    tokens``, which counts the messages about to be sent) rather than the
    session's cumulative input-token usage — a cumulative number never
    shrinks, so once it passed the budget every following turn would restart
    fresh and the session would lose its memory for good. The current-context
    estimate drops back under the budget the moment the fresh start happens,
    so turn N+1 resumes a normal small history.

    ``task_state`` is duck-typed — anything with ``render()`` works, so the
    test drives it with a fake engine and a real ``task_state.TaskState``.
    """
    if _context_tokens(engine) <= token_budget:
        return ""
    if task_state is None:
        task_state = open_tasks_for_fresh_start(engine)
    try:
        core = task_state.render() if task_state is not None else ""
    except Exception:
        core = ""
    parts = [_FRESH_CONTEXT_MARKER]
    if working_state_block:
        block = str(working_state_block).strip()
        if block:
            parts.append(block)
    if core and core.strip():
        parts.append(core.strip())
    return "\n\n".join(parts)


_DEFAULT_FRESH_BUDGET = 900_000  # the operator's stated threshold (in tokens)


def _archive_cut_history(engine, history: list) -> None:
    """Best-effort archive of the history a fresh start is about to drop.

    The engine keeps the cut history so it can be reviewed later via
    ``engine.cut_history()`` instead of being silently lost. Two engine
    shapes are accepted: a setter ``cut_history(history)`` (preferred, the
    operator's engine patch) and a getter ``cut_history()`` with a plain
    ``_archived`` slot (the reviewer's fake engine). Never raises.
    """
    try:
        engine.cut_history(history)
        return
    except (TypeError, AttributeError):
        pass
    except Exception:
        return
    try:
        engine._archived = list(history)
    except Exception:
        pass


def _resolve_fresh_budget(context_budget, engine) -> int:
    """What the fresh-start budget is for this turn, or 0 to disable.

    ``context_budget`` (from the terminal's options) wins when given; else
    the engine's own ``context_budget``; else the operator's default. A 0
    disables the fresh restart entirely (the caller keeps the history).
    """
    if context_budget is None:
        context_budget = getattr(engine, "context_budget", None)
    if context_budget is None:
        # The operator's 900k is a CEILING, not the budget. It was taken
        # from a session that re-sent >900k tokens per turn -- the sum
        # over every round of a turn -- and is compared here against the
        # CURRENT context, which a model's window bounds. GLM 5.3's window
        # is 131,072: a 900k budget on it is 6.9x the whole window and can
        # never fire, so the fresh start was dead for every KIT model while
        # one session paid 20.5M input tokens over 22 turns (2026-10-08).
        #
        # The window itself, not a fraction of it: the sliding trim (0.70
        # -> 0.50) and compaction (0.95) run first and keep a session
        # under it. A fresh start is for the case they could not -- a
        # context that is still over the window after both -- which is a
        # harder reset than either, and should not pre-empt them.
        window = int(getattr(engine, "context_window_tokens", 0) or 0)
        if window > 0:
            return min(_DEFAULT_FRESH_BUDGET, window)
        return _DEFAULT_FRESH_BUDGET
    return int(context_budget or 0)


#: The compaction kinds that leave a summary of the compacted messages in
#: the history. ``summary_unavailable`` (nothing could be summarised) and the
#: trim-only kinds do not, and count as a compaction that did not happen.
_SUMMARY_KINDS = ("summary", "deterministic_digest")


def _compact_to_fit(engine, budget: int) -> bool:
    """Try a forced compaction before a fresh start; True when it fits.

    Input: an engine whose current context is over ``budget``. Output: True
    when ``engine._compact_history(force=True)`` produced a summary and the
    context is then at or under ``budget``; False when the engine has no
    compaction, it raised, it summarised nothing, or the result is still
    over (the kept recent messages alone can exceed a small window).

    Semantics: a switch to a model with a smaller window put the history
    over the budget, and the fresh start archived it wholesale -- the next
    turn knew only the working-state block and the open tasks. A
    compaction keeps a summary of the task in context and archives the
    compacted messages the same way, so it is tried first; the fresh start
    stays the fallback. A compaction that ran and does not fit is kept: the
    fresh start then cuts the compacted history, whose older part is
    already in the archive.

    Cost: one summariser call (max_tokens 1500, input capped at 60k chars by
    ``_llm_summarize_old_messages``), only on a turn whose context is over
    the fresh-start budget; extractive and free on the CLI backend. Rejected:
    compacting at the model switch itself -- the switch has no worker
    thread of its own, and the first turn after it is where the window is
    checked on both surfaces anyway.
    """
    compact = getattr(engine, "_compact_history", None)
    if not callable(compact):
        return False
    before = getattr(engine, "last_compaction_info", None)
    try:
        compact(force=True)
    except Exception:
        return False
    info = getattr(engine, "last_compaction_info", None)
    if info is before or not isinstance(info, dict):
        return False
    if info.get("kind") not in _SUMMARY_KINDS:
        return False
    return _context_tokens(engine) <= budget


def prepare_fresh_turn(engine, prompt: str, *, workspace=None,
                       task_state=None, context_budget=None) -> str:
    """The message to send for this turn, starting fresh when over budget.

    The dashboard's entry to the same fresh restart the terminal's run_turn
    performs: under the budget it returns ``prompt`` unchanged; over it, it
    archives the history, arms the engine's one-shot ``start_fresh`` and
    returns the fresh block fused with ``prompt``. Never raises.

    Package B1: a session without its task stops and asks. When the
    person gave no task (no unmarked user row in this session's history
    and no prompt that is a person typing now), the ONE plain
    instruction is fused in front of the prompt and a notice names it
    for the person watching. Nothing is refused: the turn proceeds.
    The check runs BEFORE the budget branch, so it fires on every
    dashboard/cli turn, not only on fresh starts.

    Task-state capture (cap1/g2): the FIRST real user message of the
    session writes the persistent TaskState store here, so every
    reduction path (compaction, fresh restart, in-turn compaction)
    reads a task -- and a stated success criterion -- back verbatim.
    Only the first message writes; a store that already holds a task
    (a person's /state edit, a restored session) is never demoted.
    """
    try:
        from .task_state_capture import capture_from_first_message
        capture_from_first_message(
            engine=engine, workspace=workspace, prompt=prompt)
    except Exception:
        pass
    try:
        from . import task_presence as _tp
        _history = list(getattr(engine, "messages", None) or [])
        _ws = workspace if workspace is not None else getattr(
            getattr(engine, "kit_permissions", None), "workspace", None)
        _status, _reason = _tp.assess(_history, workspace=_ws, prompt=prompt)
        _note = _tp.instruction_for(_status)
        if _note and not isinstance(prompt, HarnessText):
            # A HarnessText wake never carries the instruction (PR #324
            # hang: the fused "stop and ask" in front of a job-finished
            # wake made the model ask — a question nobody answers in an
            # unattended session). A wake is harness transport, not where
            # a person gives a task. And a None prompt fuses the note
            # alone instead of raising past the swallow-guard below.
            was_harness = isinstance(prompt, HarnessText)
            body = prompt if isinstance(prompt, str) else ""
            prompt = _note + "\n\n" + body
            if was_harness:
                prompt = HarnessText(prompt)
    except Exception:
        pass
    try:
        budget = _resolve_fresh_budget(context_budget, engine)
        if budget <= 0:
            return prompt
        if (_context_tokens(engine) > budget
                and _compact_to_fit(engine, budget)):
            return prompt
        block = ""
        try:
            from .working_state import build_working_state_block
            block = build_working_state_block(
                list(getattr(engine, "messages", []) or []),
                session_id=str(getattr(engine, "session_id", "") or ""),
                workspace=workspace,
                refusals=getattr(engine, "_refusal_entries", lambda: None)(),
            )
        except Exception:
            block = ""
        fresh = fresh_context_for_turn(engine, task_state, token_budget=budget,
                                       working_state_block=block)
        if not fresh:
            return prompt
        _archive_cut_history(engine, list(getattr(engine, "messages", None) or []))
        engine.start_fresh = fresh
        return fresh + "\n\n" + prompt
    except Exception:
        return prompt
