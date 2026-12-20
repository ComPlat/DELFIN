"""A turn that answered nothing is retried by the harness, and never called done.

THE DEFECT THIS EXISTS FOR, measured on the product's own records. One
weak/congested endpoint (GLM at effort low, and the slow-endpoint shape
reproduced 12 times out of 12 on kit.glm-5.3: the streamed request returns
an empty content channel while the identical non-streaming request
answers). A round comes back with ``finish_reason="stop"``, no text and no
tool call. The engine notices — ``AgentEngine.stream_response`` fills
``self.last_empty_turn`` with the reasoning length, the tool count, the
duration, the model and whether the answer was there but unusable
(``AgentEngine.stream_response``) — and then:

* the client gives up after its ONE non-streaming re-read of the same
  round (api_client ``_should_retry_empty_round``), and
* the turn ends with ``stop_reason="end_turn"``, which
  ``turn_outcome.classify`` maps to ``"done"``.

Measured through ``agent_cli.main -p --output-format json`` on the tree
before this module existed: ``stop_reason "done"``, exit code 0, and the
answer text is the engine's ``[empty turn]`` sentence, whose advice is
"send it again". So the recovery was a person at a keyboard, and a
supervisor reading the JSON saw a finished run. In the field session this
cost two typed "weiter" (continue) messages, each of which again ended
empty after 79-135 s; a third case ended empty after 536 s.

``last_empty_turn`` had no reader anywhere in ``delfin/``. This module is
that reader, and the bound that keeps the retry from becoming a hammer.

WHY RE-SENDING THE PROMPT, AND NOT "continue"
    An empty turn takes the user's row back out of the history (engine
    ``_take_back_turn_row``), so the history is the one the turn started
    from — the task is NOT in it. That is why a typed "weiter" kept
    failing: the model was handed the word "continue" with no task to
    continue. Re-sending the prompt is both what the engine's own sentence
    asks the person to do and the only variant where the task is actually
    in front of the model.

WHAT BOUNDS IT
    * at most ``agent.silent_round_continuations`` re-sends per turn
      (env ``DELFIN_SILENT_ROUND_CONTINUATIONS`` over the setting over the
      default; 0 switches the recovery off);
    * the run's own ceilings, checked before every re-send
      (``run_limits.ceiling_reason``), so this never spends past a budget
      the person set;
    * the endpoint's own congestion signal
      (``endpoint_gate.is_congested``): while peers are seeing 429/503/no
      first byte for this endpoint, no extra request is issued at all. The
      gate exists because independent retries made congestion worse;
      adding requests to a saturated endpoint is the one thing that must
      not happen here.

Nothing in this module raises a limit: no round budget, output-token
backstop or token ceiling is touched, and no rate is changed. Two rounds
is the default because the measured failure is transient, and a third
re-send of a prompt that answered nothing twice is not a diagnosis.

WHEN IT GIVES UP, IT SAYS SO
    The turn's reported ``stop_reason`` is never ``"done"``: a run that
    answered nothing keeps the empty-turn reason the CLI already sets
    (``_run_once`` labels it ``"empty_turn"``, which ``turn_outcome`` maps
    to ``"empty"``, exit 13), and one whose reason was still ``"done"`` is
    relabelled ``"incomplete"`` (exit 9, the code the outcome schema already
    reserves for "the turn ended with work left"). The answer keeps the
    engine's own sentence plus one line naming what the harness already
    tried. A run that answered nothing is allowed to fail; it is not allowed
    to look finished.
"""

from __future__ import annotations

from typing import Any, Callable, Optional

#: Re-sends allowed per turn when the turn answered nothing at all.
SILENT_ROUND_CONTINUATIONS_DEFAULT = 2

#: The engine's marker for "this turn produced no answer text". The
#: sentence starts with this tag; the record on the engine is the authority
#: (``last_empty_turn``), the text is only the fallback for a caller whose
#: engine predates the record.
EMPTY_TURN_TAG = "[empty turn]"

#: What the person sees when the retries were spent too. Deliberately names
#: the moves that actually work, and says the harness already tried them,
#: so they do not spend another turn finding that out.
def why_sentence(retries: int, detail: str = "") -> str:
    """One sentence the reader can act on, after ``retries`` re-sends.

    ``detail`` carries the engine's own observation (how much reasoning
    arrived, how many tool calls ran, how long it took) where it has it.
    """
    tried = (f" re-asked {retries} time{'s' if retries != 1 else ''}"
             if retries else " not re-asked")
    tail = f" ({detail})" if detail else ""
    return (
        f"[no answer] This run ended without an answer: the model returned "
        f"nothing at all — no text and no tool call — and was{tried}{tail}. "
        f"The work is not done and your message was not lost. What usually "
        f"helps: send the message again, or switch model — a model that "
        f"answers on the reasoning channel only produces exactly this.")


def count_setting(env_var: str, key: str, default: int) -> int:
    """A non-negative count: env ``env_var`` over ``agent.<key>`` over
    ``default``. Never raises; an unreadable or negative setting keeps the
    default. Shared with the CLI's announced-work continuation count."""
    try:
        import os
        env = str(os.environ.get(env_var) or "").strip()
        if env:
            return max(0, int(env))
    except (TypeError, ValueError):
        pass
    try:
        from delfin.user_settings import load_settings
        raw = (load_settings() or {}).get("agent", {}) or {}
        val = int(raw.get(key, default))
    except Exception:
        val = default
    return val if val >= 0 else default


def resolve_continuations() -> int:
    """How many re-sends this run allows. Never raises; 0 disables."""
    return count_setting("DELFIN_SILENT_ROUND_CONTINUATIONS",
                         "silent_round_continuations",
                         SILENT_ROUND_CONTINUATIONS_DEFAULT)


def answered_nothing(engine: Any, out: Any = None) -> bool:
    """Whether this turn ended with no answer at all.

    The engine's own record decides it, not a guess at the text: on an
    empty turn ``out["text"]`` is NOT empty — it holds the engine's
    ``[empty turn]`` report — so a text check would call the worst case
    healthy. The record is reset at the start of every turn
    (in ``AgentEngine.stream_response``), so non-None here means THIS turn
    answered nothing.

    A caller whose engine has no record (a test double, an out-of-tree
    backend) falls back to the tag, which is the same fact in the text.
    """
    if isinstance(out, dict) and str(out.get("error") or ""):
        # A turn that raised has its own, louder path; do not re-ask.
        return False
    record = getattr(engine, "last_empty_turn", None)
    if record is not None:
        return True
    if isinstance(out, dict):
        return str(out.get("text") or "").lstrip().startswith(EMPTY_TURN_TAG)
    return False


def _endpoint_of(engine: Any) -> tuple[str, str]:
    client = getattr(engine, "client", None)
    return (str(getattr(client, "_base_url", "") or ""),
            str(getattr(client, "model", "") or ""))


def endpoint_congested(engine: Any) -> bool:
    """Whether the endpoint is currently signalling congestion.

    Read-only. If the state cannot be read this answers False, which is
    the safe direction for a one-off empty round and still bounded by the
    per-turn cap above.
    """
    try:
        from . import endpoint_gate as _eg
        base_url, model = _endpoint_of(engine)
        return bool(_eg.is_congested(base_url, model))
    except Exception:
        return False


def ceiling_reached(engine: Any) -> bool:
    """Whether one of the run's own ceilings says stop now."""
    try:
        from .run_limits import ceiling_reason
        return bool(ceiling_reason(engine))
    except Exception:
        return False


def continue_silent_turn(engine: Any, prompt: str, out: dict, *,
                         run_once: Callable[..., dict],
                         max_tokens: int = 0,
                         emit: Optional[Callable[[dict], None]] = None,
                         allowed: Optional[int] = None) -> dict:
    """Re-ask a turn that answered nothing, bounded; then say why it stopped.

    ``run_once`` is the caller's own way of running one turn (the CLI's
    ``_run_once``, the terminal's ``turn``), so this stays one behaviour
    shared by every surface rather than a second turn implementation.
    Returns the run's result dict: the recovered answer, or the failed one
    with a stop reason that is never ``"done"`` (``"empty"`` where the CLI
    already reported one, ``"incomplete"`` otherwise) and a sentence that
    names what to do.
    """
    if not isinstance(out, dict) or str(out.get("error") or ""):
        return out
    if not answered_nothing(engine, out):
        return out
    # Only a turn that came to its own end is this recovery's to fix. One
    # that stopped on a ceiling or a refusal (max_turns, budget, timeout,
    # refused, needs_approval) already reports WHY, with its own exit code,
    # and rewriting it to "incomplete" would erase the more specific fact:
    # measured on the first cut of this code, `run --max-turns 1` turned
    # "max_turns" (exit 6) into "incomplete" (exit 9). Same gate the
    # announced-action continuation in cli.py uses, so the two cannot
    # disagree about whose turn an unfinished turn is.
    try:
        from . import turn_outcome as _TO
        _reason = str(out.get("stop_reason") or "done")
        if not (_TO.ended_by_itself(_reason)
                or _reason in ("empty", "empty_turn")):
            return out
    except Exception:
        pass
    if allowed is None:
        allowed = resolve_continuations()
    used = 0
    while used < allowed and answered_nothing(engine, out):
        if ceiling_reached(engine) or endpoint_congested(engine):
            break
        used += 1
        if emit is not None:
            try:
                emit({"type": "notice",
                      "text": ("\n↻ the turn answered nothing → re-asking "
                               f"the same message ({used}/{allowed})\n")})
            except Exception:
                pass
        try:
            out = run_once(prompt, max_tokens=max_tokens, emit=emit)
        except Exception:
            # A re-send that itself blew up leaves the original failure in
            # place; the caller's error path is the better reporter.
            break
        if not isinstance(out, dict):
            break
    if answered_nothing(engine, out):
        detail = ""
        record = getattr(engine, "last_empty_turn", None)
        if isinstance(record, dict):
            detail = (f"{record.get('thinking_chars', 0)} chars of "
                      f"reasoning, {record.get('tool_calls', 0)} tool "
                      f"call(s), {record.get('duration_s', 0)}s")
        out = dict(out)
        # An empty turn already has its own stop reason on main ("empty",
        # exit 13); only a run that thought it was done is re-labelled, so
        # the more specific fact is never erased.
        if str(out.get("stop_reason") or "done") in ("done", "incomplete"):
            out["stop_reason"] = "incomplete"
        body = str(out.get("text") or "").strip()
        note = why_sentence(used, detail)
        out["text"] = (body + "\n\n" + note) if body else note
    return out


__all__ = [
    "SILENT_ROUND_CONTINUATIONS_DEFAULT", "EMPTY_TURN_TAG", "why_sentence",
    "resolve_continuations", "answered_nothing", "endpoint_congested",
    "ceiling_reached", "continue_silent_turn",
]
