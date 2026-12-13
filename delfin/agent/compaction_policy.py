"""The ONE compaction policy: thresholds, keep list, machine prefixes, pins.

Every compaction stage DELFIN runs asks this module instead of keeping its
own copy of a number. The four things a compaction needs to agree on are
defined here once:

* **When** a stage fires -- ``AUTO_COMPACT_PCT`` (the full summary cliff),
  ``SLIDING_WINDOW_PCT`` / ``SLIDING_WINDOW_FLOOR_PCT`` (the cheap in-place
  trim and the low-water mark it cuts to) and ``WHOLE_REQUEST_PCT`` (the
  in-turn guard for a request over the window with tool output far under
  the tool budget). The same 0.95 lived in ``engine`` and in
  ``api_client`` until this module: two spellings of one decision, so a
  tuning of one left the other behind.
* **What must survive** -- ``KEEP_LIST_CATEGORIES``, the seven categories
  ``compaction_quality.quality_report`` measures the loss against, and
  ``MACHINE_PREFIXES``, the synthetic turn prefixes that tell a tool
  result apart from a person's words.
* **What may never be cut** -- a pin. ``PIN_KEY`` is the flag the engine's
  ``pin_message`` sets on a message dict; ``is_pinned`` is the ONE reader
  of it. A stage that does not ask this question silently drops the exact
  wording the person asked to keep.

``PIN_KEY`` is private (underscore-prefixed) on purpose: both the engine's
``_wire_messages`` and the OpenAI-compatible client's row copy drop every
``_`` key before a request, so a pin never reaches a provider and never
changes the bytes of the prompt. The cost of that choice is the reason
this module exists: the in-turn compactor works on the client's own
``api_messages``, which those two boundaries have already stripped, so it
had no way to see a pin. ``pinned_texts`` (in ``compaction_log``) records
what a cut lost that way.
"""

from __future__ import annotations

from typing import Any, Iterable

#: The message-dict flag ``AgentEngine.pin_message`` sets. Private for the
#: reason in the module docstring: every ``_`` key is stripped at the wire
#: boundary, so the provider never sees it.
PIN_KEY = "_pinned"

#: Fraction of the planning window past which the full summary compaction
#: runs (``engine.AgentEngine.auto_compact_pct`` and
#: ``api_client._WHOLE_REQUEST_COMPACT_PCT`` -- one number, two callers).
#: Raised 0.80 -> 0.95 on 2026-05-11: weak MoE models lost the thread at
#: 0.80 and re-built their own work; 0.95 keeps the full thread until the
#: cliff is genuinely near.
AUTO_COMPACT_PCT = 0.95

#: Fraction past which the cheap sliding-window trim fires, long before
#: the auto-compact cliff.
SLIDING_WINDOW_PCT = 0.70

#: Where the sliding trim STOPS, which is not where it starts. A trim
#: mutates earlier messages, so a mutated prefix is a cold prefix cache;
#: stopping at the trigger shaved just enough to get back under
#: ``SLIDING_WINDOW_PCT`` and did it again every turn (measured
#: 2026-10-08: turns inside one tool round reported 84-92% of their input
#: cached, the first round of each new turn 0-9%).
SLIDING_WINDOW_FLOOR_PCT = 0.50

#: Fraction of the window past which the in-turn guard compacts when the
#: WHOLE request (assistant text and tool-call arguments included) is
#: over -- the case the tool-only budget cannot see.
WHOLE_REQUEST_PCT = 0.95

#: The seven keep-list categories the loss report measures.
KEEP_LIST_CATEGORIES = ("goal", "instruction", "constraints", "refusals",
                        "decisions", "waits", "tests")

#: Synthetic turn prefixes -- ONE definition for the three sets that had
#: drifted into three different answers. ``engine._MACHINE_TURN_PREFIXES``
#: (the trim stage: which turns it cuts first), ``working_state`` (the state
#: extractor: which turns are not the person's words) and
#: ``compaction_quality._MACHINE_PREFIXES`` (the loss report) each spelled
#: their own tuple. They are NOT the same question, and the two tuples below
#: are NOT nested -- measured:
#:
#:   trim only:   ``[Verify]``, ``[System]``
#:   reader only: ``[Message from the session``, ``[Error``
#:   both:        ``[Command results]``
#:
#: * ``MACHINE_TURN_PREFIXES`` -- the TRIM's view: context bulk, and a long
#:   injected system note is bulk too (``[System]`` is in it), as is a
#:   ``[Verify]`` reminder.
#: * ``MACHINE_TEXT_PREFIXES`` -- the READER's view: text that is not the
#:   person's words. ``[System]`` and ``[Verify]`` are deliberately absent
#:   here: both ARE a person/harness instruction, and the keep-list report
#:   must be able to see such a row as an instruction rather than discard it
#:   as machine noise. A session note and an error ARE machine output even
#:   though the trim does not cut them first.
#:
#: Flattening the two into one tuple would silently change one of the two
#: meanings -- which is the defect this module exists to stop, so the
#: difference is declared here and pinned by test rather than collapsed.
MACHINE_TURN_PREFIXES = (
    "[Command results]",
    "[Verify]",
    "[System]",
)

#: The reader's view of machine text (see above; overlapping, not a subset).
MACHINE_TEXT_PREFIXES = (
    "[Command results]",
    "[Message from the session",
    "[Error",
)


def is_pinned(msg: Any) -> bool:
    """True when ``msg`` carries the pin flag and is a message dict.

    The ONE reader of ``PIN_KEY``. A non-dict, a missing key and a falsy
    value are all "not pinned", so a caller never has to guard the type
    itself.
    """
    return isinstance(msg, dict) and bool(msg.get(PIN_KEY))


def pinned_positions(messages: Iterable[Any]) -> set[int]:
    """Indices of the pinned rows in ``messages``.

    The SECOND currency a pin travels in, and the only one that can cross
    the request boundary. A pin is private: ``engine._wire_messages``
    strips every underscore key before a request, so a row the engine sends
    cannot carry the flag. Measured (origin/main and this branch, same
    snippet):

        caller row pinned: {'role': 'user', 'content': 'goal', '_pinned': True}
        keys in first sent row: ['content', 'role']

    So a pin set on an EARLIER turn reaches the in-turn compactor only as
    an index basis: the engine computes it on its own history, the client
    carries it forward, and ``in_turn_compaction.compact`` maps it onto the
    rounds it is about to cut. A pin on a round the running turn created is
    read off the row instead (``is_pinned``), because no basis computed
    before that round existed can name it.

    Indices shift under compaction, so this is a transfer currency rather
    than a stored one; it is computed at the moment of the call.
    """
    return {i for i, m in enumerate(messages or ()) if is_pinned(m)}


def pinned_texts(messages: Iterable[dict]) -> list[str]:
    """The content of every pinned message, in order, as text.

    What a cut dropped that the person had asked to keep -- the input
    ``compaction_log.record_compaction`` needs to report a pin loss
    instead of losing it silently. The content is read with
    ``compaction_quality._text``, the SAME reader the loss report uses,
    so a row whose content is a block list (the SDK's shape) is joined one
    way only.
    """
    from .compaction_quality import _text      # local: avoids the cycle

    return [_text(m) for m in (messages or []) if is_pinned(m)]


def optional_stream_kwargs(
    stream_message: Any,
    messages: Iterable[Any],
    no_tools_value: Any = False,
) -> dict:
    """The keyword arguments the engine adds to ``stream_message`` only when
    that client's signature accepts them.

    This is the engine's established convention: adding a parameter must not
    break a caller built against an older signature (test doubles and any
    out-of-tree backend). Two of the arguments are the PIN BASIS, and they
    live here because the engine is a protected file that may not grow:
    ``_wire_messages`` strips every underscore key, so a pin set on an
    earlier turn reaches the in-turn compactor only as an index basis.

    Returns ``{}`` (never raises) when the signature cannot be inspected.
    """
    out: dict = {}
    try:
        import inspect
        params = inspect.signature(stream_message).parameters
    except (TypeError, ValueError):
        return out
    if "no_tools" in params:
        out["no_tools"] = no_tools_value
    if "pinned_indices" in params:
        out["pinned_indices"] = pinned_positions(messages)
    return out


def token_budget(window_tokens: int, pct: float = AUTO_COMPACT_PCT) -> int:
    """The token budget a stage compares its estimate against.

    One rounding rule for every caller: a stage that computed
    ``window * pct`` itself rounded differently from one that did not.
    """
    try:
        return int(int(window_tokens) * float(pct))
    except (TypeError, ValueError):
        return 0
