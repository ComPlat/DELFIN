"""The one stream contract every chat client honours, and its consumer side.

Every client's ``stream_message`` reports a failure of the provider IN the
stream, never as an exception out of it: a turn that cannot be completed
ends with a closing ``message_delta`` (its tokens and cost, so the spend is
still counted) followed by one ``error`` event whose text says what
happened. ``tests/test_every_provider_honours_one_client_contract.py`` holds
every provider to that.

Consumers that are written around exceptions -- the engine's turn loop,
subagents, structured output -- read the stream through
:func:`checked_events`, which forwards the ``error`` event and then raises
:class:`ProviderStreamError`, so the failure path they already have (turn
taken back or marked unfinished, outcome recorded as FAIL) runs unchanged.
One conversion, in one place, for every provider.

The Anthropic Messages translation lives here as well
(:func:`anthropic_events`): it is the only client whose events come from a
vendor SDK in a different shape, and keeping it beside the contract it must
meet keeps the client module free of a second event vocabulary.
"""

from __future__ import annotations

from collections.abc import Callable, Generator, Iterable
from typing import Any

#: What a stream that stopped before its end marker reads as. The SDKs drop
#: a half-written frame without a word, so the turn would otherwise end as
#: if the answer were complete.
STREAM_CUT_TEXT = (
    "The endpoint closed the stream before the model finished: no end "
    "marker arrived, so the answer above is incomplete. Send the message "
    "again to retry.")


class ProviderStreamError(RuntimeError):
    """A provider failure reported in the stream, raised for the consumer.

    ``kind`` is the failure class the engine records (``transient_api``,
    ``context_overflow`` or the vendor exception's own name), classified by
    the client that saw the vendor exception.
    """

    def __init__(self, text: str, kind: str = ""):
        super().__init__(text)
        self.kind = kind


def error_kind(exc: BaseException) -> str:
    """The failure class of a provider exception, as the engine names it."""
    from .api_client import _is_context_length_error, _is_transient_api_error
    if _is_context_length_error(exc):
        return "context_overflow"
    if _is_transient_api_error(exc):
        return "transient_api"
    return type(exc).__name__


def ended_early(closing: Any, text: str, kind: str) -> Generator[Any, None, None]:
    """The two events that end a turn the provider did not finish.

    ``closing`` is the client's own final ``message_delta`` (tokens, cost,
    a stop reason naming the failure); the ``error`` event follows it so a
    consumer that stops at the error has already counted the spend.
    """
    from .api_client import StreamEvent
    yield closing
    yield StreamEvent(type="error", text=text, stop_reason=kind)


def checked_events(events: Iterable[Any]) -> Generator[Any, None, None]:
    """``events`` unchanged, with an ``error`` event turned into a raise.

    The error event itself is forwarded first, then
    :class:`ProviderStreamError` is raised when the consumer asks for the
    next event. A consumer that stops reading at the error never sees the
    exception; one that keeps reading gets its usual failure path.
    """
    stream = iter(events)
    try:
        for event in stream:
            yield event
            if getattr(event, "type", "") == "error":
                raise ProviderStreamError(
                    str(getattr(event, "text", "") or "provider error"),
                    kind=str(getattr(event, "stop_reason", "") or ""))
    finally:
        # A consumer that stops early closes the client's stream now, as
        # it did when it iterated the client directly.
        close = getattr(stream, "close", None)
        if close is not None:
            close()


def _vendor_errors() -> tuple:
    """The exception classes that mean the provider failed, not this code."""
    found: list = []
    try:
        import anthropic
        found.append(anthropic.APIError)
    except Exception:                                   # noqa: BLE001
        pass
    try:
        import httpx
        found.append(httpx.HTTPError)
    except Exception:                                   # noqa: BLE001
        pass
    return tuple(found)


def anthropic_events(open_stream: Callable[[], Any],
                     estimate_cost: Callable[[int, int], float],
                     ) -> Generator[Any, None, None]:
    """Translate one Anthropic Messages stream into the contract's events.

    ``open_stream`` returns the SDK's stream context manager. A vendor
    error (HTTP status, dropped connection) and a stream that ends without
    ``message_stop`` both end in :func:`ended_early` instead of escaping.
    """
    from .api_client import StreamEvent
    from .scrub import _redact_tool_result
    in_tool_use = False
    tool_name = ""
    tool_chunks: list[str] = []
    total_in = 0
    finished = False
    try:
        with open_stream() as stream:
            for event in stream:
                etype = getattr(event, "type", "")
                if etype == "message_start":
                    usage = getattr(
                        getattr(event, "message", None), "usage", None)
                    if usage:
                        total_in = getattr(usage, "input_tokens", 0)
                        cache_read = getattr(usage, "cache_read_input_tokens", 0)
                        total_in += getattr(
                            usage, "cache_creation_input_tokens", 0) + cache_read
                        yield StreamEvent(type="message_start",
                                          input_tokens=total_in,
                                          cached_tokens=cache_read)
                elif etype == "content_block_start":
                    block = getattr(event, "content_block", None)
                    block_type = getattr(block, "type", "") if block else ""
                    if block_type == "tool_use":
                        in_tool_use = True
                        tool_name = getattr(block, "name", "")
                        tool_chunks.clear()
                elif etype == "content_block_delta":
                    delta = getattr(event, "delta", None)
                    if not delta:
                        continue
                    delta_type = getattr(delta, "type", "")
                    if delta_type == "text_delta":
                        yield StreamEvent(type="text_delta",
                                          text=getattr(delta, "text", ""))
                    elif delta_type == "thinking_delta":
                        yield StreamEvent(type="thinking_delta",
                                          text=getattr(delta, "thinking", ""))
                    elif delta_type == "input_json_delta":
                        tool_chunks.append(getattr(delta, "partial_json", ""))
                elif etype == "content_block_stop":
                    if in_tool_use:
                        in_tool_use = False
                        yield StreamEvent(type="tool_use", tool_name=tool_name,
                                          tool_input="".join(tool_chunks))
                        tool_name = ""
                        tool_chunks.clear()
                elif etype == "message_delta":
                    usage = getattr(event, "usage", None)
                    out_tokens = getattr(usage, "output_tokens", 0) if usage else 0
                    stop = (getattr(event.delta, "stop_reason", None)
                            if hasattr(event, "delta") else None)
                    finished = finished or bool(stop)
                    yield StreamEvent(type="message_delta",
                                      output_tokens=out_tokens,
                                      stop_reason=stop,
                                      cost_usd=estimate_cost(total_in,
                                                             out_tokens))
                elif etype == "message_stop":
                    finished = True
    except _vendor_errors() as exc:
        yield from ended_early(
            StreamEvent(type="message_delta", input_tokens=total_in,
                        stop_reason="error"),
            _redact_tool_result(f"{type(exc).__name__}: {exc}")[:1000],
            error_kind(exc))
        return
    if not finished:
        yield from ended_early(
            StreamEvent(type="message_delta", input_tokens=total_in,
                        stop_reason="stream_cut"),
            STREAM_CUT_TEXT, "transient_api")
