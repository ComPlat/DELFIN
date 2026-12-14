"""A provider failure arrives IN the stream, and its consumers still fail.

``delfin/agent/stream_contract.py`` is the one place where a client's
``error`` event becomes the exception that callers written around
exceptions expect. These cases pin its three promises without a model:

1. the error event is forwarded, THEN ``ProviderStreamError`` is raised,
   carrying the client's classification;
2. a consumer that stops early closes the client's stream at once;
3. the Anthropic translation ends a stream without ``message_stop`` with
   the closing ``message_delta`` followed by the error, never as a
   complete answer.
"""

from __future__ import annotations

import contextlib
from types import SimpleNamespace as NS

import pytest

from delfin.agent.api_client import StreamEvent
from delfin.agent.stream_contract import (
    STREAM_CUT_TEXT,
    ProviderStreamError,
    anthropic_events,
    checked_events,
)


def test_the_error_event_is_forwarded_then_raised_with_its_kind():
    events = [StreamEvent(type="text_delta", text="part"),
              StreamEvent(type="message_delta", stop_reason="stream_cut"),
              StreamEvent(type="error", text="cut", stop_reason="transient_api")]
    seen = []
    with pytest.raises(ProviderStreamError) as info:
        for event in checked_events(iter(events)):
            seen.append(event.type)
    assert seen == ["text_delta", "message_delta", "error"]
    assert info.value.kind == "transient_api"
    assert str(info.value) == "cut"


def test_a_clean_stream_passes_through_unchanged():
    events = [StreamEvent(type="text_delta", text="a"),
              StreamEvent(type="message_delta", stop_reason="end_turn")]
    assert list(checked_events(iter(events))) == events


def test_stopping_early_closes_the_client_stream():
    closed = []

    def client_stream():
        try:
            yield StreamEvent(type="text_delta", text="a")
            yield StreamEvent(type="text_delta", text="b")
        finally:
            closed.append(True)

    for _event in checked_events(client_stream()):
        break
    assert closed == [True]


def _anthropic_stream(events):
    @contextlib.contextmanager
    def opened():
        yield iter(events)
    return opened


_START = NS(type="message_start", message=NS(usage=NS(
    input_tokens=7, cache_creation_input_tokens=0,
    cache_read_input_tokens=0)))
_TEXT = NS(type="content_block_delta",
           delta=NS(type="text_delta", text="half an answer"))


def test_an_anthropic_stream_without_its_end_is_an_error():
    out = list(anthropic_events(_anthropic_stream([_START, _TEXT]),
                                lambda i, o: 0.0))
    assert [e.type for e in out] == [
        "message_start", "text_delta", "message_delta", "error"]
    assert out[-2].stop_reason == "stream_cut"
    assert out[-1].text == STREAM_CUT_TEXT


def test_a_finished_anthropic_stream_has_no_error():
    end = NS(type="message_delta", delta=NS(stop_reason="end_turn"),
             usage=NS(output_tokens=3))
    out = list(anthropic_events(
        _anthropic_stream([_START, _TEXT, end, NS(type="message_stop")]),
        lambda i, o: 0.5))
    assert [e.type for e in out] == ["message_start", "text_delta",
                                     "message_delta"]
    assert out[-1].stop_reason == "end_turn" and out[-1].cost_usd == 0.5
