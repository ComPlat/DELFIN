"""A round that shows nothing for a long time says the model is still at it.

Seen 2026-12-04 on the Pi with blablador "10 - Hydrogen 1.0": one turn
took 14 minutes and ~26k reasoning tokens, a second had nothing visible
after 15 minutes, and the user pressed Stop. The dashboard renders
reasoning only when it ends, and the "waiting" ticks stop once the
response headers arrive, so the person saw nothing at all.

Now, after _SILENT_ROUND_FIRST_S without visible output, a notice ("Model
still thinking: N min, ~M tokens so far") and then one every
_SILENT_ROUND_EVERY_S -- also while the endpoint holds its next chunk,
because the stream is read on its own thread. Driven through the real
``stream_message`` loop with the intervals shortened.
"""

from __future__ import annotations

import threading
import time

import pytest

import delfin.agent.api_client as A
import delfin.agent.model_capabilities as mc
import delfin.agent.mcp_client as M


class _Delta:
    def __init__(self, content=None, reasoning=None):
        self.content = content
        self.reasoning_content = reasoning
        self.tool_calls = None


class _Choice:
    def __init__(self, delta, finish=None):
        self.delta = delta
        self.finish_reason = finish
        self.index = 0


class _Chunk:
    def __init__(self, choices, usage=None):
        self.choices = choices
        self.usage = usage


class _SlowStream:
    """Chunks with a pause before each: (seconds, chunk)."""

    def __init__(self, steps):
        self._steps = steps
        self.closed = False

    def __iter__(self):
        for pause, chunk in self._steps:
            time.sleep(pause)
            if self.closed:
                return
            yield chunk

    def close(self):
        self.closed = True


class _EmptyReg:
    def discover_all(self): return []
    def discover_resources(self): return []
    def discover_prompts(self): return []


@pytest.fixture
def client(monkeypatch, tmp_path):
    monkeypatch.setenv("DELFIN_STREAM_RETRY_DELAY_SCALE", "0")
    # deadline 2 s -> tick 0.2 s (a tenth of it, floored at _WAIT_TICK_MIN_S)
    monkeypatch.setenv("DELFIN_REQUEST_TIMEOUT_S", "2")
    monkeypatch.setattr(A, "_SILENT_ROUND_FIRST_S", 0.5)
    monkeypatch.setattr(A, "_SILENT_ROUND_EVERY_S", 0.5)
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    cl = A.create_client(backend="api", provider="ollama", model="m",
                         cwd=str(tmp_path))
    cl.set_permissions(A.KitToolPermissions(
        workspace=tmp_path, mode="default", task_session_id="sess-silent"))
    return cl


def _run(client, stream):
    client.client.chat.completions.create = lambda **kw: stream
    return list(client.stream_message(
        "sys", [{"role": "user", "content": "hi"}], max_tokens=50))


def _notices(events):
    return [e.text for e in events if e.type == "notice"
            and "Model still thinking" in (e.text or "")]


def _text(events):
    return "".join(e.text or "" for e in events if e.type == "text_delta")


def test_reasoning_only_for_a_while_is_reported(client):
    steps = [(0.1, _Chunk([_Choice(_Delta(reasoning="x" * 400))]))
             for _ in range(14)]
    steps.append((0.0, _Chunk([_Choice(_Delta("Antwort."), finish="stop")])))
    events = _run(client, _SlowStream(steps))
    said = _notices(events)
    assert said, "1.4 s of reasoning only, notices due from 0.5 s"
    assert "tokens so far" in said[0]
    assert "no tokens" not in said[-1], "reasoning was counted"
    assert _text(events) == "Antwort."
    # No notice after the answer began.
    first_text = next(i for i, e in enumerate(events)
                      if e.type == "text_delta")
    assert not _notices(events[first_text:])


class _HeldStream:
    """One chunk, held until ``release`` is set (or ``hold_s`` passes, so
    a broken loop fails the test instead of hanging it)."""

    def __init__(self, chunk, hold_s=5.0):
        self._chunk = chunk
        self._hold_s = hold_s
        self.release = threading.Event()

    def __iter__(self):
        if not self.release.wait(self._hold_s):
            self.release.set()          # the hold ran out: nothing was said
        yield self._chunk

    def close(self):
        self.release.set()


def test_an_endpoint_that_holds_its_chunk_is_reported_meanwhile(client):
    """The endpoint holds its only chunk until the test has seen the
    notice: the notice must come while the read blocks, not when the
    chunk arrives. A loop that waits on the read itself sees the chunk
    only after the hold runs out, and fails here."""
    stream = _HeldStream(_Chunk([_Choice(_Delta("Antwort."),
                                         finish="stop")]))
    client.client.chat.completions.create = lambda **kw: stream
    events, said_while_held = [], []
    for ev in client.stream_message(
            "sys", [{"role": "user", "content": "hi"}], max_tokens=50):
        events.append(ev)
        if _notices([ev]) and not stream.release.is_set():
            said_while_held.append(ev.text)
            stream.release.set()
    assert said_while_held, "no notice while the chunk was held"
    assert "no tokens received yet" in said_while_held[0]
    assert _text(events) == "Antwort."


def test_a_quick_answer_says_nothing_extra(client):
    stream = _SlowStream([
        (0.0, _Chunk([_Choice(_Delta("Schnell."), finish="stop")]))])
    events = _run(client, stream)
    assert not _notices(events)
    assert _text(events) == "Schnell."


def test_a_read_error_reaches_the_loop_unchanged():
    class _Boom:
        def __iter__(self):
            yield "a"
            raise ConnectionResetError("cut")

        def close(self):
            pass

    got = []
    with pytest.raises(ConnectionResetError):
        for c in A._chunks_with_ticks(_Boom(), 0.05):
            got.append(c)
    assert got == ["a"]


def test_the_progress_cadence():
    p = A._SilentRoundProgress(100.0, first_s=60, every_s=60)
    assert p.due(159.0) == ""
    first = p.due(160.0)
    assert "1 min" in first and "no tokens received yet" in first
    assert p.due(190.0) == ""
    p.reasoning(4000)
    second = p.due(220.0)
    assert "2 min" in second and "~1,000 tokens so far" in second
    assert "~26,000 tokens" in p.due(281.0, tokens=26000)
    p.visible()
    assert p.due(1000.0) == ""
