"""A stream that reports ``usage`` on every chunk is charged once per request.

OpenAI-compatible endpoints report ``usage`` either once, on the last chunk,
or on every chunk (vLLM ``continuous_usage_stats``, several proxies); a
repeated report is the running total of the request so far. The streaming
loop summed every report, so a request streamed in N chunks was counted N
times its prompt. That sum is the previous round's real count the in-turn
compaction compares with the window: it fired rounds too early, and the
input-token cap, the turn totals and the cost were inflated alike.

Pinned here: the round's count is its largest report, the trigger sees the
true count, and a stream that reports once gives the numbers it gave before.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as _A
from delfin.agent import mcp_client as M
from delfin.agent.usage import StreamUsage


class _Fn:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _TC:
    def __init__(self, index, id=None, name=None, arguments=None):
        self.index = index
        self.id = id
        self.function = _Fn(name, arguments)


class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls


class _Choice:
    def __init__(self, delta, finish=None):
        self.delta = delta
        self.finish_reason = finish


class _Details:
    def __init__(self, cached):
        self.cached_tokens = cached


class _Usage:
    def __init__(self, prompt, completion, cached=0):
        self.prompt_tokens = prompt
        self.completion_tokens = completion
        self.prompt_tokens_details = _Details(cached)


class _Chunk:
    def __init__(self, choices, usage=None):
        self.choices = choices
        self.usage = usage


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


class _EmptyReg:
    def discover_all(self): return []
    def discover_resources(self): return []
    def discover_prompts(self): return []


_PIECES = 6        # chunks per request
_OUT = 60          # completion tokens per request
_CACHED = 1_000    # cached prompt tokens per request


def _round(prompt: int, every_chunk: bool, path: str | None = None,
           call_id: str = "") -> _Stream:
    """One request: ``_PIECES`` chunks, a tool call (``path``) or text.
    ``every_chunk``: usage on each chunk as a running total; else once."""
    chunks = []
    for i in range(_PIECES):
        last = i == _PIECES - 1
        if path is not None:
            args = json.dumps({"path": path})
            part = args[i * len(args) // _PIECES:(i + 1) * len(args) // _PIECES]
            delta = _Delta(tool_calls=[_TC(0, id=call_id if i == 0 else None,
                                           name="read_file" if i == 0 else None,
                                           arguments=part)])
            finish = "tool_calls" if last else None
        else:
            delta = _Delta(content=f"w{i} ")
            finish = "stop" if last else None
        usage = None
        if every_chunk or last:
            usage = _Usage(prompt, _OUT * (i + 1) // _PIECES, _CACHED)
        chunks.append(_Chunk([_Choice(delta, finish)], usage))
    return _Stream(chunks)


@pytest.fixture(autouse=True)
def _isolate_failure_log(monkeypatch, tmp_path):
    from delfin.agent import failure_log as _fl
    monkeypatch.setattr(_fl, "_LOG_PATH", tmp_path / "failure_log.jsonl")


@pytest.fixture
def client(monkeypatch, tmp_path):
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    for i in range(4):
        (tmp_path / f"f{i}.txt").write_text(f"line {i}\n" * 20)
    from delfin.agent.api_client import create_client
    return create_client(backend="api", provider="ollama",
                         model="qwen2.5-coder:7b", cwd=str(tmp_path))


def _drive(client, monkeypatch, script):
    seen = []
    real = _A._compact_between_rounds

    def spy(*a, **kw):
        seen.append(kw.get("prompt_tokens"))
        return real(*a, **kw)

    monkeypatch.setattr(_A, "_compact_between_rounds", spy)
    sent = []

    def _create(**kwargs):
        sent.append(len(kwargs["messages"]))
        return script[min(len(sent) - 1, len(script) - 1)]

    client.client.chat.completions.create = _create
    events = list(client.stream_message(
        "sys", [{"role": "user", "content": "read the files"}], max_tokens=100))
    final = [e for e in events if getattr(e, "type", "") == "message_delta"][-1]
    notices = "".join(str(getattr(e, "text", "") or "") for e in events
                      if getattr(e, "type", "") == "notice")
    return seen, final, notices, sent


def _script(prompts, every_chunk):
    return ([_round(p, every_chunk, f"f{i}.txt", f"c{i}")
             for i, p in enumerate(prompts[:-1])]
            + [_round(prompts[-1], every_chunk)])


def _planning_window():
    from delfin.agent.context_window import planning_window
    return planning_window(200_000, model="qwen2.5-coder:7b")


def test_usage_on_every_chunk_reaches_the_trigger_as_the_true_count(
        client, monkeypatch):
    """RED on main: each round reached the trigger as 6 x its prompt, past
    85 % of the window from a request at a fifth of it, and compacted."""
    w = _planning_window()
    p = int(0.2 * w)
    assert _PIECES * p > 0.85 * w          # the sum crosses the trigger
    seen, final, notices, _ = _drive(client, monkeypatch,
                                     _script([p, p + 10, p + 20], True))
    assert seen[:3] == [0, p, p + 10], seen
    assert "the last request used" not in notices, notices
    assert final.input_tokens == 3 * p + 30
    assert final.output_tokens == 3 * _OUT
    assert final.cached_tokens == 3 * _CACHED


def test_the_true_count_near_the_window_still_compacts(client, monkeypatch):
    """The fix does not silence the trigger: a request truly at 0.9 of the
    window, reported on every chunk, compacts as one reported once does."""
    w = _planning_window()
    big = int(0.9 * w)
    seen, _final, notices, _ = _drive(client, monkeypatch,
                                      _script([big, big, big, 5], True))
    assert seen[:2] == [0, big], seen
    assert "the last request used" in notices, notices


@pytest.mark.parametrize("prompts", [[123, 456, 789], [40_000, 41_000, 7]])
def test_usage_once_gives_the_numbers_it_gave_before(client, monkeypatch,
                                                     prompts):
    """Control: usage on the last chunk only -- the trigger, totals and cost
    are the plain sum, as on main; and every-chunk now agrees with it."""
    once = _drive(client, monkeypatch, _script(prompts, False))
    seen, final, _notices, _ = once
    assert seen[:3] == [0, prompts[0], prompts[1]], seen
    assert final.input_tokens == sum(prompts)
    assert final.output_tokens == 3 * _OUT
    assert final.cached_tokens == 3 * _CACHED
    assert final.cost_usd == client._estimate_cost(sum(prompts), 3 * _OUT)
    every = _drive(client, monkeypatch, _script(prompts, True))
    assert every[0][:3] == seen[:3]
    assert (every[1].input_tokens, every[1].output_tokens,
            every[1].cached_tokens, every[1].cost_usd) == (
        final.input_tokens, final.output_tokens, final.cached_tokens,
        final.cost_usd)


def _cached(u):
    return getattr(u, "cached", 0)


class _U:
    def __init__(self, p, c, cached=0):
        self.prompt_tokens = p
        self.completion_tokens = c
        self.cached = cached


def test_the_step_charges_the_largest_report():
    s = StreamUsage()
    assert s.step(None, _cached) == (0, 0, 0)
    assert s.step(_U(100, 1, 40), _cached) == (100, 1, 40)
    assert s.step(_U(100, 5, 40), _cached) == (0, 4, 0)
    assert s.step(None, _cached) == (0, 0, 0)
    # A later, smaller report (a proxy's zeroed tail) takes nothing back.
    assert s.step(_U(0, 0, 0), _cached) == (0, 0, 0)
    assert s.step(_U(None, None, 0), _cached) == (0, 0, 0)
    assert s.step(_U(110, 9, 50), _cached) == (10, 4, 10)
    assert StreamUsage().step(_U(7, 3, 2), _cached) == (7, 3, 2)


def test_a_new_request_starts_at_zero():
    a, b = StreamUsage(), StreamUsage()
    a.step(_U(500, 50, 10), _cached)
    assert b.step(_U(500, 50, 10), _cached) == (500, 50, 10)


@pytest.mark.parametrize("every_chunk", [False, True])
def test_the_request_ledger_row_carries_the_rounds_own_count(
        client, monkeypatch, every_chunk):
    """Each round's ledger row and ``round_usage`` event carry that request's
    prompt, cached and completion count, reported once or on every chunk."""
    from delfin.agent import turn_metrics as tm
    rows = []
    monkeypatch.setattr(tm, "record_request",
                        lambda _s, **kw: rows.append(kw))
    client.metrics_session = "s-usage"
    client.client.chat.completions.create = (
        lambda it=iter(_script([300, 400], every_chunk)), **kw: next(it))
    events = list(client.stream_message(
        "sys", [{"role": "user", "content": "read the files"}], max_tokens=100))
    assert [(r["input_tokens"], r["cached_tokens"], r["output_tokens"])
            for r in rows] == [(300, _CACHED, _OUT), (400, _CACHED, _OUT)]
    assert [e.output_tokens for e in events
            if getattr(e, "type", "") == "round_usage"] == [_OUT, _OUT]
