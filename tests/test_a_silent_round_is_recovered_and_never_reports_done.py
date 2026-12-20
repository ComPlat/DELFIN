"""A silent round must not end the work, and must never be reported as done.

THE MEASURED DEFECT, the same session as the "missing tool" package's other
half. One empty round, then the agent stopped for good; the person typed
"weiter" (continue) twice and each retry again ended empty after 79-135 s.
A third case the same afternoon: nine reads of one 737-row sheet, the
repeat guard aborted the loop, and the turn ended empty after 536 s.

What the product's own records say, measured on the untouched tree of this
branch through ``agent_cli.main -p --output-format json`` (the headless
front door), with a scripted endpoint whose round returns finish_reason
"stop" with no content and no tool call -- the shape measured on
kit.glm-5.3 and reproduced 12/12:

    stop_reason "done", exit code 0, and the answer is the engine's own
    "[empty turn]" sentence, which ends by telling the *person* to resend.

So a supervisor reading the JSON sees success, and the recovery is a human
at the keyboard. The engine already knows: ``engine.last_empty_turn``
(``AgentEngine.stream_response``) is filled with the reason, the thinking
length, the tool count and the duration -- and nothing in ``delfin/``
reads it.

WHAT THIS FILE JUDGES

  it recovers            a run whose first round is silent is re-asked by
                         the harness itself and finishes with the real
                         answer, exit 0. RED on the base: the base ends
                         the run on the "[empty turn]" sentence.

  a silent end is not    every round silent: the reported stop reason is
  done                   never "done" -- it keeps the "empty" (exit 13)
                         the CLI already reports for an unanswered turn,
                         or "incomplete" (exit 9) where the reason was
                         still "done" -- and the text names what the
                         harness re-asked and the next move. RED on the
                         base: the text does not say the harness re-asked.

  the bound is a bound   the request count of an all-silent run stays
                         within the recovery budget -- the run budget,
                         ``agent.max_tool_rounds``, the per-turn output
                         backstop and the endpoint gate all stay exactly
                         as they were. Green on both, on purpose: it is
                         the guard that keeps the fix from becoming a
                         hammer.

  a congested endpoint   while the shared endpoint gate is signalling
  is not hammered        congestion, no recovery request is issued at all.
                         Green on both, for the same reason.

  a short question is    a normal one-answer turn makes ONE request, gets
  not stretched          "done", exit 0, and no continuation notice. Green
                         on both: the control that says the fix does not
                         reach into a turn that answered.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from delfin.agent import api_client as _A
from delfin.agent import cli as agent_cli
from delfin.agent import mcp_client as M
from delfin.agent import turn_outcome as TO


@pytest.fixture(autouse=True)
def _uncaged(monkeypatch):
    monkeypatch.setattr(_A, "_caged_command_may_run_unasked",
                        lambda *a, **k: False)


# --- scripted OpenAI-compatible stream -------------------------------------

class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls


class _Fn:
    def __init__(self, name, arguments):
        self.name = name
        self.arguments = arguments


class _TCDelta:
    def __init__(self, index, id=None, name=None, arguments=None):
        self.index = index
        self.id = id
        self.function = _Fn(name, arguments)


class _Choice:
    def __init__(self, delta, finish=None):
        self.delta = delta
        self.finish_reason = finish


class _Usage:
    prompt_tokens = 5
    completion_tokens = 3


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


class _Msg:
    """The non-streaming shape: ``choices[0].message``."""

    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls or []


class _NonStreamChoice:
    def __init__(self, message, finish_reason="stop"):
        self.message = message
        self.finish_reason = finish_reason


class _Resp:
    def __init__(self, message):
        self.usage = _Usage()
        self.choices = [_NonStreamChoice(message)]


class _Script:
    """One round's answer, in BOTH shapes the client can ask for.

    Branching on ``stream=`` is what makes the request count mean what it
    says. The measured GLM fault is a stream that comes back empty while
    the identical non-streaming request answers, and the client already
    re-reads a silent stream without streaming (api_client
    ``_should_retry_empty_round``) — a fake that handed back a stream
    object for the non-streaming call would count that re-read as nothing
    and hide the difference between "the endpoint answered nothing" and
    "the endpoint answered, the client just could not stream it".
    """

    def __init__(self, content=None, calls=None, finish="stop"):
        self._content = content
        self._calls = calls or []
        self._finish = finish

    def stream(self) -> _Stream:
        delta = _Delta(content=self._content,
                       tool_calls=self._calls or None)
        return _Stream([_Chunk([_Choice(delta, finish=self._finish)],
                               usage=_Usage())])

    def response(self) -> _Resp:
        return _Resp(_Msg(content=self._content,
                          tool_calls=self._calls))


def _silent() -> _Script:
    """finish_reason "stop": no content, no tool call, no reasoning."""
    return _Script()


def _answer(text: str = "done.") -> _Script:
    return _Script(content=text)


def _call(name: str, args: dict, cid: str = "c1") -> _Script:
    return _Script(calls=[_TCDelta(0, id=cid, name=name,
                                   arguments=json.dumps(args))],
                   finish="tool_calls")


# --- the headless run, end to end ------------------------------------------

@pytest.fixture
def run(monkeypatch, tmp_path, capsys):
    """``run(argv, streams) -> (rc, result_dict, n_requests, engine)``."""
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    # The endpoint gate's state is shared by every DELFIN process of the user
    # on the host (rundir: $DELFIN_RUNTIME_DIR, else /tmp/delfin-<uid>), and
    # the recovery reads it (endpoint_gate.is_congested). Without a private
    # one this run inherits whatever another process or an earlier test wrote
    # for the same endpoint key (ollama localhost:11434, model "m"): measured
    # in CI shard 1, a 429 test earlier in the shard had halved that limit,
    # the gate read "congested", and the recovery was -- correctly -- not
    # attempted. The congested case is pinned on its own below.
    runtime = tmp_path / "rt"
    runtime.mkdir()
    monkeypatch.setenv("DELFIN_RUNTIME_DIR", str(runtime))
    from delfin.agent import provider_profile as PP
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)

    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")

    stdin = io.StringIO("")
    stdin.isatty = lambda: False
    monkeypatch.setattr("sys.stdin", stdin)

    real_build = agent_cli._build_engine
    built: dict = {}

    def _go(argv, streams, *, prepare=None):
        calls = {"n": 0}

        def _create(**kwargs):
            s = streams[min(calls["n"], len(streams) - 1)]
            calls["n"] += 1
            return s.stream() if kwargs.get("stream") else s.response()

        def _build(args):
            engine = real_build(args)
            engine.client.client.chat.completions.create = _create
            if prepare is not None:
                prepare(engine)
            built["engine"] = engine
            return engine

        monkeypatch.setattr(agent_cli, "_build_engine", _build)
        rc = agent_cli.main(["-p", "Count the rows in data.csv", "--cwd",
                             str(ws), "--provider", "ollama", "--model", "m",
                             "--permission-mode", "default", *argv])
        out = capsys.readouterr().out.strip()
        result = json.loads(out.splitlines()[-1])
        return rc, result, calls["n"], built.get("engine")

    _go.home = home
    _go.ws = ws
    return _go


# --- it recovers ------------------------------------------------------------

def test_a_silent_round_is_retried_and_the_run_finishes(run):
    """The harness re-asked the task, not a person typing 'weiter'.

    Two silent entries on purpose. One would be answered by the client's
    own non-streaming re-read of the same round, which main already has,
    and the test would pass there and measure nothing. Silent twice means
    the round really produced nothing and the turn is over -- which is the
    state the field session sat in -- and the third entry is the tool call
    the run only gets if the harness sends the task back in.
    """
    rc, result, n_requests, engine = run(
        ["--output-format", "json"],
        [_silent(), _silent(),
         _call("read_file", {"path": "data.csv"}), _answer("42 rows.")])
    assert result["text"] == "42 rows.", (
        "the run must end with the model's real answer, not with the "
        "harness's report that the round was silent; got: "
        + str(result["text"])[:200])
    assert result["stop_reason"] == "done"
    assert rc == 0
    assert [c["name"].rsplit("__", 1)[-1]
            for c in result["tool_calls"]] == ["read_file"], (
        "the task was never taken up: the recovery did not get as far as "
        "the tool call the model offered once it was asked again")


# --- a silent end is not "done" --------------------------------------------

def test_a_run_that_never_got_an_answer_says_what_the_harness_tried(run):
    rc, result, n_requests, engine = run(
        ["--output-format", "json"], [_silent()] * 12)
    assert result["stop_reason"] == "empty", (
        "an empty turn keeps main's own stop reason -- it is already not "
        "'done', so this recovery must not rewrite it to 'incomplete'")
    assert rc == TO.EXIT_CODES["empty"] == 13
    # The person must be able to ACT on the sentence: main's engine text says
    # 'send continue', but not that the harness ALREADY re-asked and how many
    # times. Red on main: the word 're-asked' is in no result on the base.
    text = str(result["text"])
    assert text.strip(), "the run must say why, never end empty"
    assert ("re-asked" in text or "re-ask" in text), (
        "the closing sentence has to name what the harness already tried: "
        "got " + text[:400])
    assert ("send it again" in text or "send the message again" in text
            or "switch model" in text), (
        "the closing sentence has to name the next move: got " + text[:400])


# --- the bound is a bound ---------------------------------------------------

def test_the_recovery_is_bounded_not_endless(run, monkeypatch):
    """Every round silent: the recovery stops on its own."""
    monkeypatch.setenv("DELFIN_SILENT_ROUND_CONTINUATIONS", "2")
    rc, result, n_requests, engine = run(
        ["--output-format", "json"], [_silent()] * 40)
    # 1st round + one non-streaming re-read the client already does + the
    # 2 recoveries + their re-reads. Anything unbounded blows past this.
    assert n_requests <= 1 + 2 * (1 + 2), (
        f"recovery issued {n_requests} requests for 1 turn; the bound is "
        "the point, the endpoint must not be hammered")
    assert result["stop_reason"] == "empty", (
        "main's own reason for an unanswered turn is kept, never rewritten")


def test_a_congested_endpoint_gets_no_recovery_request(run, monkeypatch):
    """The endpoint gate says 'congested' -> the harness does not re-ask.

    The same script as the recovery test, which is the point: there the
    run reaches a third request and finishes, here it must stop at two
    (the streamed round and the client's own re-read) because adding
    requests to an endpoint that is already answering 429/503/no-first-byte
    is what the endpoint gate exists to prevent. The paired difference is
    what makes this assertion able to fail.
    """
    from delfin.agent import endpoint_gate as EG
    monkeypatch.setattr(EG, "is_congested", lambda *a, **k: True,
                        raising=False)
    rc, result, n_requests, engine = run(
        ["--output-format", "json"],
        [_silent(), _silent(), _answer("42 rows.")])
    assert n_requests == 2, (
        "an endpoint already signalling congestion must not be given the "
        f"extra request the recovery would make: got {n_requests}")
    assert result["stop_reason"] == "empty"
    assert rc == TO.EXIT_CODES["empty"]


# --- controls: a turn that answered is left alone --------------------------

def test_a_normal_answer_is_one_request_and_stays_done(run):
    rc, result, n_requests, engine = run(
        ["--output-format", "json"], [_answer("42 rows.")])
    assert n_requests == 1, "a short question must not be stretched"
    assert result["text"] == "42 rows."
    assert result["stop_reason"] == "done"
    assert rc == 0


def test_a_tool_then_an_answer_is_untouched(run):
    rc, result, n_requests, engine = run(
        ["--output-format", "json"],
        [_call("read_file", {"path": "data.csv"}), _answer("42 rows.")])
    assert result["text"] == "42 rows."
    assert result["stop_reason"] == "done" and rc == 0
    assert [c["name"].rsplit("__", 1)[-1]
            for c in result["tool_calls"]] == ["read_file"]
