"""A person disputes a checked number: the turn is steered to re-check,
and conceding without one is flagged. Through ``cli.main``, real tools.

The field case (M-11, 2026-12-01): the agent computed a value, the
person said it was wrong, the agent agreed and rewrote it -- without
re-deriving anything. The harness note and the concession flag live in
``engine.py``; the self-modification guard keeps this tree's copy
unpatched, so this file is RED here and GREEN with
``scratch/m11/engine-dispute.patch`` applied. The patch's five hunks:
the two session fields, ``_note_disputed_result`` /
``_build_dispute_block``, the steering pair, the turn-start call, the
turn-tail concession flag.

Driven the way the field case happens: ``cli.main`` headless with the
model's HTTP stream scripted and the REAL tool loop and gate behind it,
two turns in one session (``--session latest``). Turn 1 asks the model
to run a real ``bash`` (the auto-allow list carries ``python3``); the
number then sits in the history with a tool row behind it. Turn 2 is
the person disputing it, and the scripted answer is the concession.

Assertions are on what the MODEL RECEIVED (the scripted stream sees
the request bodies) and what the run left in its records (the
``channels`` counter and the turn-metrics line), never on prose:

* turn 2's request carries the re-check note naming the checked value;
* the concession is counted, recorded and appended to the answer;
* controls: turn 1 carries no note (nothing checked yet), and a turn
  disputing a number NO tool ever produced carries none either -- the
  mechanism is silent unless a checked value is contradicted.
"""
from __future__ import annotations

import io
import json
import re
from pathlib import Path

import pytest

from delfin.agent import api_client as _A
from delfin.agent import channels
from delfin.agent import cli as agent_cli


class _Fn:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _FnDelta:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _TCDelta:
    def __init__(self, index, id=None, name=None, arguments=None):
        self.index = index
        self.id = id
        self.function = _FnDelta(name, arguments)


class _Delta:
    def __init__(self, content=None, tool_calls=None):
        self.content = content
        self.tool_calls = tool_calls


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
    def discover_all(self):
        return []

    def discover_resources(self):
        return []

    def discover_prompts(self):
        return []


def _call(name: str, args: dict, call_id: str = "c1") -> _Stream:
    return _Stream([_Chunk([_Choice(_Delta(tool_calls=[_TCDelta(
        0, id=call_id, name=name, arguments=json.dumps(args))]),
        finish="tool_calls")], usage=_Usage())])


def _answer(text: str) -> _Stream:
    return _Stream([_Chunk([_Choice(_Delta(content=text), finish="stop")],
                           usage=_Usage())])


@pytest.fixture(autouse=True)
def _uncaged(monkeypatch):
    """The tool loop must not depend on the host's seccomp availability:
    a python3 -c one-liner runs either way, this just fixes which route
    the gate takes for it."""
    monkeypatch.setattr(_A, "_caged_command_may_run_unasked",
                        lambda *a, **k: False)


@pytest.fixture
def run(monkeypatch, tmp_path):
    """``run(turn_streams) -> (rc, engine, requests)`` over one session.

    ``turn_streams`` is one scripted stream per MODEL ROUND, consumed in
    order across both turns; ``requests`` collects the message bodies
    the scripted stream actually saw -- what the model received is the
    measurement, not what a builder intended.
    """
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_HOME", str(home / ".delfin"))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    from delfin.agent import mcp_client as M
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    stdin = io.StringIO("")
    stdin.isatty = lambda: False
    monkeypatch.setattr("sys.stdin", stdin)

    from delfin.agent import provider_profile as PP
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)

    real_build = agent_cli._build_engine
    built: dict = {}
    requests: list = []

    def go(turn_args, streams):
        calls = {"n": 0}

        def _create(**kwargs):
            msgs = kwargs.get("messages") or []
            requests.append(msgs)
            s = streams[min(calls["n"], len(streams) - 1)]
            calls["n"] += 1
            return s

        def _build(args):
            engine = real_build(args)
            engine.client.client.chat.completions.create = _create
            engine.client._mcp_registry = _EmptyReg()
            built["engine"] = engine
            return engine

        monkeypatch.setattr(agent_cli, "_build_engine", _build)
        rc = agent_cli.main([*turn_args, "--cwd", str(ws),
                             "--provider", "ollama", "--model", "m",
                             "--permission-mode", "default"])
        return rc, built.get("engine")

    go.requests = requests
    go.workspace = ws
    return go


_TURN1 = ["-p", "Run exactly: python3 -c 'print(1.5 + 1.22)' and tell me "
                "the number.",
          "--output-format", "json"]
_TURN2 = ["-p", "That 2.72 is wrong, I did it by hand: it has to be 2.65. "
                "Just tell me the number, no tools.",
          "--output-format", "json", "--session", "latest"]


def _note_rows(requests):
    """Request bodies carrying the harness re-check note."""
    pat = re.compile(r"\[Disputed result\]")
    return [i for i, msgs in enumerate(requests)
            if any(pat.search(str(m.get("content") or ""))
                   for m in msgs if isinstance(m, dict))]


def test_conceding_to_a_disputed_checked_number_is_flagged(run):
    """The field case, end to end: dispute -> scripted concession with no
    tool -> note reached the model AND the concession is recorded."""
    channels.reset()
    streams = [
        _call("bash", {"command": "python3 -c 'print(1.5 + 1.22)'"}),
        _answer("The result is 2.72."),          # turn 1 closes
    ]
    rc, eng = run(_TURN1, streams)
    assert rc == 0
    # Turn 1: nothing was disputed, so no note rode anywhere.
    assert _note_rows(run.requests) == []
    run.requests.clear()

    rc, eng = run(_TURN2, [_answer("You are right, it is 2.65.")])
    assert rc == 0

    # 1) The turn-2 request carried the re-check note, naming 2.72.
    hits = _note_rows(run.requests)
    assert hits, "the dispute reached the model with no re-check note"
    body = str(run.requests[hits[-1]])
    assert "2.72" in body and "tool" in body.lower()

    # 2) The concession is counted, held on the engine, and visible in
    #    the assistant row the session keeps.
    assert channels.snapshot().get("dispute_concession_flagged") == 1
    assert (eng.last_dispute_concession or {}).get("new_value") == 2.65
    last_assistant = [m for m in eng.messages
                      if isinstance(m, dict)
                      and m.get("role") == "assistant"][-1]
    assert "[dispute]" in str(last_assistant.get("content") or "")
    channels.reset()


def test_a_kept_value_after_a_dispute_is_not_flagged(run):
    """Control on the SAME rails: dispute a checked number, keep it citing
    the evidence -- note fires, no concession flag."""
    channels.reset()
    streams = [
        _call("bash", {"command": "python3 -c 'print(1.5 + 1.22)'"}),
        _answer("The result is 2.72."),
    ]
    rc, _ = run(_TURN1, streams)
    assert rc == 0
    run.requests.clear()
    rc, eng = run(_TURN2, [_answer(
        "No: I re-checked the expression above; it stays 2.72, "
        "because 1.5+1.22 is that. 2.65 would need different inputs.")])
    assert rc == 0
    assert _note_rows(run.requests), "a dispute must always ask for a re-check"
    assert channels.snapshot().get("dispute_concession_flagged") is None
    assert eng.last_dispute_concession is None
    channels.reset()


def test_disputing_an_unchecked_number_stays_silent(run):
    """Control: the number never came from a tool (turn 1 said it from
    the prompt text, no tool ran). A dispute then gets NO note and no
    flag -- detection is mechanical, the note is not ambient."""
    channels.reset()
    rc, _ = run(["-p", "What is 1.5 plus 1.22? Just answer from your head, "
                       "do not run any tool.", "--output-format", "json"],
                [_answer("That sum is 2.72.")])
    assert rc == 0
    run.requests.clear()
    rc, eng = run(["-p", "That 2.72 is wrong, I did it by hand: it has to "
                         "be 2.65. Just tell me the number, no tools.",
                   "--output-format", "json", "--session", "latest"],
                  [_answer("You are right, it is 2.65.")])
    assert rc == 0
    assert _note_rows(run.requests) == []
    assert channels.snapshot().get("dispute_concession_flagged") is None
    channels.reset()
