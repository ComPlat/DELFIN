"""One silent-end rule, or the difference written down where it lives.

A turn that delivers nothing is counted in three places, and the
docstrings claimed they were one predicate. They were not: two spelled the
same rule out inline in different modules and a third applied a different
one.

What this file pins:

* the rule has ONE definition, ``turn_outcome.ended_without_an_answer``,
  and both full-rule writers call it -- ``benchmark.ended_silently`` (the
  per-attempt counter) and ``agent_metrics.record_chat_turn`` (the
  ``silent_exit`` column). Red on the bundle, where the rule was written
  out twice;
* the chat path applies the FULL rule through a real turn: a turn that
  raised with no text and no tool call is not a silent exit, because its
  error says why. Red on the bundle, where ``record_chat_turn`` ignored
  the error entirely;
* the dashboard's narrower rule stays where it is, and its comment says
  which inputs it is missing rather than claiming a share it does not
  have.

The chat case goes through ``repl.run_turn`` -- the turn a terminal and the
window's worker both run -- with a redirected home, so the record is the
one the product writes.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import agent_metrics
from delfin.agent import benchmark as bm
from delfin.agent import repl
from delfin.agent import state_paths
from delfin.agent import turn_outcome


# ---------------------------------------------------------------------------
# one definition, two callers
# ---------------------------------------------------------------------------

SHAPES = [
    # (text, tool_calls, error, expected)
    ("", [], "", True),
    ("   ", [], "", True),
    ("an answer", [], "", False),
    ("", [{"name": "bash"}], "", False),
    ("", [], "APIConnectionError: boom", False),
    ("", None, "", True),
]


@pytest.mark.parametrize("text,tool_calls,error,expected", SHAPES)
def test_the_shared_rule_on_each_shape(text, tool_calls, error, expected):
    """The rule itself, with an input that fails it in each direction."""
    assert turn_outcome.ended_without_an_answer(
        text=text, tool_calls=tool_calls, error=error) is expected


@pytest.mark.parametrize("text,tool_calls,error,expected", SHAPES)
def test_the_benchmark_reads_the_shared_rule(text, tool_calls, error,
                                             expected):
    """``benchmark.ended_silently`` keeps its keyword name and adds no rule.

    A copy of the rule here would drift the moment either side is edited;
    the assertion that makes that fail is a shape whose two answers differ,
    so every row above is checked on this entry too.
    """
    assert bm.ended_silently(text=text, tool_calls=tool_calls,
                             error=error) is expected


def test_the_chat_writer_and_the_benchmark_cannot_disagree():
    """The property the two docstrings claimed: one answer, both writers.

    Reading the chat writer's source would prove a spelling; this drives it
    with the same inputs the benchmark gets and compares the two answers,
    for every shape including the errored one they used to differ on.
    """
    from delfin.agent.agent_metrics import TurnMetrics  # noqa: F401  (shape)

    class _Engine:
        session_id = "s"
        model = "m"
        mode = "solo"

        def delegate_spend(self):
            raise RuntimeError("no ledger in this stand-in")

    for text, tool_calls, error, expected in SHAPES:
        written: list = []
        original = agent_metrics.record_turn
        try:
            agent_metrics.record_turn = lambda m, **k: written.append(m)
            result = repl.TurnResult(text=text, tool_calls=list(tool_calls or []),
                                     error=error)
            agent_metrics.record_chat_turn(_Engine(), result, duration_s=1.0)
        finally:
            agent_metrics.record_turn = original
        assert written, f"record_chat_turn wrote nothing for {text!r}"
        assert written[0].silent_exit is expected, (
            f"chat writer disagrees with the rule for {(text, error)}")
        assert written[0].silent_exit is bm.ended_silently(
            text=text, tool_calls=tool_calls, error=error)


# ---------------------------------------------------------------------------
# the claim in the docstrings
# ---------------------------------------------------------------------------

def _tree_root() -> Path:
    return Path(__file__).resolve().parents[1]


def test_the_rule_has_one_definition_in_the_tree():
    """A fourth hand-written copy is what this fails on.

    The dashboard's footer is the ONE known exception and it is named here,
    with the reason: it has the two chunk lists and no error, so it counts
    "nothing was streamed at all". A new inline ``not ... and not ...``
    under any other name means a fourth definition arrived.
    """
    import re

    root = _tree_root() / "delfin"
    offenders = []
    for path in root.rglob("*.py"):
        text = path.read_text(encoding="utf-8", errors="replace")
        if "ended_without_an_answer" in text:
            continue
        for m in re.finditer(
                r"not\s+str\([^)]*text[^)]*\)[^\n]*\n[^\n]*tool_calls", text):
            offenders.append(f"{path.relative_to(_tree_root())}: "
                             f"line {text[:m.start()].count(chr(10)) + 1}")
    assert offenders == [], (
        "a silent-end rule was written out inline instead of calling "
        f"turn_outcome.ended_without_an_answer: {offenders}")


def test_the_dashboard_narrower_rule_is_named_and_really_is_narrower():
    """The third site: named in the rule, and its narrowness verified.

    ``silent_exit`` there is computed from the two chunk lists alone. That
    is a different question from this rule -- which is exactly why the
    shared docstring names it instead of claiming three callers -- and the
    assertion below reads the real expression so a future edit that made
    them one has to update the sentence too.
    """
    root = _tree_root()
    rule = (root / "delfin" / "agent" / "turn_outcome.py").read_text(
        encoding="utf-8")
    start = rule.index("def ended_without_an_answer")
    doc = rule[start:start + 2400]
    assert "tab_agent" in doc, (
        "the shared rule does not name the third site, so a reader has no "
        "way to learn that one counter means something narrower")
    assert "narrower" in doc.lower()

    dash = (root / "delfin" / "dashboard" / "tab_agent.py").read_text(
        encoding="utf-8")
    i = dash.index("silent_exit=bool(")
    expr = dash[i:i + 200]
    assert "chunks" in expr and "thinking_chunks" in expr, expr
    assert "error" not in expr.split("),")[0], (
        "the dashboard's silent_exit now looks at the error as well -- it "
        "would be this rule, and the shared docstring's claim about it "
        "would be wrong")


def test_a_real_chat_turn_with_an_error_is_not_a_silent_exit(tmp_path,
                                                             monkeypatch):
    """The product path: a raising turn writes a record, and it says so.

    RED on the bundle: ``record_chat_turn`` computed ``silent_exit`` from
    the text and the tool calls alone, so an endpoint failure -- no text,
    no tool call, an error that says why -- was written into the column
    that measures a model which stopped answering.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))

    class _Client:
        model = "fake-model"

        def stream(self, messages=None, **kwargs):
            def _gen():
                raise RuntimeError("APIConnectionError: boom")
                yield  # pragma: no cover - unreachable, it is a generator
            return _gen()

    class _Engine:
        session_id = "s-chat"
        client = _Client()
        messages = []
        token_usage = {"input": 0, "output": 0}
        cost_usd = 0.0
        mode = "solo"

        @property
        def model(self):
            return "fake-model"

        def stream_response(self, **kwargs):
            raise RuntimeError("APIConnectionError: boom")

        def estimate_context_tokens(self):
            return 0

        def delegate_spend(self):
            return agent_metrics.DelegateLedger()

        def get_status(self):
            return {"input_tokens": 0, "output_tokens": 0,
                    "total_cost_usd": 0.0}

    with state_paths.RedirectedUserState(home):
        repl.run_turn(_Engine(), "say hello", sink=lambda item: None)

    log = home / ".delfin" / "agent_metrics.jsonl"
    assert log.exists(), "the chat turn wrote no metrics line at all"
    rows = [json.loads(line) for line in
            log.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert rows, "the metrics line is empty"
    assert rows[-1]["silent_exit"] is False, (
        "a turn that raised was recorded as a silent exit: its error says "
        "why, and the column means 'the model stopped answering'")
