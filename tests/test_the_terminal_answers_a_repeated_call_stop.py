"""The terminal's turn driver answers a repeated-call stop too.

The bundle mounts the closing round on two turn drivers: ``cli._run_once``
(the headless path) and ``repl.run_turn`` (the terminal and the dashboard).
The headless one is covered; this file covers the second, because a fix
mounted on one entry point and not the other leaves the terminal -- the
surface a person actually sits in -- exactly as silent as before.

Driven through ``repl.run_turn`` as the terminal calls it: a real
``AgentEngine`` built the normal way, a scripted OpenAI-compatible model on
the wire, and the ``sink`` the terminal passes. What is asserted is what the
person ends up with: ``TurnResult.text``, which the terminal renders.

The scripted model repeats one identical tool call until the guard ends the
turn, then answers the tools-less closing request. ``fake_model`` records
``tools_advertised`` per request, so "the tools were withdrawn" is a property
of the wire and not an inference from the messages.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.agent_terminal_probes import fake_model


# The repeats before the guard ends the turn. Kept above the default
# threshold so the guard, not the round ceiling, is what ends it.
_REPEATS = 6


def _plan_repeat_then_answer(messages):
    """Repeat one identical call, then answer the tools-less request.

    Mirrors the field case: the same python heredoc issued over and over
    with an identical result, which is what the identical-call guard exists
    to stop.
    """
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "DONE: counted the files. OPEN: nothing written. "
                        "Which directory did you mean?"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "Bash",
                "args": {"command": "python3 -c 'print(len(open(\"a.txt\").read()))'"}}
    return {"text": "unreachable"}


class _Launch:
    """``fake_model.plan`` needs a callable that may hold state."""

    def __init__(self, plan_fn):
        self.calls = 0
        self._plan_fn = plan_fn

    def plan(self, messages):
        self.calls += 1
        return self._plan_fn(messages)


def _engine(monkeypatch, tmp_path, plan_fn):
    """A real engine on the scripted model, built the way the product builds it."""
    from delfin.agent import api_client as _A
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    from delfin.agent import provider_profile as PP

    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    (ws / "a.txt").write_text("hello\n", encoding="utf-8")
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    class _EmptyReg:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    cap = mc.ModelCapabilities(model=fake_model.MODEL, provider="ollama",
                               context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: cap)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    monkeypatch.setattr(_A, "_resolve_tool_result_cap", lambda *a, **k: 5120)
    monkeypatch.setattr(_A, "_resolve_max_tool_rounds", lambda *a, **k: 12)

    launch = _Launch(plan_fn)
    monkeypatch.setattr(fake_model, "plan", launch.plan)
    log_path = tmp_path / "model.log"
    srv, port = fake_model.serve(log_path=str(log_path))
    monkeypatch.setenv("OLLAMA_HOST", f"http://127.0.0.1:{port}")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setenv("DELFIN_ANNOUNCE_CONTINUATIONS", "0")
    monkeypatch.setenv("DELFIN_APPROVAL_MODE", "default")

    from delfin.agent.engine import AgentEngine

    engine = AgentEngine(repo_dir=ws, backend="cli", provider="ollama",
                         model=fake_model.MODEL, mode="solo",
                         permission_mode="default")
    return engine, srv, log_path


def _tool_less_requests(log_path: Path) -> list[dict]:
    rows: list[dict] = []
    if not log_path.exists():
        return rows
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if row.get("tools_advertised") is False:
            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# The person gets an answer from the terminal's driver
# ---------------------------------------------------------------------------

def test_the_terminal_turns_result_carries_the_closing_answer(
        monkeypatch, tmp_path):
    from delfin.agent import repl as agent_repl

    engine, srv, log_path = _engine(monkeypatch, tmp_path,
                                    _plan_repeat_then_answer)
    sink_seen: list = []
    try:
        result = agent_repl.run_turn(
            engine, "count the characters in a.txt",
            sink=lambda item: sink_seen.append(item))
    finally:
        srv.shutdown()

    assert result.error == "", f"the turn failed: {result.error!r}"
    text = str(result.text or "")
    assert "DONE: counted the files" in text, (
        "the closing round's text did not become TurnResult.text -- the "
        f"terminal would show nothing: {text[:400]!r}")
    assert "Which directory did you mean?" in text, (
        "the answer does not carry the question the person must answer: "
        f"{text[:400]!r}")


def test_the_terminal_ask_is_one_tools_less_request(monkeypatch, tmp_path):
    from delfin.agent import repl as agent_repl

    engine, srv, log_path = _engine(monkeypatch, tmp_path,
                                    _plan_repeat_then_answer)
    try:
        agent_repl.run_turn(engine, "count the characters in a.txt",
                            sink=lambda item: None)
    finally:
        srv.shutdown()

    rows = _tool_less_requests(log_path)
    assert rows, ("no request reached the endpoint with the tools withheld: "
                  "the closing round never ran on this driver")
    assert any("Tools are NOT available to you now" in str(r.get("last_user") or "")
               for r in rows), (
        "the tools-less request did not carry the closing prompt")
    assert len(rows) == 1, (
        f"the closing round must be one ask, not a second tool loop; saw "
        f"{len(rows)}: {rows}")


def test_the_guard_is_still_what_ended_the_turn(monkeypatch, tmp_path):
    """The control that keeps the two above honest.

    If the turn had ended at the round ceiling instead of at the guard, the
    closing round would have run on a stop the fix does not target and the
    two tests above would pass while measuring the wrong path.

    ``stop_reason`` is ``"error"`` here and that is correct: the turn-outcome
    module maps the identical-call family to ``"error"`` on purpose
    (``delfin/agent/turn_outcome.py:153``), because the guard ABORTED the
    turn. So the guard is identified from the engine's own stop reason --
    the value the closing round reads -- and the mapping is asserted beside
    it, so a change to that vocabulary fails here rather than silently.
    """
    from delfin.agent import repl as agent_repl

    engine, srv, _log = _engine(monkeypatch, tmp_path,
                                _plan_repeat_then_answer)
    try:
        result = agent_repl.run_turn(engine, "count the characters in a.txt",
                                     sink=lambda item: None)
    finally:
        srv.shutdown()

    stopped_by = str(getattr(engine, "last_turn_stop_reason", "") or "")
    assert stopped_by in ("no_progress_loop", "consecutive_identical_errors"), (
        "the guard did not end this turn, so the closing round was not the "
        f"path under test; engine stop reason={stopped_by!r}")
    assert result.stop_reason == "error", (
        "the identical-call family must map to 'error' in the result "
        f"vocabulary; got {result.stop_reason!r}")
