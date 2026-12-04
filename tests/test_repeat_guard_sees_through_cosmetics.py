"""The repeated-call guard sees through cosmetic arguments and no-op commands.

Two measured field shapes the no-net-progress check missed:

1. A bash call whose ``command`` is identical but whose ``description``
   (a REQUIRED argument of the bash schema, audit text only) differs
   round to round produced a different raw-arguments signature every
   round, so the guard reset its counter and the turn ran 23 no-op calls
   until the person pressed stop.
2. Commands that DO nothing -- ``true``, ``:``, an ``echo``/``printf``
   whose output nobody uses, a ``sleep`` under a second -- are successes
   whose result carries no new information; a model can also alternate
   between them, which the fixed-signature counter never counts.

Driven through ``repl.run_turn`` on a real ``AgentEngine`` with a scripted
model, the way the terminal drives it, so the guard is reached through the
product's tool dispatch and not by calling a helper.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from tests.agent_terminal_probes import fake_model


# Above the guard's stop threshold (5) so the guard, not the round
# ceiling, is what ends the turn.
_REPEATS = 8


class _Launch:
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


def _noop_with_description(messages):
    """The field case: same no-op command, a different description each round."""
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "I stopped: I had been running a command that does "
                        "nothing. Nothing was measured. What should I "
                        "actually remind you of?"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "bash",
                "args": {"command": "true",
                         "description": f"No-op marker {len(tool_msgs)}"}}
    return {"text": "unreachable"}


def _varying_noops(messages):
    """All-no-op rounds, but a DIFFERENT command each round."""
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "I stopped: I had been running commands that do "
                        "nothing. What did you want me to remember?"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    cmds = ["true", "echo hi", "sleep 0.5", ":", "echo done", "true"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "bash",
                "args": {"command": cmds[len(tool_msgs) % len(cmds)],
                         "description": f"No-op {len(tool_msgs)}"}}
    return {"text": "unreachable"}


def _real_commands(messages):
    """The control: distinct REAL commands, varying descriptions."""
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "done"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    cmds = ["ls", "cat a.txt", "wc -c a.txt", "ls .", "cat a.txt",
            "wc -l a.txt", "ls", "cat a.txt"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "bash",
                "args": {"command": cmds[len(tool_msgs) % len(cmds)],
                         "description": f"Inspect the workspace {len(tool_msgs)}"}}
    return {"text": "unreachable"}


def _identical_real_calls(messages):
    """The byte-identical control the guard already catches."""
    text = fake_model._text_of(messages[-1]) if messages else ""
    if "Tools are NOT available to you now" in text:
        return {"text": "done"}
    tool_msgs = [m for m in messages if m.get("role") == "tool"]
    if len(tool_msgs) < _REPEATS:
        return {"tool": "bash",
                "args": {"command": "cat a.txt", "description": "Read the file"}}
    return {"text": "unreachable"}


def _run_turn(monkeypatch, tmp_path, plan_fn):
    from delfin.agent import repl as agent_repl

    engine, srv, log_path = _engine(monkeypatch, tmp_path, plan_fn)
    try:
        result = agent_repl.run_turn(engine, "do the thing", sink=lambda i: None)
    finally:
        srv.shutdown()
    # The engine's own stop reason, not TurnResult's mapped one
    # (turn_outcome maps the guard family to "error"); this is the value
    # the closing-round consumer at delfin/agent/cli.py:833 reads.
    return result, str(getattr(engine, "last_turn_stop_reason", "") or "")


def test_noop_bash_with_varying_descriptions_is_stopped(monkeypatch, tmp_path):
    result, stop = _run_turn(monkeypatch, tmp_path, _noop_with_description)
    # The engine's stop reason is what the closing-round consumer
    # (delfin/agent/cli.py:838) reads; the round ceiling never emits a
    # guard stop, so this assertion names the guard as what ended the turn.
    assert stop == "no_progress_loop", (
        f"the guard did not end the turn (stop {stop!r}); the turn ran "
        f"to the round budget on no-op calls that differ only in their "
        f"description field")


def test_varying_noops_are_stopped_too(monkeypatch, tmp_path):
    result, stop = _run_turn(monkeypatch, tmp_path, _varying_noops)
    assert stop == "no_progress_loop", (
        f"the guard did not end the turn on all-no-op rounds with "
        f"different commands (stop {stop!r})")


def test_real_commands_with_varying_descriptions_are_not_stopped(
        monkeypatch, tmp_path):
    """Control that must pass on BOTH sides: real work is never a no-op."""
    result, stop = _run_turn(monkeypatch, tmp_path, _real_commands)
    assert stop != "no_progress_loop", (
        "the guard stopped a turn whose commands did real work")


def test_identical_successful_calls_still_stop(monkeypatch, tmp_path):
    """Control, passes on both sides: the byte-identical guard still fires."""
    result, stop = _run_turn(monkeypatch, tmp_path, _identical_real_calls)
    assert stop == "no_progress_loop", (
        f"the existing byte-identical guard stopped firing (stop {stop!r})")
