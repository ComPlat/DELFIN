"""A slash command typed at the headless door reaches the model EXPANDED.

`delfin-agent chat -p "/delegate chemistry-reviewer ..."` used to hand the
raw text to the model: unlike the dashboard send path
(delfin/dashboard/tab_agent.py, three-step lookup) and the REPL dispatcher
(delfin/agent/repl_commands.py), the headless door had no expansion step.
Measured in a real run (realrun probe `pick-chem-reviewer-de`, base AND
branch alike): the model searched the SKILL catalogue for a skill called
"delegate", found none among the 40+ shipped skills, and refused to
delegate anything — the specialist was never reached.

These tests drive the real entry (`agent_cli.main([...])`) with a stubbed
engine and capture the prompt that actually reaches `_run_once` — the
string the model would be sent, not a helper's return value.

Controls (green on both sides, proving the tests measure expansion and
not the harness): a path-like prompt, an ordinary prompt, and an unknown
slash token all arrive at the model exactly as written.
"""

from __future__ import annotations

import io
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli

_RESULT = {
    "text": "ANSWER",
    "tool_calls": [],
    "input_tokens": 1,
    "output_tokens": 1,
    "error": "",
}


class _StubEngine:
    session_id = "sid-1"
    token_usage = {"input": 0, "output": 0}

    def stream_response(self, **kwargs):
        return "ANSWER"

    def export_state(self):
        return {}

    def record_cycle_outcome(self, *a, **k):
        return None


@pytest.fixture
def sent(monkeypatch, tmp_path):
    """Prompts that reached the model, in order."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: _StubEngine())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    seen: list[str] = []
    monkeypatch.setattr(
        agent_cli, "_run_once",
        lambda engine, prompt, **kw: (seen.append(prompt), dict(_RESULT))[1])
    stream = io.StringIO("")
    stream.isatty = lambda: False           # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stream)
    return seen


def test_delegate_at_the_headless_door_names_the_specialist(sent):
    """RED ON BASE: the raw '/delegate ...' string reaches the model, so it
    hunts for a nonexistent 'delegate' skill instead of delegating."""
    rc = agent_cli.main([
        "-p",
        "/delegate chemistry-reviewer check my ORCA input for methodical "
        "soundness: functional, basis, dispersion, solvent"])
    assert rc == 0
    assert len(sent) == 1
    assert "subagent_type='chemistry-reviewer'" in sent[0], (
        "the expansion directive never reached the model; it saw: "
        + sent[0][:120])
    assert "check my ORCA input" in sent[0]


def test_the_run_door_expands_too(sent):
    """`run` ends in cmd_run like chat -p, and shares the defect and fix."""
    rc = agent_cli.main(["run", "/delegate explore map the repo"])
    assert rc == 0
    assert "subagent_type='explore'" in sent[0]


# --- controls: unchanged behaviour, green on base and branch alike ---

def test_a_path_like_prompt_is_not_a_command(sent):
    agent_cli.main(["-p", "/home/user/chem/inp.out what is in here"])
    assert sent == ["/home/user/chem/inp.out what is in here"]


def test_an_ordinary_prompt_arrives_unchanged(sent):
    agent_cli.main(["-p", "sum the Gibbs energies in the folder"])
    assert sent == ["sum the Gibbs energies in the folder"]


def test_an_unknown_slash_token_reaches_the_model_as_written(sent):
    agent_cli.main(["-p", "/frobnicate the widget"])
    assert sent == ["/frobnicate the widget"]
