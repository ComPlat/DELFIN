"""Claude Code chooses and sees the model that answers through the door.

A person testing one model on their data (Blablador's Hydrogen, with a
given effort) has to be able to ask for it and to show that it answered:
delfin_task takes provider, model and effort, and delfin_result reports
them with the tokens, the duration and why a turn gave no answer.
"""
from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import remote_gate as gate

HYDROGEN = "10 - Hydrogen 1.0 - a scientific model for chemistry, materials science, and life sciences"


def test_a_model_id_with_spaces_and_an_effort_are_taken():
    assert gate.model_choice("blablador", HYDROGEN, "High") == {
        "provider": "blablador", "model": HYDROGEN, "effort": "high"}
    assert gate.model_choice() == {"provider": "", "model": "", "effort": ""}


@pytest.mark.parametrize("provider, model, effort", [
    ("Blab lador", "", ""),
    ("", "x\nrm -rf ~", ""),
    ("", "m" * (gate.MAX_MODEL_CHARS + 1), ""),
    ("", "", "maximal"),
])
def test_a_wrong_choice_is_refused(provider, model, effort):
    with pytest.raises(gate.Refused):
        gate.model_choice(provider, model, effort)


def test_the_choice_reaches_the_agent_as_one_word_each():
    argv = gate._agent_argv("do it", "", "default",
                            {"provider": "blablador", "model": "-x " + HYDROGEN, "effort": "high"})
    assert "--provider=blablador" in argv
    assert "--model=-x " + HYDROGEN in argv
    assert "--effort=high" in argv
    plain = gate._agent_argv("do it", "", "default", gate.model_choice())
    assert not [a for a in plain if a.startswith(("--provider", "--model", "--effort"))]


def _job(tmp_path, monkeypatch, events):
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    jdir = gate.jobs_dir() / ("a" * 32)
    jdir.mkdir(parents=True)
    (jdir / "out.jsonl").write_text("".join(json.dumps(e) + "\n" for e in events), encoding="utf-8")
    return "a" * 32


def test_the_result_names_what_answered_and_what_it_took(tmp_path, monkeypatch):
    job = _job(tmp_path, monkeypatch, [
        {"type": "text", "text": "..."},
        {"type": "run_info", "provider": "blablador", "model": HYDROGEN, "effort": "high", "duration_s": 42.5},
        {"type": "result", "text": "the answer", "error": "", "session_id": "s1",
         "input_tokens": 1200, "output_tokens": 340, "stop_reason": "end_turn", "model_switches": []},
    ])
    out = gate.job_status(job)
    assert out["done"] and out["answer"] == "the answer"
    assert (out["provider"], out["model"], out["effort"]) == ("blablador", HYDROGEN, "high")
    assert (out["input_tokens"], out["output_tokens"], out["duration_s"]) == (1200, 340, 42.5)
    assert out["stop_reason"] == "end_turn"
    assert "why_no_answer" not in out


def test_a_turn_without_an_answer_says_why(tmp_path, monkeypatch):
    job = _job(tmp_path, monkeypatch, [
        {"type": "run_info", "provider": "kit", "model": "kit.deepseek-v4-flash", "effort": "", "duration_s": 3360.0},
        {"type": "result", "text": "", "error": "", "session_id": "s2",
         "input_tokens": 90000, "output_tokens": 32768, "stop_reason": "max_tokens"},
    ])
    out = gate.job_status(job)
    assert out["why_no_answer"] == "max_tokens"
    assert out["duration_s"] == 3360.0


class _Engine:
    session_id = "sid-1"
    token_usage = {"input": 0, "output": 0}
    provider = "blablador"
    model = HYDROGEN
    effort = "high"

    def export_state(self):
        return {}

    def record_cycle_outcome(self, *a, **k):
        return None


def test_the_agent_writes_what_ran_before_its_result(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: _Engine())
    monkeypatch.setattr(agent_cli, "_run_once", lambda engine, prompt, **kw: {
        "text": "ANSWER", "tool_calls": [], "input_tokens": 3, "output_tokens": 4, "error": ""})
    monkeypatch.setattr(agent_cli, "_save_session", lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda engine, args: "")
    stdin = io.StringIO("")
    stdin.isatty = lambda: False            # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)
    assert agent_cli.main(["-p", "do it", "--output-format", "stream-json"]) == 0
    events = [json.loads(line) for line in capsys.readouterr().out.splitlines() if line.strip()]
    kinds = [e.get("type") for e in events]
    assert kinds[-2:] == ["run_info", "result"]
    info = events[-2]
    assert (info["provider"], info["model"], info["effort"]) == ("blablador", HYDROGEN, "high")
    assert isinstance(info["duration_s"], float)
