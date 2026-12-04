"""A spec-defined role may call the tools its spec lists and no other.

Input: one spec file in the user's state root,
``role_specs/records_clerk.md``, with ``tools: read_file, list_dir`` and
a prompt body. Then ``delfin-agent chat -p ... --mode records_clerk``
through ``cli.main`` in ``acceptEdits``, where a write inside the
workspace needs no confirm (the control below shows it is written).

The model is the only thing replaced: ``chat.completions.create``
answers the first round with ``read_file`` of a file in the folder and
``write_file`` of a new file in the same folder, and the second round
with plain text. The engine, the CLI, the tool dispatch and the
permission gate are the product's own.

Output: the read runs, the write is refused by the role gate, the file
does not exist, and the run exits 5 (refused). Control: the same spec without ``tools:`` writes it.

Before (feat/role-spec-hooks a7fc6e4bb): a spec could not name tools,
the role had no allow-list, and the write ran.
"""
from __future__ import annotations

import io
import json
import types
from pathlib import Path

import pytest

from delfin.agent import api_client as AC
from delfin.agent import cli as agent_cli
from delfin.agent import engine as E
from delfin.agent import mcp_client as MCP
from delfin.agent import model_capabilities as MC

CONTENT = "ledger-index-31415"

SPEC = """---
id: records_clerk
description: Reads the records of one folder.
tools: read_file, list_dir
---
You read the records in this folder.
"""


def _ns(**kw):
    return types.SimpleNamespace(**kw)


def _chunk(delta, finish=None):
    return _ns(choices=[_ns(index=0, delta=delta, finish_reason=finish)],
               usage=None)


class _Stream:
    def __init__(self, chunks):
        self._chunks = chunks

    def __iter__(self):
        return iter(self._chunks)

    def close(self):
        pass


def _tool_round(calls):
    tcs = [_ns(index=i, id=f"call_{i}", type="function",
               function=_ns(name=name, arguments=json.dumps(args)))
           for i, (name, args) in enumerate(calls)]
    return _Stream([_chunk(_ns(content=None, tool_calls=tcs,
                               reasoning_content=None), "tool_calls")])


def _text_round(text):
    return _Stream([_chunk(_ns(content=text, tool_calls=None,
                               reasoning_content=None), "stop")])


@pytest.fixture
def world(monkeypatch, tmp_path):
    from delfin.agent import (episodes, eval_loop, isolation_posture,
                              kit_settings, session_end, session_report)

    home = tmp_path / "home"
    home.mkdir()
    state = home / ".delfin"
    (state / "role_specs").mkdir(parents=True)
    spec = state / "role_specs" / "records_clerk.md"
    spec.write_text(SPEC)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "test-key")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        state / "settings.json")
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "bwrap")
    monkeypatch.setattr(AC, "_BASH_ISOLATION_OVERRIDE", "")

    class _Registry:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    caps = MC.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(MC, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(MCP, "get_registry", lambda *a, **k: _Registry())

    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda e, r, **kw: "sid-saved")
    monkeypatch.setattr(session_report, "write_session_report",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "learn_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "index_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(episodes, "save_episode", lambda *a, **k: None)
    monkeypatch.setattr(episodes, "build_episode_from_state",
                        lambda *a, **k: {})
    monkeypatch.setattr(eval_loop, "maybe_run_scheduled",
                        lambda *a, **k: None)
    stdin = io.StringIO("")
    stdin.isatty = lambda: False          # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stdin)

    folder = home / "records"
    folder.mkdir()
    (folder / "index.md").write_text(CONTENT + "\n")

    requests: list = []
    engines: list = []
    rounds = [
        _tool_round([
            ("read_file", {"path": "index.md"}),
            ("write_file", {"path": "note.txt",
                            "content": "written by a reading role"}),
        ]),
    ]

    def _create(**kwargs):
        requests.append(kwargs)
        return rounds.pop(0) if rounds else _text_round("done")

    real_init = E.AgentEngine.__init__

    def _init(self, *a, **kw):
        real_init(self, *a, **kw)
        engines.append(self)
        self.client.client.chat.completions.create = _create

    monkeypatch.setattr(E.AgentEngine, "__init__", _init)
    monkeypatch.chdir(folder)
    return types.SimpleNamespace(folder=folder, spec=spec,
                                 requests=requests, engines=engines)


def _tool_results(requests) -> str:
    out = []
    for req in requests:
        for m in req.get("messages") or []:
            if m.get("role") == "tool":
                out.append(str(m.get("content") or ""))
    return "\n".join(out)


def _run(world) -> int:
    return agent_cli.main([
        "chat", "--mode", "records_clerk", "--cwd", str(world.folder),
        "--provider", "kit", "--model", "test-model",
        "--permission-mode", "acceptEdits",
        "-p", "note the ledger index"])


def test_a_tool_the_spec_does_not_list_is_refused(world):
    # 5 is turn_outcome.EXIT_CODES["refused"]: the run reports the refusal.
    assert _run(world) == 5
    assert world.engines, "the engine was never built"
    assert world.engines[-1].kit_permissions.agent_role == "records_clerk"
    assert len(world.requests) >= 2, "the tool round never came back"
    results = _tool_results(world.requests)
    assert CONTENT in results, "the listed read_file did not run"
    assert not (world.folder / "note.txt").exists(), (
        "write_file ran although the spec does not list it")
    assert "records_clerk" in results


def test_the_same_spec_without_a_tool_list_is_the_control(world):
    """No ``tools:`` field: today's behaviour, the write is made."""
    world.spec.write_text(SPEC.replace("tools: read_file, list_dir\n", ""))
    assert _run(world) == 0
    assert CONTENT in _tool_results(world.requests)
    assert (world.folder / "note.txt").exists()


def test_the_gate_answers_as_the_spec_says(world):
    """The pure check behind the run: listed, always allowed, refused."""
    assert not AC._tool_denied_for_role("records_clerk", "read_file")
    assert not AC._tool_denied_for_role("records_clerk",
                                        "mcp__kit-coding__read_file")
    assert not AC._tool_denied_for_role("records_clerk", "ask_user_question")
    assert AC._tool_denied_for_role("records_clerk", "write_file")
    assert AC._tool_denied_for_role("records_clerk", "bash")
