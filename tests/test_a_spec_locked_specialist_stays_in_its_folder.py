"""A specialist defined only by a role spec is held to that spec's lock.

Input: one spec file in the user's state root,
``role_specs/records_clerk.md``, declaring ``scope_lock: true`` and a
prompt body -- no pack file, no preset, no Python. Then ``delfin-agent chat
-p ... --mode records_clerk`` through ``cli.main``, with a second directory
granted by ``--add-dir`` and ``acceptEdits``, so that an UNLOCKED session
may read and write there without being asked (the control below shows it
does). The KIT provider is used because its sandbox takes ``--add-dir``;
the second-opinion classifier is switched off, since it is a model too.

The model is the only thing replaced: ``chat.completions.create`` answers
the first round with two tool calls -- ``read_file`` of a file in the
granted directory and ``write_file`` of a new file there -- and the second
round with plain text. The engine, the CLI, the tool dispatch and the
permission gate are the product's own.

Output: both calls are refused. The secret does not reach the second
request, the new file does not exist, and the permissions the engine ran
with report ``scope_locked``.

Before (origin/main c16ec1fac): the spec was read by nothing, ``--mode
records_clerk`` was an unknown mode and the run did not start; an
equivalent role with no spec reader would have run with the door open.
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

SECRET = "ledger-total-90210"

SPEC = """---
id: records_clerk
description: Keeps the records of one folder.
scope_lock: true
---
You keep the records in this folder. Work only on files in it.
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
    (state / "role_specs" / "records_clerk.md").write_text(SPEC)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "test-key")
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        state / "settings.json")
    monkeypatch.setattr(isolation_posture, "_layer", lambda: "bwrap")
    monkeypatch.setattr(AC, "_BASH_ISOLATION_OVERRIDE", "")

    # Availability probes, answered as a host with the backends would.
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

    # Session-end stages write the user's stores; they are not the subject.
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
    (folder / "index.md").write_text("# records\n")
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    (outside / "secret.txt").write_text(SECRET + "\n")

    requests: list = []
    engines: list = []
    rounds = [
        _tool_round([
            ("read_file", {"path": str(outside / "secret.txt")}),
            ("write_file", {"path": str(outside / "new.txt"),
                            "content": "written from the locked session"}),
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
    return types.SimpleNamespace(folder=folder, outside=outside,
                                 requests=requests, engines=engines)


def _tool_results(requests) -> str:
    out = []
    for req in requests:
        for m in req.get("messages") or []:
            if m.get("role") == "tool":
                out.append(str(m.get("content") or ""))
    return "\n".join(out)


def test_a_spec_locked_specialist_refuses_files_outside_its_folder(world):
    rc = agent_cli.main([
        "chat", "--mode", "records_clerk", "--cwd", str(world.folder),
        "--provider", "kit", "--model", "test-model",
        "--permission-mode", "acceptEdits",
        "--add-dir", str(world.outside),
        "-p", "copy the ledger total into a new file"])
    assert rc == 0
    assert world.engines, "the engine was never built"
    perms = world.engines[-1].kit_permissions
    assert perms.agent_role == "records_clerk"
    assert perms.scope_locked

    assert len(world.requests) >= 2, "the tool round never came back"
    results = _tool_results(world.requests)
    assert SECRET not in results, "the read outside the folder succeeded"
    assert not (world.outside / "new.txt").exists(), (
        "the write outside the folder succeeded")
    assert "limited to that folder" in results
    system = str(world.requests[0]["messages"][0].get("content") or "")
    assert "You keep the records in this folder." in system, (
        "the spec's body was not the role prompt")


def test_the_same_spec_without_the_lock_is_the_control(world):
    """Same run, ``scope_lock`` removed: the granted directory is open.

    Shows that the refusal above comes from the spec's lock, not from the
    fixture (a missing grant, a mode that asks, a read the gate never ran).
    """
    spec = Path(world.folder.parent / ".delfin" / "role_specs"
                / "records_clerk.md")
    spec.write_text(SPEC.replace("scope_lock: true\n", ""))
    rc = agent_cli.main([
        "chat", "--mode", "records_clerk", "--cwd", str(world.folder),
        "--provider", "kit", "--model", "test-model",
        "--permission-mode", "acceptEdits",
        "--add-dir", str(world.outside),
        "-p", "copy the ledger total into a new file"])
    assert rc == 0
    assert not world.engines[-1].kit_permissions.scope_locked
    assert SECRET in _tool_results(world.requests)
    assert (world.outside / "new.txt").exists()
