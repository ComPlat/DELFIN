"""A persisted bash deny pattern and a persisted write scope hold on the
OpenAI-API and Ollama providers, as they do on KIT and Blablador.

``_workspace_sandbox`` (openai with ``--backend api``, ollama) built its
policy from the built-in bash lists only, so a deny pattern the user had
saved, or the repository's ``write_allow_globs``, did not narrow those
sessions.

Input: ``cli.main`` with ``--provider`` ollama or openai (API backend),
a repository settings file in the workspace and a one-shot prompt. Only
the HTTP call of the model client is replaced; the replaced model asks
for one tool call and then ends. Output: the tool result the session
sent back to the model, and the file system. Asserted: the denied
command does not run and the write outside the scope does not happen,
while the same calls without the persisted setting do run.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import kit_settings
from delfin.agent import mcp_client as M


class _Fn:
    def __init__(self, name=None, arguments=None):
        self.name = name
        self.arguments = arguments


class _ToolCallDelta:
    def __init__(self, name, arguments):
        self.index = 0
        self.id = "call-1"
        self.type = "function"
        self.function = _Fn(name, arguments)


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
    def discover_all(self): return []
    def discover_resources(self): return []
    def discover_prompts(self): return []


@pytest.fixture
def drive(monkeypatch, tmp_path):
    """``drive(provider_args, tool, arguments, settings) -> tool result``."""
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        home / ".delfin" / "settings.json")
    monkeypatch.setenv("OPENAI_API_KEY", "test-key-not-real")
    from delfin.agent import provider_profile as PP
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    from delfin.agent import model_capabilities as mc
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: mc.ModelCapabilities(
        model="m", provider=k.get("provider") or "ollama",
        context_window=200_000, supports_tools=True))
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    real_build = agent_cli._build_engine
    seen: dict = {}

    def run(provider_args, tool, arguments, settings=None):
        seen.clear()
        if settings is not None:
            path = ws / kit_settings.REPO_SETTINGS_RELPATH
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps({"kit": settings}), encoding="utf-8")

        def _create(**kwargs):
            seen["requests"] = seen.get("requests", 0) + 1
            if seen["requests"] == 1:
                call = _ToolCallDelta(tool, json.dumps(arguments))
                return _Stream([_Chunk([_Choice(_Delta(tool_calls=[call]),
                                                "tool_calls")],
                                       usage=_Usage())])
            seen["tool_results"] = [
                str(m.get("content")) for m in kwargs.get("messages", [])
                if isinstance(m, dict) and m.get("role") == "tool"]
            return _Stream([_Chunk([_Choice(_Delta("done."), "stop")],
                                   usage=_Usage())])

        def _build(args):
            engine = real_build(args)
            engine.client.client.chat.completions.create = _create
            return engine

        monkeypatch.setattr(agent_cli, "_build_engine", _build)
        stdin = io.StringIO("")
        stdin.isatty = lambda: False           # type: ignore[method-assign]
        monkeypatch.setattr("sys.stdin", stdin)
        agent_cli.main(["-p", "go", "--cwd", str(ws), *provider_args,
                        "--model", "m", "--permission-mode", "acceptEdits"])
        assert seen.get("requests", 0) >= 2, "the tool result never returned"
        results = seen.get("tool_results") or []
        assert results, "no tool result reached the model"
        return results[-1]

    run.ws = ws.resolve()
    return run


_PROVIDERS = {
    "ollama": ["--provider", "ollama"],
    "openai-api": ["--provider", "openai", "--backend", "api"],
}

_MARKER = "persisted-deny-marker"


@pytest.mark.parametrize("provider", sorted(_PROVIDERS))
def test_a_persisted_bash_deny_pattern_refuses_the_command(drive, provider):
    command = f"echo {_MARKER} > ran.txt"
    allowed = drive(_PROVIDERS[provider], "bash", {"command": command})
    assert (drive.ws / "ran.txt").is_file(), (
        "control: without the deny pattern the command must run: " + allowed)
    (drive.ws / "ran.txt").unlink()
    refused = drive(_PROVIDERS[provider], "bash", {"command": command},
                    settings={"deny_patterns": [_MARKER]})
    assert not (drive.ws / "ran.txt").exists(), refused
    assert _MARKER in refused, refused


@pytest.mark.parametrize("provider", sorted(_PROVIDERS))
def test_a_persisted_write_scope_refuses_a_write_outside_it(drive, provider):
    written = drive(_PROVIDERS[provider], "write_file",
                    {"path": "outside.txt", "content": "x\n"})
    assert (drive.ws / "outside.txt").is_file(), (
        "control: without a write scope the write must happen: " + written)
    (drive.ws / "outside.txt").unlink()
    refused = drive(_PROVIDERS[provider], "write_file",
                    {"path": "outside.txt", "content": "x\n"},
                    settings={"write_allow_globs": ["src/**"]})
    assert not (drive.ws / "outside.txt").exists(), refused
    assert "src/**" in refused, refused


def test_the_cli_backend_hook_carries_the_persisted_narrowings(
        monkeypatch, tmp_path):
    """The external CLI backends decide each tool through ``cli_gate``,
    whose permissions took neither the persisted deny patterns nor the
    write scope. Both narrow and now hold there; the persisted auto-allow
    patterns widen and are not applied."""
    from delfin.agent import cli_gate
    home = tmp_path / "home"
    ws = home / "ws"
    (ws / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    user = home / ".delfin" / "settings.json"
    user.parent.mkdir(parents=True, exist_ok=True)
    user.write_text(json.dumps({"kit": {"allow_patterns": ["^widen-me$"]}}),
                    encoding="utf-8")
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH", user)
    (ws / kit_settings.REPO_SETTINGS_RELPATH).write_text(json.dumps(
        {"kit": {"deny_patterns": [_MARKER],
                 "write_allow_globs": ["src/**"]}}), encoding="utf-8")
    perms = cli_gate._permissions(
        {"workspace": str(ws), "mode": "acceptEdits"}, "tok")
    assert perms.matches_bash_deny(f"echo {_MARKER}") == _MARKER
    assert tuple(perms.write_allow_globs) == ("src/**",)
    assert "^widen-me$" not in perms.bash_auto_allow_patterns


@pytest.mark.parametrize("provider", ["kit", "openai", "ollama"])
def test_gate_explain_builds_the_narrowings_the_session_gets(
        monkeypatch, tmp_path, provider):
    """``capabilities`` and ``gate explain`` build the policy through
    ``boundaries.session_permissions``; the persisted narrowings must be
    there for every gated provider, as they are in the session."""
    from delfin.agent import boundaries
    home = tmp_path / "home"
    ws = home / "ws"
    (ws / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(kit_settings, "USER_SETTINGS_PATH",
                        home / ".delfin" / "settings.json")
    (ws / kit_settings.REPO_SETTINGS_RELPATH).write_text(json.dumps(
        {"kit": {"deny_patterns": [_MARKER],
                 "write_allow_globs": ["src/**"]}}), encoding="utf-8")
    perms, _info = boundaries.session_permissions(str(ws), provider=provider)
    assert perms.matches_bash_deny(f"echo {_MARKER}") == _MARKER
    assert tuple(perms.write_allow_globs) == ("src/**",)
