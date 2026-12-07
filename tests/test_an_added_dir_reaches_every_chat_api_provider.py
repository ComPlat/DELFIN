"""``--add-dir`` reaches the permissions of every chat-API provider.

The KIT and Blablador paths build their policy with ``_kit_sandbox``,
which takes the caller's extra directories. The OpenAI-API and Ollama
paths build it with ``_workspace_sandbox``, which did not: the flag was
parsed, validated by the launch guard, handed to ``create_client`` and
then dropped, so the session ran without the granted directory and said
nothing about it.

Input: ``cli.main`` with ``--provider`` ollama or openai (API backend),
``--add-dir`` naming a sibling directory and a one-shot prompt. Only the
HTTP call of the model client is replaced. Output: the permissions of the
engine the command line built. Asserted: the granted directory is among
its extra workspace directories, and the mode and workspace are the ones
the flags name.
"""

from __future__ import annotations

import io
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import mcp_client as M


class _Delta:
    def __init__(self, content=None):
        self.content = content
        self.tool_calls = None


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
    """``drive(provider_args, extra_args) -> the session's permissions``."""
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    granted = home / "library"
    granted.mkdir()
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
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

    def _create(**kwargs):
        seen["requests"] = seen.get("requests", 0) + 1
        return _Stream([_Chunk([_Choice(_Delta("done."), "stop")],
                               usage=_Usage())])

    def _build(args):
        engine = real_build(args)
        engine.client.client.chat.completions.create = _create
        seen["perms"] = engine.kit_permissions
        return engine

    monkeypatch.setattr(agent_cli, "_build_engine", _build)

    def run(provider_args: list[str], extra: list[str] = ()) -> object:
        stdin = io.StringIO("")
        stdin.isatty = lambda: False           # type: ignore[method-assign]
        monkeypatch.setattr("sys.stdin", stdin)
        rc = agent_cli.main(["-p", "say done", "--cwd", str(ws),
                             *provider_args, "--model", "m",
                             "--add-dir", str(granted), *extra])
        assert rc == 0
        assert seen.get("requests"), "no request reached the model"
        return seen["perms"]

    run.ws = ws.resolve()
    run.granted = granted.resolve()
    return run


_PROVIDERS = {
    "ollama": ["--provider", "ollama"],
    "openai-api": ["--provider", "openai", "--backend", "api"],
}


@pytest.mark.parametrize("provider", sorted(_PROVIDERS))
def test_the_added_dir_is_in_the_session_permissions(drive, provider):
    perms = drive(_PROVIDERS[provider])
    assert perms is not None
    assert Path(perms.workspace) == drive.ws
    extra = [Path(p).resolve() for p in perms.extra_workspace_dirs]
    assert drive.granted in extra, extra


@pytest.mark.parametrize("provider", sorted(_PROVIDERS))
def test_the_permission_mode_flag_reaches_the_session(drive, provider):
    perms = drive(_PROVIDERS[provider], ["--permission-mode", "plan"])
    assert perms.mode == "plan"


@pytest.mark.parametrize("provider", ["kit", "openai", "ollama"])
def test_gate_explain_builds_the_policy_the_session_gets(
        monkeypatch, tmp_path, provider):
    """``capabilities`` and ``gate explain`` build the policy through
    ``boundaries.session_permissions``; a granted directory must appear
    there for every gated provider, as it does in the session."""
    from delfin.agent import boundaries
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    granted = home / "library"
    granted.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    perms, _info = boundaries.session_permissions(
        str(ws), add_dirs=[str(granted)], provider=provider)
    extra = [Path(p).resolve() for p in perms.extra_workspace_dirs]
    assert granted.resolve() in extra, extra
