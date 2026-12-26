"""A headless helper sends a credential only to the provider it belongs to."""

from __future__ import annotations

import pytest

from delfin.agent import job_monitor


@pytest.fixture
def keys(monkeypatch):
    """Every keyed provider has a distinct stand-in key."""
    from delfin.agent import credential_read

    def _read(name, env_fallback=True):
        return "key-of-" + name
    monkeypatch.setattr(credential_read, "read_credential", _read)


def test_a_keyless_provider_gets_no_key(keys):
    assert job_monitor._resolve_provider_and_key("qwen3-coder:32b", "ollama") == ("ollama", "")
    assert job_monitor._resolve_provider_and_key("whatever", "vllm") == ("vllm", "")


def test_an_ollama_model_id_is_not_sent_the_kit_key(keys):
    assert job_monitor._resolve_provider_and_key("qwen3-coder:32b") == ("ollama", "")


def test_a_keyed_provider_gets_its_own_key(keys):
    assert job_monitor._resolve_provider_and_key("kit.glm-5") == ("kit", "key-of-KIT_TOOLBOX_API_KEY")
    assert job_monitor._resolve_provider_and_key("gpt-5") == ("openai", "key-of-OPENAI_API_KEY")
    assert job_monitor._resolve_provider_and_key("x", "blablador") == ("blablador", "key-of-BLABLADOR_API_KEY")


def _engine_args(monkeypatch, factory, settings):
    seen = {}

    class _Engine:
        def __init__(self, **kw):
            seen.update(kw)
    import delfin.agent.engine as engine
    monkeypatch.setattr(engine, "AgentEngine", _Engine)
    factory(".", settings)
    return seen


@pytest.mark.parametrize("factory_name", ["job_monitor", "bug_watcher"])
def test_the_agent_provider_goes_with_the_agent_model(keys, monkeypatch, factory_name):
    import importlib
    mod = importlib.import_module("delfin.agent." + factory_name)
    settings = {"agent": {"provider": "blablador", "model": "alias-fast"}}
    seen = _engine_args(monkeypatch, mod._default_engine_factory, settings)
    assert seen["provider"] == "blablador"
    assert seen["api_key"] == "key-of-BLABLADOR_API_KEY"


def test_a_monitor_model_of_its_own_names_its_own_provider(keys, monkeypatch):
    settings = {"agent": {"provider": "blablador", "model": "alias-fast",
                          "job_monitor": {"model": "gpt-5"}}}
    seen = _engine_args(monkeypatch, job_monitor._default_engine_factory, settings)
    assert seen["provider"] == "openai"
    assert seen["api_key"] == "key-of-OPENAI_API_KEY"
