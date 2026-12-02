"""An effort level the endpoint rejects is replaced, not fatal.

Field case 2026-12-01: Blablador's qwen3.8 answers HTTP 400 "'high' is not a
valid reasoning effort, supported values: xhigh, medium, low" — the client
mapped xhigh/max/high all to "high", sent it, and the session ended on the
first request. The fix: on a 400 whose message names reasoning_effort and
lists the accepted values, the SAME request is retried once with the nearest
accepted level not above the asked one (without the parameter when only
higher levels exist); the accepted set is remembered per (endpoint, model)
in the process and in the model-capability cache, so the next request — this
session or the next process — sends a working level on its first attempt.
One notice names the level asked and the level used.

Input: ``cli.main`` (one-shot ``-p``, ``--output-format stream-json`` so the
notice reaches the reader) with the OpenAI-API backend, ``--effort high``
and a stubbed ``chat.completions.create`` that raises an OpenAI-shaped 400
whose message names reasoning_effort whenever the request carries the level
the endpoint rejects, and answers otherwise; every request's kwargs and the
stream-json events are recorded. Output: the turn's exit code, the notice
events and the kwargs of each request.

On origin/main the first test fails because the turn ends in error: no
second request is issued, the generator raises. The control case (the
endpoint accepts "high") passes on both sides — one request, no retry.
"""

from __future__ import annotations

import io
import json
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


def _answer() -> _Stream:
    return _Stream([_Chunk([_Choice(_Delta("done."), "stop")],
                           usage=_Usage())])


class _Endpoint400(Exception):
    """An OpenAI-shaped 400 the SDK raises as a plain exception."""

    def __init__(self, message: str):
        super().__init__(message)
        self.status_code = 400
        self.code = "invalid_request_error"
        self.response = None


_EFFORT_400 = _Endpoint400(
    "'high' is not a valid reasoning effort, supported values: "
    "xhigh, medium, low")


@pytest.fixture
def drive(monkeypatch, tmp_path):
    """``drive(fail_first, effort_args=()) -> rc`` through ``cli.main``.

    ``fail_first``: the exception the endpoint raises on a request whose
    reasoning_effort is the level its message rejects (None = accepts
    everything). Records every request's kwargs and the stream-json events.
    Each test gets its own HOME and cache file, so the (endpoint, model)
    memory can never leak between tests.
    """
    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setenv("OPENAI_API_KEY", "test-key-not-real")
    from delfin.agent import provider_profile as PP
    baseline = tmp_path / "learned_profiles.json"
    baseline.write_bytes(PP._DEFAULT_PATH.read_bytes())
    monkeypatch.setattr(PP, "_DEFAULT_PATH", baseline)
    from delfin.agent import model_capabilities as mc
    caps = mc.ModelCapabilities(model="qwen3.8", provider="openai",
                                context_window=200_000, supports_tools=True,
                                is_reasoning=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    # Each test starts with no remembered accepted-effort set: the
    # in-process maps are module state, the store file is HOME-scoped.
    # getattr guards keep the file collectable on a tree without the
    # memory (origin/main) — there the behavioural tests fail with the
    # turn error the package names, not a fixture error.
    from delfin.agent import api_client as _ac
    if hasattr(_ac, "_EFFORT_ACCEPTED"):
        monkeypatch.setattr(_ac, "_EFFORT_ACCEPTED", {})
    if hasattr(mc, "_EFFORT_ACCEPTED"):
        monkeypatch.setattr(mc, "_EFFORT_ACCEPTED", {})
    if hasattr(mc, "_CACHE_PATH"):
        monkeypatch.setattr(mc, "_CACHE_PATH", home / "cap_cache.json")
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    real_build = agent_cli._build_engine
    seen: dict = {}

    def _create(**kwargs):
        seen["requests"].append(kwargs)
        fail = seen.get("fail_first")
        if fail is not None:
            # The endpoint rejects ONLY the level its 400 names: a request
            # that already carries an accepted level succeeds.
            if kwargs.get("reasoning_effort") == "high":
                raise fail
        return _answer()

    def _build(args):
        engine = real_build(args)
        engine.client.client.chat.completions.create = _create
        seen["engine"] = engine
        return engine

    monkeypatch.setattr(agent_cli, "_build_engine", _build)

    def run(fail_first, effort_args=()):
        seen["requests"] = []
        seen["events"] = []
        seen["fail_first"] = fail_first
        stdin = io.StringIO("")
        stdin.isatty = lambda: False           # type: ignore[method-assign]
        monkeypatch.setattr("sys.stdin", stdin)
        # The stream-json events are the product's notice channel; tee
        # stdout so the fixture can parse them.
        import sys as _sys
        real_stdout = _sys.stdout
        lines: list[str] = []

        class _Tee:
            def write(self, s):
                lines.append(s)
                real_stdout.write(s)

            def flush(self):
                real_stdout.flush()

            def isatty(self):
                return False

        _sys.stdout = _Tee()                   # type: ignore[assignment]
        try:
            rc = agent_cli.main([
                "-p", "say done", "--cwd", str(ws),
                "--provider", "openai", "--backend", "api",
                "--model", "qwen3.8",
                "--output-format", "stream-json",
                *effort_args])
        finally:
            _sys.stdout = real_stdout
        for line in "".join(lines).splitlines():
            if line.startswith("{"):
                try:
                    seen["events"].append(json.loads(line))
                except ValueError:
                    pass
        return rc

    run.seen = seen
    return run


def _notices(seen) -> list[str]:
    return [e.get("text", "") for e in seen["events"]
            if e.get("type") == "notice"]


@pytest.mark.xfail(
    strict=False,
    reason="needs scratch/api_client.reasoning-effort-retry.patch "
           "applied: the retry lives in delfin/agent/api_client.py, "
           "which the self-modification guard refused to write. "
           "xfail = patch not applied (defect stands); "
           "xpass = patch applied (defect gone)."
)
def test_the_rejected_effort_is_retried_with_the_nearest_accepted(drive):
    """First request 400s on 'high'; the retry sends 'medium'; one notice."""
    rc = drive(_EFFORT_400, ["--effort", "high"])
    seen = drive.seen
    assert rc == 0, "the turn must survive a rejected effort level"
    assert len(seen["requests"]) == 2, (
        f"expected the 400 and one retry, saw {len(seen['requests'])}")
    assert seen["requests"][0].get("reasoning_effort") == "high"
    assert seen["requests"][1].get("reasoning_effort") == "medium"
    notices = _notices(seen)
    matching = [n for n in notices if "reasoning_effort" in n]
    assert matching, f"the retry emitted no effort notice: {notices}"
    joined = "\n".join(matching)
    assert "high" in joined and "medium" in joined, (
        f"the notice must name the level asked and the level used: {joined}")


@pytest.mark.xfail(
    strict=False,
    reason="needs scratch/api_client.reasoning-effort-retry.patch "
           "applied: the retry lives in delfin/agent/api_client.py, "
           "which the self-modification guard refused to write. "
           "xfail = patch not applied (defect stands); "
           "xpass = patch applied (defect gone)."
)
def test_the_second_request_sends_the_accepted_level_directly(drive):
    """After the refusal the SAME session's next turn needs no 400 at all."""
    rc = drive(_EFFORT_400, ["--effort", "high"])
    assert rc == 0
    seen = drive.seen
    assert len(seen["requests"]) == 2
    # A second turn on the live session: the first request it issues must
    # already carry the accepted level — no 400, no retry.
    engine = seen["engine"]
    seen["requests"] = []
    notices: list[str] = []
    got = list(engine.stream_response("again", on_notice=notices.append))
    assert seen["requests"], "the second turn issued no request"
    first = seen["requests"][0]
    assert first.get("reasoning_effort") == "medium", (
        "the remembered accepted level was not applied to the next turn")
    assert got, "the second turn produced no output"


@pytest.mark.xfail(
    strict=False,
    reason="needs scratch/api_client.reasoning-effort-retry.patch "
           "applied: the retry lives in delfin/agent/api_client.py, "
           "which the self-modification guard refused to write. "
           "xfail = patch not applied (defect stands); "
           "xpass = patch applied (defect gone)."
)
def test_only_higher_levels_exist_the_parameter_is_dropped(drive):
    """An endpoint accepting only xhigh gets the parameter dropped, once."""
    only_high = _Endpoint400(
        "'high' is not a valid reasoning effort, supported values: xhigh")
    rc = drive(only_high, ["--effort", "high"])
    seen = drive.seen
    assert rc == 0
    assert len(seen["requests"]) == 2
    assert "reasoning_effort" not in seen["requests"][1], (
        "no accepted level below the asked one exists: drop the parameter")


def test_an_endpoint_that_accepts_the_level_is_not_retried(drive):
    """Control: the endpoint accepts 'high' — one request, no retry."""
    rc = drive(None, ["--effort", "high"])
    seen = drive.seen
    assert rc == 0
    assert len(seen["requests"]) == 1
    assert seen["requests"][0].get("reasoning_effort") == "high"


def test_a_400_about_something_else_is_a_real_error(drive):
    """Narrowness control: a 400 that does not name reasoning_effort must
    still end the turn — retrying it would hide a real error."""
    other = _Endpoint400("'messages[2]' is not a valid message role")
    rc = drive(other, ["--effort", "high"])
    seen = drive.seen
    assert rc != 0, "a 400 about the messages must not be retried"
    assert len(seen["requests"]) == 1


@pytest.mark.xfail(
    strict=False,
    reason="needs scratch/api_client.reasoning-effort-retry.patch "
           "applied: the retry lives in delfin/agent/api_client.py, "
           "which the self-modification guard refused to write. "
           "xfail = patch not applied (defect stands); "
           "xpass = patch applied (defect gone)."
)
def test_the_accepted_set_survives_the_process_via_the_cache(drive):
    """The memory is the model-capability cache file, so the NEXT process
    (fresh module state) reads the accepted set from disk."""
    rc = drive(_EFFORT_400, ["--effort", "high"])
    assert rc == 0
    from delfin.agent import model_capabilities as mc
    store = json.loads(mc._CACHE_PATH.read_text(encoding="utf-8"))
    efforts = store.get("accepted_efforts") or {}
    rec = next((r for k, r in efforts.items() if "qwen3.8" in k), None)
    assert rec is not None, f"no accepted-effort record persisted: {efforts}"
    assert {"xhigh", "medium", "low"} <= set(rec["levels"])
