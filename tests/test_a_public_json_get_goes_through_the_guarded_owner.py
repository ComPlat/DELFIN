"""A public fixed-host JSON GET has ONE implementation: source_apis.

The four hand-rolled copies on the base (job_monitor's GitHub watch,
tool_updates' PyPI lookup, search_backends' engine GET, and the bare
urlopen each carried) now ask the owner
``delfin.agent.source_apis.fetch_json`` / :func:`fetch_bytes`, which is
web_tools' guarded stack with its deny-list, redirect re-validation,
size cap and per-host spacing. These tests are RED on the base for the
reason each names — the copy there answers with its own opener, so the
owner's guarded fetch is never consulted and the value below never
arrives. The controls at the end pass on both trees.

Product callers named: ``watch_job`` CI polling reaches
``job_monitor._default_fetch`` (delfin/agent/job_monitor.py
``check_agent_jobs``); the dashboard Settings/Submit tab reaches
``tool_updates.check_upstream`` (delfin/dashboard/tab_settings.py);
``web_tools._KEYED_ENGINES`` is ``search_backends.ENGINES`` and calls
the engine functions on every keyed search.
"""
from __future__ import annotations

import json

import pytest


@pytest.fixture(autouse=True)
def _owner_stub(monkeypatch):
    """Stub the owner's public entry points; record every call.

    The routed copies must ask ``source_apis.fetch_json`` /
    :func:`fetch_bytes` — the claim is the route, so that is the seam
    stubbed. A NOT-routed copy walks past the owner into the suite's
    network tripwire, which is the red on the base."""
    from delfin.agent import source_apis

    class _Rec(list):
        """The recorded calls; carries the pristine owner functions too."""

    calls = _Rec()

    def _json(url, timeout_s=None, headers=None):
        calls.append({"fn": "fetch_json", "url": url,
                      "timeout_s": timeout_s, "headers": headers})
        body = _answer_for(url)
        return json.loads(body.decode("utf-8")) \
            if isinstance(body, bytes) else body

    def _bytes(url, timeout_s=None, headers=None, max_bytes=None):
        calls.append({"fn": "fetch_bytes", "url": url,
                      "timeout_s": timeout_s, "headers": headers,
                      "max_bytes": max_bytes})
        return _answer_for(url)

    def _answer_for(url):
        body = _ANSWERS.get(url)
        if body is None:
            raise AssertionError(f"stub has no answer for {url}")
        return body

    calls.real_fetch_json = source_apis.fetch_json
    calls.real_fetch_bytes = source_apis.fetch_bytes
    monkeypatch.setattr(source_apis, "fetch_json", _json)
    monkeypatch.setattr(source_apis, "fetch_bytes", _bytes)
    return calls


_ANSWERS: dict[str, object] = {}


def _answer(url: str, body) -> None:
    _ANSWERS[url] = body


# --- the one default timeout -------------------------------------------------

def test_fetch_json_waits_the_one_generic_default(_owner_stub, monkeypatch):
    """fetch_json used to hand its guarded fetch 30 s while fetch_bytes
    passed 15 s from the same module. Both must now wait
    web_tools._DEFAULT_TIMEOUT_S, read live from its owner."""
    from delfin.agent import source_apis, web_tools

    calls = []
    monkeypatch.setattr(web_tools, "_check_url", lambda url: None)
    monkeypatch.setattr(
        source_apis, "_GUARDED_FETCH",
        lambda url, *a, **kw: calls.append(kw) or b'{"a": 1}')
    monkeypatch.setattr(source_apis, "_rate_limit", lambda host: None)
    _owner_stub.real_fetch_json("https://api.crossref.org/works/10.1/x")
    assert len(calls) == 1
    waited = calls[0]["timeout_s"]
    assert waited == web_tools._DEFAULT_TIMEOUT_S, (
        f"fetch_json waited {waited}s; the one generic-web default is "
        f"{web_tools._DEFAULT_TIMEOUT_S}s (fetch_json's 30 was the "
        "same-module contradiction this package closes)")
    # fetch_bytes must agree, function for function.
    raw = []
    monkeypatch.setattr(
        web_tools, "_fetch_bytes",
        lambda url, timeout_s, want_status=False, headers=None:
        raw.append(timeout_s) or (b"x", "application/json"))
    _owner_stub.real_fetch_bytes("https://export.arxiv.org/api/query")
    assert raw == [web_tools._DEFAULT_TIMEOUT_S]


def test_an_explicit_timeout_still_wins(_owner_stub, monkeypatch):
    """Control (green on both trees): an explicit timeout_s is honoured;
    unifying the default changed no caller that names its own wait."""
    from delfin.agent import source_apis, web_tools

    calls = []
    monkeypatch.setattr(web_tools, "_check_url", lambda url: None)
    monkeypatch.setattr(
        source_apis, "_GUARDED_FETCH",
        lambda url, *a, **kw: calls.append(kw) or b'{"a": 1}')
    monkeypatch.setattr(source_apis, "_rate_limit", lambda host: None)
    _owner_stub.real_fetch_json("https://api.crossref.org/works/10.1/y",
                                timeout_s=3)
    assert calls[0]["timeout_s"] == 3


def test_fetch_json_carries_headers_to_the_guarded_fetch(_owner_stub,
                                                         monkeypatch):
    """A keyed public API call needs an Accept/key header; the guarded
    fetch accepts one, but fetch_json could not pass it (red on the base:
    TypeError, fetch_json() got an unexpected keyword argument 'headers').
    A credential travels in a header, never in a URL."""
    from delfin.agent import source_apis, web_tools

    calls = []
    monkeypatch.setattr(web_tools, "_check_url", lambda url: None)
    monkeypatch.setattr(
        source_apis, "_GUARDED_FETCH",
        lambda url, *a, **kw: calls.append(kw) or b'{"a": 1}')
    monkeypatch.setattr(source_apis, "_rate_limit", lambda host: None)
    _owner_stub.real_fetch_json("https://api.crossref.org/works/10.1/z",
                                headers={"Accept": "application/json"})
    assert calls[0]["headers"] == {"Accept": "application/json"}


def test_the_deny_list_refusal_is_unchanged(_owner_stub, monkeypatch):
    """Control (green on both): routing headers in changed no refusal —
    a deny-listed host is still refused before any socket."""
    from delfin.agent import web_tools

    monkeypatch.setattr(web_tools, "_check_url", lambda url: "deny-listed")
    with pytest.raises(ValueError, match="refused"):
        _owner_stub.real_fetch_json("http://127.0.0.1:8/x")


# --- the routed copies -------------------------------------------------------

def test_the_ci_watch_asks_github_through_the_owner(monkeypatch):
    """job_monitor._default_fetch opened its own urlopen(timeout=15).
    Routed: the guarded fetch answers it, so the watch call that reaches
    here comes from the owner (red on the base: this stub is never
    consulted — the copy dials api.github.com itself)."""
    from delfin.agent import job_monitor as jm

    _answer("https://api.github.com/repos/o/r/actions/runs",
            b'{"workflow_runs": []}')
    out = jm._default_fetch("https://api.github.com/repos/o/r/actions/runs")
    assert out == {"workflow_runs": []}


def test_the_pypi_lookup_asks_through_the_owner(monkeypatch):
    """tool_updates._pypi_latest opened its own urlopen(timeout=8).
    check_upstream (the Submit tab's update line) reaches it by default;
    red on the base: the owner stub is never consulted."""
    from delfin.dashboard import tool_updates

    _answer("https://pypi.org/pypi/architector/json",
            json.dumps({"info": {"version": "9.9.9"}}).encode())
    assert tool_updates._pypi_latest("architector") == "9.9.9"


def test_a_keyed_engine_gets_its_answer_through_the_owner(monkeypatch):
    """search_backends._get_json re-implemented check + fetch + parse on
    web_tools internals. brave_search — one of the engines
    web_tools._KEYED_ENGINES drives — must get its hits from the owner.
    Red on the base: the copy uses web_tools._fetch_bytes directly, so
    this stub never answers and the call meets the tripwire."""
    from delfin.agent import search_backends as B

    monkeypatch.setattr(B, "_credential", lambda name: "tok")
    monkeypatch.setattr(B, "options", lambda: {"include": [], "exclude": [],
                                               "deep": False})
    _answer("https://api.search.brave.com/res/v1/web/search?"
            "q=x&count=3",
            json.dumps({"web": {"results": [
                {"title": "t", "url": "https://a/b", "description": "d"}]}})
            .encode())
    hits = B.brave_search("x", 3, 7.5)
    assert hits and hits[0]["url"] == "https://a/b"


def test_a_provider_probe_is_not_routed(monkeypatch):
    """The split this package draws: a provider/model endpoint must NOT
    get the guarded owner's deny-list (localhost providers are exactly
    what it refuses). model_capabilities keeps its own unguarded probe —
    this names the boundary so a later sweep does not 'unify' it away."""
    import inspect

    from delfin.agent import model_capabilities as mc

    src = inspect.getsource(mc._http_get_json)
    # Through the credentialed send (RT-47), whose transport is the
    # configured-endpoint owner http_json -- never the guarded public stack.
    assert "credentialed_http" in src and "source_apis" not in src
