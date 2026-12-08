"""The two answer routes say a failure out loud, and a search says what it sent.

Three claims, each measured through ``ac._DocToolExecutor()._execute_web_search``
-- the tool dispatch the model reaches -- with the transport replaced by a fake:
no network, no DNS, no keyed engine, nothing installed.

1. **A DOI Crossref does not know is reported as unresolved.** The resolver
   answers ``{"status": "not_found"}`` for a DOI that does not exist. That is
   not a document, and a caller must not be handed one: inventing a hit titled
   with the DOI's own string is the failure mode this pins.

2. **A URL is answered by ``web_fetch`` and never by a search.** Rework 2
   (item 1): a URL-only ``web_search`` sent nothing, because the same URL as a
   ``web_fetch`` call takes the egress host decision that a search walked
   around. The page is still reachable -- through the gated tool.

3. **A search whose query was redacted says what actually went out.** The
   result keeps the person's own question in ``query`` and reports the reduced
   text in ``sent_query``, so a model cannot believe the whole question was
   searched. This is the field the bundle adds at ``web_tools.py`` and that no
   test covered before this file.

RED on the base for the DOI and ``sent_query`` claims: ``_doi_answer`` and
``sent_query`` do not exist there, so each measurement raises ``AttributeError``
or finds no such key. The controls below pass on both trees, which is what
makes them controls.
"""

from __future__ import annotations

import json
import urllib.error

import pytest

from delfin.agent import api_client as ac
from delfin.agent import search_sources as ss
from delfin.agent import source_apis as sa
from delfin.agent import untrusted
from delfin.agent import web_tools as w

_DDG_HIT = (b'<div class="result__body"><a class="result__a" '
            b'href="https://example.org/x">Example</a>'
            b'<a class="result__snippet">snip</a></div>')


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No live engine, no DNS, no remembered pause, no keyed engine, no cache."""
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    sa.clear_cache()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")


def _ask(arguments: dict) -> tuple[list[str], dict]:
    """Ask through the tool dispatch; return (URLs sent, payload the model gets).

    ``_fetch_bytes`` is replaced inside each test, so the URLs recorded here are
    the ones a real call would have requested.
    """
    raw = ac._DocToolExecutor()._execute_web_search(arguments)
    return list(_SENT), json.loads(untrusted.unwrap(raw))


_SENT: list[str] = []


@pytest.fixture(autouse=True)
def _reset_sent():
    _SENT.clear()


def _record(monkeypatch, fetch):
    """Wrap ``fetch`` so every URL it is asked for is recorded.

    The wrapper also honours ``_fetch_bytes``'s own contract
    (``web_tools.py:517-524``): a 3-tuple only when ``want_status`` is true,
    a 2-tuple otherwise. A fake that always returned three values would fail
    the two-value unpack in ``web_fetch`` and prove the fake instead of the
    code.
    """
    def recording(url, timeout_s, want_status=False, headers=None):
        _SENT.append(url)
        got = fetch(url, timeout_s, want_status=want_status, headers=headers)
        if not want_status and isinstance(got, tuple) and len(got) == 3:
            return got[:2]
        return got
    monkeypatch.setattr(w, "_fetch_bytes", recording)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: recording(url, t)[:2])


# -- 1. a DOI the resolver does not know --------------------------------------

def test_a_doi_the_resolver_cannot_resolve_is_reported_not_invented(monkeypatch):
    """RED on the base: the DOI route does not exist, and the empty query was
    sent to six hosts. RED on the branch *without* its ``status != "ok"``
    guard: the resolver's ``not_found`` record has no ``title``, so the hit
    built from it is titled with the DOI itself and ``result_count`` is 1 --
    a document that does not exist, presented as an answer."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        # Crossref's own 404 for a DOI that does not exist.
        raise urllib.error.HTTPError(url, 404, "Not Found", None, None)

    _record(monkeypatch, fetch)

    def fetch_json(url, timeout_s=30):
        body, _ctype, status = fetch(url, timeout_s)
        return json.loads(body.decode("utf-8", errors="replace"))

    # The resolver fetches through its own seam, not through ``_fetch_bytes``.
    monkeypatch.setattr(sa, "_GUARDED_FETCH", fetch_json)

    sent, payload = _ask({"query": "doi 10.1021/acs.jctc.0c00999", "max_results": 3})

    assert payload.get("result_count") == 0, payload
    assert payload.get("results") == [], payload
    assert payload.get("error"), (
        f"an unresolved DOI came back as an answer instead of an error: {payload}")
    assert "10.1021/acs.jctc.0c00999" in str(payload["error"]), payload
    search_sources = [u for u in sent
                      if "crossref" not in u and "doi.org" not in u]
    assert not search_sources, f"a search source was asked for a DOI: {search_sources}"


def test_a_doi_the_resolver_knows_is_answered_with_its_document(monkeypatch):
    """The paired case: the same route, a DOI that resolves.

    RED on the base too, for a different reason: the DOI branch does not exist,
    so ``doi …`` is treated as a search of the word "doi" and the caller is
    handed a DuckDuckGo hit titled "Example" instead of the resolved document.
    Its purpose is to show the test above fails on the *unresolved* verdict
    rather than because the route never answers at all.
    """
    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return (_DDG_HIT, "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    def fetch_json(url, timeout_s=30):
        return {"message": {"DOI": "10.1021/acs.jctc.0c00123",
                            "title": ["A JCTC paper"],
                            "container-title": ["J. Chem. Theory Comput."],
                            "issued": {"date-parts": [[2020]]},
                            "type": "journal-article"}}

    monkeypatch.setattr(sa, "_GUARDED_FETCH", fetch_json)

    sent, payload = _ask({"query": "doi 10.1021/acs.jctc.0c00123", "max_results": 3})

    assert not payload.get("error"), payload
    assert payload.get("result_count") == 1, payload
    assert payload["results"][0]["title"] == "A JCTC paper", payload
    search_sources = [u for u in sent
                      if "crossref" not in u and "doi.org" not in u]
    assert not search_sources, f"a search source was asked for a DOI: {search_sources}"


# -- 2. a URL is not a search ------------------------------------------------

def test_a_url_question_sends_nothing_to_a_search_source(monkeypatch):
    """A URL is a page, not a search term, and a search does not fetch one.

    Rework 2 of the package (item 1): this file's first version asserted that
    a URL query was answered with its page through ``_url_answer``, which
    called ``web_fetch`` from inside ``web_search`` -- so a URL named in a
    search reached its host without the egress host decision that refuses the
    same host for a ``web_fetch`` call. The contract is now the opposite, and
    the assertion is stated for it: no request leaves, and the answer names the
    tool that takes the decision.

    Failing input: a bare URL. It used to produce one fetch here and reaches
    ``web_fetch`` now only through ``_execute_web_fetch``.
    """
    def fetch(url, timeout_s, want_status=False, headers=None):
        raise TimeoutError("no answer from " + url)

    _record(monkeypatch, fetch)

    sent, payload = _ask({"query": "https://example.invalid/page", "max_results": 3})

    assert sent == [], f"a URL question reached the network: {sent}"
    assert payload.get("result_count") == 0, payload
    assert payload.get("results") == [], payload
    assert "web_fetch" in str(payload.get("error") or ""), payload


def test_the_gated_tool_still_answers_a_url(monkeypatch):
    """The control: the page is still reachable, by the tool meant for it.

    Without this, a search that refused every URL would satisfy the test above
    and remove the only way to read a page the model was given.
    """
    def fetch(url, timeout_s, want_status=False, headers=None):
        if url.startswith("https://example.invalid/ok"):
            return (b"<html><body><p>Bond lengths</p></body></html>",
                    "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    raw = ac._DocToolExecutor()._execute_web_fetch(
        {"url": "https://example.invalid/ok"})
    got = json.loads(untrusted.unwrap(raw))

    assert not got.get("error"), got
    assert "Bond lengths" in str(got.get("text") or ""), got


# -- 3. what a redacted search actually sent ----------------------------------

def test_a_redacted_search_reports_what_went_out_and_silence_when_nothing_did(
        monkeypatch):
    """One reduction, and what it reports in both of its states.

    RED on the base, for the first case: ``sent_query`` does not exist there, so
    a caller reading only ``query`` believed the whole question had been
    searched. RED on the branch *without* its
    ``public != " ".join(query.split())`` guard: the reduced text is known and
    never reported.

    The second case is the branch-side guard, not a red-on-base claim:
    ``sent_query`` is never set on the base at all, so "absent when nothing was
    removed" is true there for the wrong reason and measures nothing on its own.
    It is here to keep the branch from *always* setting the field, which is the
    defect the empty-query package's own reasoning warns about -- a caller told
    a second text exists when it does not. Both cases share one instrument
    state, so the pair is meaningful and neither can pass by the field being
    unknown.
    """
    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return (_DDG_HIT, "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    # -- nothing removed: no second text exists, so none is reported ----------
    plain = "iron spin states in thiourea"
    _sent, payload = _ask({"query": plain, "max_results": 3})
    assert "sent_query" not in payload, payload
    assert payload.get("query") == plain, payload

    # -- a path removed: it is gone from the wire, kept in the answer, reported -
    question = "how to fix the xtb error in /scratch/run_aa12"
    sent, payload = _ask({"query": question, "max_results": 3})

    asked = " ".join(u for u in sent)
    assert "run_aa12" not in asked, f"the path was sent: {sent}"
    assert payload.get("query") == question, payload
    assert payload.get("sent_query") == "how to fix the xtb error in", payload


# -- 4. a code host is told the redacted question, not the question -----------

_CHALLENGE = (b"<html><body>Unfortunately, bots use DuckDuckGo too.</body></html>",
              "text/html", 200)


def test_a_code_host_is_asked_the_redacted_question_not_a_vocabulary(monkeypatch):
    """RED on the base: a code host was asked with a vocabulary alone --
    ``api.github.com/search/repositories`` received ``q=pandas`` out of "pandas
    groupby sum returns wrong column", which ranks a library above the question
    (``docs/SECURITY_MODEL.md`` states this row; measured 2026-12-07). The
    bundle asks it with the same redacted question every other source gets.

    The vocabulary branch itself is gone (2026-12-08): it ran only when the
    redaction left nothing, and ``web_search`` returns before any source is
    asked in that case. ``gather`` hands the code host ``public_query``'s
    answer, the text every other source gets, and this pins that it does.

    The engine is made to answer with its bot challenge, because the code host
    is only reached through ``_gather_and_rank``, which ``web_search`` calls
    when the first engine produced no hits.
    """
    asked: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        asked.append(url)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.github.com" in url:
            return (b'{"items": []}', "application/json", 200)
        return (b"{}", "application/json", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])

    w.web_search("pandas groupby sum returns wrong column")

    repos = [u for u in asked if "search/repositories" in u]
    assert repos, f"the code host was never asked: {asked}"
    url = repos[0]
    assert "wrong" in url and "column" in url, (
        f"the code host was asked a vocabulary, not the question: {url}")
    assert "groupby" in url, url


# -- 4. the DOI resolver is held to the declared hosts ----------------------

def test_the_doi_resolver_asks_only_a_declared_host(monkeypatch):
    """The resolver is a third party like every search source, so its host
    is on ``search_hosts()`` and every redirect hop of its request is held
    to that list. RED without the change: ``api.crossref.org`` was asked
    while ``undeclared_host_reason`` refused it, and no redirect gate was
    set for the lookup."""
    asked: list[tuple[str, object]] = []

    def fetch_json(url, timeout_s=30):
        asked.append((url, w.REDIRECT_GATE.get()))
        return {"message": {"DOI": "10.1021/acs.jctc.0c00123",
                            "title": ["A JCTC paper"],
                            "type": "journal-article"}}

    monkeypatch.setattr(sa, "_GUARDED_FETCH", fetch_json)
    _record(monkeypatch, lambda *a, **k: (_ for _ in ()).throw(TimeoutError()))

    _sent, payload = _ask({"query": "doi 10.1021/acs.jctc.0c00123"})

    assert payload.get("result_count") == 1, payload
    assert len(asked) == 1, asked
    url, gate = asked[0]
    assert ss.undeclared_host_reason(url) is None, url
    assert gate is not None, "the lookup ran with no redirect gate"
    assert gate("https://evil.example/works/x"), "a hop off the list passed"
    assert gate("https://api.crossref.org/works/x") is None


def test_a_resolver_failure_reports_its_kind_not_its_text(monkeypatch):
    """An exception's text can carry a path or a host; the result reaches
    the model and the transcript, so only the kind of failure is said.
    RED without the change: the text came back word for word."""
    def fetch_json(url, timeout_s=30):
        raise OSError("boom at /home/alice/secret-project")

    monkeypatch.setattr(sa, "_GUARDED_FETCH", fetch_json)

    _sent, payload = _ask({"query": "doi 10.1021/acs.jctc.0c00777"})

    assert payload.get("result_count") == 0, payload
    assert "OSError" in str(payload.get("error")), payload
    assert "/home/alice" not in json.dumps(payload), payload
