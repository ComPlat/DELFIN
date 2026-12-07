"""The two answer routes say a failure out loud, and a search says what it sent.

Three claims, each measured through ``ac._DocToolExecutor()._execute_web_search``
-- the tool dispatch the model reaches -- with the transport replaced by a fake:
no network, no DNS, no keyed engine, nothing installed.

1. **A DOI Crossref does not know is reported as unresolved.** The resolver
   answers ``{"status": "not_found"}`` for a DOI that does not exist. That is
   not a document, and a caller must not be handed one: inventing a hit titled
   with the DOI's own string is the failure mode this pins.

2. **A URL whose page cannot be downloaded is reported, not turned into a
   result with an empty snippet.** ``web_fetch`` returns ``{"error": ...}`` when
   it cannot fetch; a result built from that error would read to a model as a
   page that was fetched and had nothing on it.

3. **A search whose query was redacted says what actually went out.** The
   result keeps the person's own question in ``query`` and reports the reduced
   text in ``sent_query``, so a model cannot believe the whole question was
   searched. This is the field the bundle adds at ``web_tools.py`` and that no
   test covered before this file.

RED on the base for all three: ``_doi_answer``, ``_url_answer`` and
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


# -- 2. a URL whose page cannot be fetched ------------------------------------

def test_a_url_that_cannot_be_fetched_is_reported_not_returned_as_a_result(monkeypatch):
    """RED on the base: the URL route does not exist, so the empty query went
    to six hosts. RED on the branch *without* its ``if got.get("error")``
    guard: the failed fetch becomes a hit with an empty snippet and
    ``result_count`` 1 -- a page presented as fetched and empty."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        raise TimeoutError("no answer from " + url)

    _record(monkeypatch, fetch)

    _sent, payload = _ask({"query": "https://example.invalid/page", "max_results": 3})

    assert payload.get("result_count") == 0, payload
    assert payload.get("results") == [], payload
    assert payload.get("error"), (
        f"a page that could not be fetched came back as a result: {payload}")


def test_a_url_that_can_be_fetched_is_answered_with_its_page(monkeypatch):
    """The control for the case above: the same route, a page that loads."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        if url.startswith("https://example.invalid/ok"):
            return (b"<html><body><p>Bond lengths</p></body></html>",
                    "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    _sent, payload = _ask({"query": "https://example.invalid/ok", "max_results": 3})

    assert not payload.get("error"), payload
    assert payload.get("result_count") == 1, payload
    assert "Bond lengths" in payload["results"][0]["snippet"], payload


# -- 3. what a redacted search actually sent ----------------------------------

def test_a_redacted_search_reports_what_went_out(monkeypatch):
    """RED on the base: ``sent_query`` does not exist, and the result carried
    only the person's own question, so a caller reading ``query`` believed the
    whole question had been searched. RED on the branch *without* its
    ``public != " ".join(query.split())`` guard: the reduced text is known
    but never reported."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return (_DDG_HIT, "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    question = "how to fix the xtb error in /scratch/run_aa12"
    sent, payload = _ask({"query": question, "max_results": 3})

    # The path is gone from what a host was told ...
    asked = " ".join(u for u in sent)
    assert "run_aa12" not in asked, f"the path was sent: {sent}"
    # ... while the caller's own question is kept as it was written ...
    assert payload.get("query") == question, payload
    # ... and the reduced text is reported, not left to be guessed.
    assert payload.get("sent_query") == "how to fix the xtb error in", payload


def test_an_unredacted_search_reports_no_sent_query(monkeypatch):
    """The control: nothing was removed, so there is no second text to report."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return (_DDG_HIT, "text/html", 200)
        raise TimeoutError("no recorded answer for " + url)

    _record(monkeypatch, fetch)

    _sent, payload = _ask({"query": "iron spin states in thiourea", "max_results": 3})

    assert "sent_query" not in payload, payload
    assert payload.get("query") == "iron spin states in thiourea", payload
