"""A search answer says which sources it asked, and which of them failed.

Review item 9 of #1070. On the base a search had no way to say either:

* ``search_sources.gather`` runs every source in a worker and its wrapper is
  ``except Exception: hits = []`` -- a source that RAISED and a source that
  found nothing produce the same empty list, so ``_gather_and_rank`` cannot
  tell them apart, and the answer says ``source: "wikipedia"`` whether
  Wikipedia answered or OpenAlex was down.
* a source that was never started (the search ran out of its time limit
  before its worker was asked, or the question named no manual it applies to)
  is indistinguishable from one that was asked and answered nothing.

``sources_asked`` and ``sources_failed`` make both visible, and the second is
the one that keeps ``COULD_NOT_CHECK``'s rule: a source that could not be
checked is named, never folded into an empty result that reads as "nothing
there". The failure is reported by KIND -- a status, an HTTP code, a timeout
-- and never by echoing the exception text, which can carry a host or a path
(the same rule ``_doi_answer`` already follows).

Every test drives the tool the model calls (``web_search``), not the helper.
"""

from __future__ import annotations

import json
import socket
import urllib.error

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import source_apis
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>no result markup</html>", "text/html", 202)


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    ss.forget_stackexchange_pause()
    source_apis.clear_cache()


def _index(**extra):
    """A small Sphinx index for whichever manual is asked."""
    body = {"docnames": ["tddft"], "titles": ["Excited States via TD-DFT"],
            "terms": {"tddft": [0], "nroot": [0]},
            "titleterms": {"tddft": 0}, "alltitles": {"TDDFT": [[0, "tddft"]]}}
    return ("Search.setIndex(" + json.dumps(body) + ")").encode()


def _drive(monkeypatch, *, openalex="answer", wikipedia="answer",
           query="TDDFT excited states nroots"):
    """Ask through ``web_search``; *openalex* / *wikipedia* decide each index.

    ``"answer"`` returns one work, ``"empty"`` a well-formed empty answer,
    ``"raise"`` a network error. Every other host is answered emptily, so the
    only thing that varies between the cases is how one index behaved.
    """
    def fetch(url, timeout_s, want_status=False, **kw):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            if openalex == "raise":
                raise urllib.error.URLError("down")
            if openalex == "empty":
                return (b'{"results": []}', "application/json", 200)
            return (json.dumps({"results": [{
                "title": "Excited states of TADF emitters", "doi": "",
                "publication_year": 2019,
                "primary_location": {"landing_page_url": "https://x",
                                     "source": {"display_name": "Adv Sci"}},
                "authorships": []}]}).encode(), "application/json", 200)
        if "wikipedia.org" in url:
            if wikipedia == "raise":
                raise urllib.error.URLError("down")
            if wikipedia == "empty":
                return (b'{"query": {"search": []}}', "application/json", 200)
            return (json.dumps({"query": {"search": [
                {"title": "Excited states", "snippet": "TDDFT nroots"}]}}).encode(),
                "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            return (_index(), "application/javascript")
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return w.web_search(query, max_results=5)


# -- the names are there ----------------------------------------------------

def test_a_search_names_every_source_it_asked(monkeypatch):
    """RED on the base: the answer carried no such key at all."""
    out = _drive(monkeypatch)
    assert out.get("sources_asked"), out
    asked = out["sources_asked"]
    assert isinstance(asked, list) and all(isinstance(s, str) for s in asked), out
    # The two indexes really were asked -- the answer says so, and the fake
    # above only has to answer them for the search to have got this far.
    assert {"openalex", "wikipedia"} <= set(asked), asked


def test_a_source_that_answered_is_not_named_as_failed(monkeypatch):
    """The pairing control: naming who was asked must not name a fault."""
    out = _drive(monkeypatch)
    assert out.get("sources_asked"), out
    assert not out.get("sources_failed"), out


def test_a_source_that_raised_is_named_as_failed_not_as_empty(monkeypatch):
    """RED on the base, and the whole point of the item: a raising source and
    an empty answer are the same list to the code that collects them.

    ``sources_failed`` names the kind (``network error``), so a model can say
    "OpenAlex could not be reached" instead of "the literature has nothing".
    """
    out = _drive(monkeypatch, openalex="raise")
    failed = out.get("sources_failed") or {}
    assert failed.get("openalex"), out
    assert "network" in str(failed["openalex"]).lower(), failed
    # It was still ASKED: the two lists answer different questions.
    assert "openalex" in (out.get("sources_asked") or []), out


def test_a_source_that_answered_emptily_is_not_named_as_failed(monkeypatch):
    """The control that separates "nothing there" from "could not ask": the
    same source, an empty well-formed answer, must not be a failure."""
    out = _drive(monkeypatch, openalex="empty")
    failed = out.get("sources_failed") or {}
    assert "openalex" not in failed, out
    assert "openalex" in (out.get("sources_asked") or []), out


def test_a_failed_wikipedia_lookup_is_named_and_does_not_end_the_answer(monkeypatch):
    """RED on the base, and the half-wave the other tests left unmeasured: the
    Wikipedia full-text lookup is a second exception path, and it is the one
    that returns ``None`` rather than ``[]`` so the caller can tell a failed
    ask from an empty one.

    Without this case the path was never reached by any test: the mutant that
    inverts the accounting guard here survived the whole suite, which says the
    guard was measured by nothing. A source that could not be asked is named;
    the answer still comes back from the index that did answer.
    """
    out = _drive(monkeypatch, wikipedia="raise")
    failed = out.get("sources_failed") or {}
    assert failed.get("wikipedia"), out
    assert "network" in str(failed["wikipedia"]).lower(), failed
    assert "wikipedia" in (out.get("sources_asked") or []), out
    # The index that answered is still an answer: one source failing is not
    # the search failing.
    assert out.get("results"), out


def test_a_failure_is_reported_by_kind_and_never_pasted(monkeypatch):
    """An exception's text can carry a host, a path or an account name, and
    this answer goes to the model and into the transcript. The kind is said;
    the message is not (the rule ``_doi_answer`` already follows)."""
    def fetch(url, timeout_s, want_status=False, **kw):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            raise urllib.error.URLError(
                "/home/someone/private/place.invalid: refused")
        if url.endswith(("searchindex.js", "search-data.json")):
            return (_index(), "application/javascript")
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    out = w.web_search("TDDFT excited states nroots", max_results=5)
    text = json.dumps(out)
    assert "someone" not in text and "private" not in text, text
    assert (out.get("sources_failed") or {}).get("openalex"), out


def test_a_manual_that_was_asked_is_in_the_list_and_a_failed_one_is_too(monkeypatch):
    """The manual path shares the same accounting: a docs source started by
    ``gather`` is asked under its own label, and its failure is named by it.

    The question names ORCA, which is the word that selects its manual -- a
    query that names no program is correctly asked no manual at all.
    """
    seen = {}

    def flaky(query, label, base, fetch, timeout_s, max_results=3):
        seen[label] = True
        raise urllib.error.URLError("index down")

    monkeypatch.setattr(ss, "docs_search", flaky)
    out = _drive(monkeypatch, query="ORCA TDDFT excited states nroots")
    assert seen, "the manual source was never asked"
    asked = out.get("sources_asked") or []
    failed = out.get("sources_failed") or {}
    label = next(iter(seen))
    assert label in asked, asked
    assert failed.get(label), out


def test_an_answer_from_the_cache_says_the_same_thing(monkeypatch):
    """A cached answer repeats its own accounting: it is the same answer."""
    first = _drive(monkeypatch, openalex="raise")
    assert first.get("sources_failed"), first
    second = w.web_search("TDDFT excited states nroots", max_results=5)
    assert second.get("cached") is True, second
    assert second.get("sources_failed") == first.get("sources_failed"), second
    assert second.get("sources_asked") == first.get("sources_asked"), second
