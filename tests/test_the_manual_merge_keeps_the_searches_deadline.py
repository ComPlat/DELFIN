"""The manual merge spends the search's ONE time limit, like every other step.

Measured 2026-12-05 through ``web_search`` with the reviewer's probe (fakes
only, no network): once a general engine had answered, ``_merge_manuals``
asked each manual the question named -- each fetch with the FULL ``timeout_s``
instead of what was left of the search's limit. With every index server
sleeping and ``timeout_s=1`` (limit 2 s), "ORCA xtb crest censo conformer
keywords" took **3.00 s**; at the default 15 s the same shape took about 45 s.
A search that had already answered in one second was held for the sum of every
manual's own timeout.

``web_search`` is the tool the model calls, so every test here drives it, with
the network replaced by doubles. The control case is the one that must not
change: a manual that DOES answer is still merged into the answer.
"""

from __future__ import annotations

import socket
import time

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

#: The whole-call limit ``web_search`` promises: ``_SEARCH_LIMIT_FACTOR``
#: times ``timeout_s`` (2 * 1 s in these tests).
_LIMIT_S = 2.0

_DDG_PAGE = (b'<html><div class="result__body">'
             b'<a class="result__a" href="https://example.org/a">'
             b'ORCA TDDFT nroots example</a>'
             b'<a class="result__snippet" href="#">'
             b'ORCA tddft nroots keyword crest</a></div></html>')


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No DNS and a cold index cache, as the other search suites do it.

    ``_check_url`` resolves every host; a machine with no resolver (the sandbox
    a test may run in) would otherwise answer "DNS lookup failed" and the test
    would measure the host, not the code.
    """
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()


def _search_with(monkeypatch, answer):
    """Drive ``web_search`` with *answer(url, t)* deciding every other host.

    Everything but a manual index is answered at once and emptily, so the only
    request that takes time is the one the merge sends.
    """
    sent: list[str] = []

    def fetch(url, t, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return (_DDG_PAGE, "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            return answer(url, t)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    return sent


def _is_index(url: str) -> bool:
    return url.endswith(("searchindex.js", "search-data.json"))


def test_a_sleeping_manual_index_cannot_outlive_the_searchs_limit(monkeypatch):
    """RED on the base: 3.00 s at a 2 s limit -- each manual got its own full
    timeout, so the merge spent the search's budget once per manual."""
    def sleeping_index(url, t):
        time.sleep(t)                 # ignores what the limit has left
        raise TimeoutError(url)

    sent = _search_with(monkeypatch, sleeping_index)

    start = time.monotonic()
    out = w.web_search("ORCA xtb crest censo conformer keywords", timeout_s=1)
    wall = time.monotonic() - start

    assert wall < _LIMIT_S + 0.5, f"the search ran {wall:.2f} s at a {_LIMIT_S:g} s limit"
    # ...because the merge really ran: an index was asked, it just did not
    # answer. Without this the wall time could be short because nothing tried.
    assert any(_is_index(u) for u in sent), sent
    # The web engine's own answer survives: the merge adds, it does not replace.
    assert out.get("results"), out
    assert any("example.org" in r["url"] for r in out["results"]), out["results"]


def test_the_limit_ends_the_merge_instead_of_each_manual_having_its_own(monkeypatch):
    """The spent limit is not re-spent: the second manual is never asked.

    RED on the base for the same reason -- with four manuals named ("orc",
    "xtb", "crest" and a CENSO entry that shares xtb's index) the base sent one
    index request per manual, each with a fresh full timeout.
    """
    def sleeping_index(url, t):
        time.sleep(t)
        raise TimeoutError(url)

    sent = _search_with(monkeypatch, sleeping_index)
    w.web_search("ORCA xtb crest censo conformer keywords", timeout_s=1)

    index_requests = [u for u in sent if _is_index(u)]
    # The base asked the ORCA, the xtb AND the CREST index (3 requests, 3 s).
    assert 1 <= len(index_requests) < 3, index_requests


def test_a_manual_that_answers_is_still_merged_into_the_answer(monkeypatch):
    """The control, green before and after: the fix must not turn the merge off.

    A manual whose index answers is appended to the engine's results, and the
    answer says a docs source was added.
    """
    def answering_index(url, t):
        body = (
            'Search.setIndex({"docnames": ["contents/spectroscopyproperties/tddft"],'
            ' "titles": ["Excited States via TD-DFT"],'
            ' "terms": {"tddft": [0], "nroot": [0]},'
            ' "titleterms": {"tddft": [0]}, "alltitles": {}})'
        ).encode()
        return (body, "text/javascript")

    _search_with(monkeypatch, answering_index)
    out = w.web_search("ORCA TDDFT nroots keyword", timeout_s=5)

    urls = [r["url"] for r in out["results"]]
    assert any("faccts.de" in u for u in urls), urls
    assert "docs" in out.get("source", ""), out.get("source")
    # The engine's own hit is still first: the manual is added, not put in front.
    assert "example.org" in urls[0], urls
