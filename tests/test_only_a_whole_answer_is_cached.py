"""Only a whole answer is cached, and every caller gets its own copy.

Two defects, both measured 2026-12-05 through ``web_search``:

* an answer cut short by the search's time limit was cached for 300 s, so a
  retry within five minutes was served the degraded answer -- and told it was
  cached -- instead of a chance at the sources the first run never reached;
* the cached entry was handed out by a one-level ``{**hit[1]}``, which copies
  the dict but SHARES the ``results`` list. A caller that trimmed or reordered
  it (a model does) changed what the next caller was served.

``web_search`` is the tool the model calls, so each test drives it. The
controls are here too: a whole answer is still cached and still costs zero
requests, which is the behaviour the cache exists for.
"""

from __future__ import annotations

import socket

import pytest

from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """A recorded public address and a cold cache, as the other suites do it."""
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    w._QUERY_CACHE.clear()


_DDG_PAGE = (b'<html><div class="result__body">'
             b'<a class="result__a" href="https://example.org/a">t0</a>'
             b'<a class="result__snippet" href="#">s0</a></div></html>')


def _recorded(monkeypatch, answers=True):
    """An engine that answers at once; every other host answers at once too."""
    sent: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return (_DDG_PAGE, "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    return sent


def test_a_search_cut_short_by_its_limit_is_not_cached(monkeypatch):
    """RED on the base: the limited answer was stored for 300 s.

    The engine answers at once, so there IS an answer -- and then the manual
    merge overruns the search's limit, so that answer is incomplete and says
    so. It must not be cached: a retry has to reach the sources again, not be
    told "cached" about an answer that was never whole.
    """
    import time

    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return (_DDG_PAGE, "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            time.sleep(timeout_s)      # the manual overruns what is left
            raise TimeoutError(url)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))

    # The query names several manuals, so the merge spends the limit and the
    # answer comes back with less than the search could have found.
    first = w.web_search("ORCA xtb crest conformer keywords", timeout_s=1)
    assert first.get("results"), first
    assert "time limit" in str(first.get("note") or ""), first

    # Nothing was stored.
    assert not w._QUERY_CACHE, list(w._QUERY_CACHE)

    second = w.web_search("ORCA xtb crest conformer keywords", timeout_s=1)
    assert not second.get("cached"), second


def test_a_whole_answer_is_still_cached_and_costs_no_second_request(monkeypatch):
    """The control, green before and after: the cache keeps its purpose."""
    sent = _recorded(monkeypatch)
    first = w.web_search("tight convergence criteria TightSCF")
    assert first.get("results"), first
    before = len(sent)

    second = w.web_search("tight convergence criteria TightSCF")

    assert len(sent) == before, sent[before:]
    assert second.get("cached") is True, second


def test_a_caller_that_edits_the_results_does_not_change_the_cached_answer(monkeypatch):
    """RED on the base: ``{**hit[1]}`` shared the ``results`` LIST.

    The first caller empties the list it was handed -- what a model trimming a
    long result list does. The second caller must still get the full list.
    """
    _recorded(monkeypatch)
    first = w.web_search("orca CPCM solvation model")
    assert first.get("results"), first
    wanted = [dict(r) for r in first["results"]]

    # A caller mutates the answer it was given.
    first["results"].clear()
    first["results"].append({"url": "https://tampered.example", "title": "x",
                             "snippet": "y"})

    second = w.web_search("orca CPCM solvation model")

    assert second.get("cached") is True, second
    assert second["results"] == wanted, second["results"]
    assert not any("tampered" in r.get("url", "") for r in second["results"])


def test_the_cached_hit_metadata_survives_a_deep_copy(monkeypatch):
    """The cache hit still says it was cached, and keeps its own fields.

    A guard against the copy being taken of the wrong thing: the ``cached``
    flag is added on read, so what is stored must not carry it forward as
    ``False`` for the next caller.
    """
    _recorded(monkeypatch)
    w.web_search("orca CPCM solvation model")
    again = w.web_search("orca CPCM solvation model")
    third = w.web_search("orca CPCM solvation model")

    assert again.get("cached") is True
    assert third.get("cached") is True
    assert again["result_count"] == third["result_count"]
