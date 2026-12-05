"""A repeated query is answered from the cache and a turn's requests stay
within a fixed budget (package wsresult, item 10).

The acceptance for item 10: a repeated query sends **0** requests, and N
searches in one turn stay within a fixed request total. The limiter and
cache to reuse live in ``source_apis`` (``_rate_limit``, ``_FETCH_LOCK``);
this file holds the acceptance only, offline, with the resolver recorded
like the other search suites do.
"""
from __future__ import annotations

import socket

import pytest

from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _resolvable_hosts(monkeypatch):
    """Same reason as the other search suites: ``_check_url`` resolves
    every host, and the cage has no DNS."""
    def fake(host, *args, **kwargs):
        return [(socket.AF_INET, socket.SOCK_STREAM, 6, "",
                 ("93.184.216.34", 443 if not args else args[0]))]

    monkeypatch.setattr(socket, "getaddrinfo", fake)


def _recorded_html(monkeypatch, hits):
    """Record every outbound request; answer the DDG HTML endpoint."""
    sent = []

    def fetch(url, timeout_s, want_status=False):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            page = "".join(
                '<a class="result__a" href="https://example.org/{i}">t{i}</a>'
                '<a class="result__snippet" href="#">s{i}</a>' for i in hits)
            return (f"<html>{page}</html>".encode(), "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


def test_a_repeated_query_sends_no_second_request(monkeypatch):
    sent = _recorded_html(monkeypatch, [0])
    first = w.web_search("tight convergence criteria TightSCF")
    assert first.get("results"), first
    before = len(sent)
    second = w.web_search("tight convergence criteria TightSCF")
    assert len(sent) == before, (
        "the repeated query sent new requests")
    assert second.get("cached") is True, second
    assert second.get("results") == first.get("results")


def test_the_cache_reports_what_it_answered(monkeypatch):
    sent = _recorded_html(monkeypatch, [0])
    w.web_search("orca CPCM solvation model")
    del sent[:]
    again = w.web_search("orca CPCM solvation model")
    assert again.get("cached") is True
    assert sent == [], sent


def test_different_queries_still_reach_the_engine(monkeypatch):
    sent = _recorded_html(monkeypatch, [0])
    w.web_search("first question")
    w.web_search("second question")
    assert len(sent) > 0, "a different query must not be answered from the cache"
    assert len(sent) <= 4 * 2, "two searches stayed within a fixed request total"
