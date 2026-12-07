"""A repeated query is answered from the cache and costs no second request.

The acceptance for item 10: a repeated query sends **0** requests. This file
holds the acceptance only, offline, with the resolver recorded like the other
search suites do.

What it does NOT claim, and used to: that "N searches in one turn stay within
a fixed request total". No such total existed -- ``_TURN_REQUEST_CAP`` was
never set by the product, and the counter it read lived in a ContextVar that
the gather workers only ever held a copy of (review 2026-12-05). The old
assertion (``len(sent) <= 4 * 2``) passed with no cap at all, so it could not
fail; the cap is removed and the false claim with it. The per-search deadline
is the limit that does exist, and it has its own suite.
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
    """A second, DIFFERENT query is not answered from the cache.

    The assertion is that the engine was asked again -- "more than 0" has the
    input that fails it (a cache keyed on something a different query shares).
    The old upper bound here (``<= 8``) could not fail with any cap set, so it
    is replaced by the claim it was meant to be: the new query reached the
    engine, and it answered.
    """
    sent = _recorded_html(monkeypatch, [0])
    w.web_search("first question")
    first_calls = len(sent)
    assert first_calls > 0, sent

    out = w.web_search("second question")

    assert len(sent) > first_calls, (
        "the different query was answered from the cache of the first: "
        f"{len(sent)} requests)")
    assert out.get("cached") is not True, out
