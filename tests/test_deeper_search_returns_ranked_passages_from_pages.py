"""Deeper search: several public queries, merged hits, pages read, passages back.

This is wsearch2 item 3 as the executor's option: the person's existing
"Deeper search" setting (Settings > Web search) switches the behaviour on --
the model-visible ``web_search`` schema gains no parameter (the schema budget
is paid, not raised). With it on, one product call to ``web_search``:

* asks the ordinary search plus up to three reformulated PUBLIC queries;
* merges and de-duplicates the hits;
* reads the top pages through the product's own ``web_fetch``;
* returns ``passages`` -- the ranked paragraphs that address the question,
  each with its URL and position -- and a page it could not read is named in
  ``passages_skipped`` rather than silently missing.

The whole chain runs on stubs at ``_fetch_bytes`` (the seam the existing web
suites use): the DDG result-page shape, two fixture pages. Nothing leaves the
machine; the privacy spy on every stubbed URL is acceptance (d).

The web modules are imported inside the fixture / tests so this file COLLECTS
on the base tree too (on the base there is no web_passages module, and a
module-level import would make pytest exit 4 on the red-on-base check instead
of running the tests red).
"""
from __future__ import annotations

import json
import urllib.parse

import pytest

_QUESTION = ("How did jane.doe@example.com describe the ventilation of a "
             "glovebox for air-sensitive synthesis?")
_PRIVATE = "jane.doe@example.com"

_PAGE = """<html><head><title>Air-sensitive technique</title></head><body>
<nav>Home Sign in Subscribe Cookies</nav>
<article>
<h1>Gloveboxes in practice</h1>
<p>A glovebox for air-sensitive synthesis is ventilated by cycling the
antechamber three times with dry nitrogen before any material is taken in.
The circulation fan keeps the working pressure a few pascals above the room
so that leaks flow outward, not inward.</p>
<p>Solvent jars stay in the antechamber; a solvent sensor trips the fan if
the vapour pressure rises above a hundred parts per million. A typical
glovebox is ventilated at a rate of two air changes per hour through the
recirculation loop, while the antechamber is purged at four changes.</p>
</article>
<footer>Terms Privacy Contact</footer>
</body></html>
"""

_OTHER = """<html><head><title>Schlenk lines</title></head><body>
<article>
<h1>Schlenk lines and vacuum</h1>
<p>A Schlenk line provides vacuum and inert gas through a double manifold.
The vacuum manifold is cooled to trap solvent vapours before they reach the
pump, and the inert line carries nitrogen or argon dried over a catalyst.</p>
<p>For air-sensitive synthesis the Schlenk line is the alternative to a
glovebox; it is cheaper but needs a freeze-pump-thaw cycle for the solvent.</p>
</article>
</body></html>
"""

_EMPTYISH = """<html><head><title>Thin page</title></head><body>
<p>No useful article here.</p></body></html>
"""


def _ddg_page(rows):
    body = "".join(
        f'<div class="result__body"><a class="result__a" href="{u}">{t}</a>'
        f'<a class="result__snippet" href="{u}">{s}</a></div>'
        for u, t, s in rows)
    return f"<html><body>{body}</body></html>".encode()


class _Net:
    """The stubbed network: DDG result pages by query, fixture pages by URL."""

    def __init__(self):
        self.urls: list[str] = []
        self.searches: list[str] = []
        self.page_fetches: list[str] = []
        self.pages_down: set = set()

    def __call__(self, url, timeout_s, want_status=False, headers=None):
        self.urls.append(url)
        parsed = urllib.parse.urlparse(url)
        if parsed.netloc.endswith("duckduckgo.com"):
            q = urllib.parse.parse_qs(parsed.query).get("q", [""])[0]
            self.searches.append(q)
            if "ventilation" in q:
                body = _ddg_page([
                    ("https://lab.example/glovebox", "Gloveboxes in practice",
                     "ventilation of a glovebox"),
                    ("https://lab.example/glovebox", "duplicate placement",
                     "same page from a later query"),
                    ("https://lab.example/schlenk", "Schlenk lines",
                     "vacuum and inert gas"),
                ])
                ctype = "text/html"
            elif "crystallis" in q or "crystallization" in q:
                body = _ddg_page([("https://lab.example/schlenk",
                                   "Schlenk lines", "vacuum and inert gas")])
                ctype = "text/html"
            else:
                body = _ddg_page([])
                ctype = "text/html"
        elif parsed.netloc == "lab.example":
            self.page_fetches.append(url)
            if parsed.path in self.pages_down:
                return (b"", "text/html", 200) if want_status else (b"", "text/html")
            body = {"_EMPTYISH": _EMPTYISH.encode()}.get(
                parsed.path, {"glovebox": _PAGE, "schlenk": _OTHER}[parsed.path[1:]].encode())
            ctype = "text/html"
        else:  # any other request (manual index, scholarly): nothing found
            return (b"[]", "application/json", 200) if want_status else (b"[]", "application/json")
        return (body, ctype, 200) if want_status else (body, ctype)


def _choose(monkeypatch, *, deep):
    from delfin.agent import search_backends as B
    monkeypatch.setattr(B, "settings", lambda: {
        "backend": "builtin", "searxng_url": "", "ddgs": False, "deep": deep})


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    from delfin.agent import search_backends as B
    from delfin.agent import web_tools as W
    net = _Net()
    monkeypatch.setattr(W, "_fetch_bytes", net)
    monkeypatch.setattr(W.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", 80))])
    monkeypatch.setattr(B, "scholarly_hits", lambda *a, **k: [])
    monkeypatch.setattr(B, "ddgs_installed", lambda: False)
    monkeypatch.setattr(W, "_credential", lambda name: "")
    _choose(monkeypatch, deep=True)
    W._QUERY_CACHE.clear()
    yield net
    W._QUERY_CACHE.clear()


def test_the_deep_answer_carries_ranked_passages_with_sources(_offline):
    """Red on the base: web_search never read pages or returned passages --
    there is no web_passages module and no deepen step there (the ImportError
    is raised when ``web_passages.deepen`` is reached at decorate time)."""
    from delfin.agent import web_tools as W
    out = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert "error" not in out, out
    passages = out.get("passages")
    assert passages, out
    first = passages[0]
    assert first["url"] == "https://lab.example/glovebox"
    assert "cycling the antechamber" in first["text"]
    assert isinstance(first["position"], int) and first["position"] >= 0
    # Sources: the passages name where they came from, and the queries sent.
    assert {p["url"] for p in passages} <= {"https://lab.example/glovebox",
                                            "https://lab.example/schlenk"}
    # The queries the answer reports sending are the public text only.
    assert out["deep_queries"][0] == ("How did describe the ventilation of a "
                                      "glovebox for air-sensitive synthesis?")
    assert len(out["deep_queries"]) <= 4  # the original + at most 3 reformulated
    assert _PRIVATE not in json.dumps(out["deep_queries"])


def test_every_outbound_query_is_the_redacted_public_text(_offline):
    """Acceptance (d), the privacy spy: NO url asked during the whole deep
    search carries the private e-mail or the home path -- and every query
    sent is a redacted public query (no '@' left in any outbound query)."""
    from delfin.agent import web_tools as W
    net = _offline
    W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert net.searches, "nothing was searched"
    for q in net.searches:
        assert _PRIVATE not in q, q
        assert "@" not in q, q
    for url in net.urls:
        assert _PRIVATE not in url, url


def test_hits_are_merged_and_de_duplicated(_offline):
    """The same URL returned by two different queries is read ONCE, and it
    stays one entry in the merged hit list."""
    from delfin.agent import web_tools as W
    net = _offline
    W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert net.page_fetches.count("https://lab.example/glovebox") == 1, \
        net.page_fetches


def test_a_page_that_cannot_be_read_is_named_not_skipped_silently(_offline):
    net = _offline
    net.pages_down.add("/glovebox")
    from delfin.agent import web_tools as W
    out = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert "https://lab.example/glovebox" in out.get("passages_skipped", []), \
        out.get("passages_skipped")
    assert out.get("passages"), out  # the other page still answers


def test_the_control_off_is_the_plain_search(monkeypatch):
    """(the fixture set deep=True; this test re-stubs it off)"""
    from delfin.agent import search_backends as B
    from delfin.agent import web_tools as W
    net = _Net()
    monkeypatch.setattr(W, "_fetch_bytes", net)
    monkeypatch.setattr(W.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", 80))])
    monkeypatch.setattr(B, "scholarly_hits", lambda *a, **k: [])
    monkeypatch.setattr(B, "ddgs_installed", lambda: False)
    monkeypatch.setattr(W, "_credential", lambda name: "")
    _choose(monkeypatch, deep=False)
    W._QUERY_CACHE.clear()
    out = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert "passages" not in out
    assert net.page_fetches == []
    assert out["results"], "the ordinary search still answers"


def test_passages_stay_within_the_searchs_char_budget(_offline):
    from delfin.agent import web_passages as P
    from delfin.agent import web_tools as W
    out = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    total = sum(len(p["text"]) for p in out.get("passages", []))
    assert total <= P.PASSAGES_TOTAL_CHARS


def test_a_repeated_query_answers_the_same_way(_offline):
    """A second ask of the same query comes from the search cache. The deep
    answer must not depend on timing: the passages are there again, and they
    are the same passages. A cached repeat asks the engine NOTHING (the base
    promise for a repeated query), but the cache holds no passages -- the
    answering pages are read again, and only those."""
    from delfin.agent import web_tools as W
    net = _offline
    first = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    pages_after_first = list(net.page_fetches)
    searches_after_first = list(net.searches)
    second = W.web_search(_QUESTION, max_results=5, timeout_s=10)
    assert second.get("cached"), "the repeat is answered from the cache"
    assert second.get("passages"), ("the cached answer lost the passages: "
                                    "the deep answer changed by timing alone")
    assert [p["text"] for p in second["passages"]] == \
        [p["text"] for p in first["passages"]]
    assert net.searches == searches_after_first, "the repeat asked the engine again"
    again = net.page_fetches[len(pages_after_first):]
    # The cache's merged hit list (the first search's results; no
    # reformulations are asked): the repeat reads exactly those pages.
    assert again == ["https://lab.example/glovebox",
                     "https://lab.example/schlenk"], again
