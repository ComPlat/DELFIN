"""DELFIN searches the web the way other agents do.

Agents commonly take a chain of search backends -- Tavily, Brave, SearXNG,
the keyless DDGS -- and the first one that is set up answers; their search
takes allowed / blocked domains, and their fetch reads PDFs. These tests
hold DELFIN to that:

* the engine order of ``auto``, a named engine, and the built-in reader;
* Tavily is asked with its key in the header and the person's domains;
* allowed / blocked domains and the "Deeper search" setting reach the
  result, and a filtered search does not answer an unfiltered one from the
  cache;
* DDGS runs only when the person switched the metasearch on (an installed
  package is not consent -- ``search_sources.metasearch_enabled``);
* ``web_fetch`` reads a PDF, within a CPU-time cap;
* the Settings tab has the section, and a stored key leaves no trace in it.
"""
from __future__ import annotations

import json
import sys

import pytest

from delfin.agent import page_text
from delfin.agent import search_backends as B
from delfin.agent import web_tools as W


@pytest.fixture(autouse=True)
def _clean(monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("DELFIN_WEB_METASEARCH")
    W._QUERY_CACHE.clear()
    yield
    W._QUERY_CACHE.clear()


def _creds(monkeypatch, **values):
    monkeypatch.setattr(W, "_credential", lambda name: values.get(name, ""))


def _choose(monkeypatch, backend="auto", searxng_url="", ddgs=False, deep=False):
    monkeypatch.setattr(B, "settings", lambda: {
        "backend": backend, "searxng_url": searxng_url, "ddgs": ddgs, "deep": deep})


# -- which engine is asked ----------------------------------------------------

def test_auto_tries_every_engine_set_up_in_the_order_the_others_use(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="t", BRAVE_SEARCH_API_KEY="b")
    _choose(monkeypatch, searxng_url="https://searx.example.org")
    assert B.configured() == ["tavily", "brave", "searxng"]
    assert W.keyed_engines_configured() == ["tavily", "brave", "searxng"]


def test_a_named_engine_is_the_only_one_and_builtin_asks_none(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="t", BRAVE_SEARCH_API_KEY="b")
    _choose(monkeypatch, backend="brave")
    assert B.configured() == ["brave"]
    _choose(monkeypatch, backend="builtin")
    assert B.configured() == []
    # A named engine that is not set up is not tried at all.
    _creds(monkeypatch)
    _choose(monkeypatch, backend="tavily")
    assert B.configured() == []


def test_google_is_not_offered_after_it_is_switched_off(monkeypatch):
    import datetime as dt
    _creds(monkeypatch, GOOGLE_CSE_API_KEY="k", GOOGLE_CSE_CX="cx")
    assert B.is_set_up("google", today=dt.date(2026, 12, 31))
    assert not B.is_set_up("google", today=dt.date(2027, 1, 1))


def test_an_installed_metasearch_is_not_consent(monkeypatch):
    _creds(monkeypatch)
    _choose(monkeypatch)
    monkeypatch.setattr(B, "ddgs_installed", lambda: True)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    assert "ddgs" not in B.configured()
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "on")
    assert B.configured() == ["ddgs"]


# -- Tavily -------------------------------------------------------------------

def _tavily(monkeypatch, results):
    sent = []

    def fake_post(url, payload, timeout_s, headers):
        sent.append({"url": url, "payload": payload, "headers": headers})
        return {"results": results}
    monkeypatch.setattr(B, "_post_json", fake_post)
    monkeypatch.setattr(W, "_merged_manuals", lambda q, h, t, a: {})
    return sent


def test_tavily_answers_with_its_key_and_long_passages(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    long = "TD-DFT in ORCA: " + "nroots sets the number of states. " * 40
    sent = _tavily(monkeypatch, [{"title": "ORCA TDDFT", "url": "https://www.faccts.de/docs/orca/tddft",
                                  "content": long, "published_date": "2025-03-01T00:00:00"}])
    out = W.web_search("ORCA TDDFT nroots", max_results=5)
    assert out["source"] == "tavily"
    assert sent[0]["url"] == "https://api.tavily.com/search"
    assert sent[0]["headers"]["Authorization"] == "Bearer tvly-x"
    assert sent[0]["payload"]["search_depth"] == "basic"
    hit = out["results"][0]
    assert len(hit["snippet"]) > 300 and hit["date"] == "2025-03-01"


def test_domains_and_the_deeper_search_reach_the_engine_and_the_result(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch, deep=True)
    sent = _tavily(monkeypatch, [
        {"title": "a", "url": "https://www.faccts.de/docs/a", "content": "x"},
        {"title": "b", "url": "https://forum.example.org/b", "content": "y"}])
    monkeypatch.setattr(B, "scholarly_hits", lambda q, m, t: [
        {"title": "A paper", "url": "https://doi.org/10.1/x", "snippet": "2024", "index": "arxiv"}])
    out = W.web_search("ORCA TDDFT", allowed_domains=["https://www.faccts.de/x"],
                       blocked_domains="forum.example.org")
    payload = sent[0]["payload"]
    assert payload["include_domains"] == ["faccts.de"]
    assert payload["exclude_domains"] == ["forum.example.org"]
    assert payload["search_depth"] == "advanced"
    urls = [r["url"] for r in out["results"]]
    assert "https://forum.example.org/b" not in urls
    assert "https://doi.org/10.1/x" in urls
    assert out["deep"] is True
    assert out["domains"] == {"allowed": ["faccts.de"], "blocked": ["forum.example.org"]}


def test_a_filtered_search_does_not_answer_an_unfiltered_one(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    sent = _tavily(monkeypatch, [
        {"title": "a", "url": "https://a.example.org/1", "content": "x"},
        {"title": "b", "url": "https://b.example.org/2", "content": "y"}])
    narrow = W.web_search("same words", allowed_domains=["a.example.org"])
    assert [r["url"] for r in narrow["results"]] == ["https://a.example.org/1"]
    whole = W.web_search("same words")
    assert len(sent) == 2 and not whole.get("cached")
    assert len(whole["results"]) == 2


def test_a_tavily_request_goes_through_the_url_check(monkeypatch):
    monkeypatch.setattr(W, "_check_url", lambda url: "blocked host")
    with pytest.raises(OSError, match="blocked host"):
        B._post_json("https://api.tavily.com/search", {}, 5, {})


def test_the_engine_is_asked_with_the_public_words_only(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    sent = _tavily(monkeypatch, [{"title": "t", "url": "https://x.org/", "content": "c"}])
    W.web_search("xtb failed for sample DX-4471 in /home/someone/run7")
    query = sent[0]["payload"]["query"]
    assert "DX-4471" not in query and "/home/someone" not in query


def test_domain_cleaning():
    assert B.clean_domains(["https://www.Example.org/x", "docs.python.org", "", "nodot"]) \
        == ("example.org", "docs.python.org")
    assert B.clean_domains("a.org, b.org") == ("a.org", "b.org")
    assert B.with_sites("q", ("a.org", "b.org"), ("c.org",)) \
        == "q (site:a.org OR site:b.org) -site:c.org"


# -- the domain lists cannot be walked around ---------------------------------

@pytest.mark.parametrize("url", [
    "https://blocked.example/a",
    "https://BLOCKED.Example/a",
    "https://blocked.example./a",
    "https://deep.sub.blocked.example/a",
    "https://user@blocked.example:8443/a",
    "https://b\u00fccher.example/a",
    "https://xn--bcher-kva.example/a",
    "https://r.search.example/l?u=https://blocked.example/a",
    "https://r.search.example/l?u=https%3A%2F%2Fsub.blocked.example%2Fa&x=1",
    "https://r.search.example/l?u=https%253A%252F%252Fblocked.example%252Fa",
    "https://archive.example/web/2020/http://blocked.example/a",
    "https://r.search.example/l#https://blocked.example./a",
    "https://fine.example\\@blocked.example/a",
    "https://blocked.example\\@fine.example/a",
    "https://[not-an-address/a",
    "",
])
def test_a_blocked_domain_is_not_reached_by_another_spelling(url):
    blocked = B.clean_domains(["Blocked.Example.", "b\u00fccher.example"])
    assert blocked == ("blocked.example", "xn--bcher-kva.example")
    assert not B.passes(url, exclude=blocked)
    assert B.within([{"url": url}], exclude=blocked) == []


def test_a_wildcard_names_the_domain_and_a_pattern_is_refused():
    assert B.clean_domains(["*.Blocked.example"]) == ("blocked.example",)
    assert not B.passes("https://sub.blocked.example/a",
                        exclude=B.clean_domains(["*.blocked.example"]))
    for pattern in ("*blocked.example", "blocked.*", "bl*cked.example"):
        assert B.unreadable_domains([pattern]) == [pattern], pattern


@pytest.mark.parametrize("url", [
    "https://notblocked.example/a",
    "https://blocked.example.fine.example/a",
    "https://fine.example/blocked.example?q=blocked.example",
    "https://fine.example/l?u=https://other.example/a",
])
def test_a_blocked_domain_takes_no_other_domain_with_it(url):
    assert B.passes(url, exclude=("blocked.example",))


@pytest.mark.parametrize("url, kept", [
    ("https://allowed.example/a", True),
    ("https://docs.Allowed.example./a", True),
    ("https://allowed.example/l?next=https://allowed.example/b", True),
    ("https://allowed.example.evil.example/a", False),
    ("https://notallowed.example/a", False),
    ("https://evil.example/?allowed.example", False),
    ("https://allowed.example@evil.example/a", False),
    ("https://allowed.example/l?u=https://evil.example/a", False),
    ("https://evil.example\\@allowed.example/a", False),
])
def test_only_an_allowed_domain_passes_an_allowed_list(url, kept):
    assert B.passes(url, include=("allowed.example",)) is kept


def test_a_domain_both_allowed_and_blocked_stays_blocked():
    search = B.with_options(lambda query, **kwargs: {"query": query, "results": [
        {"title": "a", "url": "https://a.example.org/1", "snippet": "x"}]})
    assert len(search("words", allowed_domains=["a.example.org"])["results"]) == 1
    out = search("words", allowed_domains=["a.example.org"],
                 blocked_domains=["a.example.org"])
    assert out["results"] == [] and out["result_count"] == 0
    assert out["domains"]["blocked"] == ["a.example.org"]


@pytest.mark.parametrize("lists", [
    {"allowed_domains": ["nodot"]},
    {"allowed_domains": ["a.example.org", "exa mple"]},
    {"blocked_domains": ["https://[bad"]},
    {"blocked_domains": {"a.example.org": True}},
    {"blocked_domains": [f"d{i}.example.org" for i in range(21)]},
])
def test_a_domain_list_that_is_not_understood_searches_nothing(monkeypatch, lists):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    sent = _tavily(monkeypatch, [{"title": "a", "url": "https://a.example.org/1", "content": "x"}])
    out = W.web_search("words", **lists)
    assert sent == [] and out["results"] == []
    assert "nothing was searched" in out["error"]


# -- what the model passes reaches the search and the fetch --------------------

def _call(tool: str, arguments: dict) -> dict:
    """The tool's executor, as the agent loop calls it; neither reads ``self``."""
    from delfin.agent import api_client as A
    text = getattr(A._DocToolExecutor, f"_execute_{tool}")(None, arguments)
    return json.loads(text[text.index("{"):text.rindex("}") + 1])


def test_the_tool_call_hands_the_domains_to_the_search(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    sent = _tavily(monkeypatch, [
        {"title": "a", "url": "https://docs.a.example.org/1", "content": "x"},
        {"title": "b", "url": "https://b.example.org/2", "content": "y"},
        {"title": "c", "url": "https://bad.a.example.org/3", "content": "z"}])
    monkeypatch.setattr(B, "scholarly_hits", lambda q, m, t: [
        {"title": "A paper", "url": "https://a.example.org/paper", "snippet": "2024",
         "index": "arxiv"}])
    plain = _call("web_search", {"query": "same words"})
    assert len(plain["results"]) == 3 and "deep" not in plain
    asked = _call("web_search", {"query": "same words",
                                 "allowed_domains": ["a.example.org"],
                                 "blocked_domains": ["bad.a.example.org"]})
    assert sent[1]["payload"]["search_depth"] == "basic"
    assert sent[1]["payload"]["include_domains"] == ["a.example.org"]
    assert [r["url"] for r in asked["results"]] == ["https://docs.a.example.org/1"]
    _choose(monkeypatch, deep=True)
    deep = _call("web_search", {"query": "other words",
                                "allowed_domains": ["a.example.org"]})
    assert sent[2]["payload"]["search_depth"] == "advanced"
    assert [r["url"] for r in deep["results"]] == [
        "https://docs.a.example.org/1", "https://bad.a.example.org/3",
        "https://a.example.org/paper"]
    _choose(monkeypatch)
    blocked = _call("web_search", {"query": "same words",
                                   "blocked_domains": ["b.example.org"]})
    assert [r["url"] for r in blocked["results"]] == [
        "https://docs.a.example.org/1", "https://bad.a.example.org/3"]


# -- web_fetch: PDFs -------------------------------------------------------------

def _pdf(text: str) -> bytes:
    """A one-page PDF whose text layer says *text*."""
    stream = f"BT /F1 12 Tf 72 720 Td ({text}) Tj ET".encode()
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >>",
        b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    ]
    out = b"%PDF-1.4\n"
    offsets = []
    for number, body in enumerate(objects, start=1):
        offsets.append(len(out))
        out += f"{number} 0 obj\n".encode() + body + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objects) + 1}\n0000000000 65535 f \n".encode()
    out += b"".join(f"{o:010d} 00000 n \n".encode() for o in offsets)
    out += (f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref}\n%%EOF\n").encode()
    return out


def test_web_fetch_reads_a_pdf(monkeypatch):
    pytest.importorskip("pypdf")
    body = _pdf("The ORCA keyword NRoots sets the number of excited states")
    monkeypatch.setattr(W, "_check_url", lambda url: None)
    monkeypatch.setattr(W, "_fetch_bytes", lambda url, t, **k: (body, "application/pdf"))
    out = W.web_fetch("https://example.org/si.pdf")
    assert out["status"] == "ok" and out["pdf"] is True
    assert "NRoots" in out["text"] and "[page 1]" in out["text"]


def test_a_pdf_without_the_reader_says_how_to_get_it(monkeypatch):
    import builtins
    real = builtins.__import__

    def no_pypdf(name, *a, **k):
        if name == "pypdf":
            raise ImportError("no pypdf")
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", no_pypdf)
    text, error = page_text.pdf_text(b"%PDF-1.4 ...")
    assert not text and "pypdf" in error and "pip install" in error


def _pdf_of_pages(pages) -> bytes:
    """A PDF with one page per entry of *pages*; an entry lists
    ``(content stream, times the page names it)``, each stream FlateDecoded."""
    import zlib
    objects = [b"<< /Type /Catalog /Pages 2 0 R >>", b"",
               b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>"]
    kids = []
    for contents in pages:
        refs = []
        for data, times in contents:
            body = zlib.compress(data, 9)
            objects.append(b"<< /Length %d /Filter /FlateDecode >>\nstream\n" % len(body)
                           + body + b"\nendstream")
            refs += [f"{len(objects)} 0 R"] * times
        objects.append(("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
                        f"/Contents [{' '.join(refs)}] "
                        "/Resources << /Font << /F1 3 0 R >> >> >>").encode())
        kids.append(f"{len(objects)} 0 R")
    objects[1] = f"<< /Type /Pages /Kids [{' '.join(kids)}] /Count {len(kids)} >>".encode()
    out = b"%PDF-1.4\n"
    offsets = []
    for number, body in enumerate(objects, start=1):
        offsets.append(len(out))
        out += f"{number} 0 obj\n".encode() + body + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objects) + 1}\n0000000000 65535 f \n".encode()
    out += b"".join(f"{o:010d} 00000 n \n".encode() for o in offsets)
    out += (f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref}\n%%EOF\n").encode()
    return out


def test_a_hostile_pdf_is_stopped_by_its_limits_and_keeps_the_pages_read(monkeypatch):
    """Page 2 names one compressed stream ten times: 3 KB that cost pypdf
    about 12 s of CPU and 300 MB when read in-process. The limits here are
    lowered so the test is quick; they are the same mechanism.

    Runs on every machine: where the child gets a CPU limit (Linux) that
    limit stops it, elsewhere the wall time does, and either way the page
    read before the stop is kept. That the CPU and memory limits are the
    ones set is pinned without the host by the test after this one."""
    pytest.importorskip("pypdf")
    import time
    heavy = b"BT /F1 12 Tf 72 720 Td (x) Tj ET\n" * 20_000
    body = _pdf_of_pages([[(b"BT /F1 12 Tf 72 720 Td (the first page) Tj ET", 1)],
                          [(heavy, 10)]])
    assert len(body) < 10_000
    monkeypatch.setattr(page_text, "PDF_MAX_CPU_S", 1)
    monkeypatch.setattr(page_text, "PDF_MAX_MEMORY_MB", 200)
    monkeypatch.setattr(page_text, "PDF_MAX_WALL_S", 3.0)
    started = time.monotonic()
    text, error = page_text.pdf_text(body)
    took = time.monotonic() - started
    assert took < 8, took
    assert not error
    assert "[page 1]\nthe first page" in text
    assert "read 1 of 2 pages; the rest is too expensive to read" in text


def test_the_pdf_child_gets_the_cpu_and_memory_limits(monkeypatch):
    """The limits reach the child as stated, through a stand-in for
    ``resource`` -- so the check runs on every machine, prlimit or not.

    Re-pinned for wsearch2: the setter reports whether the limits went on,
    because a parser child that cannot be limited is now REFUSED instead of
    run unbounded (the old contract, "the wall time is the only limit", is
    what this package replaced; the refusal is pinned by
    tests/test_the_parser_child_fails_closed_without_limits.py)."""
    import types
    calls = []
    fake = types.SimpleNamespace(
        RLIMIT_CPU="cpu", RLIMIT_AS="as",
        prlimit=lambda pid, which, limits: calls.append((pid, which, limits)))
    monkeypatch.setitem(sys.modules, "resource", fake)
    assert page_text._limits_set(4242, 7, 200) is True
    memory = 200 * 1024 * 1024
    assert calls == [(4242, "cpu", (7, 7)), (4242, "as", (memory, memory))]
    # Without prlimit the setter says so -- the caller's signal to refuse the
    # parse, not to start the child unbounded.
    monkeypatch.setitem(sys.modules, "resource", types.SimpleNamespace())
    assert page_text._limits_set(4242, 7, 200) is False


def test_a_pdf_too_expensive_from_its_first_page_says_so(monkeypatch):
    pytest.importorskip("pypdf")
    body = _pdf_of_pages([[(b"BT /F1 12 Tf 72 720 Td (x) Tj ET\n" * 20_000, 10)]])
    monkeypatch.setattr(page_text, "PDF_MAX_WALL_S", 0.5)  # the wall time alone
    text, error = page_text.pdf_text(body)
    assert not text and "too expensive to read" in error


# -- what leaves for the scholarly indexes and the engines ----------------------

class _Index:
    def __init__(self, asked):
        self.asked = asked

    def search(self, query, max_results=10, timeout_s=10):
        self.asked.append(query)
        return [{"title": "A paper", "url": "https://arxiv.org/abs/1", "year": 2024}]


def _spy_indexes(monkeypatch) -> list:
    from delfin.agent import scholarly_sources
    asked: list = []
    monkeypatch.setattr(scholarly_sources, "SOURCES",
                        {"europe_pmc": _Index(asked), "arxiv": _Index(asked)})
    return asked


def test_a_deep_search_asks_the_indexes_only_the_public_words(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch, deep=True)
    _tavily(monkeypatch, [{"title": "t", "url": "https://x.org/", "content": "c"}])
    asked = _spy_indexes(monkeypatch)
    out = W.web_search("B3LYP energy for sample DX-4471 in /home/alice/secret/run.out")
    assert asked and out["deep"] is True
    for query in asked:
        assert "DX-4471" not in query and "/home/alice" not in query
        assert "B3LYP" in query


def test_a_deep_search_with_nothing_public_asks_no_index(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch, deep=True)
    sent = _tavily(monkeypatch, [])
    asked = _spy_indexes(monkeypatch)
    out = W.web_search("/home/alice/projects/secret_batch_DX-4471/run.out")
    assert sent == [] and asked == []
    assert out["results"] == [] and "nothing public" in out["error"]


def test_a_deep_search_asks_no_index_when_the_redaction_failed(monkeypatch):
    from delfin.agent import search_sources

    def broken(query):
        raise search_sources.RedactionFailed("identity pass failed")
    monkeypatch.setattr(search_sources, "public_query", broken)
    _choose(monkeypatch, deep=True)
    asked = _spy_indexes(monkeypatch)
    search = B.with_options(lambda query, **kwargs: {"query": query, "results": []})
    out = search("B3LYP energy")
    assert asked == [] and out["results"] == []


def test_google_is_asked_with_its_key_in_a_header_not_in_the_url(monkeypatch):
    key = "google-key-held-by-delfin-0123456"
    monkeypatch.setattr(W, "_known_secret_values", lambda: [key])
    _creds(monkeypatch, GOOGLE_CSE_API_KEY=key, GOOGLE_CSE_CX="cx-1")
    seen = {}

    def fake_fetch(url, timeout_s, want_status=False, headers=None):
        seen["url"], seen["headers"] = url, headers
        return (json.dumps({"items": [{"title": "t", "link": "https://x.org/",
                                       "snippet": "s"}]}).encode(), "application/json")
    monkeypatch.setattr(W, "_fetch_bytes", fake_fetch)
    monkeypatch.setattr(W.socket, "getaddrinfo",
                        lambda *a, **k: [(2, 1, 6, "", ("142.250.0.1", 0))])
    hits = B.google_cse_search("ORCA TDDFT", 5, 5)
    assert [h["url"] for h in hits] == ["https://x.org/"]
    assert key not in seen["url"] and seen["headers"]["X-Goog-Api-Key"] == key


@pytest.mark.parametrize("address", ["http://localhost:8888", "http://192.168.1.20",
                                     "http://127.0.0.1:8080/"])
def test_a_searxng_address_no_search_can_reach_is_refused_when_saved(tmp_path, address):
    with pytest.raises(ValueError, match="cannot reach"):
        B.save(searxng_url=address)
    assert B.settings()["searxng_url"] == ""


@pytest.mark.parametrize("url", [
    "https://example.org/redirect?to=//evil.example/x",
    "https://example.org/redirect?to=%2F%2Fevil.example%2Fx",
    "https://example.org/r#//evil.example",
    "https://example.org/redirect?to=https:/evil.example/x",
    "https://example.org/redirect?to=https:evil.example",
    "https://example.org/redirect?to=%09//evil.example",
    "https://example.org/redirect?to=%20%0a//evil.example",
    "https://example.org/redirect?to=HTTPS:%2Fevil.example",
])
def test_a_scheme_relative_target_is_a_host_the_lists_see(url):
    assert not B.passes(url, include=("example.org",))
    assert not B.passes(url, exclude=("evil.example",))


def test_a_redirect_to_another_host_carries_no_key(monkeypatch):
    import urllib.request
    monkeypatch.setattr(W, "_check_url", lambda url: None)
    handler = W._GuardedRedirectHandler()
    req = urllib.request.Request("https://api.search.example/q", headers={
        "User-Agent": "DELFIN", "Accept": "application/json",
        "X-Subscription-Token": "k1", "Authorization": "Bearer k2",
        "X-Goog-Api-Key": "k3"})
    same = handler.redirect_request(req, None, 302, "Found", {}, "https://api.search.example/r")
    assert same.headers.get("Authorization") == "Bearer k2"
    other = handler.redirect_request(req, None, 302, "Found", {}, "https://example.org/r")
    assert {k.lower() for k in other.headers} == {"user-agent", "accept"}
    plain = handler.redirect_request(req, None, 302, "Found", {}, "http://api.search.example/r")
    assert {k.lower() for k in plain.headers} == {"user-agent", "accept"}


# -- the Settings tab ---------------------------------------------------------

def test_the_settings_choice_is_stored_and_read_back(monkeypatch, tmp_path):
    monkeypatch.setattr(W, "_check_url", lambda url: None)
    assert B.settings() == {"backend": "auto", "searxng_url": "", "ddgs": False,
                            "deep": False}
    B.save(backend="searxng", searxng_url="https://searx.example.org/", ddgs=True,
           deep=True)
    assert B.settings() == {"backend": "searxng",
                            "searxng_url": "https://searx.example.org", "ddgs": True,
                            "deep": True}
    stored = json.loads((tmp_path / ".delfin_settings.json").read_text())
    assert stored["agent"]["web_search_backend"] == "searxng"
    with pytest.raises(ValueError):
        B.save(searxng_url="file:///etc/passwd")
    with pytest.raises(ValueError):
        B.save(backend="altavista")


def test_the_settings_tab_has_the_section_and_a_stored_key_leaves_no_trace(monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import web_search_access as S
    stored = {}
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "set_credential",
                        lambda name, value: stored.__setitem__(name, value))
    monkeypatch.setattr(S, "_key_stored",
                        lambda engine: B.KEY_NAMES.get(engine, engine) in stored)
    box = S.build()
    fields = [w for row in box.children if hasattr(row, "children")
              for w in row.children if type(w).__name__ == "Password"]
    buttons = [w for row in box.children if hasattr(row, "children")
               for w in row.children if type(w).__name__ == "Button"
               and w.description == "Store Tavily key"]
    fields[0].value = "tvly-secret-123"
    buttons[0].click()
    assert stored == {"TAVILY_API_KEY": "tvly-secret-123"}
    assert fields[0].value == ""
    status = box.children[-1].value
    assert "tvly-secret-123" not in status and "Tavily key stored" in status


def test_every_engine_in_the_dropdown_can_be_set_up_in_the_section(monkeypatch):
    """Google is offered, so its key and engine ID can be stored here too."""
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import web_search_access as S
    stored = {}
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "set_credential",
                        lambda name, value: stored.__setitem__(name, value))
    monkeypatch.setattr(S, "_key_stored", lambda engine: False)
    box = S.build()
    rows = {row.children[1].description: row.children[0] for row in box.children
            if hasattr(row, "children") and len(row.children) == 3
            and type(row.children[0]).__name__ == "Password"}
    for button, value in (("Store Google key", "g-key-0123456789"),
                          ("Store Google engine ID", "0123:abcd")):
        rows[button].value = value
        [w for row in box.children if hasattr(row, "children") for w in row.children
         if getattr(w, "description", "") == button][0].click()
    assert stored == {"GOOGLE_CSE_API_KEY": "g-key-0123456789",
                      "GOOGLE_CSE_CX": "0123:abcd"}


def test_the_section_is_in_the_settings_tab():
    import inspect
    from delfin.dashboard import tab_settings
    src = inspect.getsource(tab_settings)
    assert "_optional_section('web_search_access'" in src
    assert "'Web search'" in src
