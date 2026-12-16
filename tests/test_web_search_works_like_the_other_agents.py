"""DELFIN searches the web the way other agents do (asked 2026-12-16:
"delfin muss perfekt googlen können").

Hermes Agent and OpenClaw take a chain of search backends -- Tavily, Brave,
SearXNG, the keyless DDGS -- and the first one that is set up answers;
Claude Code's search takes allowed / blocked domains, and its fetch takes a
question and returns what answers it. These tests hold DELFIN to that:

* the engine order of ``auto``, a named engine, and the built-in reader;
* Tavily is asked with its key in the header and the person's domains;
* allowed / blocked domains and ``mode="extended"`` reach the result, and a
  filtered search does not answer an unfiltered one from the cache;
* DDGS runs only when the person switched the metasearch on (an installed
  package is not consent -- ``search_sources.metasearch_enabled``);
* ``web_fetch`` reads a PDF and, with a question, returns the passage that
  answers it instead of the page's head;
* the Settings tab has the section, and a stored key leaves no trace in it.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import page_text
from delfin.agent import search_backends as B
from delfin.agent import web_tools as W


@pytest.fixture(autouse=True)
def _clean(monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("DELFIN_WEB_METASEARCH", raising=False)
    W._QUERY_CACHE.clear()
    yield
    W._QUERY_CACHE.clear()


def _creds(monkeypatch, **values):
    monkeypatch.setattr(W, "_credential", lambda name: values.get(name, ""))


def _choose(monkeypatch, backend="auto", searxng_url="", ddgs=False):
    monkeypatch.setattr(B, "settings", lambda: {
        "backend": backend, "searxng_url": searxng_url, "ddgs": ddgs})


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


def test_domains_and_extended_mode_reach_the_engine_and_the_result(monkeypatch):
    _creds(monkeypatch, TAVILY_API_KEY="tvly-x")
    _choose(monkeypatch)
    sent = _tavily(monkeypatch, [
        {"title": "a", "url": "https://www.faccts.de/docs/a", "content": "x"},
        {"title": "b", "url": "https://forum.example.org/b", "content": "y"}])
    monkeypatch.setattr(B, "scholarly_hits", lambda q, m, t: [
        {"title": "A paper", "url": "https://doi.org/10.1/x", "snippet": "2024", "index": "arxiv"}])
    out = W.web_search("ORCA TDDFT", allowed_domains=["https://www.faccts.de/x"],
                       blocked_domains="forum.example.org", mode="extended")
    payload = sent[0]["payload"]
    assert payload["include_domains"] == ["faccts.de"]
    assert payload["exclude_domains"] == ["forum.example.org"]
    assert payload["search_depth"] == "advanced"
    urls = [r["url"] for r in out["results"]]
    assert "https://forum.example.org/b" not in urls
    assert "https://doi.org/10.1/x" in urls
    assert out["mode"] == "extended"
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


# -- web_fetch: PDFs and a question ------------------------------------------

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


def test_a_question_keeps_the_passage_that_answers_it(monkeypatch):
    filler = "".join(f"<p>Chapter {i}: geometry optimisation details and convergence "
                     f"thresholds of section {i}.</p>" for i in range(600))
    page = ("<html><body>" + filler
            + "<p>The NRoots keyword in the TDDFT block sets how many excited "
              "states are computed.</p>" + filler + "</body></html>").encode()
    monkeypatch.setattr(W, "_check_url", lambda url: None)
    monkeypatch.setattr(W, "_fetch_bytes", lambda url, t, **k: (page, "text/html"))
    whole = W.web_fetch("https://example.org/manual")
    asked = W.web_fetch("https://example.org/manual",
                        question="how many excited states does NRoots TDDFT compute")
    assert "NRoots keyword" not in whole["text"][:5000]
    assert "NRoots keyword in the TDDFT block" in asked["text"]
    assert len(asked["text"]) <= page_text.FOCUS_CHARS
    assert asked["focus"]["matched"] is True


# -- the Settings tab ---------------------------------------------------------

def test_the_settings_choice_is_stored_and_read_back(monkeypatch, tmp_path):
    assert B.settings() == {"backend": "auto", "searxng_url": "", "ddgs": False}
    B.save(backend="searxng", searxng_url="https://searx.example.org/", ddgs=True)
    assert B.settings() == {"backend": "searxng",
                            "searxng_url": "https://searx.example.org", "ddgs": True}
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
    monkeypatch.setattr(S, "_key_stored", lambda engine: B.KEY_NAMES[engine] in stored)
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


def test_the_section_is_in_the_settings_tab():
    import inspect
    from delfin.dashboard import tab_settings
    src = inspect.getsource(tab_settings)
    assert "_optional_section('web_search_access'" in src
    assert "'Web search'" in src
