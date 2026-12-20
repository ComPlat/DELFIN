"""A fetched HTML page arrives as its article, not as the whole page.

The fixture (``tests/fixtures/web_page_news_layout.html``) is a hand-written
news/blog layout with the shapes every fetch meets: cookie banner, top nav,
"Read next" sidebar, advert, footer of legal and promo links, and a real
article in the middle. On the base, ``web_fetch`` returned the tag-stripped
whole page: the model read "Subscribe to the newsletter" and "We use cookies"
beside the answer, and a question the page answered arrived wrapped in noise.

wsearch2 item 1: HTML is reduced to its main text (trafilatura in the limited
child, the built-in density reader under it), falling back to the plain
extractor when no article is found. These tests drive the product's
``web_fetch`` entry point with the network stubbed at ``_fetch_bytes`` (the
same seam the section-anchor suite uses); nothing is fetched, and every test
here runs on a machine WITHOUT trafilatura installed -- the density tier
answers -- so no test skips and none passes vacuously.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import web_tools as w

_FIXTURE = (Path(__file__).resolve().parent / "fixtures"
            / "web_page_news_layout.html")
_HTML = "text/html; charset=utf-8"

_NAV = ["We use cookies", "Subscribe to the newsletter", "Sign in",
        "Privacy policy", "Advertise with us", "Contact the editors",
        "40% off compute credits", "join the Discord", "Read next"]
_ARTICLE = ["NEVPT2 replaces the zeroth-order Hamiltonian",
            "the IPEA shift controls the dynamic correlation",
            "state-averaged NEVPT2 with a def2-TZVPP basis"]


@pytest.fixture
def _page(monkeypatch):
    """web_fetch over the fixture page: the seam is ``_fetch_bytes``."""
    body = _FIXTURE.read_bytes()
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setattr(w, "_fetch_bytes",
                        lambda url, timeout_s, *a, **k: (body, _HTML))
    return body


def _fetch(url="https://news.example/nevpt2"):
    return w.web_fetch(url)


def test_the_navigation_cookie_banner_and_footer_are_gone(_page):
    """The acceptance: navigation drops out, the article stays.

    Red on the base: ``web_fetch`` ran ``_html_to_text`` over the whole
    page and kept every word of chrome -- "We use cookies" and
    "Subscribe to the newsletter" arrived in the text beside the article.
    """
    out = _fetch()
    assert out["status"] == "ok", out
    for chrome in _NAV:
        assert chrome not in out["text"], chrome
    for line in _ARTICLE:
        assert " ".join(line.split()) in " ".join(out["text"].split()), line


def test_a_whole_page_is_read_through_the_main_text_reader(_page, monkeypatch):
    """The PRODUCT wiring, on every machine: a whole-page HTML fetch asks
    ``page_text.main_text`` for the article and returns what it gives.

    Red on the base: ``page_text`` has no ``main_text`` and ``web_fetch``
    never calls it. The extractor's own behaviour is pinned by the suite
    above; this pins the call, so a web_fetch that stopped asking the
    reader is caught even where the reader answers differently.
    """
    monkeypatch.setattr(w._page_text, "main_text",
                        lambda body: "ARTICLE-MARKER-4c8e")
    out = _fetch()
    assert out["status"] == "ok", out
    assert out["text"].strip() == "ARTICLE-MARKER-4c8e"


def test_a_pages_script_and_style_never_arrive_as_prose(_page):
    """The trust boundary holds through the new tier: what a page RUNS is
    not what the page SAYS."""
    out = _fetch()
    assert "SCRIPT-LEAK-9f2c" not in out["text"]
    assert "STYLE-LEAK-77aa" not in out["text"]


def test_a_page_without_an_article_reads_exactly_as_before(monkeypatch):
    """The fallback is the OLD extractor, unchanged: a page with no article
    (no long paragraph at all) keeps the whole-page text of the base --
    the new tier must never be worse than what web_fetch used to return."""
    body = ("<html><body><p>short line</p><p>another short line</p>"
            "<nav>Home</nav></body></html>").encode()
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setattr(w, "_fetch_bytes",
                        lambda url, timeout_s, *a, **k: (body, _HTML))
    out = w.web_fetch("https://bare.example/")
    assert out["status"] == "ok", out
    assert "short line" in out["text"] and "Home" in out["text"]


def test_the_section_anchor_path_still_uses_the_plain_extractor(monkeypatch):
    """A fetch of ``page.html#section`` is the caller pinpointing a section:
    the anchor path keeps the plain extractor verbatim (re-extracting the
    section could drop the heading the caller asked for)."""
    body = (b"<html><body><nav>Home Sign in</nav><h2 id='sec'>Target Section"
            b"</h2><p>" + b"x" * 200 + b"</p><footer>Terms Privacy Ads</footer>"
            b"</body></html>")
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setattr(w, "_fetch_bytes",
                        lambda url, timeout_s, *a, **k: (body, _HTML))
    out = w.web_fetch("https://manual.example/page.html#sec")
    assert out["status"] == "ok", out
    assert out.get("section") is True
    assert "Target Section" in out["text"]


def test_the_page_stays_within_the_fetch_char_budget(_page, monkeypatch):
    """The 50,000-character cap of web_fetch is untouched by the new tier."""
    monkeypatch.setattr(w._page_text, "TEXT_CHARS", 400)
    out = _fetch()
    assert out["truncated"] is True
    assert len(out["text"]) <= 400
