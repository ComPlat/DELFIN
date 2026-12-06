"""A section link's slug is what the page carries, not a regex escape.

Measured 2026-12-05 through ``web_fetch`` against a page shaped like a Sphinx
manual: ``#tddft-and-related-methods``, ``#keyword-list`` and ``#sec.2`` all
came back ``section=False``, i.e. the whole page, while the purely
alphanumeric ``#id57`` worked. ``_section_start`` put ``re.escape(fragment)``
into a plain ``str.find``, so it searched for ``keyword\\-list`` and
``sec\\.2`` -- strings no page contains. Sphinx ids are mostly such slugs, so
on the real manual nearly every section link was decoration.

``web_fetch`` is the tool the model calls, so each test drives it against a
recorded body. The negative case is here too: an anchor the page does not
carry must stay ``False`` and read the whole page, with ``id57`` not matching
``id="id570"``.
"""

from __future__ import annotations

import pytest

from delfin.agent import web_tools as w

_HTML = "text/html; charset=utf-8"

#: Filler of the shape and size of a manual page above its first section:
#: 120,000 characters, so a section is well past the 50,000-character bound and
#: "the whole page came back" is visible in the text.
_ABOVE = ("<html><body><nav><h1>Manual</h1>"
          + ("<a href='#top'>Contents</a> " * 3000) + "</nav><p>"
          + ("Preface prose about this manual. " * 3000) + "</p>")

#: The four anchors a Sphinx / just-the-docs page actually writes: a plain
#: ``id``, a hyphenated slug, a slug on a ``<section>`` element (rather than on
#: a heading), and a dotted id. Each carries a word no other section has.
_BELOW = (
    "<h2 id='keyword-list'>Keyword list</h2><p>nroots maxdim</p>"
    "<h2 id='id57'>x57</h2><p>triplets</p>"
    "<h2 id='id570'>x570</h2><p>decoy</p>"
    "<section id='tddft-and-related-methods'><h2>TDDFT</h2>"
    "<p>soctddft</p></section>"
    "<h2 id='sec.2'>Dotted</h2><p>ghost</p></body></html>"
)

_PAGE = (_ABOVE + _BELOW).encode("utf-8")


@pytest.fixture(autouse=True)
def _public_addresses(monkeypatch):
    """Resolve every host to a public address, as these pages have.

    ``_check_url`` resolves each host before fetching, and a machine with no
    DNS would otherwise answer "DNS lookup failed" and the test would measure
    the host, not the code.
    """
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", port or 443))])


def _serve(body: bytes = _PAGE):
    asked: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        asked.append(url)
        return (body, _HTML)
    return fetch


_BASE = "https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/tddft.html"


@pytest.mark.parametrize("fragment, own_word", [
    ("keyword-list", "nroots"),                       # a hyphenated slug
    ("sec.2", "ghost"),                               # a dotted id
    ("tddft-and-related-methods", "soctddft"),        # an id on <section>
])
def test_a_slug_anchor_finds_its_section(monkeypatch, fragment, own_word):
    """RED on the base: all three came back ``section=False`` (whole page).

    The escaping is the cause and only slugs expose it: ``id57`` contains no
    character ``re.escape`` changes, so the plain case passed while every real
    Sphinx heading did not.
    """
    monkeypatch.setattr(w, "_fetch_bytes", _serve())

    out = w.web_fetch(_BASE + "#" + fragment)

    assert out["status"] == "ok", out
    assert out["section"] is True, out
    assert own_word in out["text"], out["text"][:300]
    # The section is at the TOP of what came back, not at character 100,000.
    assert out["text"].index(own_word) < 2_000, out["text"].index(own_word)
    assert "Preface prose" not in out["text"]


def test_a_slug_anchor_cuts_at_its_own_section_and_not_an_earlier_one(monkeypatch):
    """The page is read FROM the named section, not from the first match.

    ``tddft-and-related-methods`` sits after ``keyword-list`` on the page; a
    search that matched loosely would return the earlier section's words.
    """
    monkeypatch.setattr(w, "_fetch_bytes", _serve())

    out = w.web_fetch(_BASE + "#tddft-and-related-methods")

    assert out["section"] is True, out
    assert "nroots" not in out["text"], out["text"][:300]
    assert "soctddft" in out["text"]


def test_an_anchor_the_page_does_not_carry_still_reads_the_page(monkeypatch):
    """The negative case: ``False`` and the whole page, as before.

    A stale or guessed link must not yield an empty answer, and the prefix
    rule must survive the change: ``id57`` is a prefix of ``id570``, so
    ``#id5700`` matches neither and falls back to the whole page.
    """
    monkeypatch.setattr(w, "_fetch_bytes", _serve())

    out = w.web_fetch(_BASE + "#missing-anchor")

    assert out["status"] == "ok", out
    assert out["section"] is False, out
    assert "Preface prose" in out["text"]


def test_a_plain_alphanumeric_anchor_still_works(monkeypatch):
    """The control, green before and after: ``#id57`` was found on the base.

    It must keep working, and it must keep NOT matching ``id="id570"``.
    """
    monkeypatch.setattr(w, "_fetch_bytes", _serve())

    out = w.web_fetch(_BASE + "#id57")

    assert out["section"] is True, out
    assert "triplets" in out["text"]
    assert "decoy" in out["text"], "id57's section runs on to the next heading"
    assert "nroots" not in out["text"]
