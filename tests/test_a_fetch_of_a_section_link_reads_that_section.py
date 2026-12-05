"""A documentation link names a section, and the section is what gets read.

Measured 2026-12-05: the ORCA manual's TD-DFT page is 111,588 characters of
text, the ``%tddft`` keyword table sits at character 107,946, and a search hit
links it as ``tddft.html#id57``. ``web_fetch`` dropped the anchor and returned
the first 50,000 characters, so the answer to "which keywords does %tddft
take" was the page's opening prose and none of its table.

These tests drive ``web_fetch`` (the tool the model calls) against a page
shaped like that one, with the network replaced by a recorded body.
"""

from __future__ import annotations

from delfin.agent import web_tools as w

import pytest

_HTML = "text/html; charset=utf-8"


@pytest.fixture(autouse=True)
def _public_addresses(monkeypatch):
    """Resolve every host to a public address, as these pages have.

    ``_check_url`` resolves each host before fetching, and a machine with no
    DNS (the sandbox a test may run in, and a cluster login node behind a
    firewall) would otherwise answer "DNS lookup failed" and the test would
    measure the host, not the code.
    """
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", port or 443))])


#: Filler of the size and shape of a manual page above the section: prose,
#: links and the table of contents. 120,000 characters, so the section is
#: well past the 50,000-character bound the tool applies to its text.
_ABOVE_THE_SECTION = (
    "<!DOCTYPE html><html><head><title>The ORCA manual</title>"
    "<script>var x = 'the keyword table is not here';</script></head><body>"
    "<nav><h1>ORCA 6.1 manual</h1>" + ("<a href='#top'>Contents</a> " * 3000)
    + "</nav><p>" + ("Preface prose about this manual and its conventions. " * 2000)
    + "</p>"
)

_BELOW_THE_SECTION = (
    "<h2 id='id57'>%tddft block<em>Keywords</em></h2>"
    "<table class='docutils'><tr><td>nroots</td><td>Number of roots</td></tr>"
    "<tr><td>iroot</td><td>The root to follow</td></tr>"
    "<tr><td>triplets</td><td>Include triplet states</td></tr></table>"
    "<p>Use <b>%tddft</b> to request excited states.</p>"
    "</body></html>"
)

_PAGE = (_ABOVE_THE_SECTION + _BELOW_THE_SECTION).encode("utf-8")


def _serve(body: bytes = _PAGE, ctype: str = _HTML):
    """A ``_fetch_bytes`` double that records each URL it was asked for."""
    asked: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        asked.append(url)
        if want_status:
            return body, ctype, 200
        return body, ctype
    return fetch, asked


def test_the_section_a_link_names_is_the_text_that_comes_back(monkeypatch):
    fetch, asked = _serve()
    monkeypatch.setattr(w, "_fetch_bytes", fetch)

    out = w.web_fetch("https://www.faccts.de/docs/orca/6.1/manual/"
                      "contents/spectroscopyproperties/tddft.html#id57")

    assert out["status"] == "ok", out
    assert out["section"] is True, out
    # The section's own table is in the text...
    assert "nroots" in out["text"] and "triplets" in out["text"], out["text"][:400]
    # ...and it is not at the far end of 110,000 characters of preface.
    assert out["text"].index("nroots") < 2_000, out["text"].index("nroots")
    assert "Preface prose" not in out["text"]
    # The section heading survives, so the answer can say where it came from.
    assert "%tddft block" in out["text"]
    # Bounded exactly as before: the 50,000-character bound still applies.
    assert len(out["text"]) <= 50_000
    # The section comes out of the ONE response that was fetched: the anchor
    # is applied to the body, not chased with a second request.
    assert len(asked) == 1, asked


def test_a_link_without_an_anchor_reads_the_whole_page_as_before(monkeypatch):
    """The control: the same page without an anchor is unchanged.

    This is the case that passed before the change and must keep passing --
    it shows the new behaviour is the anchor and not a new truncation rule.
    """
    fetch, _ = _serve()
    monkeypatch.setattr(w, "_fetch_bytes", fetch)

    out = w.web_fetch("https://www.faccts.de/docs/orca/6.1/manual/"
                      "contents/spectroscopyproperties/tddft.html")

    assert out["status"] == "ok", out
    assert "section" not in out
    assert "Preface prose" in out["text"]
    assert "nroots" not in out["text"], "the section is past the 50,000 bound"
    assert out["truncated"] is True


def test_an_anchor_the_page_does_not_carry_says_so_and_reads_the_page(monkeypatch):
    """A stale or guessed anchor must not return an empty page.

    ``section: False`` is what tells the model the link's section was not
    found, instead of it believing the page starts with a heading.
    """
    fetch, _ = _serve()
    monkeypatch.setattr(w, "_fetch_bytes", fetch)

    out = w.web_fetch("https://www.faccts.de/docs/orca/6.1/manual/"
                      "contents/spectroscopyproperties/tddft.html#id570")

    assert out["status"] == "ok", out
    assert out["section"] is False, out
    assert "Preface prose" in out["text"]
    # ``id57`` is a prefix of ``id570``; the section must not be taken for it.
    assert "nroots" not in out["text"]


def test_a_section_near_the_top_still_returns_that_section(monkeypatch):
    """A short page whose section is early: the cut happens, nothing is lost."""
    page = ("<html><body><p id='intro'>Intro text.</p>"
            "<h2 id='method'>The method</h2><p>The B3LYP functional.</p>"
            "</body></html>").encode()
    fetch, _ = _serve(page)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)

    out = w.web_fetch("https://xtb-docs.readthedocs.io/en/latest/method.html#method")

    assert out["section"] is True, out
    assert "B3LYP" in out["text"]
    assert "Intro text" not in out["text"]
    assert out["truncated"] is False


def test_a_percent_encoded_anchor_is_matched_unencoded(monkeypatch):
    """``#caf%C3%A9`` names ``id="café"``; the fragment arrives encoded."""
    page = ("<html><body><p>Above.</p><h2 id='café'>Café</h2>"
            "<p>Section text.</p></body></html>").encode("utf-8")
    fetch, _ = _serve(page)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)

    out = w.web_fetch("https://example.org/page.html#caf%C3%A9")

    assert out["section"] is True, out
    assert "Section text" in out["text"]
    assert "Above" not in out["text"]


def test_a_section_fetch_is_still_refused_where_the_url_would_be(monkeypatch):
    """The anchor path adds no way round the address checks: a blocked host
    is refused before anything is fetched, with its fragment or without."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        raise AssertionError("nothing may be fetched: " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_fetch("http://169.254.169.254/latest/meta-data/#id57")
    assert "error" in out
    assert "denied" in out["error"] or "deny-list" in out["error"], out
