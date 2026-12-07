"""A local documentation hit names a relative file, and an anchor is an id.

Two leaks measured 2026-12-06 on main:

* ``local_docs_search`` returned ``file:///home/<account>/.../docs/
  USER_MANUAL.md#resource-settings``. The hit is handed to the MODEL as a tool
  result, so every DELFIN question about its own documentation published the
  home directory and the account name of whoever ran it. A path relative to
  the checkout says the same thing to a person and to ``read_file``, and names
  nobody.

* ``_section_start`` looked for the literal ``id="{frag}"``, which is also the
  tail of ``data-id="{frag}"``. On a page that repeats a slug on a wrapper
  element -- just-the-docs and Sphinx pages do -- the section was cut at the
  WRAPPER, so ``web_fetch`` of a section link returned the page above the
  section the link named.

RED on the base: the first test fails on the absolute path, the second on the
``data-id`` decoy. Both are green after.
"""

from __future__ import annotations

import re

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w


# -- 1. a local hit publishes no home directory and no account name -----------

def test_a_local_hit_names_a_path_relative_to_the_checkout():
    """RED on the base: the URL began ``file:///home/<account>/``."""
    hits = ss.local_docs_search("CONTROL key for the number of cores")
    assert hits, "the local checkout documents this"
    for hit in hits:
        url = str(hit["url"])
        assert not url.startswith("file://"), url
        assert "/home/" not in url and "~" not in url, url
        assert url.startswith("docs:delfin/"), url


def test_no_local_hit_carries_the_checkout_path_anywhere():
    """The whole hit -- title and snippet as well -- is what the model reads."""
    root = ss._repo_root()
    assert root, "these tests run from a checkout"
    hits = ss.local_docs_search("OCCUPIER CONTROL key", 5)
    assert hits, "the local checkout documents this"
    joined = " ".join(f"{h.get('title')} {h.get('url')} {h.get('snippet')}"
                      for h in hits)
    assert root not in joined, joined
    assert "/home/" not in joined, joined


def test_a_local_hit_still_names_the_file_and_the_heading():
    """Relative, but not less useful: the file and the section anchor stay, so
    the model can still cite and read the right place."""
    hits = ss.local_docs_search("CONTROL key for the number of cores")
    assert hits
    url = str(hits[0]["url"])
    assert re.match(r"^docs:delfin/[A-Za-z_]+\.md#[-a-z0-9]+$", url), url


# -- 2. an id attribute is matched as an attribute, not as a suffix -----------

_DECOY_PAGE = (
    "<html><body>"
    "<div data-id='keyword-list'>DECOY decoyword</div>"
    "<h2 id='keyword-list'>Keyword list</h2><p>nroots maxdim</p>"
    "</body></html>"
)


def test_a_data_id_does_not_stand_in_for_the_id():
    """RED on the base: the cut landed on the ``data-id`` div, so the text
    began with the decoy instead of the section the link names."""
    text, found = w._from_section(_DECOY_PAGE.encode(), "keyword-list")
    assert found is True
    body = text.decode()
    assert "nroots" in body, body
    assert "DECOY" not in body, body


def test_the_section_starts_at_the_real_heading():
    """``_section_start`` is the decision; the cut above is its consequence."""
    at = w._section_start(_DECOY_PAGE, "keyword-list")
    assert at != -1
    assert _DECOY_PAGE[at:].startswith("id='keyword-list'"), _DECOY_PAGE[at:at + 40]


@pytest.mark.parametrize("attribute, matched", [
    ("id='keyword-list'", True),                    # the attribute itself
    ("class='x' id='keyword-list'", True),          # a later attribute
    ("data-id='keyword-list'", False),              # a decoy, same slug
    ("my-id='keyword-list'", False),                # another attribute ending in id
    ("data-name='keyword-list'", False),            # the name= form likewise
])
def test_the_anchor_boundary_is_an_attribute_boundary(attribute, matched):
    """Each page carries exactly one attribute, so the answer is about the
    boundary and not about which of two attributes comes first."""
    page = f"<h2 {attribute}>Keyword list</h2>"
    assert (w._section_start(page, "keyword-list") != -1) is matched, page


def test_a_decoy_before_the_real_id_does_not_hide_it():
    """The case that a plain ``find`` cannot see: a decoy attribute comes
    first, and the real anchor is further down the page."""
    page = ("<div data-id='keyword-list'>DECOY</div>"
            "<h2 id='keyword-list'>Keyword list</h2>")
    at = w._section_start(page, "keyword-list")
    assert at != -1
    assert page[at:].startswith("id='keyword-list'"), page[at:at + 40]


def test_a_leading_slug_still_finds_its_section():
    """The boundary must not break the anchors that worked: a plain id, a
    hyphenated slug, a dotted id, and an id on a <section> element."""
    page = ("<html><body><p>Preface</p>"
            "<section id='tddft-and-related-methods'><h2>TDDFT</h2></section>"
            "<h2 id='sec.2'>Dotted</h2><p>ghost</p>"
            "<h2 id='id57'>x57</h2><p>triplets</p></body></html>")
    for frag in ("tddft-and-related-methods", "sec.2", "id57"):
        assert w._section_start(page, frag) != -1, frag
