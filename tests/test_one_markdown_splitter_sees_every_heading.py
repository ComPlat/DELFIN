"""One Markdown splitter, so a heading the index can cite is one the search can name.

Two readers split Markdown into sections: ``doc_server.indexer`` (what the
search index stores) and ``agent.search_sources`` (what a question about
DELFIN's own docs is answered from). They carried two heading rules:

    indexer   ``^(#{1,4})\\s+(.+)$``   one to FOUR hashes, whitespace needed
    agent     ``line.startswith("#")``  any number of hashes, whitespace not

Measured on the 52 real Markdown files this repository searches (``docs/``,
``README``, ``CHANGELOG``): 815 headings, and the two rules find the same 815,
because 0 of those files carries a fifth-level heading and 0 line begins with
a hash and no space. The corpus therefore cannot see what the rules disagree
about, and nothing told anyone they disagreed. Two ways it bites a document
that is not in that corpus:

* a fifth- or sixth-level heading is folded into the section above it by the
  indexer, so a passage under it can never be cited at its own heading -- the
  section id, the title and the anchor all name the parent;
* a line such as ``#NoSpace`` is a paragraph in Markdown, and the agent's
  search minted a section and a ``file://...#nospace`` anchor out of it.

Both tests below drive a real entry point (``build_index`` and
``local_docs_search``, the two callers), not the private helpers, and both are
RED on the base for the reason their docstring names.
"""
from __future__ import annotations

from pathlib import Path

from delfin.agent import search_sources as ss
from delfin.doc_server.indexer import build_index

#: One document that exercises every place the two rules disagreed.
#: ``## Second`` is the control: both rules already make it a section, so a
#: test that asserts it passes on the base and after the change.
DOC = """# Top

alpha text mentioning widget here

## Second

second body also about widget

##### Deep five

deep body about widget

#NoSpace

quokka body
"""


def _workspace(tmp_path: Path) -> Path:
    """A root shaped like a checkout: ``docs/USER_MANUAL.md`` plus ``literature/``.

    That is the layout both callers read: ``build_index`` takes the
    literature directory and picks up ``<root>/docs/*.md`` beside it, and
    ``local_docs_search(root=...)`` reads the same file by its
    ``DELFIN_DOC_FILES`` name.
    """
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "USER_MANUAL.md").write_text(DOC, encoding="utf-8")
    (tmp_path / "literature").mkdir()
    return tmp_path


def _index_titles(tmp_path: Path) -> list[str]:
    index = build_index(tmp_path / "literature", quiet=True)
    doc = index["documents"]["delfin_USER_MANUAL"]
    return [section["title"] for section in doc["sections"].values()]


def _search_titles(tmp_path: Path, query: str) -> list[str]:
    hits = ss.local_docs_search(query, max_results=10, root=str(tmp_path))
    return [hit["title"].rsplit(" -- ", 1)[-1] for hit in hits]


def test_the_index_sees_a_fifth_level_heading(tmp_path):
    """RED on the base: the indexer's rule stopped at four hashes, so
    ``##### Deep five`` was not a section at all -- its text and its title
    were folded into ``## Second``, and a passage under it could only ever be
    cited at the parent heading."""
    titles = _index_titles(_workspace(tmp_path))
    assert "Deep five" in titles, (
        "a fifth-level heading is a section of the document it is written in; "
        f"the index holds {titles!r}")
    assert titles == ["Top", "Second", "Deep five"], titles


def test_the_doc_search_does_not_mint_a_section_from_a_hash_without_a_space(tmp_path):
    """RED on the base: the agent's rule split on any line beginning with
    ``#``, so ``#NoSpace`` became a section titled ``NoSpace`` with a
    ``file://...#nospace`` anchor -- a heading that is a paragraph."""
    root = _workspace(tmp_path)
    titles = _search_titles(root, "quokka")
    assert titles == ["Deep five"], (
        "the text after a hash without a space belongs to the heading above "
        f"it; the search named {titles!r}")


def test_the_two_readers_name_the_same_headings(tmp_path):
    """RED on the base: the index held ``['Top', 'Second']`` and the search
    named ``['Top', 'Second', 'Deep five', 'NoSpace']`` for one file -- two
    answers to one question, so a hit could name a heading no index entry
    has and an index entry could name a heading no hit can reach."""
    root = _workspace(tmp_path)
    from_index = _index_titles(root)
    from_search = sorted(_search_titles(root, "widget"))
    assert from_search == sorted(from_index), (
        "the index and the doc search are two readers of one rule; "
        f"index={from_index!r} search={from_search!r}")


def test_a_second_level_heading_is_a_section_for_both(tmp_path):
    """Control: passes on the base and after the change. If this went red,
    the suite would be measuring the fixture rather than the rule."""
    root = _workspace(tmp_path)
    assert "Second" in _index_titles(root)
    assert "Second" in _search_titles(root, "second body")


def test_the_text_before_the_first_heading_is_still_a_section(tmp_path):
    """Regression guard: green on the base and after the change.

    The one-rule change rewrote ``_markdown_sections`` from a line walk onto an
    index-based slice. The rewritten function has two branches the heading tests
    never reach -- the preamble before the first heading, and the early return
    when a document has no heading at all -- so this pins both: the preamble is
    filed under ``opening`` AND the headings after it still get their own
    sections. Asserting only that ``opening`` exists would pass even if the
    function returned the whole document as one ``opening`` section, which is
    exactly what an inverted preamble test leaves behind.

    The second document has no preamble at all -- it begins with its heading,
    so ``headings[0][1]`` is 0. That is the only input on which the bound
    ``> 0`` and ``>= 0`` differ: a looser bound files an empty string as an
    ``opening`` section of its own, and the search then offers a citation
    naming no text. A document that starts with a heading must therefore name
    no ``opening`` section, while the preamble document above must.
    """
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "USER_MANUAL.md").write_text(
        "alpha preamble mentioning widget\n\n## Second\n\nsecond body about widget\n",
        encoding="utf-8")
    (tmp_path / "literature").mkdir()
    titles = _search_titles(tmp_path, "widget")
    assert "opening" in titles, (
        "the text before the first heading is filed under 'opening'; "
        f"the search named {titles!r}")
    assert "Second" in titles, (
        "a heading after the preamble is still a section of its own; "
        f"the search named {titles!r}")

    # A document that opens with its heading has no preamble to file.
    (tmp_path / "docs" / "USER_MANUAL.md").write_text(
        "## Lead\n\nlead body about widget\n", encoding="utf-8")
    titles = _search_titles(tmp_path, "widget")
    assert "opening" not in titles, (
        "a document that begins with a heading has no preamble, so nothing "
        f"may be filed under 'opening'; the search named {titles!r}")
    assert "Lead" in titles, (
        f"the heading itself is still a section; the search named {titles!r}")

    # The preamble section is citable, so a phantom one is reachable: a query
    # that matches its name surfaces it even though it holds no text, and the
    # answer then cites a section with an empty snippet. That is the visible
    # cost of the off-by-one bound, and it is why this query is asked here.
    hits = _search_titles(tmp_path, "opening")
    assert "opening" not in hits, (
        "a document with no preamble offers no 'opening' section to cite, "
        f"not even for a query naming it; the search named {hits!r}")


def _line_walk_sections(text: str) -> list[tuple[str, str]]:
    """The doc search's former rule, verbatim, as the reference for its caller."""
    out: list[tuple[str, str]] = []
    heading, body = "", []
    for line in (text or "").splitlines():
        if line.startswith("#"):
            if heading or body:
                out.append((heading or "opening", "\n".join(body)))
            heading = line.lstrip("#").strip()
            body = []
        else:
            body.append(line)
    if heading or body:
        out.append((heading or "opening", "\n".join(body)))
    return out


def test_an_empty_manual_offers_no_opening_section(tmp_path):
    """RED before the fix: an empty file became one ``opening`` section.

    The former line walk returned no section for an empty text, so an empty
    manual offered no hit. The shared rule's caller returned
    ``[("opening", "")]``, and ``local_docs_search`` then held a page whose
    whole text is the word ``opening`` -- a citation for a question that
    happens to use that word, from a file with nothing in it.
    """
    assert ss._markdown_sections("") == _line_walk_sections("") == []
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "USER_MANUAL.md").write_text("", encoding="utf-8")
    assert ss.local_docs_search("opening", max_results=10,
                                root=str(tmp_path)) == []


def test_every_shipped_manual_splits_as_the_line_walk_did():
    """CONTROL for the doc search's caller group: green before and after.

    On every file ``local_docs_search`` actually reads (``DELFIN_DOC_FILES``)
    the shared rule names the same headings in the same order and files the
    same words under each as the former line walk; only line-ending whitespace
    differs, which the scorer's tokeniser does not see. The rule change is
    visible only on a heading shape no shipped manual has (``#NoSpace``, a
    fifth level), which the cases above measure.
    """
    root = Path(__file__).resolve().parent.parent
    checked = 0
    for rel in ss.DELFIN_DOC_FILES:
        path = root / rel
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        want = [(h, b.split()) for h, b in _line_walk_sections(text)]
        got = [(h, b.split()) for h, b in ss._markdown_sections(text)]
        assert got == want, rel
        checked += 1
    assert checked >= 5, checked
