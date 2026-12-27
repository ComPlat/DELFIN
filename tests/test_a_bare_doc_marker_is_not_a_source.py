"""A bare «doc_id» marker with no page/section is not a source.

Finding F2 (x2-30): ``check_answer_citations`` accepted a bare «doc_id»
marker as a citation whenever the document existed in the corpus. Step 1 only
flagged a bare marker when the document was absent, and step 2 treated any
sentence carrying a citation as sourced — so a wrong method claim passed the
audit by naming any indexed document ("B3LYP «doc-abc.pdf» gives the best
geometry." -> []).

RED on origin/main: the bare-marker answer returns [].
GREEN after: a ``claim-no-locator`` error naming the bare marker is reported,
and the method claim is still no-source. The controls (page citation, section
citation, no marker) are unchanged.
"""

from delfin.agent.cited_retrieval import check_answer_citations


def _corpus():
    return {
        "documents": {
            "doc-abc.pdf": {
                "title": "The ABC Method Paper",
                "source_type": "pdf",
                "sections": {
                    "sec_0": {"section_id": "sec_0", "title": "Methods",
                              "text": "B3LYP is reliable here."},
                    "sec_1": {"section_id": "sec_1", "title": "Results",
                              "text": "B3LYP is reliable here."},
                },
            }
        }
    }


def _codes(claims):
    return sorted(c.code for c in claims)


def test_a_bare_marker_against_an_existing_document_is_flagged():
    claims = check_answer_citations(
        "B3LYP «doc-abc.pdf» gives the best geometry.", corpus=_corpus())
    codes = _codes(claims)
    assert "claim-no-locator" in codes, claims
    assert any(c.code == "claim-no-locator" and c.level == "error"
               for c in claims), claims
    # the wrong method claim is not turned into a sourced one either
    assert "claim-no-source" in codes, claims


def test_a_located_page_marker_is_clean():
    claims = check_answer_citations(
        "B3LYP «doc-abc.pdf p.1» gives the best geometry.", corpus=_corpus())
    assert _codes(claims) == [], claims


def test_a_located_section_marker_is_clean():
    claims = check_answer_citations(
        "B3LYP «doc-abc.pdf §sec_0» is reliable.", corpus=_corpus())
    assert _codes(claims) == [], claims


def test_no_marker_still_flags_the_method_claim():
    claims = check_answer_citations(
        "B3LYP/def2-TZVP gives the best geometry.", corpus=_corpus())
    assert any(c.code == "claim-no-source" and c.level == "error"
               for c in claims), claims


def test_the_cite_sources_skill_no_longer_offers_a_bare_marker():
    """The skill the agent follows must not teach the marker the audit
    now reports: a bare «doc» is named only as what is not a source."""
    from pathlib import Path

    import delfin.agent as agent_pkg

    skill = (Path(agent_pkg.__file__).parent / "pack" / "skills"
             / "cite-sources.md").read_text(encoding="utf-8")
    assert "(whole document)" not in skill
    assert "is not a source" in skill
