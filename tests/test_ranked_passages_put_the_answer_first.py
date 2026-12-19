"""The passage that answers a question comes back first, not somewhere in a page.

Two levels, one claim:

* :func:`web_passages.split_passages` + :func:`web_passages.rank_passages`
  put the answering paragraph of a fixture article first for the fixture
  question, and every returned position points at its passage in the source
  text (a wrong position would send a reader to the wrong line);
* the ranking is DELFIN's own BM25 (:func:`memory_store.bm25_scores`, the
  one episodes/history/knowledge use), so no second ranker exists to drift;
  an unrankable question must not scramble the order.

The module is imported INSIDE each test on purpose: on the base tree
``delfin.agent.web_passages`` does not exist yet, and a module-level import
would turn the whole file into a collection error (pytest exit 4) rather than
a red test. The other tests in the public API (``merge_hits``,
``reformulations``) likewise import lazily.

The fixture is a small methods-page text with one answering paragraph among
several that share topic words but not the answer -- the shape of a real
page, where every paragraph mentions the method but one states the number.
"""
from __future__ import annotations

_ARTICLE = """[1] The CASSCF reference
Choosing the active space is the hard part of a multireference calculation.
Chemists usually start from natural orbitals of a prior CISD and keep the
orbitals with occupations between 0.02 and 1.98.

[2] Perturbation treatment
The dynamic correlation is then recovered with second-order perturbation
theory on top of the reference. State averaging over the low-lying states
keeps the orbitals balanced between the roots.

[3] The shift that matters
For spin-state splittings of first-row transition metals the IPEA shift of
0.25 hartree over-stabilises the high-spin state by about two kcal per mole,
which is why many protocols switch it off for those systems.

[4] Frequencies
Harmonic frequencies computed with D3 in small basis sets are commonly
scaled by 0.96 to 0.98. The zero-point correction changes relative energies
by a few kcal per mole.
"""

_QUESTION = ("Which shift over-stabilises the high-spin state of first-row "
             "transition metals, and by how much?")


def _mod():
    from delfin.agent import web_passages as P
    return P


def test_split_passages_keeps_headings_and_positions():
    P = _mod()
    passages = P.split_passages(_ARTICLE)
    assert len(passages) >= 4, passages
    # Every position points at the passage's first character in the source.
    for pos, text in passages:
        assert _ARTICLE[pos:pos + len(text)].strip() == text.strip(), (pos, text)
    # A heading marker opens a new passage rather than being buried mid-way.
    heads = [t for _pos, t in passages if t.lstrip().startswith("[")]
    assert len(heads) >= 4, heads


def test_the_ranking_puts_the_answering_passage_first():
    P = _mod()
    ranked = P.rank_passages(_QUESTION, P.split_passages(_ARTICLE))
    assert ranked, "no passage was ranked"
    _pos, first, score = ranked[0]
    assert "IPEA shift" in first, f"the answer passage is not first: {first[:160]}"
    assert score > 0.0, "the answering passage scored zero against its own question"


def test_positions_survive_ranking():
    P = _mod()
    passages = P.split_passages(_ARTICLE)
    ranked = P.rank_passages(_QUESTION, passages)
    assert sorted(p[0] for p in ranked) == sorted(p[0] for p in passages)


def test_an_unrankable_question_does_not_scramble_the_order():
    P = _mod()
    passages = P.split_passages(_ARTICLE)
    same = P.rank_passages("!! ?? ...", passages)
    assert [p[0] for p in same] == [p[0] for p in passages]


def test_no_second_bm25_exists():
    """One ranking implementation: the passage ranker calls the BM25 the
    memory store has had all along (prior art reused, not re-written)."""
    import inspect

    from delfin.agent import memory_store
    P = _mod()
    src = inspect.getsource(P.rank_passages)
    assert "bm25_scores" in src
    assert P.rank_passages.__globals__["bm25_scores"] is memory_store.bm25_scores


def test_passages_never_exceed_their_length_cap():
    """A single huge paragraph is cut, so one wall of text cannot become one
    unrankable passage and crowd out the answering one."""
    P = _mod()
    text = "word " * 500
    cut = P.split_passages(text.strip(), max_chars=200)
    assert len(cut) >= 6
    assert all(len(p) <= 200 for _pos, p in cut)


def test_merge_de_duplicates_by_url_and_keeps_the_better_place():
    """The multi-step search merges: the first search's placement wins, and a
    later search's description is not lost."""
    P = _mod()
    merged = P.merge_hits([
        [{"url": "https://a.example", "snippet": "first look"},
         {"url": "https://b.example", "snippet": "other"}],
        [{"url": "https://a.example", "snippet": "second look"}],
    ])
    assert [m["url"] for m in merged] == ["https://a.example", "https://b.example"]
    assert "first look" in merged[0]["snippet"]
    assert "second look" in merged[0]["snippet"]


def test_reformulations_are_three_distinct_angles_on_the_public_text():
    """The deep step's queries differ from EACH OTHER, not only from the
    question. A first version reduced by leading words alone collapsed a
    long question to its first two words and then to one word ("did
    describe", "did") -- three names for the same nothing. The window now
    slides: first words, last words, middle. A short question gets its
    ends, never a duplicate of itself."""
    P = _mod()
    long_q = ("How did the 2019 follow-up study change the reported "
              "reorganization energy for the iron complex in acetonitrile?")
    refs = P.reformulations(long_q)
    assert 1 <= len(refs) <= 3
    assert len({r.lower() for r in refs}) == len(refs), refs
    assert all(r.lower() != long_q.lower() for r in refs)
    # At least one angle reaches the END of the sentence, where the person
    # usually put what they actually want to know.
    assert any("acetonitrile" in r for r in refs), refs
    short = P.reformulations("glovebox ventilation rate")
    assert len({r.lower() for r in short}) == len(short)


def test_reformulations_carry_nothing_the_redaction_removed():
    """Built from public_query's output only: an e-mail in the question can
    not reappear through the side door of a reformulation."""
    P = _mod()
    refs = P.reformulations("What did jane.doe@example.com report about "
                            "glovebox leak rates last quarter?")
    assert refs
    assert all("jane" not in r and "@" not in r for r in refs), refs
