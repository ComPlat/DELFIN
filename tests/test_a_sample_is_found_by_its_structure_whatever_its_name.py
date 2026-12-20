"""A sample is found by its STRUCTURE, whatever it is called.

WHAT THIS PROTECTS. `eln_find` could only ask about a name. A sample's name
is the one thing about it a person chooses freely, so the same molecule
sits in a notebook under several labels -- benzaldehyde bought in 2024 as
"Probe A" and made in 2026 as "S-107" are one molecule. The question "is
this aldehyde already in the notebook?" is about the MOLECULE, and until
this change there was no way to ask it: `eln_find` searched names, and a
name search for benzaldehyde misses "Probe A" by construction.

The three answers, and why each is asserted separately:

* MATCH -- a sample whose molecule carries the queried InChIKey is found
  even though its name spells a completely different thing.
* CANDIDATE, NOT MATCH -- the server's scope matches tokens, so it can
  return rows of other molecules; a row whose own key differs is NOT a
  match. This is the assertion the fake cannot pass on the client's behalf:
  the fake returns both stereoisomers of one molecule for either key, and
  exactly one of them must come back as a match.
* UNDETERMINED -- a row the server returned without its molecule (a sample
  detail level of 0 withholds it) is reported as undetermined, never as a
  match and never as "no such sample".

Red on the base, and for the stated reason: the base's `_find` reads
neither `smiles` nor `inchikey`, so the structure question is answered by
an unqualified search over the collection -- the row named "Probe A" cannot
be selected by its structure, because nothing on the base ever computes
one. Run on the base, these tests fail on `rows == []` and on the missing
`structure` key, not on an import error: the same module, the same fake,
the same entry point.

The entry point driven is the PRODUCT's: `eln_tools.execute`, the dispatch
the tool server calls, with the arguments a model sends. `tool_eln_find`
in the ops server is driven separately, because a key the MCP signature
does not name can never reach `execute` in a real session at all.

The far end is `tests/_eln_fake.py`, an in-process function: no socket, so
nothing here can reach a real ELN.
"""

from __future__ import annotations

import json

import pytest

from _eln_fake import FAKE_URL, FakeELN

#: The three molecules the assertions turn on, and their InChIKeys as RDKit
#: computes them (measured with the installed RDKit; the test below asserts
#: that these are what the product derives, so a wrong constant fails here
#: rather than quietly searching for something else).
BENZALDEHYDE = "O=Cc1ccccc1"
BENZALDEHYDE_KEY = "HUMNYLRZRPPJDN-UHFFFAOYSA-N"
#: A second spelling of the SAME molecule: ring closure first, aldehyde last.
#: Reaching the server as one key is the whole point of canonicalising.
BENZALDEHYDE_OTHER_SPELLING = "c1ccccc1C=O"
#: The same skeleton, a different molecule: the (R) and (S) enantiomers of
#: carvone. They share InChIKey block one -- ``JBVPKJLQZCENCU`` -- so a
#: token-matching server scope returns both for either key.
CARVONE_R = "CC1=CC[C@@H](C(=O)C1)C(=C)C"
CARVONE_R_KEY = "JBVPKJLQZCENCU-SECBINFHSA-N"
CARVONE_S = "CC1=CC[C@H](C(=O)C1)C(=C)C"
CARVONE_S_KEY = "JBVPKJLQZCENCU-VIFPVBQESA-N"


@pytest.fixture
def eln(tmp_path, monkeypatch):
    """A scratch HOME, lab dir, person and credential store.

    Set up the way the client's own tests and the lab suite do it, so this
    measures the product's credential lookup and not a path invented here.
    """
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_LAB_DIR", str(tmp_path / "lab"))
    monkeypatch.setenv("DELFIN_PERSON", "alice")
    monkeypatch.setenv("DELFIN_ELN_URL", FAKE_URL)
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    from delfin.agent import credentials
    credentials.set_credential("CHEMOTION_API_TOKEN",
                               "chemtoken_SMILES_7b31", store="file")
    return FakeELN()


def _find(fake, **args):
    """One `eln_find` call through the product's dispatch, parsed."""
    from delfin.lab import eln_tools
    raw = eln_tools.execute("eln_find", {**args, "_transport": fake.send})
    return json.loads(raw)


def test_the_key_the_product_derives_is_the_one_the_notebook_stores():
    """The constants above are RDKit's, not mine.

    FALSIFIED by the product canonicalising a SMILES to a different key than
    this file names -- which would make every other assertion here search
    for the wrong molecule and still look green.
    """
    from delfin.lab import scheme_check
    for smiles, key in ((BENZALDEHYDE, BENZALDEHYDE_KEY),
                        (BENZALDEHYDE_OTHER_SPELLING, BENZALDEHYDE_KEY),
                        (CARVONE_R, CARVONE_R_KEY),
                        (CARVONE_S, CARVONE_S_KEY)):
        entry = scheme_check._species(smiles)
        assert entry.get("ok"), (smiles, entry)
        assert entry.get("inchikey") == key, (smiles, entry.get("inchikey"))


def test_a_sample_is_found_by_its_structure_and_not_by_its_name(eln):
    """The package's claim, on the product's entry point.

    "Probe A" carries benzaldehyde but spells nothing of it. A name search
    for "benzaldehyde" cannot reach it; a structure search must.
    """
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY,
                              cano_smiles=BENZALDEHYDE)
    eln.sample_with_structure(72, "S-002", 3, CARVONE_R_KEY,
                              cano_smiles=CARVONE_R)
    answer = _find(eln, element="samples", collection="Synthesis 2026",
                   smiles=BENZALDEHYDE)
    assert "error" not in answer, answer
    assert [row["name"] for row in answer["rows"]] == ["Probe A"], answer
    assert answer["count"] == 1
    assert answer["structure"]["query_inchikey"] == BENZALDEHYDE_KEY


def test_two_spellings_of_one_molecule_are_one_search(eln):
    """The reason a SMILES is canonicalised before it is sent.

    ``c1ccccc1C=O`` and ``O=Cc1ccccc1`` are the same molecule written the
    other way round. If the raw string went to the server, one of the two
    would be "not found" -- and it would be the sample that is there.
    """
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    for spelling in (BENZALDEHYDE, BENZALDEHYDE_OTHER_SPELLING):
        answer = _find(eln, collection="Synthesis 2026", smiles=spelling)
        assert "error" not in answer, answer
        assert [r["name"] for r in answer["rows"]] == ["Probe A"], \
            (spelling, answer)
        assert answer["structure"]["query_inchikey"] == BENZALDEHYDE_KEY


def test_an_inchikey_is_searched_as_given_and_checked_by_its_shape(eln):
    """``inchikey=`` is a question; a malformed one is refused by name."""
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    answer = _find(eln, collection="Synthesis 2026",
                   inchikey=BENZALDEHYDE_KEY.lower())
    assert "error" not in answer, answer
    assert [r["name"] for r in answer["rows"]] == ["Probe A"], answer
    # The key is compared in the case the notebook stores, not the case the
    # person typed, so a lowercase key finds the same sample.
    assert answer["structure"]["query_inchikey"] == BENZALDEHYDE_KEY

    bad = _find(eln, collection="Synthesis 2026", inchikey="benzaldehyde")
    assert "error" in bad, bad
    assert "InChIKey" in bad["error"], bad


def test_a_candidate_that_is_another_molecule_is_not_a_match(eln):
    """The server's answer is a candidate set; equality is decided here.

    ``pg_search_scope :search_by_inchikey`` matches TOKENS, and the two
    carvone enantiomers share block one -- so the server returns both for
    either key. Exactly one is the molecule that was asked for. FALSIFIED by
    both coming back as matches, which is what taking the server's answer at
    face value would do.
    """
    assert CARVONE_R_KEY.split("-")[0] == CARVONE_S_KEY.split("-")[0]
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    eln.sample_with_structure(72, "R-carvone", 3, CARVONE_R_KEY)
    eln.sample_with_structure(73, "S-carvone", 3, CARVONE_S_KEY)
    answer = _find(eln, collection="Synthesis 2026", smiles=CARVONE_R)
    assert "error" not in answer, answer
    assert [r["name"] for r in answer["rows"]] == ["R-carvone"], answer
    assert answer["count"] == 1
    # Both enantiomers were returned as candidates, and the other one is
    # reported as a candidate whose key differs -- not silently dropped,
    # because "2 candidates, 1 match" is the honest answer.
    assert answer["candidates"] == 2, answer
    assert [r["name"] for r in answer.get("undetermined") or []] \
        == ["S-carvone"], answer


def test_a_row_without_a_molecule_is_undetermined_not_absent(eln):
    """Detail level 0 withholds the molecule; that is a third answer.

    ``SampleEntity#molecule`` returns only two weights below sample detail
    level 0. Counting such a row as "no match" would let the tool answer
    "benzaldehyde is not in the notebook" about a notebook it could not
    read. FALSIFIED by the row being dropped silently (the answer would
    claim no such sample) or counted as a match (it would claim one).
    """
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    eln.sample_with_structure(74, "S-004", 3, BENZALDEHYDE_KEY)
    eln.hide_molecule(74)
    answer = _find(eln, collection="Synthesis 2026", smiles=BENZALDEHYDE)
    assert [r["name"] for r in answer["rows"]] == ["Probe A"], answer
    assert [r["name"] for r in answer.get("undetermined") or []] \
        == ["S-004"], answer
    assert answer["candidates"] == 2
    assert "detail level" in (answer["undetermined"][0]["why"])


def test_a_structure_nothing_carries_is_not_found_and_says_so(eln):
    """The negative case: no match is an answer, with its population."""
    eln.sample_with_structure(72, "S-002", 3, CARVONE_R_KEY)
    answer = _find(eln, collection="Synthesis 2026", smiles=BENZALDEHYDE)
    assert "error" not in answer, answer
    assert answer["rows"] == []
    assert answer["count"] == 0
    assert BENZALDEHYDE_KEY in answer["answer"], answer
    assert "0 of" in answer["population"], answer


def test_an_unparseable_smiles_is_refused_rather_than_searched(eln):
    """A typo is refused with RDKit's reason; nothing is sent.

    The alternative is worse than an error: sent as a string search it comes
    back "no rows", which reads as "that molecule is not in the notebook".
    FALSIFIED by any search request reaching the fake, or by an answer that
    reports a count.
    """
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    before = len(eln.calls)
    answer = _find(eln, collection="Synthesis 2026", smiles="C1CC(")
    assert "error" in answer, answer
    assert "parse" in answer["error"].lower(), answer
    assert "rows" not in answer
    searches = [c for c in eln.calls[before:]
                if c["path"].startswith("/api/v1/search/")]
    assert searches == [], searches


def test_both_a_smiles_and_an_inchikey_is_refused(eln):
    """One structure per search, or the answer is about two."""
    answer = _find(eln, collection="Synthesis 2026", smiles=BENZALDEHYDE,
                   inchikey=BENZALDEHYDE_KEY)
    assert "error" in answer, answer
    assert "not both" in answer["error"], answer


def test_a_structure_search_without_a_collection_uses_the_all_collection(eln):
    """A search must name a collection; the account's own ``All`` is one.

    ``search_api.rb`` declares ``requires :collection_id`` and
    ``CollectionHelpers#set_var`` resolves it with
    ``Collection.accessible_for(current_user).find(c_id)`` -- so a body
    without one is a 400, not a search. The notebook's root collection is
    the one that holds everything (``collection.rb``: ``label: 'All',
    is_locked: true``), and the answer says which collection it used.
    """
    eln.sample_with_structure(71, "Probe A", 3, BENZALDEHYDE_KEY)
    answer = _find(eln, smiles=BENZALDEHYDE)
    assert "error" not in answer, answer
    assert answer["collection"]["label"] == "All", answer
    assert [r["name"] for r in answer["rows"]] == ["Probe A"], answer
    sent = [c for c in eln.calls if c["path"].startswith("/api/v1/search/")]
    assert sent and str(sent[-1]["body"].get("collection_id")) == "2", sent


def test_the_mcp_signature_names_both_structure_arguments():
    """A key the tool does not declare can never reach the product.

    ``tool_eln_find`` is what ``mcp.tool(name="eln_find")`` publishes, so a
    model calling ``eln_find(smiles=...)`` is only able to spell it when the
    signature names it. FALSIFIED by either parameter being absent -- the
    call would be rejected before `eln_tools.execute` is reached, which is
    exactly the "added a name to an allow-list and every call answered
    Unknown tool" failure.
    """
    import inspect

    from delfin.ops_server import server
    params = inspect.signature(server.tool_eln_find).parameters
    assert "smiles" in params, list(params)
    assert "inchikey" in params, list(params)
    # And the signature forwards what it takes: the two names reach the
    # lab tool's arguments, which is what makes the schema a route rather
    # than a label.
    seen: list = []
    original = server._eln
    server._eln = lambda name, args: (seen.append((name, dict(args))), "{}")[1]
    try:
        server.tool_eln_find(collection="Synthesis 2026",
                             smiles=BENZALDEHYDE,
                             inchikey=BENZALDEHYDE_KEY)
    finally:
        server._eln = original
    assert seen and seen[0][0] == "eln_find", seen
    assert seen[0][1].get("smiles") == BENZALDEHYDE, seen
    assert seen[0][1].get("inchikey") == BENZALDEHYDE_KEY, seen


# ---------------------------------------------------------------------------
# The control: the search that already worked still works, on base and branch
# ---------------------------------------------------------------------------

def test_a_plain_search_over_a_collection_is_unchanged_by_the_structure_route(eln):
    """CONTROL -- passes on the base AND on the branch, by construction.

    Without it, a file that failed on the base for any reason at all (a
    typo, an import) would look like proof of the change. This drives the
    same entry point, the same fake and the same fixture with no structure
    argument, and asserts the answer every other `eln_find` call gives: the
    collection's rows, condensed, with its population. If this is red, the
    rest of the file measures nothing about structure.
    """
    answer = _find(eln, element="samples", collection="Synthesis 2026")
    assert "error" not in answer, answer
    assert {row["name"] for row in answer["rows"]} == {"S-001", "S-002",
                                                       "S-003", "S-004"}
    assert answer["count"] == 4
    assert "population" in answer


def test_a_structure_search_with_no_all_collection_names_the_collections(eln):
    """No collection named and no own 'All' collection: the refusal lists
    the collections the account can reach, so the next call can pick one.

    FALSIFIED by the refusal crashing while it builds that list (it once
    iterated the keys of the listing dict and answered an AttributeError).
    """
    eln.own = [c for c in eln.own if c["label"] != "All"]
    answer = _find(eln, element="samples", smiles=BENZALDEHYDE)
    assert "no collection to search" in answer.get("error", ""), answer
    assert [c["label"] for c in answer["collections"]] == [
        "Synthesis 2026", "Analysis"], answer
