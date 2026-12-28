"""The PubChem cache keys a SMILES on its exact spelling.

SMILES is case-sensitive: lower-case atoms are aromatic, upper-case atoms
aliphatic. ``O=C(O)c1ccccc1`` (benzoic acid, C7H6O2) and ``O=C(O)C1CCCCC1``
(cyclohexanecarboxylic acid, C7H12O2) differ only in case, so a case-folded
cache key would answer the second query with the first compound's record.
Names stay case-insensitive (PubChem's name lookup is), so their key is
still folded.
"""

from __future__ import annotations

import urllib.parse

import pytest

from delfin.agent import source_apis

_ROWS = {
    "O=C(O)c1ccccc1": {"CID": 243, "MolecularFormula": "C7H6O2",
                       "IUPACName": "benzoic acid"},
    "O=C(O)C1CCCCC1": {"CID": 7413, "MolecularFormula": "C7H12O2",
                       "IUPACName": "cyclohexanecarboxylic acid"},
    "benzoic acid": {"CID": 243, "MolecularFormula": "C7H6O2",
                     "IUPACName": "benzoic acid"},
}


@pytest.fixture
def wire(monkeypatch):
    calls: list[str] = []

    def fake_fetch_json(url, **_kw):
        if "/synonyms/" in url:
            return {"InformationList": {"Information": [{"Synonym": []}]}}
        calls.append(url)
        ident = urllib.parse.unquote(url.split("/compound/")[1].split("/")[1])
        row = _ROWS.get(ident) or _ROWS[ident.lower()]
        return {"PropertyTable": {"Properties": [dict(row)]}}

    monkeypatch.setattr(source_apis, "fetch_json", fake_fetch_json)
    source_apis.clear_cache()
    yield calls
    source_apis.clear_cache()


def test_aromatic_and_aliphatic_smiles_get_their_own_records(wire):
    aro = source_apis.lookup_compound("O=C(O)c1ccccc1")
    ali = source_apis.lookup_compound("O=C(O)C1CCCCC1")
    assert (aro["cid"], aro["formula"]) == (243, "C7H6O2")
    assert (ali["cid"], ali["formula"]) == (7413, "C7H12O2")
    assert len(wire) == 2


def test_the_same_smiles_is_still_served_from_the_cache(wire):
    source_apis.lookup_compound("O=C(O)c1ccccc1")
    again = source_apis.lookup_compound("O=C(O)c1ccccc1")
    assert again["cid"] == 243 and len(wire) == 1


def test_a_name_is_still_case_insensitive_in_the_cache(wire):
    source_apis.lookup_compound("benzoic acid")
    again = source_apis.lookup_compound("Benzoic Acid")
    assert again["cid"] == 243 and len(wire) == 1
