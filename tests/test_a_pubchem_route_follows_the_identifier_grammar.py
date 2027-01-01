"""The PubChem route follows the identifier's grammar, not its punctuation.

``source_apis.lookup_compound`` promises that "the route is chosen from the
identifier's shape".  Until 2026-12-27 the choice was a character class
(any of ``=[]()#/\\@``): a valid SMILES written without those marks
(``CCO``, ``c1ccccc1``) went to the name route, and a chemical NAME that
carries parentheses (``tris(2-aminoethyl)amine``, ``D-(+)-glucose``) went
to the SMILES route.  Both are the wrong route.

Driven through the product caller -- the ``verify_source`` tool the agent
calls (``_DocToolExecutor.execute``) -- with the HTTP layer replaced by a
recorded stand-in: no network, no host state.  Only the route URL is
asserted; the payload itself is the stubbed transport's.
"""
from __future__ import annotations

import tempfile

import pytest

from delfin.agent import source_apis, web_tools
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

_PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"


@pytest.fixture
def routes(monkeypatch):
    """Record every PubChem route URL the product asks for."""
    calls: list[str] = []

    def fake_fetch_json(url, **kw):
        calls.append(url)
        if url.endswith("/synonyms/JSON"):
            return {"InformationList": {"Information": [
                {"CID": 1, "Synonym": ["x", "50-00-0"]}]}}
        return {"PropertyTable": {"Properties": [{
            "CID": 1, "MolecularFormula": "CH2O", "MolecularWeight": "30.03",
            "SMILES": "C=O", "InChIKey": "WSFSSNUMVMOOMR-UHFFFAOYSA-N",
            "IUPACName": "formaldehyde"}]}}

    monkeypatch.setattr(source_apis, "fetch_json", fake_fetch_json)
    # DNS resolution is refused in a no-network cage; the guard itself is
    # covered by its own tests.
    monkeypatch.setattr(web_tools, "_check_url", lambda url: None)
    source_apis.clear_cache()
    yield calls
    source_apis.clear_cache()


def _lookup(value: str) -> list[str]:
    """Drive the agent's verify_source tool for one compound identifier."""
    with tempfile.TemporaryDirectory() as ws:
        perms = KitToolPermissions(mode="default", workspace=ws)
        _DocToolExecutor().execute(
            "verify_source", {"action": "compound", "value": value}, perms)
    return []


def _route_for(value: str, calls: list[str]) -> str:
    calls.clear()
    _lookup(value)
    assert calls, f"no PubChem request was made for {value!r}"
    first = calls[0]
    assert first.startswith(_PUBCHEM), first
    return first[len(_PUBCHEM):].split("/", 1)[0]


# A SMILES with none of the old punctuation marks must use the smiles route,
# and a NAME with parentheses must use the name route.  Red on main for the
# reason the finding names; green with the grammar-based route choice.
@pytest.mark.parametrize("value,route", [
    ("c1ccccc1", "smiles"),
    ("C1CCCCC1", "smiles"),
    ("tris(2-aminoethyl)amine", "name"),
    ("D-(+)-glucose", "name"),
    ("bis(2-ethylhexyl) phthalate", "name"),
])
def test_route_follows_the_identifier_grammar(value, route, routes):
    assert _route_for(value, routes) == route


# Control cases: routes that were already right on main and must stay so.
@pytest.mark.parametrize("value,route", [
    ("ethanol", "name"),
    ("benzene", "name"),
    ("aspirin", "name"),
    ("not-a-molecule", "name"),
    ("C6H6", "name"),
    ("CO2", "name"),
    ("C([H])(=O)/N", "smiles"),
    ("O=C(O)c1ccccc1", "smiles"),
    # A broken SMILES: RDKit refuses the open ring, but it carries SMILES
    # syntax marks and tokenizes as SMILES, so it stays on the smiles route
    # (the adversarial suite pins the same fixture at CID 241).
    ("CN1C=NC2=C1C=O", "smiles"),
    ("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", "inchikey"),
])
def test_route_stays_for_the_already_correct_identifiers(value, route, routes):
    assert _route_for(value, routes) == route


# A phrase with a space is a NAME: RDKit's parser stops at the first space and
# would read "CCO test" as the SMILES "CCO".  The whitespace guard keeps it on
# the name route.
@pytest.mark.parametrize("value", ["CCO test", "ethyl acetate"])
def test_a_phrase_with_whitespace_is_a_name(value, routes):
    assert _route_for(value, routes) == "name"


# The agent installs without the chemistry stack, so RDKit can be absent.  The
# grammar route choice must still hold there: an explicit ImportError, not a
# query of what this host has installed.
def test_the_grammar_choice_survives_without_rdkit(monkeypatch, routes):
    import builtins
    import sys

    real_import = builtins.__import__

    def no_rdkit(name, *args, **kwargs):
        if name.split(".")[0] == "rdkit":
            raise ImportError("No module named 'rdkit'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_rdkit)
    monkeypatch.setitem(sys.modules, "rdkit", None)
    source_apis.clear_cache()
    assert _route_for("c1ccccc1", routes) == "smiles"
    assert _route_for("tris(2-aminoethyl)amine", routes) == "name"
    assert _route_for("ethanol", routes) == "name"
    assert _route_for("C6H6", routes) == "name"
    # An unpaired ring label is not a SMILES: the ring-pairing branch must
    # reject it (a ring label opens and closes on its second appearance).
    assert _route_for("C1CC", routes) == "name"
    # Nor is a string with no atom at all.
    assert _route_for("1", routes) == "name"


@pytest.fixture
def name_misses(monkeypatch, routes):
    """The name route answers 404 for the listed strings, like PubChem for a
    SMILES that is no compound's name."""
    import io
    import urllib.error
    misses: set[str] = set()
    inner = source_apis.fetch_json

    def fetch(url, **kw):
        for m in misses:
            if f"/compound/name/{m}/" in url:
                routes.append(url)
                raise urllib.error.HTTPError(url, 404, "Not Found", {}, io.BytesIO(b""))
        return inner(url, **kw)

    monkeypatch.setattr(source_apis, "fetch_json", fetch)
    return misses


def _routes(value, calls):
    calls.clear()
    _lookup(value)
    return [c[len(_PUBCHEM):].split("/", 1)[0] for c in calls
            if c.startswith(_PUBCHEM) and "/synonyms/" not in c]


# A formula or abbreviation that is also valid SMILES letters goes by its name
# first: "CO" is carbon monoxide to a chemist, methanol as a SMILES.
@pytest.mark.parametrize("value", ["CO", "NO", "NBS", "CSI", "BOP"])
def test_letters_that_name_a_compound_take_the_name_route(value, routes, name_misses):
    assert _routes(value, routes) == ["name"]


# A plain-letter SMILES no compound is named by falls back to the smiles route.
@pytest.mark.parametrize("value", ["CCO", "CCN", "CCC"])
def test_letters_no_name_matches_fall_back_to_smiles(value, routes, name_misses):
    name_misses.add(value)
    assert _routes(value, routes) == ["name", "smiles"]
