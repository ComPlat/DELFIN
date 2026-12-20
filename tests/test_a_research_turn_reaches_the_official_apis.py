"""A research turn reaches PubChem and Crossref the direct way.

Measured 2026-12-09 on a single-board install (office folder, a fast
model): asked for SMILES, CAS number, molar mass and density of four
compounds "aus PubChem" and for two DOIs, the agent made 12 web searches
and fetched PubChem's REST API through a third-party reader proxy, because
web_fetch refused ``application/json`` and verify_source -- deferred, its
schema never in the request -- was never called.
"""
from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent import source_apis as S
from delfin.agent import web_tools as W


@pytest.fixture
def fetched(monkeypatch):
    def fake(ctype, body=b'{"a": 1}'):
        monkeypatch.setattr(W, "_check_url", lambda url: None)
        monkeypatch.setattr(W, "_fetch_bytes",
                            lambda url, timeout_s, **kw: (body, ctype))
        return W.web_fetch("https://api.example.org/x")
    return fake


@pytest.mark.parametrize("ctype", ["application/json",
                                   "application/json; charset=utf-8",
                                   "application/ld+json", "application/xml"])
def test_web_fetch_reads_json_and_xml(fetched, ctype):
    out = fetched(ctype)
    assert out.get("status") == "ok", out
    assert '"a": 1' in out["text"]


# application/pdf is read since 2026-12-16 (web_fetch reads PDFs through
# pypdf; tests/test_web_search_works_like_the_other_agents.py).
@pytest.mark.parametrize("ctype", ["application/octet-stream",
                                   "application/jsonp"])
def test_web_fetch_still_refuses_binaries(fetched, ctype):
    assert "unsupported content type" in fetched(ctype).get("error", "")


def test_the_cas_check_digit_is_checked():
    assert S.cas_valid("100-52-7")          # benzaldehyde
    assert S.cas_valid("7732-18-5")         # water
    assert not S.cas_valid("100-52-8")
    assert not S.cas_valid("NCI-C56133")


def test_a_compound_lookup_gives_smiles_name_and_cas(monkeypatch):
    S._CACHE.clear()
    seen = []

    def fake_json(url, **kw):
        seen.append(url)
        if url.endswith("/synonyms/JSON"):
            return {"InformationList": {"Information": [{"CID": 240, "Synonym": [
                "benzaldehyde", "Caswell No. 076", "100-52-7"]}]}}
        return {"PropertyTable": {"Properties": [{
            "CID": 240, "MolecularFormula": "C7H6O", "MolecularWeight": "106.12",
            "SMILES": "C1=CC=C(C=C1)C=O", "InChIKey": "HUMNYLRZRPPJDN-UHFFFAOYSA-N",
            "IUPACName": "benzaldehyde"}]}}

    monkeypatch.setattr(S, "fetch_json", fake_json)
    rec = S.lookup_compound("benzaldehyde")
    assert rec["smiles"] == "C1=CC=C(C=C1)C=O"
    assert rec["iupac_name"] == "benzaldehyde"
    assert rec["cas"] == "100-52-7"
    assert "SMILES" in seen[0]
    S.lookup_compound("benzaldehyde")
    assert len(seen) == 2                    # both answers cached


def test_a_request_naming_pubchem_offers_verify_source():
    msgs = [{"role": "user", "content":
             "Hol SMILES und CAS-Nummer aus PubChem und zwei DOIs."}]
    assert "web" in A.task_prompt_modules(msgs)
    assert "verify_source" in A._hot_tool_names(False, A.task_prompt_modules(msgs))


def test_an_unrelated_request_keeps_it_deferred():
    msgs = [{"role": "user", "content": "Doing the accounts: fill in the sheet."}]
    assert "verify_source" not in A._hot_tool_names(
        False, A.task_prompt_modules(msgs))
