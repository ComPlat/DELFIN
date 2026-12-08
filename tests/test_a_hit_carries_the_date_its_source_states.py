"""A hit carries the date its source states -- and only when it states one.

Review item 8 of #1070: a search result named a work and never said when it
was from, so a model quoting a five-year-old paper and a manual revision two
years apart could not tell them apart, and a person reading the list could not
either. Every source this module reads states a date for some of its answers:
OpenAlex a publication year, the DOI resolver a year from Crossref's
``issued`` date-parts, GitHub a last-updated stamp. Measured on the base with
``scratch/probe_hit_shape.py``: not one hit of any source carried a date.

The second half matters as much as the first: a source that states NO date
must not be given one. An empty ``date``, a date of "today" or a year guessed
from a title would all be inventions in a scientific answer, so the key is
ABSENT rather than empty -- a reader can tell "this source said nothing" from
"this source said 2018".

Driven through the product's own readers (``web_search``'s source functions
and the DOI route), with the network replaced by payloads shaped the way the
sources answer.
"""

from __future__ import annotations

import json
import socket

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import source_apis
from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No DNS, no keyed engine, no remembered pause between tests."""
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    source_apis.clear_cache()


# -- the sources that state a date ------------------------------------------

def _openalex_body(year=2018):
    """One work as OpenAlex answers it, with the fields the reader selects."""
    return json.dumps({"results": [{
        "title": "Triazatruxene: a rigid donor for TADF",
        "doi": "https://doi.org/10.1002/advs.201700989",
        "publication_year": year,
        "primary_location": {"landing_page_url": "https://x",
                             "source": {"display_name": "Advanced Science"}},
        "authorships": [{"author": {"display_name": "A. Author"}}]}]}).encode()


def test_an_openalex_work_carries_its_publication_year(monkeypatch):
    """RED on the base: the year was folded into the snippet and nowhere else,
    so the answer had ``2018`` as prose a reader had to parse."""
    monkeypatch.setattr(w, "_fetch_bytes",
                        lambda url, t, **k: (_openalex_body(), "application/json"))
    hits = w._openalex_search("triazatruxene TADF", 5, 15)
    assert hits, "the reader returned nothing to check"
    assert hits[0].get("date") == "2018", hits[0]


def test_a_work_whose_source_states_no_year_carries_no_date(monkeypatch):
    """The control that keeps the field honest: absent, not empty.

    OpenAlex holds works with no publication year (a dataset, a preprint with
    no date yet). A reader that filled in something -- "unknown", "" or a
    year taken from the DOI -- would put an invention into a citation.
    """
    body = json.loads(_openalex_body())
    body["results"][0].pop("publication_year")
    monkeypatch.setattr(w, "_fetch_bytes",
                        lambda url, t, **k: (json.dumps(body).encode(),
                                             "application/json"))
    hits = w._openalex_search("triazatruxene TADF", 5, 15)
    assert hits, "the reader returned nothing to check"
    assert "date" not in hits[0], hits[0]


def test_a_doi_answer_carries_the_year_the_resolver_states(monkeypatch):
    """RED on the base: ``_doi_answer`` built a hit with no date at all,
    although ``verify_doi`` had already parsed Crossref's issued date-parts."""
    monkeypatch.setattr(source_apis, "verify_doi", lambda doi: {
        "status": "ok", "doi": doi, "title": "A Test Title on Solvation",
        "authors": ["A. Researcher"], "journal": "J. Phys. Chem. Lett.",
        "year": 2015, "type": "journal-article", "source": "crossref"})
    out = w._doi_answer("doi 10.1021/acs.jpclett.5b00331",
                        "10.1021/acs.jpclett.5b00331")
    assert out.get("results"), out
    assert out["results"][0].get("date") == "2015", out["results"][0]


def test_a_github_hit_carries_the_day_the_api_states():
    """RED on the base: no date. ``updated_at`` is the stamp ``forge_watch``
    already reads from the same api.github.com payloads, so the field is the
    one this repository knows; the day is taken, not the second."""
    payload = json.dumps({"items": [{
        "full_name": "ComPlat/DELFIN",
        "html_url": "https://github.com/ComPlat/DELFIN",
        "description": "workflow automation",
        "stargazers_count": 5,
        "updated_at": "2026-12-01T10:11:12Z"}]}).encode()
    hits = ss.github_search("delfin", lambda url, t: (payload, ""), 15)
    assert hits, "the reader returned nothing to check"
    assert hits[0].get("date") == "2026-12-01", hits[0]


def test_a_github_item_without_a_stamp_carries_no_date():
    """The pairing control: the same reader, a payload without the field."""
    payload = json.dumps({"items": [{
        "full_name": "ComPlat/DELFIN",
        "html_url": "https://github.com/ComPlat/DELFIN",
        "description": "workflow automation", "stargazers_count": 5}]}).encode()
    hits = ss.github_search("delfin", lambda url, t: (payload, ""), 15)
    assert hits, "the reader returned nothing to check"
    assert "date" not in hits[0], hits[0]


# -- the date survives the way to the answer -------------------------------

def test_the_date_reaches_the_model_through_the_search(monkeypatch):
    """The field is only worth having if ``web_search`` hands it on: the
    ranking strips the private ``_``-prefixed fields and must keep this one.

    Driven end to end through the tool the model calls, with DuckDuckGo
    challenged so the index answers -- the path a scientific question takes
    on a host where the general engine refuses automated requests.
    """
    def fetch(url, timeout_s, want_status=False, **kw):
        if "duckduckgo.com/html" in url:
            return (b"<html>no result markup</html>", "text/html", 202)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            return (_openalex_body(), "application/json", 200)
        if "wikipedia.org" in url:
            return (b'{"query": {"search": []}}', "application/json", 200)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    out = w.web_search("triazatruxene TADF", max_results=5)
    dated = [r for r in out.get("results") or [] if r.get("date")]
    assert dated, out
    assert dated[0]["date"] == "2018", dated
    assert not any(k.startswith("_") for r in out["results"] for k in r), \
        "a private ranking field reached the answer"
