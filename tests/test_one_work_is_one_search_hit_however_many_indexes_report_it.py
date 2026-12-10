"""One work is one hit, however many indexes report it.

Review item 12 of #1070. ``search_sources.rank`` de-duplicates by URL, and two
indexes describing one paper give two URLs:

* OpenAlex answers with ``https://doi.org/10.1002/ADVS.201700989`` (the DOI as
  the registrar spells it: uppercase registrant, no trailing punctuation);
* Crossref, Wikipedia's citation or the publisher answers with
  ``https://doi.org/10.1002/advs.201700989``, or ``http://dx.doi.org/...``;

and a DOI is case-insensitive, so all three name ONE document. The answer then
carried the same paper two or three times, each with a different snippet, and a
model reading it counted three sources agreeing with each other.

``scholarly_sources.merge_records`` already decided what "the same work" means
for the literature tab (same DOI, else a normalised title with a year at most
one apart). This module must not grow a second answer to that question, so the
key is built on ``source_apis._normalise_doi`` -- the ONE definition of what a
DOI is, which ``search_sources.doi_in`` already reuses.

Two things are NOT the same work and must stay apart: two papers with no DOI
whose titles differ, and the same title by the same authors in different years
(a preprint and its paper are one work to the literature tab, but two hits
here, where the snippet -- venue and year -- is what a person reads).

Driven through ``rank``, the function every answer passes through, and through
``web_search`` for the end-to-end case.
"""

from __future__ import annotations

import json
import socket

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No DNS, no keyed engine, no remembered pause between tests.

    ``_check_url`` resolves every host it is asked about, so a host whose
    resolver is reachable would make this file's result depend on the machine.
    """
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()


def _hit(title, url, snippet="", source="openalex", **extra):
    return {"title": title, "url": url, "snippet": snippet,
            "source": source, **extra}


# -- the same DOI in two spellings is one work ------------------------------

def test_a_doi_is_one_work_however_the_registrar_spells_it():
    """RED on the base: two hits, one per URL spelling."""
    a = _hit("Triazatruxene: a rigid donor for TADF",
             "https://doi.org/10.1002/ADVS.201700989",
             "A. Author, Advanced Science, 2018", "openalex")
    b = _hit("Triazatruxene: a rigid donor for TADF",
             "https://doi.org/10.1002/advs.201700989",
             "A. Author, Advanced Science, 2018", "crossref")
    ranked = ss.rank("triazatruxene TADF donor", [a, b], 5)
    assert len(ranked) == 1, ranked


def test_the_surviving_hit_keeps_the_first_source_and_its_url():
    """Which one survives, stated: the ranking's own order decides, so the
    answer does not change when a source's prior changes. The loser's snippet
    does not overwrite the winner's."""
    a = _hit("Triazatruxene: a rigid donor for TADF",
             "https://doi.org/10.1002/advs.201700989",
             "first, Advanced Science, 2018", "openalex")
    b = _hit("Triazatruxene: a rigid donor for TADF",
             "https://doi.org/10.1002/ADVS.201700989",
             "second, a preprint server", "crossref")
    ranked = ss.rank("triazatruxene TADF donor", [a, b], 5)
    assert len(ranked) == 1, ranked
    assert ranked[0]["source"] == "openalex", ranked
    assert ranked[0]["snippet"] == "first, Advanced Science, 2018", ranked


def test_every_spelling_of_one_doi_is_the_same_work():
    """The spellings a real answer mixes. ``_normalise_doi`` decides them --
    it strips ``dx.``, the scheme, the case and the trailing slash -- so this
    module does not restate the rule.

    One case over all five spellings, not a parametrized case per spelling:
    the landing duty measures an added test by its bare nodeid, and a
    parametrized nodeid has no bare case, so it reported this test as one
    that "did not run" and refused the branch. Every spelling is still
    asserted, and the first two are the ones dedup on the URL alone already
    collapses -- they are in the list so the DOI rule is not credited with
    what the URL rule does.
    """
    spellings = [
        "https://doi.org/10.1002/advs.201700989",
        "http://doi.org/10.1002/advs.201700989",
        "https://dx.doi.org/10.1002/advs.201700989",
        "https://doi.org/10.1002/ADVS.201700989",
        "https://doi.org/10.1002/advs.201700989/",
    ]
    for spelling in spellings:
        a = _hit("Triazatruxene TADF donor",
                 "https://doi.org/10.1002/advs.201700989",
                 "Advanced Science, 2018", "openalex")
        b = _hit("Triazatruxene TADF donor", spelling, "Crossref, 2018",
                 "crossref")
        ranked = ss.rank("triazatruxene TADF donor", [a, b], 5)
        assert len(ranked) == 1, (spelling, ranked)


# -- what must stay apart ---------------------------------------------------

def test_two_different_dois_are_two_works():
    """The control that keeps the rule from eating the answer."""
    a = _hit("Triazatruxene TADF donor", "https://doi.org/10.1002/advs.201700989",
             "Advanced Science, 2018")
    b = _hit("Triazatruxene TADF acceptor", "https://doi.org/10.1002/advs.201700990",
             "Advanced Science, 2018")
    ranked = ss.rank("triazatruxene TADF donor acceptor", [a, b], 5)
    assert len(ranked) == 2, ranked


def test_a_hit_without_a_doi_is_not_merged_into_one():
    """A GitHub page and a manual page stay separate hits: neither names a
    DOI, and folding them together would drop a source that answered."""
    a = _hit("ORCA TDDFT nroots", "https://www.faccts.de/docs/orca/6.1/manual/tddft.html",
             "ORCA manual index: tddft, nroots", "docs")
    b = _hit("ORCA TDDFT nroots issue", "https://github.com/a/b/issues/1",
             "a/b: closed, 2 comments", "github:issues")
    ranked = ss.rank("ORCA TDDFT nroots keyword", [a, b], 5)
    assert len(ranked) == 2, ranked


def test_one_title_in_two_years_is_two_works():
    """A preprint and its paper both answer, and the year is the difference a
    person reads. Only a DOI makes them one hit."""
    a = _hit("Benchmarking nroots for TADF",
             "https://doi.org/10.26434/chemrxiv-2023-abc",
             "ChemRxiv, 2023", "openalex")
    b = _hit("Benchmarking nroots for TADF",
             "https://doi.org/10.1021/acs.jctc.4c00123",
             "J. Chem. Theory Comput., 2024", "crossref")
    ranked = ss.rank("benchmarking nroots TADF", [a, b], 5)
    assert len(ranked) == 2, ranked


# -- and it reaches the answer ---------------------------------------------

def test_the_model_is_served_one_hit_for_one_work(monkeypatch):
    """End to end: both indexes answer, and the answer holds the work once.

    The two indexes' works are deliberately spelled differently, which is what
    the real APIs do with a registry DOI.
    """
    def fetch(url, timeout_s, want_status=False, **kw):
        if "duckduckgo.com/html" in url:
            return (b"<html>no result markup</html>", "text/html", 202)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            return (json.dumps({"results": [{
                "title": "Triazatruxene: a rigid donor for TADF",
                "doi": "https://doi.org/10.1002/advs.201700989",
                "publication_year": 2018,
                "primary_location": {"landing_page_url": "https://x",
                                     "source": {"display_name": "Advanced Science"}},
                "authorships": []}]}).encode(), "application/json", 200)
        if "wikipedia.org" in url:
            return (b'{"query": {"search": []}}', "application/json", 200)
        if "searchindex.js" in url:
            return (b"Search.setIndex({})", "application/javascript")
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))

    # The work arrives twice, spelled two ways, from the two indexes the
    # search asks -- which is what the real APIs do with a registry DOI
    # (one answers the registrar's lower-case DOI, the other the
    # publisher's landing page under ``dx.doi.org``). The pool ``web_search``
    # ranks is assembled from exactly these two answers.
    one_work = [
        {"title": "Triazatruxene: a rigid donor for TADF",
         "url": "https://doi.org/10.1002/advs.201700989",
         "snippet": "Advanced Science, 2018", "source": "openalex"},
        {"title": "Triazatruxene: a rigid donor for TADF",
         "url": "https://dx.doi.org/10.1002/ADVS.201700989",
         "snippet": "Advanced Science, 2018", "source": "crossref"},
    ]

    def gather(query, fetch, clock, max_results, extra=None, always=None,
               metadata=None):
        # The real gather's call: one pool of every source that answered.
        return {"openalex": list(one_work[:1]), "crossref": list(one_work[1:])}

    monkeypatch.setattr(ss, "gather", gather)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    ssl_clear = ss._INDEX_CACHE
    ssl_clear.clear()
    w._QUERY_CACHE.clear()

    out = w.web_search("triazatruxene TADF donor", max_results=5)
    urls = [r["url"] for r in out.get("results") or []]
    assert urls, out
    # One work, one hit: the two spellings of the one DOI are one document.
    assert len(urls) == 1, f"the same work was served {len(urls)} times: {urls}"
    lowered = [u.lower() for u in urls]
    assert len(lowered) == len(set(lowered)), urls
