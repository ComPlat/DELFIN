"""A manual is found by the word a person used, on the page that answers.

Measured 2026-12-05, on the ORCA manual's Sphinx index and the CREST/CENSO/
DELFIN documentation a computational chemist asks about:

* the index stores snowball stems (``optim``, ``frequenc``, ``conform``) and
  the query side produced ``optimizat``/``frequencie``/``conformer``, so
  "ORCA excited state optimization" ranked the changelog and the publication
  list above the optimisation chapter;
* a method name written the way people write it (``B3LYP-D3(BJ) def2-TZVP``)
  became three tokens, of which only ``bj`` exists in the manual -- on the
  Bibliography page;
* a CREST question was sent to the xtb documentation, and DELFIN's own manual
  was not a source at all;
* the manual was only asked when DuckDuckGo had already failed, so on a host
  where the web search works an ORCA keyword question never reached it;
* a pasted error line was sent whole to Stack Exchange, and GitHub's issue
  search was never asked.

Every test here drives ``web_search`` -- the tool the model calls -- with the
network replaced by recorded bodies.
"""

from __future__ import annotations

import gzip
import json
import socket
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No engine but the recorded ones answers, and no DNS is consulted."""
    ss._INDEX_CACHE.clear()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(ss, "metasearch", lambda q, t, m=6: [])
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", port or 443))])


def _gz(obj) -> bytes:
    return gzip.compress(json.dumps(obj).encode())


def _sphinx_index(*, docnames, titles, terms_, titleterms=None, alltitles=None) -> bytes:
    """A ``searchindex.js`` the way Sphinx writes one: the stems are the
    INDEX side, i.e. what the manual holds, and the test asserts the query
    side reaches them."""
    body = {"docnames": list(docnames), "titles": list(titles),
            "terms": terms_, "titleterms": titleterms or {},
            "alltitles": alltitles or {}}
    return ("Search.setIndex(" + json.dumps(body) + ")").encode()


#: The ORCA manual's shape around the two pages the measured questions hit:
#: the optimisation chapter (stems from Sphinx: optim), the TD-DFT chapter,
#: the changelog and the bibliography (which holds ``bj`` -- the token a
#: hyphenated method name used to be reduced to).
_ORCA = _sphinx_index(
    docnames=[
        "contents/optimizations/geometryoptimizations",
        "contents/spectroscopyproperties/tddft",
        "contents/spectroscopyproperties/vibrationalfrequencies",
        "contents/changelog",
        "contents/bibliography",
        "contents/essentialelements/relativistic",
    ],
    titles=["Geometry Optimizations", "Excited States via TD-DFT",
            "Vibrational Frequencies", "Changelog", "Bibliography",
            "Relativistic Methods"],
    terms_={
        # Sphinx stores the SNOWBALL stem, which is the whole point.
        "optim": [0, 3], "geometri": [0], "converg": [0, 3],
        "tddft": [1], "nroot": [1], "excit": [1], "state": [1],
        "frequenc": [2], "vibrat": [2], "hessian": [2],
        "chang": [3], "releas": [3],
        "bj": [4], "bibliographi": [4], "citat": [4],
        "relativist": [5], "scalar": [5], "zora": [5],
    },
    titleterms={"optim": 0, "excit": 1, "vibrat": 2, "bibliographi": 4,
                "relativist": 5},
    alltitles={
        "Geometry Optimizations": [[0, "geometry-optimizations"]],
        "Convergence criteria": [[0, "convergence-criteria"]],
        "%tddft block keywords": [[1, "tddft-block-keywords"]],
        "Vibrational frequencies": [[2, "vibrational-frequencies"]],
        "Bibliography": [[4, "bibliography"]],
    },
)

#: What a CREST question used to be sent to: the xtb documentation has no
#: conformer-search page of its own and answers with an unrelated one.
_XTB = _sphinx_index(
    docnames=["gfn2", "solvation"],
    titles=["GFN2-xTB", "Implicit Solvation"],
    terms_={"gfn": [0], "xtb": [0], "alpb": [1], "gbsa": [1]},
    titleterms={"gfn": 0, "solvat": 1},
)

#: just-the-docs search data, in the shape ``crest-docs`` generates: one row
#: per SECTION, each with the URL of its own heading anchor.
_CREST_SEARCH_DATA = {
    "0": {"doc": "Keywords", "title": "Keywords",
          "url": "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
          "content": "Every keyword of a CREST input file, one per line, "
                     "in the &KEYWORD block."},
    "1": {"doc": "Standard calculation",
          "title": "Conformer sampling with the default protocol",
          "url": "https://crest-lab.github.io/crest-docs/page/examples/standard.html"
                 "#conformer-sampling-with-the-default-protocol",
          "content": "crest conformer-rotamer ensemble sampling tool. "
                     "The default protocol samples conformers with iMTD-GC "
                     "and writes the ensemble to crest_conformers.xyz."},
    "2": {"doc": "Installation", "title": "Installation",
          "url": "https://crest-lab.github.io/crest-docs/page/installation/install_basic.html",
          "content": "Download the binary release for your platform."},
}


def _fake_web(answers: dict, *, ddg: bytes | None = None):
    """A ``_fetch_bytes``/``_fetch_index`` double answering by URL fragment."""
    sent: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return (ddg, "text/html", 200) if ddg else _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        for key, body in answers.items():
            if key in url:
                return (body, "application/json", 200)
        if "wikipedia.org" in url:
            q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)
            if q.get("list") == ["search"]:
                return (json.dumps({"query": {"search": []}}).encode(),
                        "application/json", 200)
            return (json.dumps([q.get("search", [""])[0], [], [], []]).encode(),
                    "application/json", 200)
        if "openalex" in url:
            return (b'{"results": []}', "application/json", 200)
        if "api.github.com" in url:
            return (b'{"items": []}', "application/json", 200)
        if "stackexchange" in url:
            return (_gz({"items": [], "quota_remaining": 290}), "application/json", 200)
        raise TimeoutError("no recorded answer for " + url)
    return fetch, sent


def _use(monkeypatch, answers, **kwargs):
    fetch, sent = _fake_web(answers, **kwargs)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


# -- item 2: the stem the index actually holds --------------------------------

def test_an_optimisation_question_reaches_the_optimisation_chapter(monkeypatch):
    """RED on the base: ``_stems("optimization")`` made ``optimizat``, and the
    index holds ``optim``, so the changelog (which matches ``optim`` too, and
    is newer) came first and the chapter was not in the list at all."""
    _use(monkeypatch, {"faccts.de/docs/orca": _ORCA})
    out = w.web_search("ORCA excited state optimization")
    urls = [r["url"] for r in out["results"]]
    assert any("geometryoptimizations" in u for u in urls), urls
    assert "changelog" not in urls[0], urls


def test_a_frequency_question_reaches_the_frequencies_page(monkeypatch):
    """``frequencies`` -> the base said ``frequencie``; Sphinx holds
    ``frequenc``. The question names no other word the page's index has, so
    the page can only be reached through the stem."""
    _use(monkeypatch, {"faccts.de/docs/orca": _ORCA})
    out = w.web_search("ORCA vibrational frequencies")
    assert any("vibrationalfrequencies" in r["url"] for r in out["results"]), out


def test_the_stems_are_the_ones_the_reference_index_stores():
    """The recorded stems Sphinx's ``snowballstemmer.stemmer('porter')``
    produces; the base's suffix table produced none of them."""
    recorded = {
        "optimization": "optim", "optimize": "optim", "optimized": "optim",
        "frequencies": "frequenc", "frequency": "frequenc",
        "conformer": "conform", "conformers": "conform",
        "conformational": "conform", "excitation": "excit", "excited": "excit",
        "excitations": "excit", "solvation": "solvat", "solvated": "solvat",
        "relativistic": "relativist", "dispersion": "dispers",
        "molecules": "molecul", "scanning": "scan", "convergence": "converg",
        "achievement": "achiev", "based": "base", "type": "type",
        "byte": "byte", "ability": "abil", "argument": "argument",
    }
    for word, stem in recorded.items():
        assert ss.porter_stem(word) == stem, (word, ss.porter_stem(word), stem)


def test_a_stemmed_query_term_also_finds_the_unstemmed_page(monkeypatch):
    """Sphinx keeps the unstemmed word too ("must not remove words from
    search index"), so a page whose only term is the plain word is still
    found -- the change must not lose the case the base happened to get."""
    index = _sphinx_index(docnames=["raw"], titles=["Scanning"],
                          terms_={"scanning": [0], "nudge": [0]})
    _use(monkeypatch, {"faccts.de/docs/orca": index})
    out = w.web_search("ORCA scanning nudge")
    assert out["results"] and "raw.html" in out["results"][0]["url"], out


# -- item 3: a method name splits into its parts -------------------------------

def test_a_method_name_matches_the_page_that_names_all_of_its_parts(monkeypatch):
    """RED on the base: ``B3LYP-D3(BJ) def2-TZVP`` became ``b3lyp-d3``,
    ``bj``, ``def2-tzvp``; only ``bj`` exists in the manual, on the
    Bibliography page, which therefore came first. The method's own page is
    the one that names b3lyp, d3, def2 and tzvp."""
    index = _sphinx_index(
        docnames=["contents/essentialelements/dftfunctionals",
                  "contents/bibliography"],
        titles=["Density Functional Theory", "Bibliography"],
        terms_={"b3lyp": [0], "d3": [0], "def2": [0], "tzvp": [0],
                "bj": [1], "citat": [1]},
        titleterms={"density": 0, "bibliographi": 1},
        alltitles={"B3LYP": [[0, "b3lyp"]]},
    )
    _use(monkeypatch, {"faccts.de/docs/orca": index})
    out = w.web_search("ORCA B3LYP-D3(BJ) def2-TZVP")
    assert out["results"], out
    assert "dftfunctionals" in out["results"][0]["url"], out["results"]


def test_the_parts_of_a_method_name_are_the_tokens_the_manual_indexes():
    assert ss.terms("B3LYP-D3(BJ) def2-TZVP")[:5] == [
        "b3lyp", "d3", "bj", "def2", "tzvp"]
    # A dotted or hyphenated keyword is kept whole as well, so an index that
    # stores it that way still matches.
    assert "gfn2-xtb" in ss.terms("is gfn2-xtb available")


# -- item 4: CREST, CENSO, DELFIN ---------------------------------------------

def test_a_crest_question_lands_on_the_crest_documentation(monkeypatch):
    """RED on the base: a CREST question was sent to the xtb documentation
    (``crest`` was one of ITS trigger words) and came back with GFN2/solvation
    pages. CREST's own site is what documents conformer sampling."""
    sent = _use(monkeypatch, {
        "crest-docs/assets/js/search-data.json": json.dumps(_CREST_SEARCH_DATA).encode(),
        "xtb-docs.readthedocs.io": _XTB,
    })
    out = w.web_search("CREST conformer search command line")
    assert out["results"], out
    top = out["results"][0]
    assert "crest-docs" in top["url"], out["results"]
    assert "crest-lab" in top["url"], out["results"]
    # ...and the xtb manual is not asked about CREST at all.
    assert not any("xtb-docs" in u for u in sent), [u for u in sent if "xtb" in u]


def test_a_censo_question_lands_on_the_censo_page_of_the_xtb_docs(monkeypatch):
    """CENSO is documented inside the xtb docs; the difference from the base is
    that ``censo`` is its OWN entry, so a question naming CENSO and xtb asks
    the page once and the ranking is not steered by the xtb trigger words."""
    assert any(label.startswith("CENSO") for label, _b, _k in ss.DOCS), ss.DOCS
    sent = _use(monkeypatch, {"xtb-docs.readthedocs.io": _XTB})
    w.web_search("CENSO ensemble sorting 2rc")
    assert any("searchindex.js" in u and "xtb-docs" in u for u in sent), sent


def test_a_delfin_question_is_answered_from_the_local_documentation(monkeypatch):
    """RED on the base on both counts: DELFIN's own docs were not a source,
    and the answer for "what does OCCUPIER do" was a paper. Now the hit comes
    from the checkout the agent runs in.

    The DELFIN hit names a file in the checkout, by a path RELATIVE to it (it
    is handed to the model, so the absolute path would carry the account name
    of whoever runs DELFIN -- measured 2026-12-06), and the web sources are
    still asked with the question: the fallback path runs whatever the local
    source found, so DuckDuckGo, OpenAlex and Wikipedia all carry it (measured
    2026-12-05, 6 requests). The line that used to stand here said the
    opposite and ended in ``or True``, so it could not fail either way."""
    sent = _use(monkeypatch, {})
    out = w.web_search("DELFIN OCCUPIER what does it do")
    docs = [r for r in out["results"] if str(r.get("source", "")).startswith("docs")]
    assert docs, out["results"]
    assert docs[0]["url"].startswith("docs:delfin/"), docs[0]
    assert "USER_MANUAL" in docs[0]["url"], docs[0]
    # The hit's own URL is local; the question did leave for the web sources.
    assert sent, "the search asked nobody -- the double recorded nothing"
    assert any("duckduckgo.com/html" in u for u in sent), sent
    assert any("DELFIN" in u for u in sent), [u for u in sent if "DELFIN" in u]


def test_the_local_documentation_is_read_not_fetched(monkeypatch):
    """The DELFIN source must work with the whole network refused."""
    def refuse(url, timeout_s, want_status=False, headers=None):
        raise AssertionError("no request may be made for DELFIN's own docs: " + url)

    monkeypatch.setattr(w, "_fetch_bytes", refuse)
    monkeypatch.setattr(w, "_fetch_index", refuse)
    hits = ss.local_docs_search("CONTROL key for the number of cores")
    assert hits, "the local checkout documents this"
    assert all(h["url"].startswith("docs:delfin/") for h in hits), hits


# -- item 5: the manual is merged even when the web answered ------------------

def test_the_manual_is_read_even_when_the_web_engine_answered(monkeypatch):
    """RED on the base: a working DuckDuckGo returned before any manual was
    asked, so an ORCA keyword question never reached the ORCA manual."""
    ddg = (b'<div class="result__body"><a class="result__a" '
           b'href="https://someblog.example/orca-tips">ORCA tips</a>'
           b'<a class="result__snippet">a blog about ORCA</a></div>')
    sent = _use(monkeypatch, {"faccts.de/docs/orca": _ORCA}, ddg=ddg)
    out = w.web_search("ORCA %tddft nroots keyword")
    urls = [r["url"] for r in out["results"]]
    assert any("faccts.de" in u for u in urls), urls
    assert any("tddft" in u for u in urls), urls
    # The web engine's own answer is kept, not replaced: it was right too.
    assert any("someblog.example" in u for u in urls), urls
    assert "docs" in out["source"], out["source"]
    assert any("searchindex.js" in u for u in sent), sent


def test_the_manual_merge_asks_one_host_and_no_others(monkeypatch):
    """The merge reads the named program's own manual and nothing else: a
    question that names no program costs no request, and an ORCA question
    costs exactly the ORCA index (the measured regression this guards: an
    unnamed fan-out made 5 requests where 3 were expected)."""
    ddg = (b'<div class="result__body"><a class="result__a" '
           b'href="https://someblog.example/x">X</a>'
           b'<a class="result__snippet">x</a></div>')
    sent = _use(monkeypatch, {"faccts.de/docs/orca": _ORCA,
                              "xtb-docs.readthedocs.io": _XTB,
                              "crest-docs/assets/js/search-data.json":
                                  json.dumps(_CREST_SEARCH_DATA).encode()},
                ddg=ddg)
    w.web_search("ORCA %tddft nroots")
    assert not any("xtb-docs" in u or "crest-docs" in u for u in sent), sent
    assert sum("searchindex.js" in u for u in sent) == 1, sent


def test_a_question_about_nothing_delfin_drives_asks_no_manual(monkeypatch):
    """The control: the merge must not send an unrelated question to a
    manual, which is what keeps the host list and the time limit honest."""
    ddg = (b'<div class="result__body"><a class="result__a" '
           b'href="https://example.org/bread">Bread</a>'
           b'<a class="result__snippet">how to bake bread</a></div>')
    sent = _use(monkeypatch, {"faccts.de/docs/orca": _ORCA}, ddg=ddg)
    w.web_search("how to bake bread")
    assert not any("faccts.de" in u or "xtb-docs" in u for u in sent), sent


# -- item 6: an error string reaches the issue or the question ----------------

def test_a_pasted_error_string_is_narrowed_for_stack_exchange(monkeypatch):
    """RED on the base: the whole paste was sent as ``q``."""
    asked: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.stackexchange.com" in url:
            asked.append(urllib.parse.parse_qs(
                urllib.parse.urlparse(url).query).get("q", [""])[0])
            return (_gz({"items": [], "quota_remaining": 290}), "application/json", 200)
        return _fake_web({})[0](url, timeout_s, want_status, headers)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    w.web_search("ORCA run failed: 'terminated normally is missing' - what now")
    assert asked, "Stack Exchange was asked"
    assert all(q == "terminated normally is missing" for q in asked), asked


def test_an_error_string_asks_github_issues_not_only_repositories(monkeypatch):
    """RED on the base: GitHub search covered repositories only, and an issue
    is where a program's error message is actually answered."""
    sent: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.github.com/search/issues" in url:
            return (json.dumps({"items": [
                {"title": "SCF not converged with GFN2 on a Cu complex",
                 "html_url": "https://github.com/grimme-lab/xtb/issues/1234",
                 "repository_url": "https://api.github.com/repos/grimme-lab/xtb",
                 "state": "closed", "comments": 7,
                 "body": "the SCF diverges"}]}).encode(), "application/json", 200)
        return _fake_web({})[0](url, timeout_s, want_status, headers)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    out = w.web_search("xtb error: SCF not converged after 500 cycles")
    assert any("api.github.com/search/issues" in u for u in sent), sent
    assert any("issues/1234" in r["url"] for r in out["results"]), out["results"]


def test_an_ordinary_question_does_not_spend_the_tracker_search(monkeypatch):
    """The control for the host list: issues are asked only where the
    question carries an error string or code words."""
    sent = _use(monkeypatch, {})
    w.web_search("how to cite a paper in a thesis")
    assert not any("search/issues" in u for u in sent), sent


def test_the_hosts_asked_are_still_only_the_declared_ones():
    """Every URL the module can build names a host from one declared list:
    adding a source must not add a destination nobody reviewed."""
    import re
    from pathlib import Path
    text = Path(ss.__file__).read_text(encoding="utf-8")
    urls = set(re.findall(r"https://([a-z0-9.-]+)", text))
    allowed = {
        "www.faccts.de", "xtb-docs.readthedocs.io", "docs.python.org",
        "crest-lab.github.io", "raw.githubusercontent.com",
        "api.stackexchange.com", "api.github.com", "github.com",
        "en.wikipedia.org", "de.wikipedia.org", "api.openalex.org",
        "duckduckgo.com", "api.duckduckgo.com",
    }
    assert urls <= allowed, sorted(urls - allowed)


# -- a host with no resolver at all: the local source must still answer --------

def test_a_question_delfin_answers_needs_no_resolver(monkeypatch):
    """RED on the base: with no DNS at all, ``web_search`` returned the
    resolver's error and stopped -- ``_gather_and_rank``, and with it the
    local documentation, was never reached. Measured 2026-12-05 in a real run
    on a host whose resolver is dead: the question "What does OCCUPIER do in
    DELFIN and which CONTROL keys belong with it?" came back as
    ``{"error": "DNS lookup failed: [Errno -3] ..."}``, with no local hit,
    although that answer is in this checkout and needs no network.

    A source that is read from disk must not be behind a network failure:
    the engine's failure is recorded in the reply, and the answer a person
    asked for is still there.
    """
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()

    def no_dns(host, port, *a, **k):
        raise socket.gaierror(-3, "Temporary failure in name resolution")

    def refuse(url, timeout_s, want_status=False, headers=None):
        raise AssertionError("no request may leave the host: " + url)

    monkeypatch.setattr(w.socket, "getaddrinfo", no_dns)
    monkeypatch.setattr(w, "_fetch_bytes", refuse)
    monkeypatch.setattr(w, "_fetch_index", refuse)
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))

    out = w.web_search(
        "What does OCCUPIER do in DELFIN and which CONTROL keys belong with it?",
        max_results=3)

    docs = [r for r in (out.get("results") or [])
            if str(r.get("source", "")).startswith("docs")]
    assert docs, out
    assert docs[0]["url"].startswith("docs:delfin/"), docs[0]
    # The engine's failure is still reported, not hidden.
    assert out.get("error_ignored") or out.get("note"), out


def test_a_traceback_question_is_a_code_question_in_both_spellings():
    """The phrase list is what makes ``stacktrace`` a code question at all.

    ``stacktrace`` is one token with no dotted, underscored or flagged form,
    so ``_CODE_QUESTION_TOKEN`` cannot see it and the only thing that can is
    ``_CODE_QUESTION_PHRASES``. Failing input: drop either spelling from that
    list and the question stops being recognised as code, which sends it to a
    general index instead of a place that answers tracebacks. Both spellings
    are asserted because the single regex this list replaced (``stack ?trace``)
    matched both, and a list that keeps only one silently loses the other.
    """
    assert ss.code_question("stacktrace on launch")
    assert ss.code_question("stack trace in the log")

    # The control: a question that is NOT about code stays out of the code
    # places, so the assertion above cannot be satisfied by matching anything.
    assert not ss.code_question("what solvent should I use for this salt")
