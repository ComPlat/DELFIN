"""With DuckDuckGo refusing automated requests (HTTP 202), the keyless
fallbacks are the search. Pi, 2026-12-04: "Chemotion ELN elektronisches
Laborbuch open source KIT Stuttgart Ruby on Rails MongoDB" found nothing
in OpenAlex nor in Wikipedia's title prefixes, and the person was told the
search was unavailable. Wikipedia's full-text search finds Chemotion, and
a question that matches nothing as a whole is tried by its leading terms.
"""

import json
import urllib.parse

from delfin.agent import web_tools as w

_CHALLENGE = (b"<html><body>anomaly</body></html>", "text/html", 202)
_NICOLE = ("Chemotion ELN elektronisches Laborbuch open source KIT Stuttgart "
           "Ruby on Rails MongoDB")


def _q(url: str, key: str) -> str:
    return urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get(key, [""])[0]


def _fulltext(*titles):
    return json.dumps({"query": {"search": [
        {"title": t, "snippet": f"<span class=\"searchmatch\">{t}</span> text"}
        for t in titles]}}).encode()


def _backends(answer):
    """DuckDuckGo refuses; *answer(kind, query)* decides the rest."""
    calls = []

    def fetch(url, timeout_s, want_status=False):
        calls.append(url)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            return (answer("openalex", _q(url, "search")), "application/json", 200)
        if "wikipedia.org" in url and _q(url, "list") == "search":
            lang = urllib.parse.urlparse(url).hostname.split(".")[0]
            return (answer("wiki-" + lang, _q(url, "srsearch")), "application/json", 200)
        if "wikipedia.org" in url:
            return (answer("titles", _q(url, "search")), "application/json", 200)
        raise AssertionError(url)
    return fetch, calls


def _nothing(kind, q):
    return {"openalex": b'{"results": []}', "titles": json.dumps([q, [], [], []]).encode()
            }.get(kind, _fulltext())


def test_wikipedia_full_text_answers_what_title_prefixes_miss(monkeypatch):
    def answer(kind, q):
        if kind == "wiki-en" and q == "Chemotion ELN":
            return _fulltext("List of electronic laboratory notebook software packages")
        return _nothing(kind, q)
    fetch, _ = _backends(answer)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search("Chemotion ELN")
    assert not out.get("error"), out
    assert out["source"] == "wikipedia" and "searched_for" not in out
    hit = out["results"][0]
    assert hit["url"] == ("https://en.wikipedia.org/wiki/"
                          "List_of_electronic_laboratory_notebook_software_packages")
    assert "<span" not in hit["snippet"] and "Chemotion" not in hit["title"]


def test_the_german_wikipedia_is_asked_when_the_english_has_nothing(monkeypatch):
    def answer(kind, q):
        if kind == "wiki-de":
            return _fulltext("Elektronisches Laborbuch")
        return _nothing(kind, q)
    fetch, _ = _backends(answer)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search("elektronisches Laborbuch")
    assert out["results"][0]["url"] == "https://de.wikipedia.org/wiki/Elektronisches_Laborbuch"


def test_a_long_question_is_tried_by_its_leading_terms_and_says_so(monkeypatch):
    asked = []

    def answer(kind, q):
        asked.append((kind, q))
        if kind == "wiki-en" and q == "Chemotion ELN elektronisches":
            return _fulltext("List of electronic laboratory notebook software packages")
        return _nothing(kind, q)
    fetch, _ = _backends(answer)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search(_NICOLE)
    assert not out.get("error"), out
    assert out["searched_for"] == "Chemotion ELN elektronisches"
    assert "Chemotion ELN elektronisches" in out["note"] and "Wikipedia" in out["note"]
    assert out["query"] == _NICOLE
    # The whole question first, in every index, before any shorter one.
    first_short = next(i for i, (_, q) in enumerate(asked) if q != _NICOLE)
    assert {k for k, q in asked[:first_short]} == {"openalex", "wiki-en", "wiki-de", "titles"}


def test_an_article_comes_before_papers_that_merely_share_a_word(monkeypatch):
    def answer(kind, q):
        if kind == "openalex":
            return json.dumps({"results": [
                {"title": f"Synthese {i}", "doi": f"https://doi.org/10.1/{i}",
                 "primary_location": {}, "authorships": []} for i in range(4)]}).encode()
        if kind == "wiki-de":
            return _fulltext("Glovebox")
        return _nothing(kind, q)
    fetch, _ = _backends(answer)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search("Was ist eine Glovebox", max_results=4)
    assert out["source"] == "wikipedia+openalex"
    assert [h["title"] for h in out["results"]] == ["Glovebox", "Synthese 0", "Synthese 1", "Synthese 2"]


def test_filler_words_are_not_what_is_searched_for():
    assert w._narrower("Hallo, erzähl mir was über chemotion") == ["chemotion"]
    assert w._narrower("what is the xtb GFN2 method") == ["xtb GFN2 method", "xtb"]
    assert w._narrower("xtb") == []


def test_nothing_anywhere_is_still_a_refusal_not_an_empty_answer(monkeypatch):
    fetch, calls = _backends(_nothing)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search(_NICOLE)
    assert out.get("error") and "anti-bot challenge" in out["error"]
    # Bounded: the whole question and two shorter ones, four requests each.
    assert len([c for c in calls if "duckduckgo" not in c]) <= 12
