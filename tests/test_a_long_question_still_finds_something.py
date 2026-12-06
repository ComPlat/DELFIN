"""With DuckDuckGo refusing automated requests (HTTP 202), the keyless
fallbacks are the search. Pi, 2026-12-04: "Chemotion ELN elektronisches
Laborbuch open source KIT Stuttgart Ruby on Rails MongoDB" found nothing
in OpenAlex nor in Wikipedia's title prefixes, and the person was told the
search was unavailable. Wikipedia's full-text search finds Chemotion, and
a question that matches nothing as a whole is tried by its leading terms.
"""

import json
import socket
import urllib.parse

import pytest

from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _resolvable_hosts(monkeypatch):
    """``_check_url`` resolves every host to reject private IPs (DNS
    rebinding), and this file's doubles replace only ``_fetch_bytes`` --
    so the resolver reaches the real DNS and every answer dies as
    ``DNS lookup failed`` in the cage. A recorded public address keeps the
    address checks running, offline."""
    def fake(host, *args, **kwargs):
        return [(socket.AF_INET, socket.SOCK_STREAM, 6, "",
                 ("93.184.216.34", 443 if not args else args[0]))]

    monkeypatch.setattr(socket, "getaddrinfo", fake)


_CHALLENGE = (b"<html><body>anomaly</body></html>", "text/html", 202)
_LONG_QUESTION = ("Chemotion ELN elektronisches Laborbuch open source KIT Stuttgart "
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
        if any(s in url for s in _NEW_SOURCES):
            raise TimeoutError("not recorded: no answer from this source")
        raise AssertionError(url)
    return fetch, calls


#: The sources search_sources adds (#1040 follow-up). They are asked once,
#: for the whole question, at the same time as the two indexes; the bounds
#: below are about the indexes and their narrowing.
_NEW_SOURCES = ("api.stackexchange.com", "api.github.com", "searchindex.js")


def _indexes_only(urls):
    return [u for u in urls if not any(s in u for s in _NEW_SOURCES)]


def _new_sources_once(urls):
    new = [u for u in urls if any(s in u for s in _NEW_SOURCES)]
    return len(new) == len(set(new)) and len(new) <= 4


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
    out = w.web_search(_LONG_QUESTION)
    assert not out.get("error"), out
    assert out["searched_for"] == "Chemotion ELN elektronisches"
    assert "Chemotion ELN elektronisches" in out["note"] and "Wikipedia" in out["note"]
    assert out["query"] == _LONG_QUESTION
    # The whole question first, in every index, before any shorter one.
    first_short = next(i for i, (_, q) in enumerate(asked) if q != _LONG_QUESTION)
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
    out = w.web_search(_LONG_QUESTION)
    assert out.get("error") and "anti-bot challenge" in out["error"]
    # Bounded: the whole question and two shorter ones, four requests each.
    assert len([c for c in _indexes_only(calls) if "duckduckgo" not in c]) <= 12
    assert _new_sources_once(calls)


# ---------------------------------------------------------------------------
# One time limit for the whole search
# ---------------------------------------------------------------------------
#
# A narrowed attempt is up to four requests (OpenAlex, two full-text
# searches, the title search). Checking the clock only before a shorter
# query starts let one search run 5.8 s at timeout_s=1 (about 87 s at the
# default 15 s). Every request now gets what is left of one limit.

def _slow_backends(whole_query_answers_empty):
    """DuckDuckGo refuses at once; every keyless index waits out the
    timeout it is given and fails -- or, with *whole_query_answers_empty*,
    answers the whole query empty after 0.45 of the timeout."""
    import time

    sent = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        sent.append(url)
        q = _q(url, "search") or _q(url, "srsearch")
        if whole_query_answers_empty and q == _LONG_QUESTION:
            time.sleep(0.45 * timeout_s)
            if "api.openalex.org" in url:
                return (b'{"results": []}', "application/json", 200)
            if _q(url, "list") == "search":
                return (_fulltext(), "application/json", 200)
            return (json.dumps([q, [], [], []]).encode(), "application/json", 200)
        time.sleep(timeout_s)
        raise TimeoutError("timed out")
    return fetch, sent


def _timed_search(monkeypatch, fetch, timeout_s=1):
    import time

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    t0 = time.monotonic()
    out = w.web_search(_LONG_QUESTION, timeout_s=timeout_s)
    return out, time.monotonic() - t0


def test_a_search_whose_indexes_all_time_out_ends_at_its_limit(monkeypatch):
    fetch, sent = _slow_backends(whole_query_answers_empty=False)
    out, wall = _timed_search(monkeypatch, fetch)
    assert wall <= 2 * 1 + 0.5, (wall, len(sent))
    assert len(_indexes_only(sent)) <= 3, sent
    assert _new_sources_once(sent), sent
    assert out.get("error") and "time limit" in out["error"], out


def test_a_slow_empty_answer_leaves_no_time_for_four_more_requests(monkeypatch):
    fetch, sent = _slow_backends(whole_query_answers_empty=True)
    out, wall = _timed_search(monkeypatch, fetch)
    assert wall <= 2 * 1 + 0.5, (wall, len(sent))
    assert len(_indexes_only(sent)) <= 6, sent
    assert _new_sources_once(sent), sent
    assert out.get("error") and "time limit" in out["error"], out


def test_what_was_found_before_the_limit_is_returned_and_says_so(monkeypatch):
    """OpenAlex answers, Wikipedia never does: the papers come back, with a
    note that not every index was asked."""
    import time

    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.openalex.org" in url:
            return (json.dumps({"results": [
                {"title": "Synthese", "doi": "https://doi.org/10.1/x",
                 "primary_location": {}, "authorships": []}]}).encode(),
                "application/json", 200)
        time.sleep(timeout_s)
        raise TimeoutError("timed out")
    out, wall = _timed_search(monkeypatch, fetch)
    assert wall <= 2 * 1 + 0.5, wall
    assert [h["title"] for h in out["results"]] == ["Synthese"]
    assert "time limit" in out["note"], out


# ---------------------------------------------------------------------------
# The note names the reason the web search gave nothing
# ---------------------------------------------------------------------------

def _narrowing_answer(kind, q):
    if kind == "wiki-en" and q == "Chemotion ELN elektronisches":
        return _fulltext("List of electronic laboratory notebook software packages")
    return _nothing(kind, q)


def test_a_refused_web_search_is_called_refused(monkeypatch):
    fetch, _ = _backends(_narrowing_answer)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search(_LONG_QUESTION)
    assert "refused automated requests" in out["note"], out


def test_a_web_search_that_found_nothing_is_not_called_refused(monkeypatch):
    refusing, _ = _backends(_narrowing_answer)

    def fetch(url, timeout_s, want_status=False):
        if "duckduckgo.com/html" in url:
            return (b"<html><body>No results found.</body></html>", "text/html", 200)
        return refusing(url, timeout_s, want_status)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    out = w.web_search(_LONG_QUESTION)
    assert out["searched_for"] == "Chemotion ELN elektronisches"
    assert "refused" not in out["note"], out["note"]
    assert "found nothing" in out["note"], out["note"]


# ---------------------------------------------------------------------------
# Wikimedia and OpenAlex are told which tool is calling
# ---------------------------------------------------------------------------

def _sent_user_agent(monkeypatch, url):
    seen = {}

    class _Resp:
        headers = {"Content-Type": "application/json"}
        status = 200

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self, n):
            return b"{}"

    class _Opener:
        def open(self, req, timeout):
            seen["ua"] = req.get_header("User-agent")
            return _Resp()
    monkeypatch.setattr(w, "_guarded_opener", lambda: _Opener())
    w._fetch_bytes(url, 1)
    return seen["ua"]


def test_wikimedia_and_openalex_get_a_tool_user_agent_with_a_contact(monkeypatch):
    for url in ("https://en.wikipedia.org/w/api.php?action=query",
                "https://de.wikipedia.org/w/api.php?action=query",
                "https://api.openalex.org/works?search=x"):
        ua = _sent_user_agent(monkeypatch, url)
        assert ua.startswith("DELFIN/"), (url, ua)
        assert "https://github.com/ComPlat/DELFIN" in ua, (url, ua)
        assert "Chrome" not in ua and "@" not in ua, (url, ua)


def test_duckduckgo_keeps_the_browser_shaped_user_agent(monkeypatch):
    ua = _sent_user_agent(monkeypatch, "https://duckduckgo.com/html/?q=x")
    assert ua == w._USER_AGENT and "Chrome/" in ua
