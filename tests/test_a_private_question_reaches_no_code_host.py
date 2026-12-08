"""A private question is never sent to a code host, and an error is.

Measured 2026-12-05 (PR #1070 review, reworked here): GitHub's ISSUE search was
asked whenever the question named a program -- ``orca``, ``xtb``, ``python`` --
because the gate was ``qterms & DOCS keys``. Every one of these went out whole:

* "ORCA optimisation of tris(bipyridine)ruthenium(II) for my unpublished
  complex"  -> ``api.github.com/search/issues?q=<the whole question>``
* "crest conformer sampling keywords"      -> ``...?q=keywords``
* "why is my ORCA job not starting"        -> ``...?q=`` (``not`` is a
  stopword, and the narrowing found nothing else)

The gate is now a real error text: a quoted message, or at least two specific
error words. The issue search is then asked with the NARROWED text, and not at
all when there is nothing to narrow to.

Every test drives ``web_search`` -- the tool the model calls -- with the
network replaced by a recording fake.
"""

from __future__ import annotations

import json
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No live engine, no DNS, no remembered pause between tests."""
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")


def _record(monkeypatch, *, issues=None):
    """A recording ``_fetch_bytes``. Returns the list of URLs it was asked."""
    sent: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.stackexchange.com" in url:
            return (json.dumps({"items": [], "quota_remaining": 290}).encode(),
                    "application/json", 200)
        if "api.openalex.org" in url:
            return (b'{"results": []}', "application/json", 200)
        if "api.github.com/search/issues" in url:
            return (json.dumps({"items": issues or []}).encode(),
                    "application/json", 200)
        if "api.github.com" in url:
            return (b'{"items": []}', "application/json", 200)
        if "list=search" in url:
            return (b'{"query":{"search":[]}}', "application/json", 200)
        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            raise TimeoutError(url)
        raise TimeoutError("no recorded answer for " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


def _issue_queries(sent):
    """The ``q`` each GitHub ISSUE-search request carried."""
    out = []
    for url in sent:
        if "api.github.com/search/issues" not in url:
            continue
        q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("q", [""])[0]
        out.append(q)
    return out


# -- 1. a private chemistry question reaches no GitHub host --------------------

def test_an_unpublished_complex_reaches_no_github_host(monkeypatch):
    """RED on the base: this question was sent WHOLE to
    ``api.github.com/search/issues`` because it names ORCA."""
    sent = _record(monkeypatch)
    w.web_search("ORCA optimisation of tris(bipyridine)ruthenium(II) "
                 "for my unpublished complex")
    github = [u for u in sent if "github" in urllib.parse.urlparse(u).netloc
              or "api.github.com" in u]
    assert not github, f"a private question reached a code host: {github}"


def test_a_keyword_question_is_not_narrowed_to_junk_for_stack_exchange(monkeypatch):
    """The measured junk case: the CREST question was sent to Stack Exchange
    (and to GitHub's tracker) as ``q=keywords`` -- the narrowing produced a
    single code word, which finds every keyword question ever asked.

    A topical site is still asked, and with the QUESTION: ``mattermodeling``
    lists ``crest``/``conformer``, so it is the right place for this question.
    What must not travel is the narrowed fragment standing in for it."""
    assert ss.error_query("crest conformer sampling keywords") == ""
    sent = _record(monkeypatch)
    w.web_search("crest conformer sampling keywords")
    for url in sent:
        if "api.stackexchange.com" not in url:
            continue
        q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("q", [""])[0]
        assert q != "keywords", f"the junk narrowing was sent: {url}"
        assert "conformer" in q, f"the question itself was not sent: {url}"


# -- 2. a real error text does reach the tracker, narrowed --------------------

def test_a_pasted_error_reaches_github_issues_with_the_narrowed_text_only(monkeypatch):
    """The control for the two tests above: the source must stay open for the
    questions it exists for -- and carry only the quoted message, not the
    sentence around it."""
    sent = _record(monkeypatch, issues=[{
        "title": "terminated normally is missing",
        "html_url": "https://github.com/grimme-lab/xtb/issues/7",
        "repository_url": "https://api.github.com/repos/grimme-lab/xtb",
        "state": "closed", "comments": 2, "body": "ORCA aborted"}])
    out = w.web_search("ORCA run failed: 'terminated normally is missing'")
    queries = _issue_queries(sent)
    assert queries, f"an error question never reached the tracker: {sent}"
    assert queries[0] == "terminated normally is missing", queries
    assert "ORCA run failed" not in queries[0], queries
    assert out.get("results"), out


def test_two_specific_error_words_are_enough_without_quotes(monkeypatch):
    """A person who paraphrases an error instead of pasting it is still
    asking about an error. The gate is two specific words, not one."""
    sent = _record(monkeypatch)
    assert ss.carries_error_text("xtb crashed with a segfault after 3 cycles")
    w.web_search("xtb crashed with a segfault after 3 cycles")
    queries = _issue_queries(sent)
    assert queries, sent
    assert "segfault" in queries[0] and "crashed" in queries[0], queries


# -- 3. no empty and no junk query -------------------------------------------

def test_a_stopword_error_word_sends_no_empty_query(monkeypatch):
    """RED on the base: ``not`` is in STOPWORDS and was in the error words, so
    the narrowing produced ``''`` and Stack Exchange was asked ``q=``."""
    assert "not" in ss.STOPWORDS
    assert not ss.carries_error_text("why is my ORCA job not starting")
    assert ss.error_query("why is my ORCA job not starting") == ""
    sent = _record(monkeypatch)
    w.web_search("why is my ORCA job not starting")
    for url in sent:
        q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("q", [None])[0]
        if q is None:
            continue                      # a source that does not use ``q``
        assert q.strip(), f"an empty query was sent: {url}"
    assert not _issue_queries(sent), sent


def test_a_keyword_question_is_not_narrowed_to_its_keyword_word(monkeypatch):
    """RED on the base: ``keywords`` is a code word, so the CREST question was
    sent to GitHub's issue tracker as ``q=keywords`` -- a query that finds
    every keyword question ever asked, about nothing this person asked."""
    assert ss.error_query("crest conformer sampling keywords") == ""
    sent = _record(monkeypatch)
    w.web_search("crest conformer sampling keywords")
    assert _issue_queries(sent) == [], sent


def test_a_shouted_error_sentence_is_not_pasted_verbatim(monkeypatch):
    """The narrowing must still happen where it applies: an unquoted error
    sentence goes out as its error words, not as the sentence."""
    sent = _record(monkeypatch)
    w.web_search("ORCA terminated normally is missing and the run aborted "
                 "with SIGKILL on our cluster")
    queries = _issue_queries(sent)
    assert queries, sent
    assert "our cluster" not in queries[0], queries
    assert len(queries[0].split()) <= 6, queries
