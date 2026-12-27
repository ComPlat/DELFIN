"""web_search keeps its promise to the person who called it.

Every defect pinned here was measured on the base (2026-12-05, PR #1046):

* the whole-call deadline did nothing. ``gather`` used the pool as a context
  manager, and leaving a ``with`` block calls ``shutdown(wait=True)``, so a
  slow source was waited for whatever ``wait(timeout=...)`` said: 4.0 s of
  wall time at a 2 s limit, 8.0 s at 4 s, about a minute at the default.
* the metasearch ran because the library was installed, not because anyone
  asked, and under a random browser identity of its own.
* every question was sent to GitHub, including a compound name a code host
  has nothing to say about; one question reached 8 hosts.
* a repository that merely shares a name with the subject outranked the
  article that answers the question.
* a manual hit's snippet was generated from the words it matched, so it was
  relevant by construction and the top prior put "Abbreviations" first.
* a Stack Exchange ``backoff`` / ``throttle_violation`` was dropped on the
  floor and the refusal blamed only DuckDuckGo.
* a compressed API body was expanded with no cap at all (194 KB -> 200 MB).

The network is replaced by recorded answers throughout: nothing here touches
a socket, no test depends on what this machine can resolve, and no test
depends on a package being installed (the ``ddgs`` stand-in is put into
``sys.modules`` by the test that needs it).
"""

from __future__ import annotations

import gzip
import json
import sys
import threading
import time
import types
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)
_JSON_OK = (b'{"items": []}', "application/json", 200)


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No sockets, no live metasearch, no remembered Stack Exchange pause."""
    ss._INDEX_CACHE.clear()
    # A symbol this package adds; on the base it does not exist yet, and a
    # test that cannot even start reports the wrong reason for being red.
    getattr(ss, "forget_stackexchange_pause", lambda: None)()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    # The address checks are exercised elsewhere; here they would only ask DNS
    # what this machine can resolve, and the recorded answers never leave.
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "on")
    yield
    sys.modules.pop("ddgs", None)


def _fake_ddgs(sleep_s: float):
    """A ``ddgs`` stand-in that sleeps instead of searching."""
    module = types.ModuleType("ddgs")

    class DDGS:
        def __init__(self, *a, **k):
            DDGS.last_kwargs = dict(k)

        def text(self, query, **kwargs):
            DDGS.last_kwargs = dict(kwargs)
            time.sleep(sleep_s)
            return []

    module.DDGS = DDGS
    return module


def _search_double(answers=None, seen=None):
    """A ``_fetch_bytes`` double; *seen* collects every URL it was asked for."""
    answers = answers or {}

    def fetch(url, timeout_s, want_status=False, headers=None):
        if seen is not None:
            seen.append(url)
        for key, answer in answers.items():
            if key in url:
                return answer
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.stackexchange.com" in url:
            return _JSON_OK
        if "api.openalex.org" in url:
            return (b'{"results": []}', "application/json", 200)
        if "list=search" in url:
            return (b'{"query":{"search":[]}}', "application/json", 200)
        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        if url.endswith("searchindex.js"):
            return (b"Search.setIndex({})", "application/javascript")
        raise TimeoutError(f"no recorded answer for {url}")
    return fetch


def _use(monkeypatch, answers=None, seen=None):
    fetch = _search_double(answers, seen)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return fetch


# -- 1. the deadline the docstring promises ------------------------------------

def _blocked_ddgs(started, release, finished):
    """A ``ddgs`` stand-in whose search does not end until *release* is set;
    *started* is set when it is asked, *finished* when it ends."""
    module = types.ModuleType("ddgs")

    class DDGS:
        def __init__(self, *a, **k):
            pass

        def text(self, query, **kwargs):
            started.set()
            release.wait()
            finished.set()
            return []

    module.DDGS = DDGS
    return module


def test_a_slow_source_does_not_hold_the_call_past_its_limit(monkeypatch):
    """``web_search`` says it ends within ``2 * timeout_s``. Measured on the
    base: 4.0 s of wall time at ``timeout_s=1``, because the pool was left
    through a ``with`` block that waits for its workers.

    Ordered by events, not by a stopwatch: the source cannot finish until the
    test releases it, so the call keeps its promise exactly when it returns
    while the source is still running. A call that waits for its workers
    instead sits until the backstop below releases the source, and then sees
    it finished."""
    started, release, finished = (threading.Event(), threading.Event(),
                                  threading.Event())
    sys.modules["ddgs"] = _blocked_ddgs(started, release, finished)
    _use(monkeypatch)
    # Only a call that waits for its workers ever gets here: without the
    # backstop it would hang the test instead of failing it.
    backstop = threading.Timer(30.0, release.set)
    backstop.daemon = True
    backstop.start()
    try:
        w.web_search("ORCA how to cancel a slurm job", timeout_s=1)
        held = finished.is_set()
        asked = started.wait(timeout=30.0)
    finally:
        backstop.cancel()
        release.set()
    assert asked, "the slow source was never asked -- the test measures nothing"
    assert not held, "the call waited for the slow source to finish"


def test_a_search_that_finishes_in_time_is_not_cut_short(monkeypatch):
    """The control: a fast source still answers. A deadline that cut
    everything off would pass the test above and fail this one."""
    sys.modules["ddgs"] = _fake_ddgs(sleep_s=0.0)
    article = json.dumps({"query": {"search": [
        {"title": "Handschuhkasten", "snippet": "Eine Glovebox ist ein Behaelter"}]}}).encode()
    _use(monkeypatch, {"de.wikipedia.org/w/api.php": (article, "application/json", 200)})
    out = w.web_search("Was ist eine Glovebox", timeout_s=5)
    assert out["results"][0]["title"] == "Handschuhkasten"


# -- 2. the metasearch is off unless asked for --------------------------------

def test_the_metasearch_is_off_unless_the_person_switches_it_on(monkeypatch):
    """An installed library is not consent. Measured on the base: with
    ``ddgs`` importable it ran, under a randomised browser identity."""
    built = []
    module = types.ModuleType("ddgs")

    class DDGS:
        def __init__(self, *a, **k):
            built.append((a, k))

        def text(self, query, **kwargs):
            built.append(kwargs)
            return []

    module.DDGS = DDGS
    sys.modules["ddgs"] = module
    monkeypatch.delenv("DELFIN_WEB_METASEARCH", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda *a, **k: {"agent": {}})
    assert ss.metasearch("compute a HOMO-LUMO gap in ORCA", 5) == []
    assert built == [], built


def test_the_switch_turns_the_metasearch_on_and_names_its_engines(monkeypatch):
    """The control for the test above: switched on, it runs -- and asks the
    engines ``METASEARCH_BACKENDS`` names, not whatever the library decides."""
    seen = {}
    module = types.ModuleType("ddgs")

    class DDGS:
        def __init__(self, *a, **k):
            pass

        def text(self, query, **kwargs):
            seen.update(kwargs)
            return []

    module.DDGS = DDGS
    sys.modules["ddgs"] = module
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {"web_metasearch": True}})
    monkeypatch.delenv("DELFIN_WEB_METASEARCH", raising=False)
    assert ss.metasearch("anything at all", 5) == []
    assert seen.get("backend") == ",".join(ss.METASEARCH_BACKENDS), seen
    assert "auto" not in str(seen.get("backend"))


# -- 3. only the declared hosts are asked -------------------------------------

def test_every_host_a_search_asks_is_on_the_declared_list(monkeypatch):
    """The list exists so that "which third parties see a query" is a
    decision, not an accident. Measured on the base: 10 requests to 8 hosts
    for one question, GitHub among them for a chemistry question."""
    seen = []
    _use(monkeypatch, seen=seen)
    w.web_search("ORCA TDDFT nroots keyword")
    hosts = {urllib.parse.urlparse(url).netloc for url in seen}
    declared = set(ss.search_hosts())
    assert hosts, "the search asked nobody -- the double recorded nothing"
    assert hosts <= declared, f"undeclared hosts were asked: {sorted(hosts - declared)}"
    assert "www.faccts.de" in declared


def test_a_compound_name_is_not_sent_to_a_code_host(monkeypatch):
    """A private compound name is not a programming question. GitHub is asked
    only when the question names a language, a tool or a file format."""
    seen = []
    _use(monkeypatch, seen=seen)
    w.web_search("synthesis of chloroauric acid glovebox")
    assert not any("api.github.com" in url for url in seen), seen


def test_a_programming_question_still_reaches_github(monkeypatch):
    """The control: the gate must not close the source for the questions it
    exists for."""
    seen = []
    _use(monkeypatch, seen=seen)
    w.web_search("python subprocess timeout in a slurm batch script")
    assert any("api.github.com" in url for url in seen), seen


# -- 4. the article outranks the namesake -------------------------------------

def _glovebox_answers():
    return {
        "api.github.com": (json.dumps({"items": [{
            "full_name": "acme/glovebox",
            "html_url": "https://github.com/acme/glovebox",
            "description": "Sandbox for running untrusted shell scripts",
            "stargazers_count": 300}]}).encode(), "application/json", 200),
        "openalex": (json.dumps({"results": [{
            "title": "Synthesis of air-sensitive complexes in a glovebox",
            "doi": "https://doi.org/10.1000/x", "publication_year": 2019}]}).encode(),
            "application/json", 200),
        "de.wikipedia.org": (json.dumps({"query": {"search": [{
            "title": "Handschuhkasten",
            "snippet": "Eine Glovebox ist ein Behaelter"}]}}).encode(),
            "application/json", 200),
    }


def test_the_article_outranks_a_namesake_repository(monkeypatch):
    """Measured on the base: ``['acme/glovebox', <paper>, 'Handschuhkasten']``.
    A shell-script sandbox that happens to be called "glovebox" is not an
    answer to "what is a glovebox"."""
    _use(monkeypatch, _glovebox_answers())
    out = w.web_search("Was ist eine Glovebox")
    titles = [r["title"] for r in out["results"]]
    assert titles, out
    assert titles[0] != "acme/glovebox", titles


def test_a_repository_that_names_the_question_is_still_ranked(monkeypatch):
    """The control for the source's prior: 0 must not mean "dropped". A
    repository whose name and description name the question keeps its place."""
    hits = [{"title": "acme/slurm-cancel", "url": "https://github.com/acme/slurm-cancel",
             "snippet": "cancel a slurm job from python", "source": "github"}]
    ranked = ss.rank("slurm cancel", hits, 5)
    assert [h["title"] for h in ranked] == ["acme/slurm-cancel"]


# -- 5. a manual hit ranks on what its index matched --------------------------

def test_a_manual_page_ranks_on_what_its_index_matched(monkeypatch):
    """Measured on the base: a handbook page whose snippet was generated from
    the matched words ranked above the article that answers the question."""
    docs_junk = {"title": "Abbreviations",
                 "url": "https://xtb-docs.readthedocs.io/en/latest/abbreviations.html",
                 "snippet": "xtb documentation index: crest, conformer, search",
                 "source": "docs", "_matched": {"crest"}, "_quality": 0.4}
    article = {"title": "Conformational isomerism",
               "url": "https://en.wikipedia.org/wiki/Conformational_isomerism",
               "snippet": "a conformer search with CREST explores rotamers",
               "source": "wikipedia"}
    ranked = ss.rank("crest conformer search", [docs_junk, article], 5)
    assert ranked[0]["title"] == "Conformational isomerism", ranked


def test_a_manual_page_that_names_the_question_still_ranks_first():
    """The control: a manual page that carries every asked word still wins,
    which is the whole reason the manual is consulted first."""
    page = {"title": "The %tddft block", "url": "https://www.faccts.de/docs/orca/x/tddft.html",
            "snippet": "ORCA manual index: nroots, tddft", "source": "docs",
            "_matched": {"orca", "tddft", "nroots"}, "_quality": 1.0}
    paper = {"title": "Benchmarking nroots", "url": "https://doi.org/10.1000/y",
             "snippet": "a study", "source": "openalex"}
    ranked = ss.rank("ORCA TDDFT nroots", [paper, page], 5)
    assert ranked[0]["source"] == "docs", ranked


def test_a_manual_page_is_found_through_the_index_and_not_its_snippet(monkeypatch):
    """Driven end to end: the page that carries both asked words is the one
    the index puts first, and its snippet no longer repeats the query."""
    index = "Search.setIndex(" + json.dumps({
        "docnames": ["abbreviations", "conformers"],
        "titles": ["Abbreviations", "Conformer search with CREST"],
        "terms": {"crest": [0, 1], "conformer": [1], "search": [0, 1]},
        "titleterms": {"conformer": 1, "search": 1},
        "alltitles": {"Conformer search": [[1, "conformer-search"]]},
    }) + ")"
    fetch = _use(monkeypatch, {"xtb-docs.readthedocs.io": (index.encode(), "application/javascript")})
    hits = ss.docs_search("crest conformer search", "xtb documentation",
                          "https://xtb-docs.readthedocs.io/en/latest/", fetch, 5)
    assert hits and hits[0]["url"].endswith("conformers.html#conformer-search"), hits
    assert "matches" not in hits[0]["snippet"], hits[0]["snippet"]


# -- 6. Stack Exchange says when it will not answer ---------------------------

def _throttled_answer():
    return (gzip.compress(json.dumps({
        "items": [], "backoff": 60, "quota_remaining": 0,
        "error_id": 502, "error_name": "throttle_violation"}).encode()),
        "application/json", 200)


def test_a_stack_exchange_backoff_is_remembered_and_named(monkeypatch):
    """Measured on the base: the ``backoff`` and the spent quota were dropped,
    the next question was asked again, and the refusal blamed only
    DuckDuckGo. The keyless quota is 300 a day per ADDRESS, shared on a
    cluster login node."""
    seen = []
    _use(monkeypatch, {"api.stackexchange.com": _throttled_answer()}, seen=seen)
    first = w.web_search("ORCA how to cancel a slurm job")
    after_first = sum("api.stackexchange.com" in u for u in seen)
    assert after_first >= 1, seen
    assert "Stack Exchange" in json.dumps(first), first
    seen.clear()
    w.web_search("ORCA how to cancel a slurm job again")
    assert not any("api.stackexchange.com" in u for u in seen), seen


def test_an_ordinary_stack_exchange_answer_does_not_pause_it(monkeypatch):
    """The control: a normal answer (quota left, no backoff) changes nothing."""
    seen = []
    ordinary = (gzip.compress(json.dumps({
        "items": [{"title": "How to cancel a Slurm job", "link": "https://unix.stackexchange.com/q/1",
                   "is_answered": True, "score": 5, "tags": ["slurm"]}],
        "quota_remaining": 290}).encode()), "application/json", 200)
    _use(monkeypatch, {"api.stackexchange.com": ordinary}, seen=seen)
    out = w.web_search("how to cancel a slurm job")
    assert out["results"], out
    assert ss.stack_exchange_paused() is None
    assert any("api.stackexchange.com" in u for u in seen)


# -- 7. a compressed body is not expanded past its cap ------------------------

def test_a_compressed_body_is_not_expanded_past_the_cap():
    """Measured on the base: a 194 KB body became 200 MB before JSON refused
    it. ``gzip.decompress`` has no limit of its own."""
    bomb = gzip.compress(b"\0" * 200_000_000)
    assert len(bomb) < w._MAX_BYTES          # it passes every size check
    t0 = time.monotonic()
    with pytest.raises(ValueError) as caught:
        ss._json(bomb)
    assert time.monotonic() - t0 < 5.0
    assert "expand" in str(caught.value) or "refused" in str(caught.value)


def test_an_ordinary_compressed_answer_is_read(monkeypatch):
    """The control: every Stack Exchange answer arrives gzipped, so a cap that
    refused gzip outright would break the source it protects."""
    assert ss._json(gzip.compress(b'{"items": []}')) == {"items": []}
    assert ss._json(b'{"items": []}') == {"items": []}


# -- 8. one definition of the index cap --------------------------------------

def test_the_index_cap_has_one_definition():
    """Two module-level ``_INDEX_MAX_BYTES = 8 * 1024 * 1024`` let a body be
    fetched under one limit and parsed under another. One object, imported."""
    assert ss._INDEX_MAX_BYTES is w._INDEX_MAX_BYTES
    assert ss._INDEX_MAX_BYTES == 8 * 1024 * 1024
