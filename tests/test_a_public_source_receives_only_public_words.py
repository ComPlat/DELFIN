"""A public search source receives no private text, and still gets the words.

Measured 2026-12-06 (second review of #1070, on main): ``web_search`` decides
per source what part of the question to carry, and only two of the nine decided
carefully. With every socket replaced by a recording fake, this question

    "xtb failed with invalid geometry for compound DX-4471 from Novartis
     batch 7"

reached ``api.github.com/search/repositories``, ``duckduckgo.com``,
``api.duckduckgo.com``, ``en/de.wikipedia.org`` and ``api.openalex.org``
VERBATIM -- the compound name, the customer name and the batch number in it.
Only Stack Exchange and the issue search got ``failed invalid``.

The fix is one function that decides what may leave (``public_query``), called
by every source. These tests drive ``web_search`` -- the tool the model calls
-- with a recording fake and assert on the URLs it produced, so no claim here
depends on a helper's own report.

RED on the base: every test in `A private question leaves nothing` fails there,
because no source but the issue search narrowed anything. The controls (a
topical question, a tool question) pass on both trees, which is what makes them
controls rather than a second copy of the claim.
"""

from __future__ import annotations

import json
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)


def names_private_material(query: str):
    """Why *query* still carries something that belongs to one person, or None.

    A TEST ORACLE, moved here from ``search_sources`` (wave w227): it was
    defined in the product and called by nothing there, so it was a second
    decision about what is private that could disagree with ``public_query``.
    It is rebuilt from the product's own tables -- the same patterns, asked
    the same question -- so it still cannot drift from them, and the product
    no longer carries a rule only its tests use.
    """
    for token in str(query or "").split():
        core = token.strip(".,;:!?()[]{}\"'`")
        if not core:
            continue
        if ss._ID_TOKEN.match(core) and not ss.is_science_word(core):
            return f"an identifier-shaped token ({core[:40]!r})"
        if (ss._URL_TOKEN.search(core) or ss._EMAIL_TOKEN.search(core)
                or ss._PATH_TOKEN.search(core) or ss._PLAIN_PATH_RE.search(core)
                or ss._FILE_NAME_RE.search(core)
                or ss._HOST_TOKEN_RE.search(core)):
            return f"an address, URL, path or host ({core[:40]!r})"
    return None


#: The question from the package, plus who and what it is about. Every one of
#: these must be absent from every URL a public source receives.
_PRIVATE_QUESTION = ("xtb failed with invalid geometry for compound DX-4471 "
                     "from Novartis batch 7")
#: The pieces that must never leave. Spelled out rather than derived, so this
#: list cannot move with the code it is checking.
_PRIVATE_FRAGMENTS = ("DX-4471", "dx-4471", "DX4471", "dx4471", "Novartis",
                      "novartis", "batch 7", "batch%207", "compound DX")


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No live engine, no DNS, no remembered pause between tests."""
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")


def _record(monkeypatch):
    """A recording ``_fetch_bytes``: returns the list of URLs it was asked.

    Every host answers with an empty, well-formed answer, so a source is asked
    (which is what this file measures) without any of them finding anything.
    """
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
        if "api.github.com" in url:
            return (b'{"items": []}', "application/json", 200)
        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            raise TimeoutError(url)
        raise TimeoutError("no recorded answer for " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


def _queries(sent):
    """``(host, the text it was asked)`` for every request that carries one.

    Every spelling a source uses: ``q`` (DuckDuckGo, Stack Exchange, GitHub),
    ``search`` (OpenAlex, Wikipedia's opensearch), ``srsearch`` (Wikipedia's
    full text). Reading only ``q`` would miss three of the nine sources.
    """
    out = []
    for url in sent:
        parsed = urllib.parse.urlparse(url)
        for key in ("q", "search", "srsearch"):
            values = urllib.parse.parse_qs(parsed.query).get(key) or []
            for text in values:
                out.append((parsed.netloc, text))
    return out


# -- 1. a private question leaves nothing that belongs to a person -------------

def test_no_public_source_receives_a_compound_identifier(monkeypatch):
    """RED on the base: five of the nine sources got the question verbatim."""
    sent = _record(monkeypatch)
    w.web_search(_PRIVATE_QUESTION)
    leaked = [(host, text) for host, text in _queries(sent)
              if any(frag in text for frag in _PRIVATE_FRAGMENTS)]
    assert not leaked, f"private text reached a public source: {leaked}"


def test_no_public_source_receives_the_whole_private_question(monkeypatch):
    """The other half of the same claim, read literally: no URL -- in any
    parameter, encoded or not -- carries the question as one piece."""
    sent = _record(monkeypatch)
    w.web_search(_PRIVATE_QUESTION)
    whole = urllib.parse.quote_plus(_PRIVATE_QUESTION)
    offenders = [u for u in sent
                 if whole in u or _PRIVATE_QUESTION.replace(" ", "+") in u]
    assert not offenders, offenders


def test_the_repository_search_is_asked_with_the_code_words_only(monkeypatch):
    """The source named in the package. It is asked -- a tool question is its
    business -- but with the vocabulary, not with the question."""
    sent = _record(monkeypatch)
    w.web_search(_PRIVATE_QUESTION)
    repos = [text for host, text in _queries(sent) if host == "api.github.com"
             and any("search/repositories" in u for u in sent)]
    assert repos, f"the repository search was not asked at all: {sent}"
    q = repos[0]
    assert "xtb" in q, q
    assert any(word in q for word in ("failed", "invalid", "geometry")), q
    for fragment in _PRIVATE_FRAGMENTS:
        assert fragment not in q, q


def test_the_paths_a_person_pastes_do_not_leave(monkeypatch):
    """A home path, an e-mail address and a URL inside the question: none of
    the three is a search term, and all three name somebody."""
    sent = _record(monkeypatch)
    w.web_search("python script /home/alice/run/secret.py fails for "
                 "alice.beispiel@example.org see https://intranet.example/run/77")
    joined = " ".join(sent)
    for fragment in ("alice", "secret.py", "example.org", "intranet.example",
                     "/home/"):
        assert fragment not in joined, (fragment, joined)


def test_a_quoted_compound_name_is_not_forwarded(monkeypatch):
    """A quotation is the person's own text. Only an ERROR quotation is a
    search term; a quoted compound name is not, and it used to travel."""
    sent = _record(monkeypatch)
    w.web_search("my ligand 'DX-4471' won't converge in ORCA")
    joined = " ".join(sent)
    assert "DX-4471" not in joined and "dx-4471" not in joined, joined


# -- 2. the controls: a normal question still reaches the sources --------------

def test_a_tool_question_still_reaches_the_code_places_with_its_tool(monkeypatch):
    """The control. A question about a program must still be asked, and the
    query must still contain the tool -- otherwise this "fix" would be a
    search that finds nothing, which is worse than the leak."""
    sent = _record(monkeypatch)
    w.web_search("python subprocess timeout in a slurm batch script")
    asked = _queries(sent)
    assert asked, sent
    github = [t for h, t in asked if h == "api.github.com"]
    assert github, sent
    assert any("python" in t for t in github), github


def test_a_topical_question_reaches_a_general_index_unchanged(monkeypatch):
    """A question with nothing private in it comes back word for word. If the
    redaction touched this, it is too broad and the general indexes would stop
    answering ordinary questions (`test_a_long_question_still_finds_something`
    pins that they do)."""
    sent = _record(monkeypatch)
    w.web_search("Was ist eine Glovebox")
    texts = [t for _host, t in _queries(sent)]
    assert texts, sent
    assert any(t == "Was ist eine Glovebox" for t in texts), texts


def test_a_chemical_method_question_keeps_its_method_name(monkeypatch):
    """``B3LYP-D3(BJ)`` must survive: a parenthesis inside the word is part of
    the method's name, not punctuation around it. (An earlier version of this
    redaction dropped the closing parenthesis and searched for a method that
    does not exist.)"""
    sent = _record(monkeypatch)
    w.web_search("energy of caffeine with B3LYP-D3(BJ)")
    texts = [t for _host, t in _queries(sent)]
    assert any("B3LYP-D3(BJ)" in t for t in texts), texts


# -- 3. the decision itself, on the cases a test cannot reach through a URL ---

@pytest.mark.parametrize("text, must_keep", [
    ("ORCA TDDFT nroots keyword", "ORCA"),                 # a tool, a keyword
    ("how to cancel a slurm job", "slurm"),
    ("xtb crashed with a segfault", "segfault"),
    ("energy of caffeine with B3LYP-D3(BJ)", "B3LYP-D3(BJ)"),
])
def test_public_query_keeps_what_a_search_needs(text, must_keep):
    assert must_keep in ss.public_query(text)


@pytest.mark.parametrize("text", [
    "compound DX-4471 fails",
    "batch 7 crashed",
    "sample 12-A failed",
    "project 4471 diverged",
    "see /home/alice/run/secret.py",
    "write to alice.beispiel@example.org",
    "upload https://intranet.example/run/77",
])
def test_public_query_drops_what_belongs_to_one_person(text):
    out = ss.public_query(text)
    assert names_private_material(out) is None, out
    for fragment in ("DX-4471", "batch 7", "12-A", "4471", "/home/",
                     "example.org", "intranet.example"):
        assert fragment not in out, (fragment, out)


def test_public_query_never_returns_the_question_when_nothing_survives():
    """An empty ``q`` finds everything, so it is not sent: the empty string is
    the caller's instruction to skip the source."""
    assert ss.public_query("DX-4471") == ""
