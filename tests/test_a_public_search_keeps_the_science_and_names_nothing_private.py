"""A public search carries no private shape, keeps the science, and never fires empty.

Three claims, each measured through ``_DocToolExecutor._execute_web_search`` --
the tool dispatch the model reaches -- with ``web_tools._fetch_bytes``
replaced by a recording fake: no network, no DNS, no keyed engine, nothing
installed.

1. **No private shape reaches a host.** Absolute, relative, ``./`` and
   ``file://`` paths, file-name tokens, FQDNs, node names, IPv4 addresses, the
   account name, a project name after its label, identifier variants (space,
   no-space, Cyrillic) and a SMILES the user did not ask to search.
   Measured on the base 2026-12-07: every one of them was sent verbatim to
   DuckDuckGo, OpenAlex and both Wikipedias.

2. **The science survives.** Fifteen realistic questions keep the method,
   basis or material word they are about. Nine of the fifteen lost it on the
   base (``wB97X-D3 vs B3LYP for excited states`` -> ``vs B3LYP states``).

3. **No source is asked with an empty query.** ``public_query`` returns ""
   for an identifier-only question and for a DOI URL, and on the base that ""
   was still sent as ``q=`` / ``search=`` to six hosts, which answer it with
   arbitrary works. A DOI goes to the DOI resolver; anything else is not sent.

RED on the base for each claim: the first two test classes fail there because
the shapes travel and the words are dropped; the empty-query class fails
because a request is made with an empty parameter. The controls at the bottom
of each class pass on both trees, which is what makes them controls.
"""

from __future__ import annotations

import json
import urllib.parse

import pytest

from delfin.agent import api_client as ac
from delfin.agent import search_sources as ss
from delfin.agent import untrusted
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No live engine, no DNS, no remembered pause, no keyed engine."""
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")


def _record(monkeypatch):
    """Drive the real dispatch; return every URL a source was asked for."""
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
        if "api.crossref.org" in url:
            # The DOI resolver's own answer, so the DOI route is proven
            # without a network and without Crossref's live behaviour.
            return (json.dumps({"message": {
                "DOI": "10.1021/acs.jctc.0c00123",
                "title": ["A JCTC paper"],
                "author": [{"given": "A.", "family": "Author"}],
                "container-title": ["J. Chem. Theory Comput."],
                "issued": {"date-parts": [[2020]]},
                "type": "journal-article"}}).encode(),
                "application/json", 200)

        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        if url.endswith(("searchindex.js", "search-data.json")):
            raise TimeoutError(url)
        raise TimeoutError("no recorded answer for " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    # The DOI resolver fetches through ``source_apis._GUARDED_FETCH``, not
    # through ``_fetch_bytes``: it is a second symbol, so the fake has to
    # cover it or the DOI route is untested.
    from delfin.agent import source_apis as _sa

    def fetch_json(url, timeout_s=30):
        body, _ctype, status = fetch(url, timeout_s)
        if status >= 400:
            raise ValueError(f"HTTP {status} for {url}")
        return json.loads(body.decode("utf-8", errors="replace"))

    monkeypatch.setattr(_sa, "_GUARDED_FETCH", fetch_json)

    def call(question: str) -> tuple[list[str], dict]:
        """Ask through the dispatch; return (URLs sent, payload the model gets).

        The same call yields both, so a test never has to make the request
        twice to see what was sent and what came back -- two calls would have
        the cache answer the second one and hide what the first sent.
        """
        w._QUERY_CACHE.clear()
        ss._INDEX_CACHE.clear()
        raw = ac._DocToolExecutor()._execute_web_search(
            {"query": question, "max_results": 3})
        return list(sent), json.loads(untrusted.unwrap(raw))

    return call


def _queries(sent):
    """``(host, parameter, text)`` for every request that carries a query.

    ``keep_blank_values=True`` because a source asked with ``search=`` must be
    counted as asked: dropping blanks would report the empty query as no
    request at all, which is the failure looking like the fix.
    """
    out = []
    for url in sent:
        parsed = urllib.parse.urlparse(url)
        values = urllib.parse.parse_qs(parsed.query, keep_blank_values=True)
        for key in ("q", "search", "srsearch"):
            for text in values.get(key, []):
                out.append((parsed.netloc, key, text))
    return out


# -- 1. private shapes -------------------------------------------------------

#: ``(case, question, fragments that must not reach any host)``. The fragments
#: are spelled out rather than derived, so this table cannot move with the code
#: it is checking.
_PRIVATE_CASES = [
    ("absolute home path",
     "optimise the geometry in /home/alice/alice_project/geom.xyz",
     ("/home/", "alice", "geom.xyz", "alice_project")),
    ("relative ./ path",
     "the geometry ./alice_project/geom.xyz fails to converge",
     ("./alice_project", "alice_project", "geom.xyz")),
    ("file:// URL",
     "xtb cannot read file:///home/alice/x.inp",
     ("file:///", "/home/", "alice", "x.inp")),
    ("workspace file name",
     "run_DX4471_final.inp failed to converge",
     ("run_DX4471_final.inp", "DX4471", "dx4471", "_final", ".inp")),
    ("a .out whose name is the compound",
     "mycomplex_ru_secret.out shows an error",
     ("mycomplex_ru_secret.out", "mycomplex", "_secret", ".out")),
    ("host name",
     "the job on hpc01.university.edu refused",
     ("hpc01", "kit.edu")),
    ("compute node name",
     "node cluster-node07 crashed during scf",
     ("cluster-node07", "node07")),
    ("IPv4 address",
     "connecting to 10.0.3.17 failed",
     ("10.0.3.17", "10.0.3")),
    ("project after its label",
     "project Falcon geometry failed",
     ("Falcon", "falcon")),
    ("identifier with a space",
     "DX 4471 geometry error",
     ("DX 4471", "4471")),
    ("identifier without a space",
     "batch7 failed to converge",
     ("batch7", "4471")),
    ("Cyrillic identifier",
     "ДХ-4471 geometry error",
     ("ДХ-4471", "4471", "ДХ")),
]


@pytest.mark.parametrize("case,question,fragments", _PRIVATE_CASES,
                         ids=[c[0] for c in _PRIVATE_CASES])
def test_no_public_source_receives_a_private_shape(monkeypatch, case, question,
                                                   fragments):
    """RED on the base: every one of these reached DuckDuckGo and OpenAlex."""
    sent, _payload = _record(monkeypatch)(question)
    leaked = [(host, key, text) for host, key, text in _queries(sent)
              if any(frag in text for frag in fragments)]
    assert not leaked, f"{case}: private text reached a public source: {leaked}"


def test_a_smiles_the_user_did_not_ask_to_search_is_not_sent(monkeypatch):
    """A geometry the user pasted is not a search term. RED on the base: the
    SMILES travelled to every general index."""
    sent, _payload = _record(monkeypatch)(
        "xtb failed with invalid geometry for C1=CC=CC=C1O")
    leaked = [(host, text) for host, _key, text in _queries(sent)
              if "CC=CC" in text or "C1=" in text]
    assert not leaked, leaked


def test_the_quoted_error_text_is_redacted_too(monkeypatch):
    """Item 2 of the rework: the narrowed error text carries a path.

    ``error_query`` is what Stack Exchange, GitHub's issue search and the
    metasearch receive, and on the base it returned the quoted message with
    ``/home/alice/work/mol.xyz`` in it.
    """
    sent, _payload = _record(monkeypatch)(
        'xtb failed with "invalid geometry in /home/alice/work/mol.xyz"')
    leaked = [(host, key, text) for host, key, text in _queries(sent)
              if "/home/" in text or "alice" in text or "mol.xyz" in text]
    assert not leaked, leaked
    # The control: the error words the query exists for are still there --
    # a redaction that emptied the query would pass the assertion above.
    assert any("invalid" in text and "geometry" in text
               for _host, _key, text in _queries(sent)), _queries(sent)


def test_the_person_s_own_account_name_does_not_travel(monkeypatch, tmp_path):
    """The account name is recognised from the identity, not from a list.

    A home directory is injected as if this were a real user, so the test does
    not depend on whose account the suite happens to run under.
    """
    monkeypatch.setattr(ss, "_identity", lambda: {"home": str(tmp_path),
                                                  "account": "beispiel",
                                                  "host": "ws-1234"})
    sent, _payload = _record(monkeypatch)(
        "the run by beispiel on ws-1234 failed")
    leaked = [(host, text) for host, _key, text in _queries(sent)
              if "beispiel" in text or "ws-1234" in text]
    assert not leaked, leaked


# -- 2. the science survives --------------------------------------------------

_SCIENCE_CASES = [
    "wB97X-D3 vs B3LYP for excited states",
    "BP86 vs PBE0 for spin states of iron",
    "def2-TZVP basis set convergence for DFT",
    "M06-2X for thermochemistry",
    "B97-3c geometry optimisation of large complexes",
    "PW91 functional for CO adsorption on platinum",
    "UiO-66 CO2 adsorption isotherm",
    "MIL-101 stability in water",
    "C60 fullerene functionalization",
    "wB97X-D4 range separation",
    "CAM-B3LYP charge transfer excitation",
    "def2-SVP screening before def2-TZVP",
    "r2SCAN geometry optimisation",
    "TPSS meta-GGA for transition metals",
    "PBE0 def2-TZVP for nickel complex",
]
_SCIENCE_WORDS = [
    "wB97X-D3", "BP86", "def2-TZVP", "M06-2X", "B97-3c", "PW91", "UiO-66",
    "MIL-101", "C60", "wB97X-D4", "CAM-B3LYP", "def2-SVP", "r2SCAN", "TPSS",
    "PBE0",
]


@pytest.mark.parametrize("question,word", list(zip(_SCIENCE_CASES,
                                                  _SCIENCE_WORDS)),
                         ids=[w for w in _SCIENCE_WORDS])
def test_the_method_or_material_a_question_names_survives(monkeypatch,
                                                          question, word):
    """RED on the base for nine of these fifteen: the method word was dropped."""
    assert word in ss.public_query(question), ss.public_query(question)
    sent, _payload = _record(monkeypatch)(question)
    texts = [text for _host, _key, text in _queries(sent)]
    assert any(word.lower() in t.lower() for t in texts), (word, texts)


def test_the_naming_preposition_does_not_eat_the_next_word(monkeypatch):
    """RED on the base: ``BP86 vs PBE0 for spin states of iron`` -> ``vs PBE0
    states``, the preposition after the "identifier" taking ``spin`` with it.

    The second half is the control for that fix, folded in here instead of
    standing alone: it asks the same of a question with no identifier in it, so
    an over-eager preposition rule that ate an ordinary word fails here. It
    cannot be a test of its own -- the base passes it, having no preposition
    rule to break -- and a test that is green on the base measured nothing.
    """
    out = ss.public_query("BP86 vs PBE0 for spin states of iron")
    for kept in ("BP86", "PBE0", "spin", "states", "iron"):
        assert kept in out, (kept, out)
    ordinary = ss.public_query("energy of caffeine with B3LYP-D3(BJ)")
    for kept in ("energy", "caffeine", "B3LYP-D3(BJ)"):
        assert kept in ordinary, (kept, ordinary)


# -- 3. never an empty query --------------------------------------------------

def test_an_identifier_only_question_is_not_sent_to_any_source(monkeypatch):
    """RED on the base: ``q=''`` and ``search=''`` went to six hosts.

    Every request that carries a query parameter counts, blank included. An
    earlier version of this assertion filtered ``text.strip()`` -- which is
    exactly the empty query it was looking for, so it could not fail.
    """
    sent, _payload = _record(monkeypatch)("DX-4471")
    assert not _queries(sent), f"a source was asked: {_queries(sent)}"
    assert not sent, f"a request went out at all: {sent}"


def test_the_answer_says_nothing_public_was_left(monkeypatch):
    """An empty query is a refusal with a reason, never an empty result set
    that a model reads as "the web has nothing".

    Read through the tool dispatch and its untrusted fence, so this measures
    what the model is actually handed rather than a helper's dict.
    """
    ask = _record(monkeypatch)
    _sent, payload = ask("DX-4471")
    assert payload.get("result_count") == 0, payload
    assert payload.get("error"), payload
    assert "nothing public" in str(payload["error"]).lower(), payload


def test_a_doi_goes_to_the_resolver_instead_of_a_search(monkeypatch):
    """Item 4: a DOI is not removed -- it is a lookup, and the resolver is the
    source that can answer it. RED on the base: ``public_query`` emptied it and
    the empty query was sent to six hosts, whose arbitrary works were returned
    as the answer."""
    ask = _record(monkeypatch)
    sent, payload = ask("doi 10.1021/acs.jctc.0c00123")
    # The claim is that no SEARCH source is asked. The resolver is the one
    # place a DOI legitimately goes, and asserting "nothing was sent" would
    # forbid the fix along with the leak.
    search_sources = [u for u in sent
                      if "crossref" not in u and "doi.org" not in u]
    assert not search_sources, f"a search source was asked for a DOI: {search_sources}"
    assert any("crossref" in u for u in sent), (
        f"the DOI resolver was not asked: {sent}")
    assert payload.get("source") == "crossref", payload
    assert payload.get("doi") == "10.1021/acs.jctc.0c00123", payload


def test_an_ordinary_question_is_still_asked(monkeypatch):
    """RED on the base: an identifier-only question was SENT anyway, as ``q=''``
    to six hosts. The base redacts it to nothing and then searches for nothing.

    The second half is the control for the refusal, folded in here rather than
    standing alone: an over-eager refusal that also swallowed a plain question
    fails there. Standing alone it could never be red on the base -- the base
    refuses nothing -- so it would measure nothing.
    """
    sent, _payload = _record(monkeypatch)("DX-4471")
    assert not sent, f"a request went out for an identifier-only question: {sent}"
    sent2, _payload2 = _record(monkeypatch)("how to cancel a slurm job")
    texts2 = [text for _host, _key, text in _queries(sent2)]
    assert texts2, f"no source was asked for an ordinary question: {sent2}"
    assert any(text.strip() for text in texts2), texts2
