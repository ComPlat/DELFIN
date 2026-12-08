"""No public source is asked with an empty query, and none gets an identifier.

The land stage mutated the decisive lines of this bundle one at a time and
these four survived, so the suite was not holding the decision down: a mutant
that the tests do not notice is a line the tests do not measure. Each test here
names the input that would make it fail, and drives ``web_search`` -- the tool
the model calls -- with every socket replaced by a recording fake, so no claim
below depends on a helper's own report.

What survived, and what each one would have done in the product:

* ``search_sources.py:1359`` -- the Stack Exchange jobs' ``if not narrowed:
  continue``. Negated, the ``continue`` fires exactly when there IS a narrowed
  query, so a programming question would drop Stack Exchange entirely: a
  capable source silently not asked. It is the guard that says "never ask a
  site with an empty query", and its other side matters too -- asked with
  nothing, a site answers every question ever asked (measured 2026-12-05:
  the CREST question reached a tracker as ``keywords``).
* ``search_sources.py:1389`` -- the metasearch's ``if narrowed:``. Negated, a
  general index that is only walked when the person asked for it by name is
  told the WHOLE question instead of the redacted one, which is the one leak
  ``public_query`` exists to close.
* ``search_sources.py:418`` -- the empty-token ``continue`` in
  ``names_private_material``. It is EQUIVALENT and cannot be killed: an empty
  ``core`` is tested against ``_ID_TOKEN.match`` and the three ``search``
  patterns, and none of them matches ``""``, so removing the guard changes no
  answer on any input. Enumerated over 1854 inputs (every 1- and 2-character
  punctuation combination, plus the shapes a person writes) and confirmed
  directly on the four patterns in scratch/PR.md. The test below pins the
  BEHAVIOUR the line guards -- redacted text is not called private -- which is
  the property worth holding down, and it is stated here rather than claimed as
  a kill.

``search_sources.py:183`` is not covered here: it mutates the element of
``_CODE_QUESTION_PHRASES`` before the regex is built from the union, and the
phrase is still present through ``CODE_QUESTION_WORDS`` and the other entry of
the tuple, so the mutation changes nothing a test could observe. There is no
input that reaches it -- recorded in scratch/PR.md rather than papered over.
"""

from __future__ import annotations

import json
import urllib.parse

import pytest
from test_a_public_source_receives_only_public_words import names_private_material

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)

#: A question that names a tool AND a real error text, so it is a
#: programming question by every rule: ``code_question`` sees the tool, and
#: ``carries_error_text`` sees the error words. Both gates in ``gather`` are
#: therefore open, which is what lets the mutants above be reached at all.
_CODE_QUESTION = "xtb failed with invalid geometry for compound DX-4471"
#: The pieces that must never leave, spelled out rather than derived.
_PRIVATE_FRAGMENTS = ("DX-4471", "dx-4471", "DX4471", "dx4471")


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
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

    Every spelling a source uses: ``q``, ``search``, ``srsearch``.
    """
    out = []
    for url in sent:
        parsed = urllib.parse.urlparse(url)
        for key in ("q", "search", "srsearch"):
            for text in urllib.parse.parse_qs(parsed.query).get(key) or []:
                out.append((parsed.netloc, text))
    return out


# -- 1359: a programming question must still reach Stack Exchange ---------------

def test_a_programming_question_is_actually_asked_of_stack_exchange(monkeypatch):
    """Fails if line 1359's ``continue`` stops a question that WAS narrowed.

    Failing input for a negated condition: a question that reads like code and
    carries error text, which is the only case that opens both gates. With the
    condition negated this list is empty -- Stack Exchange is never asked --
    which is what the mutant did and what no existing test noticed.
    """
    sent = _record(monkeypatch)
    w.web_search(_CODE_QUESTION)
    asked = [host for host, _ in _queries(sent) if "stackexchange" in host]
    assert asked, ("a code question reached no Stack Exchange site: "
                   f"the sources asked were {sorted({h for h, _ in _queries(sent)})}")


def test_stack_exchange_is_told_the_narrowed_text_not_the_question(monkeypatch):
    """The other half of 1359: it is asked, and with words it can answer.

    Failing input: a source asked with an empty ``q``. It answers every
    question ever asked rather than refusing, which is why the guard is a
    ``continue`` and not a fallback to the whole text.
    """
    sent = _record(monkeypatch)
    w.web_search(_CODE_QUESTION)
    stack = [(h, t) for h, t in _queries(sent) if "stackexchange" in h]
    assert stack, "no Stack Exchange request to inspect"
    for host, text in stack:
        assert text, f"{host} was asked with an empty query"
        assert any(frag in text for frag in _PRIVATE_FRAGMENTS) is False, (
            f"{host} was asked with the identifier: {text!r}")


# -- 1389: the metasearch is told the redacted question, not the whole one ------

def test_the_metasearch_is_asked_with_the_redacted_question(monkeypatch):
    """Fails if line 1389's guard lets the whole question through.

    The assertion has to be that the metasearch was ASKED, not merely that
    nothing leaked: with the guard negated ``gather`` asks it with ``narrowed``
    -- which is ``""``, because this question's option gate is the
    identifier -- and an unasked source leaks nothing either. So the seam is
    recorded: ``gather`` calls the module-level ``metasearch``, and this test
    reads what it was handed.

    Failing input: a source handed the question instead of the redaction,
    which is the leak ``public_query`` exists to close.
    """
    # The recorder is installed for its side effect only: what this test reads
    # is ``asked``, filled by the patched ``metasearch`` below.
    _record(monkeypatch)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "on")
    asked: list[str] = []

    def recording_metasearch(q, t, max_results=6):
        asked.append(q)
        return []

    monkeypatch.setattr(ss, "metasearch", recording_metasearch)
    w.web_search(_CODE_QUESTION)
    assert asked, ("the metasearch was never asked: with the guard negated it is "
                   "skipped whenever there IS a narrowed query, and a source "
                   "that is not asked leaks nothing -- which is why this test "
                   "asserts the call, not only its text")
    for text in asked:
        for frag in _PRIVATE_FRAGMENTS:
            assert frag not in text, f"the metasearch was told {text!r} (contains {frag})"


# -- 1517: an index is not asked the same text twice ---------------------------

def test_a_public_index_is_not_asked_the_same_text_twice(monkeypatch):
    """Fails if line 1517's reuse of the first answer is negated.

    ``_gather_and_rank`` has already asked both indexes with ``public``. The
    loop's first attempt is that same text, so it REUSES those answers instead
    of asking again. Negated, the first attempt re-asks: a public index gets the
    same query twice, and -- because every request draws on the search's single
    time limit -- the duplicate spends the deadline that the narrower attempts
    need, so a long question then reaches no index at all.

    Failing input: any question, on either side of the mutation; the assertion
    is that no index is asked one text more than once.
    """
    sent = _record(monkeypatch)
    w.web_search("what is a glovebox for chemists")
    asked = [text for host, text in _queries(sent) if host == "api.openalex.org"]
    assert asked, f"OpenAlex was never asked; the sources were {_queries(sent)}"
    assert len(asked) == len(set(asked)), (
        "a public index was asked the same text more than once: " + repr(asked))


# -- 418: the oracle must accept what the redaction produced -------------------

@pytest.mark.parametrize("text", [
    'He said "hello" and left',
    "see (this) [note]",
    "a sentence with 'quoted' words.",
    "trailing punctuation!!",
])
def test_the_oracle_does_not_call_redacted_text_private(text):
    """Fails if line 418's ``continue`` is dropped.

    Failing input: a token that is nothing but punctuation once stripped, e.g.
    the ``"`` left after ``"@``-style detection. Without the ``continue`` the
    empty ``core`` is matched against the identifier patterns, so ordinary
    punctuation is reported as private material and the oracle's answer stops
    meaning what it says.
    """
    assert names_private_material(ss.public_query(text)) is None, text


def test_the_oracle_still_names_what_is_private():
    """The control for the test above: the oracle can still say yes.

    Without this, ``names_private_material`` returning None for everything
    would satisfy every assertion above -- the failure mode the land stage's
    negated-condition mutant at 418 would have introduced sideways.
    """
    for private in ("compound DX-4471", "/home/alice/run.py",
                    "alice.beispiel@example.org", "https://intranet.example/x"):
        assert names_private_material(private), private
