"""A bare URL is fetched only through web_fetch, and a redaction that cannot
run sends nothing.

Measured through ``ac._DocToolExecutor()._execute_web_search`` -- the tool
dispatch the model reaches -- with every transport symbol replaced by a
recording fake: ``web_tools._fetch_bytes``, ``web_tools._fetch_index``, the
keyed engine, ``source_apis._GUARDED_FETCH`` and ``web_tools.web_fetch``
itself. No network, no DNS, nothing installed.

Rework 2 of the public-search package. Two claims:

1. **A URL-shaped ``web_search`` sends nothing.** On the draft the URL branch
   called ``web_fetch()`` itself, so a bare URL reached whatever host it named
   through a search call, while the same URL spelled as a ``web_fetch`` call
   takes the egress host decision that refuses an unknown host unattended.
   The fix is the one that decision is written for: send nothing, and answer
   with the gated tool's name.

2. **A redaction step that raises sends nothing.** The account name is what
   ``output_guard.home_paths_in`` finds; when that call raises, the base
   swallowed the exception and sent the question with the account name still
   in it to every source. A guard that cannot run does not get to pass.

The controls are the second half of each: an ordinary question still leaves,
and a private shape is still removed while the search still happens -- a
"fix" that silenced the search would satisfy the assertions and destroy the
tool.
"""

from __future__ import annotations

import json
import urllib.parse

from delfin.agent import output_guard, untrusted
from delfin.agent import search_sources as ss
from delfin.agent import source_apis as sa
from delfin.agent import web_tools as w
from delfin.agent.api_client import _DocToolExecutor
from delfin.agent.output_guard import home_paths_in

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)


class _Recorder:
    """Every transport the search chain can reach, replaced by a recorder.

    ``sent`` is every URL that left for a destination -- the one number
    that says whether a request went anywhere at all. There is no second
    counter for "web_fetch was entered", because entering it is what calls
    ``_fetch_bytes``: a patched-out ``web_fetch`` would be a fake that answers
    questions the real one does not have.
    """

    def __init__(self, monkeypatch, *, page: str = "Bond lengths"):
        self.sent: list[str] = []
        self.page = page
        ss._INDEX_CACHE.clear()
        w._QUERY_CACHE.clear()
        # The DOI route caches its answer in ``source_apis._CACHE`` for an
        # hour, in a module-level dict that ``monkeypatch`` does not restore.
        # Left alone, this file's DOI test hands the crossref answer to the
        # next DOI test in the same session: ``_GUARDED_FETCH`` is never
        # called, nothing is recorded as sent, and a test asserting "the
        # resolver was asked" fails on an empty list. Measured: this file's
        # DOI test followed by the older public-search suite's is 1 failed /
        # 1 passed before, 2 passed after. The empty original is cleared of
        # an earlier test's entries, and the fresh dict is what this test
        # writes into; teardown puts the (empty) original back, so this file
        # also stops polluting the tests that run after it.
        sa.clear_cache()
        monkeypatch.setattr(sa, "_CACHE", {})
        ss.forget_stackexchange_pause()
        monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
        monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
        monkeypatch.setattr(w, "_check_url", lambda url: None)

        def transport(url, timeout_s, want_status=False, headers=None):
            """``_fetch_bytes``'s own contract: a 3-tuple only when asked.

            A fake that always returned three values fails the two-value
            unpack inside ``web_fetch`` and would then prove the fake.
            """
            self.sent.append(url)
            got = self._answer(url)
            return got if want_status else got[:2]

        self.transport = transport
        monkeypatch.setattr(w, "_fetch_bytes", transport)
        monkeypatch.setattr(w, "_fetch_index",
                            lambda url, t: transport(url, t, want_status=True)[:2])

        def fetch_json(url, timeout_s=30):
            body, _ctype, _status = transport(url, timeout_s, want_status=True)
            return json.loads(body.decode("utf-8", errors="replace"))

        monkeypatch.setattr(sa, "_GUARDED_FETCH", fetch_json)

    def _answer(self, url):
        if self.page and url.startswith("https://example.invalid/ok"):
            body = f"<html><body><p>{self.page}</p></body></html>"
            return (body.encode(), "text/html", 200)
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
            return (json.dumps({"message": {
                "DOI": "10.1021/acs.jctc.0c00123",
                "title": ["A JCTC paper"],
                "container-title": ["J. Chem. Theory Comput."],
                "issued": {"date-parts": [[2020]]},
                "type": "journal-article"}}).encode(), "application/json", 200)
        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        raise TimeoutError("no recorded answer for " + url)

    def ask(self, query: str) -> dict:
        """What the model is handed, fence and all off.

        The dispatch fences a result and returns a bare ``{"error": ...}`` for
        a call that raised, so both shapes are read here: a test that assumed
        the fence would report "no untrusted opener found" instead of the
        failure it is looking for.
        """
        raw = _DocToolExecutor()._execute_web_search(
            {"query": query, "max_results": 3})
        return json.loads(untrusted.unwrap(raw) if untrusted.is_fenced(raw) else raw)

    def queries(self) -> list[tuple[str, str]]:
        out = []
        for url in self.sent:
            parsed = urllib.parse.urlparse(url)
            values = urllib.parse.parse_qs(parsed.query, keep_blank_values=True)
            for key in ("q", "search", "srsearch"):
                for text in values.get(key, []):
                    out.append((parsed.netloc, text))
        return out


# -- 1. a URL-shaped search sends nothing -------------------------------------

def test_a_bare_url_search_does_not_fetch_the_host_it_names(monkeypatch):
    """RED on the draft: the URL branch called ``web_fetch()`` itself.

    Failing input: a query that is only a URL. ``_url_answer`` entered
    ``web_fetch``, so the host named in a search reached the network on the
    search's account -- past the egress host decision ``web_fetch`` takes.
    """
    rec = _Recorder(monkeypatch)
    payload = rec.ask("https://evil-unknown.example/x")
    assert rec.sent == [], f"a URL-shaped search sent: {rec.sent}"
    assert payload.get("result_count") == 0, payload


def test_the_answer_names_the_gated_tool_to_use_instead(monkeypatch):
    """A refusal that does not say what to do instead sends the model in a
    circle: it retries the same query. The answer names ``web_fetch``."""
    rec = _Recorder(monkeypatch)
    payload = rec.ask("https://evil-unknown.example/x")
    said = str(payload.get("error") or "")
    assert "web_fetch" in said, payload


def test_the_url_itself_is_not_echoed_back_into_the_answer(monkeypatch):
    """The refusal is words, not the person's link pasted back at them.

    Failing input: the URL carries a token in its path
    (``https://host/x?k=…``); an answer built with the whole query in it puts
    that token into the transcript and into every later request.
    """
    rec = _Recorder(monkeypatch)
    payload = rec.ask("https://evil-unknown.example/x?token=abcdef123456")
    said = str(payload.get("error") or "")
    assert "abcdef123456" not in said, payload


def test_a_url_web_fetch_can_answer_still_reaches_its_page(monkeypatch):
    """The control: the gated tool still answers, through its own call.

    It drives ``_execute_web_fetch`` -- the tool the answer tells the model to
    use -- against the recorder's transport, so the page is proven to arrive
    by the gated route and not by a search.
    """
    _Recorder(monkeypatch)
    raw = _DocToolExecutor()._execute_web_fetch(
        {"url": "https://example.invalid/ok"})
    got = json.loads(untrusted.unwrap(raw))
    assert not got.get("error"), got
    assert "Bond lengths" in str(got.get("text") or ""), got


# -- 2. a redaction that cannot run sends nothing ------------------------------

def test_a_home_path_pass_that_raises_sends_nothing(monkeypatch):
    """RED on the draft: ``except Exception: pass`` around the home-path pass.

    Failing input: ``output_guard.home_paths_in`` raising while the question
    carries an account name. On the base the pass that would have removed the
    name was skipped in silence and the item went out anyway.
    """
    rec = _Recorder(monkeypatch)

    def boom(text, **kwargs):
        raise RuntimeError("the home-path pass could not run")

    # Patched on ``output_guard``, where ``_identity_hits`` imports it from:
    # patching the importer's namespace would leave the name unbound.
    monkeypatch.setattr(output_guard, "home_paths_in", boom)
    payload = rec.ask("the run by beispiel on ws-1234 failed")
    assert rec.sent == [], f"a request left after a redaction failed: {rec.sent}"
    assert payload.get("result_count") == 0, payload


def test_the_answer_says_the_redaction_could_not_run(monkeypatch):
    """The reason, not silence: a model told nothing retries the search."""
    rec = _Recorder(monkeypatch)

    def boom(text, **kwargs):
        raise RuntimeError("the home-path pass could not run")

    # Patched on ``output_guard``, where ``_identity_hits`` imports it from:
    # patching the importer's namespace would leave the name unbound.
    monkeypatch.setattr(output_guard, "home_paths_in", boom)
    payload = rec.ask("the run by beispiel on ws-1234 failed")
    said = str(payload.get("error") or "").lower()
    assert "redact" in said, payload


def test_an_identity_lookup_that_raises_sends_nothing(monkeypatch):
    """The same rule for the other redaction input, at the real seam.

    ``_identity`` delegates to ``api_client._identity_for_commit_texts``, and
    that is where the failure is patched: patching ``search_sources._identity``
    itself would raise a plain ``RuntimeError``, which the wrapper around the
    redaction turns into a ``RedactionFailed`` anyway -- so the test would pass
    whether or not ``_identity`` states the failure itself, and would measure
    nothing about this change. Through the delegate, ``_identity`` raises the
    one exception the wrapper is written to pass through.

    Failing input: the lookup raising. On the base ``_identity`` swallowed it
    and returned ``{}``, so the search went ahead with no identity shapes to
    remove; on a bundle that swallows the wrapper's own pass-through, the
    refusal turns into ``'NoneType' object has no attribute 'strip'``.
    """
    from delfin.agent import api_client as ac

    rec = _Recorder(monkeypatch)

    def boom(*args, **kwargs):
        raise RuntimeError("no identity available")

    monkeypatch.setattr(ac, "_identity_for_commit_texts", boom)
    payload = rec.ask("the geometry failed")
    assert rec.sent == [], f"a request left after the identity lookup failed: {rec.sent}"
    said = str(payload.get("error") or "")
    assert "private-text redaction could not run" in said, payload


def test_the_home_path_pass_is_the_one_the_product_uses(monkeypatch):
    """The reason the two tests above are about the right function.

    ``search_sources`` must call ``output_guard.home_paths_in`` -- the reused
    one -- and not a private copy: a copy could be patched out from under a
    test that then measures nothing.
    """
    import inspect

    source = inspect.getsource(ss._identity_hits)
    assert "home_paths_in" in source, source


# -- 3. the controls: the search still works ----------------------------------

def test_a_question_with_nothing_private_still_leaves(monkeypatch):
    """The control for the fail-closed rule: an ordinary question must reach
    the sources, or the "fix" would be a dead search."""
    rec = _Recorder(monkeypatch)
    payload = rec.ask("what is a glovebox for chemists")
    assert rec.sent, "an ordinary question reached no source at all"
    # Every recorded backend refuses in this fixture, so the result may carry
    # that refusal; what it must not carry is the redaction failure, which is
    # the path that would have meant the guard was never reached.
    assert "redact" not in str(payload.get("error") or "").lower(), payload


def test_a_private_shape_is_still_removed_and_the_search_still_happens(monkeypatch):
    """The second control: failure paths must not become the normal path."""
    rec = _Recorder(monkeypatch)
    rec.ask("compound DX-4471 failed")
    texts = [text for _host, text in rec.queries()]
    assert texts, rec.sent
    assert not any("DX-4471" in t for t in texts), texts


def test_a_doi_question_still_reaches_the_resolver_and_no_search_host(monkeypatch):
    """A control against over-refusing: a DOI is not a URL-shaped search, and
    its one public answer (the resolver) must still be reached."""
    rec = _Recorder(monkeypatch)
    payload = rec.ask("doi 10.1021/acs.jctc.0c00123")
    assert payload.get("result_count") == 1, payload
    assert payload["results"][0]["title"] == "A JCTC paper", payload
    others = [u for u in rec.sent if "crossref" not in u and "doi.org" not in u]
    assert not others, f"a search source was asked for a DOI: {others}"


def test_the_real_home_path_pass_still_finds_a_home_path():
    """Pinned so the patched-out function above is the product's, and it
    answers the question the redaction asks of it."""
    assert home_paths_in("see /home/alice/x.inp for the run"), "no hit"


# -- 3. one refusal class, not two --------------------------------------------

def test_the_redaction_refusal_is_the_one_the_report_writer_raises():
    """RED on the base: there was no ``search_sources.RedactionFailed``.

    Two classes with one name is two answers to one question. ``web_tools``
    caught this module's class and the bug-report writer caught
    ``bug_report``'s, so a text that moved from one path to the other was
    caught by neither. Failing input: a second class defined here instead of
    imported -- the identity below is then False, and a caller that catches
    one of them misses the other.
    """
    from delfin.agent import bug_report as br

    assert ss.RedactionFailed is br.RedactionFailed, (
        "search_sources defines its own RedactionFailed again")
    assert issubclass(ss.RedactionFailed, RuntimeError)


def test_two_searches_in_one_session_each_ask_the_resolver(monkeypatch):
    """The DOI answer is cached for an hour in ``source_apis._CACHE``.

    Failing input: two asks in one process where the first leaves its answer
    behind. The second ask is then a cache hit -- ``_GUARDED_FETCH`` is never
    called and the second recorder sees nothing. That is exactly how this file
    made the older public-search suite's DOI test fail when both ran in one
    session, because that suite clears its own caches and not this one
    (measured: 1 failed / 1 passed before the fresh dict, 2 passed after).
    """
    first = _Recorder(monkeypatch)
    first.ask("doi 10.1021/acs.jctc.0c00123")
    assert first.sent, "the first recorder saw no request at all"

    # The entry the first ask stored must not be in the module's dict after
    # the test: ``monkeypatch.undo`` puts the original back, and the original
    # is what the NEXT test file reads. Asserting on the module dict, not on
    # a second recorder, is what tells "cleared for this test" apart from
    # "left for the session" -- a ``clear_cache()`` at the start would make a
    # second recorder pass while the pollution remained.
    monkeypatch.undo()
    assert not sa._CACHE, (
        "the DOI answer outlived the test in the shared cache: "
        f"{sorted(sa._CACHE)}")


