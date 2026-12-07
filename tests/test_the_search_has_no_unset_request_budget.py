"""There is no per-turn request cap, and nothing claims there is one.

Review of #1070, 2026-12-05: ``web_tools`` carried a per-turn request budget --
``_TURN_REQUEST_CAP`` read in ``_fetch_bytes``, a counter in ``_TURN_REQUESTS``
-- that the PRODUCT never set. Measured: ``_TURN_REQUEST_CAP.get()`` is
``None`` everywhere in ``delfin/``, so ``_turn_requests_left()`` returned
``None`` and the branch never refused anything. Nothing named a setter either
(``git log -S``: the constant and its one caller arrived in the same commit).
Two further reasons it could not have worked as written:

* the counter was a ``contextvars.ContextVar`` set inside
  ``search_sources.gather``'s worker threads -- ``copy_context().run`` gives
  each worker a COPY, so every increment was discarded when the worker
  finished;
* the only test that mentioned a total asserted ``<= 8`` with no cap set, so it
  could not fail either way.

A budget nothing sets is not a budget: it reads as a guarantee and delivers
none. Removed rather than wired, because the search already has a limit that
does work -- the whole-call deadline (``_SEARCH_BUDGET``) -- and a second,
product-invisible one on top of it would be a number nobody chose. The
product-level property this leaves behind is the one that is actually true and
is asserted below: N searches in one turn all reach the engine.

Each test here drives the module the product imports.
"""

from __future__ import annotations

import socket

import pytest

from delfin.agent import web_tools as w

_DDG_PAGE = (b'<html><div class="result__body">'
             b'<a class="result__a" href="https://example.org/a">t0</a>'
             b'<a class="result__snippet" href="#">s0</a></div></html>')


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    w._QUERY_CACHE.clear()


def test_the_modules_carry_no_per_turn_request_budget():
    """RED on the base: both names exist there and ``_fetch_bytes`` reads them.

    The names are asserted ABSENT, not just unused: a constant nothing sets is
    the defect, and keeping it around "for later" is how it read as a
    guarantee for a whole wave.
    """
    for name in ("_TURN_REQUEST_CAP", "_TURN_REQUESTS", "_turn_requests_left"):
        assert not hasattr(w, name), (
            f"web_tools still defines {name}: the product never sets it, so it "
            "refuses nothing while reading as a budget")


def test_no_search_is_refused_for_a_budget_nobody_set(monkeypatch):
    """The property a cap would have provided, as a limit that DOES exist.

    Ten distinct queries in one "turn" all reach the engine. On the base this
    also passed -- with the cap unset -- which is exactly why the cap was
    removed rather than tested harder: it changed no answer. What this pins is
    that removing it did not remove a limit that worked.
    """
    sent: list[str] = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return (_DDG_PAGE, "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))

    for i in range(10):
        out = w.web_search(f"distinct question number {i}")
        assert out.get("results"), out
        assert not str(out.get("error", "")).startswith("the turn's request budget"), out

    assert sum(1 for u in sent if "duckduckgo.com/html" in u) == 10, sent


def test_the_source_claims_no_per_turn_budget():
    """A claim in a comment is a promise to the next reader, so it is checked.

    The base's ``_fetch_bytes`` said "N searches in one turn stay within a
    fixed total" and its cache comment said "(measured gap 10)"; nothing in the
    product set that total. Any surviving mention of a per-turn request cap in
    this module is either dead code or a false promise.
    """
    from pathlib import Path

    text = Path(w.__file__).read_text(encoding="utf-8")
    for claim in ("per-turn request cap", "turn's request budget",
                  "delfin_web_turn_request", "in one turn stay within a fixed"):
        assert claim not in text, f"web_tools still claims: {claim!r}"
