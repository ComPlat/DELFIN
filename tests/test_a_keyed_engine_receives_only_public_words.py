"""A keyed engine (Google CSE, Brave) is asked with the redacted question.

``docs/SECURITY_MODEL.md`` says the person's own keyed engines get the same
redacted text as every keyless source: a key buys a better index, not the
right to see a home path or a sample code. The keyless sources are pinned by
``test_a_public_source_receives_only_public_words.py``; nothing pinned the
keyed call, so ``_keyed_search(query, ...)`` -- the whole private question --
passed every test (mutation measured 2026-12-08).

The engine is replaced by a recorder and configured by name; no key, no
network.
"""
from __future__ import annotations

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import source_apis as sa
from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    sa.clear_cache()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")

    def no_network(*_a, **_k):
        raise TimeoutError("offline")

    monkeypatch.setattr(w, "_fetch_bytes", no_network)
    monkeypatch.setattr(w, "_fetch_index", no_network)


def test_a_keyed_engine_receives_the_public_words_only(monkeypatch):
    sent: list[str] = []

    def engine(query, max_results, timeout_s):
        sent.append(query)
        return [{"title": "SCF convergence", "url": "https://example.org/scf",
                 "snippet": "damping"}]

    monkeypatch.setattr(w, "_KEYED_ENGINES", (("google", engine),))
    monkeypatch.setattr(w, "keyed_engines_configured", lambda: ["google"])

    question = ("ORCA SCF not converging for sample DX-4471 in "
                "/home/alice/projects/run7/orca.out")
    result = w.web_search(question, max_results=3)

    assert sent, f"the keyed engine was not asked: {result}"
    assert sent[0] == ss.public_query(question), sent
    for private in ("DX-4471", "/home/alice", "orca.out"):
        assert private not in sent[0], (private, sent[0])
    assert "SCF" in sent[0], sent[0]
