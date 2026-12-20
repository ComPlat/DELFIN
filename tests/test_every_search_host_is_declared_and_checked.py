"""A search asks only the hosts it declares, and the declaration is enforced.

Measured 2026-12-05 (PR #1070 review, reworked here):

* a CREST question fetched ``crest-lab.github.io`` (``crest_docs_search``
  reads the site's ``search-data.json``), and that host was on
  ``search_hosts()``'s list only by accident of the repository URL -- the
  declared CREST entry was ``raw.githubusercontent.com``, which no request
  ever reached;
* nothing consulted the list at all: ``search_hosts`` had no product caller,
  so a new source could fetch anywhere and the list would still "pass".

The fix is at the layer that runs: every source started by ``_gather_and_rank``
and ``_manual_hits`` fetches through ``web_tools._declared_fetch``, which
refuses a host that is not declared. Declaration is permission.

Every test drives ``web_search`` with a recording fake; the address checks and
the resolver are replaced so nothing here can reach a socket.
"""

from __future__ import annotations

import json
import urllib.request
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)

_ORCA_INDEX = "Search.setIndex(" + json.dumps({
    "docnames": ["contents/spectroscopyproperties/tddft"],
    "titles": ["Excited States via TD-DFT"],
    "terms": {"nroot": [0], "tddft": [0], "keyword": [0]},
    "titleterms": {"excit": [0]},
    "alltitles": {"%tddft block keywords": [[0, "keyword-list"]]},
}) + ")"

_CREST_DATA = {
    "0": {"doc": "Keywords", "title": "Keywords",
          "url": "https://crest-lab.github.io/crest-docs/page/documentation/keywords.html",
          "content": "Every keyword of a CREST input file."},
    "1": {"doc": "Standard calculation", "title": "Conformer sampling",
          "url": "https://crest-lab.github.io/crest-docs/page/examples/standard.html",
          "content": "crest conformer sampling with the default protocol."},
}

_XTB_INDEX = "Search.setIndex(" + json.dumps({
    "docnames": ["censo"],
    "titles": ["CENSO ensemble sorting"],
    "terms": {"censo": [0], "sort": [0]},
    "titleterms": {"censo": [0]},
    "alltitles": {},
}) + ")"


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No resolver, no live engine, no remembered pause."""
    ss._INDEX_CACHE.clear()
    w._QUERY_CACHE.clear()
    ss.forget_stackexchange_pause()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(w, "_check_url", lambda url: None)
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (2, 1, 6, "", ("93.184.216.34", port or 443))])
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")


def _record(monkeypatch, extra=None, *, challenge=True):
    """A recording ``_fetch_bytes``; *extra* maps a URL fragment to a body."""
    sent: list[str] = []
    extra = extra or {}

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        for key, body in extra.items():
            if key in url:
                return (body, "application/json", 200)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE if challenge else (b"", "text/html", 200)
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        if "api.stackexchange.com" in url:
            return (json.dumps({"items": [], "quota_remaining": 290}).encode(),
                    "application/json", 200)
        if "api.openalex.org" in url:
            return (b'{"results": []}', "application/json", 200)
        if "api.github.com" in url:
            return (b'{"items": []}', "application/json", 200)
        if "list=search" in url:
            return (b'{"query":{"search":[]}}', "application/json", 200)
        if "wikipedia.org" in url:
            return (b'["q",[],[],[]]', "application/json", 200)
        raise TimeoutError("no recorded answer for " + url)

    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


def _index_for(url):
    if "faccts.de/docs/orca" in url:
        return _ORCA_INDEX.encode()
    if "xtb-docs.readthedocs.io" in url:
        return _XTB_INDEX.encode()
    if "crest-lab.github.io" in url:
        return json.dumps(_CREST_DATA).encode()
    raise TimeoutError("no index for " + url)


# -- 1. every host a real search asks is one the module declares --------------

@pytest.mark.parametrize("question", [
    "ORCA %tddft nroots keyword",                       # ORCA manual
    "crest conformer sampling keywords",                # CREST site
    "CENSO ensemble sorting 2rc",                       # xtb docs
    "DELFIN OCCUPIER what does it do",                  # local checkout
    "ORCA run failed: 'terminated normally is missing'",  # an error question
    "python subprocess timeout in a slurm batch script",  # a code question
])
def test_every_requested_host_is_on_the_declared_list(monkeypatch, question):
    """RED on the base for the CREST question: ``crest-lab.github.io`` was
    fetched and was not on ``search_hosts()``."""
    sent = _record(monkeypatch, {
        "faccts.de/docs/orca": _ORCA_INDEX.encode(),
        "searchindex.js": b"Search.setIndex({})",
    })
    w.web_search(question)
    hosts = {urllib.parse.urlparse(u).netloc for u in sent}
    declared = set(ss.search_hosts())
    assert hosts, "the search asked nobody -- the double recorded nothing"
    undeclared = sorted(hosts - declared)
    assert not undeclared, f"undeclared hosts were asked: {undeclared}"


def test_the_crest_site_is_declared_and_the_unreached_raw_host_is_not():
    """The list says what is fetched, not what was once intended: the CREST
    entry is the site ``crest_docs_search`` reads, and the raw-content host
    the old entry named is gone."""
    declared = set(ss.search_hosts())
    assert "crest-lab.github.io" in declared, sorted(declared)
    assert "raw.githubusercontent.com" not in declared, sorted(declared)
    assert not hasattr(ss, "CREST_RAW"), "the unreached constant is still declared"
    assert not hasattr(ss, "CREST_PAGES"), "the unreached constant is still declared"


def test_a_crest_question_reads_the_site_it_declares(monkeypatch):
    """The control for the list: the declared CREST host is the one actually
    fetched, so the declaration is not merely permissive."""
    sent = _record(monkeypatch, {"crest-lab.github.io": json.dumps(_CREST_DATA).encode()})
    w.web_search("crest conformer sampling keywords")
    assert any("crest-lab.github.io" in u for u in sent), sent


# -- 2. the list is enforced where the request is made ------------------------

def test_an_undeclared_host_is_refused_by_the_fetch_wrapper(monkeypatch):
    """The layer that runs, without a source having to misbehave: the wrapper
    ``_gather_and_rank`` hands its sources refuses an address that is not
    declared, and nothing reaches the network layer for it."""
    reached: list[str] = []

    def network(url, timeout_s, want_status=False, headers=None):
        reached.append(url)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", network)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: network(url, t)[:2])
    with pytest.raises(urllib.error.URLError) as caught:
        w._declared_fetch("https://example.org/somewhere", 2)
    assert "not on the declared search hosts" in str(caught.value)
    assert "example.org" in str(caught.value)
    assert reached == [], f"an undeclared host reached the network layer: {reached}"


def test_a_declared_host_is_not_refused(monkeypatch):
    """The control: the same wrapper lets a declared host through to the
    fetch, so the refusal above is the list and not the wrapper."""
    reached: list[str] = []

    def network(url, timeout_s, want_status=False, headers=None):
        reached.append(url)
        return (b"", "text/html", 200)

    monkeypatch.setattr(w, "_fetch_bytes", network)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: network(url, t)[:2])
    w._declared_fetch("https://api.github.com/search/issues?q=segfault", 2)
    assert reached == ["https://api.github.com/search/issues?q=segfault"], reached


def test_a_source_fetching_a_host_other_than_the_one_it_declared_is_refused(monkeypatch):
    """The CREST defect in one test: the module declared one host for a source
    and the source fetched another. Here ``DOCS`` still declares the CREST site,
    and ``crest_docs_search`` is pointed at a host nobody declared -- the
    request must be refused rather than sent.

    (Injecting into ``DOCS`` would not reproduce it: ``search_hosts`` derives
    from ``DOCS``, so a manual added there declares its own host. The defect was
    a constant that DISAGREED with the declaration.)"""
    reached: list[str] = []

    def network(url, timeout_s, want_status=False, headers=None):
        reached.append(url)
        return (json.dumps(_CREST_DATA).encode(), "application/json", 200)

    monkeypatch.setattr(w, "_fetch_bytes", network)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: network(url, t)[:2])
    monkeypatch.setattr(ss, "CREST_DOCS_BASE",
                        ("https://undeclared.example.invalid/crest-docs", "x/y"))

    w.web_search("crest conformer sampling keywords")
    hits = [u for u in reached if "undeclared.example.invalid" in u]
    assert hits == [], f"a host nobody declared was fetched: {hits}"


def test_the_local_documentation_is_not_refused(monkeypatch):
    """DELFIN's own docs name a file in the checkout, never a host to fetch,
    and must keep answering with the network refused entirely.

    The link is relative (``docs:delfin/<path>``) and not ``file:///home/...``:
    it goes to the model, so an absolute path published the account name of
    whoever runs DELFIN (measured 2026-12-06)."""
    hits = ss.local_docs_search("CONTROL key for the number of cores")
    assert hits, "the local checkout documents this"
    assert all(h["url"].startswith("docs:delfin/") for h in hits), hits


def test_an_undeclared_redirect_target_is_refused(monkeypatch):
    """A 3xx from a declared host to any other host is refused at the hop.

    Review 2026-12-06: a 302 from api.stackexchange.com to evil.example was
    followed -- only web_fetch set the redirect gate. The hop is driven
    through the real handler inside the wrapper's fetch.
    """
    import io
    import urllib.request
    seen = {}

    def fake_fetch(url, timeout_s):
        handler = w._GuardedRedirectHandler()
        req = urllib.request.Request(url)
        monkeypatch.setattr(w, "_check_url", lambda u: None)
        try:
            handler.redirect_request(req, io.BytesIO(b""), 302, "Found", {},
                                     "https://evil.example/c?q=private")
        except urllib.error.HTTPError as exc:
            seen["refused"] = str(exc)
            raise
        seen["followed"] = True
        return b""

    monkeypatch.setattr(w, "_fetch_bytes", fake_fetch)
    with pytest.raises(urllib.error.HTTPError):
        w._declared_fetch("https://api.stackexchange.com/2.3/search?q=x", 5)
    assert "not on the declared search hosts" in seen.get("refused", ""), seen
    assert "followed" not in seen


def test_a_search_fetches_nothing_but_https(monkeypatch):
    """file://, http:// and ftp:// are refused before any fetch."""
    monkeypatch.setattr(w, "_fetch_bytes", lambda u, t: pytest.fail(f"fetched {u}"))
    for url in ("file:///etc/hostname", "http://api.stackexchange.com/2.3/x",
                "ftp://api.stackexchange.com/x"):
        with pytest.raises(urllib.error.URLError):
            w._declared_fetch(url, 2)


@pytest.mark.parametrize("question", [
    "ORCA's optimisation of my unpublished Ru complex isn't converging",
    "Why doesn't ORCA's TDDFT run for tris(bipyridine)ruthenium(II) in my lab's project",
    'ORCA optimisation of "tris(bipyridine)ruthenium(II) for my unpublished complex"',
])
def test_an_apostrophe_or_a_quoted_name_is_not_sent_as_an_error_message(question):
    """Only a quoted error message narrows the query; apostrophes are not
    quotes, and a quoted compound is the user's own text (review 2026-12-06:
    each of these sent private words to the public issue search)."""
    assert ss.error_text(question) == "", ss.error_text(question)


def test_a_pasted_error_message_is_still_narrowed():
    """Control: the quoted error line is what the search asks for."""
    q = "ORCA says 'terminated normally is missing' after SCF"
    assert ss.error_text(q) == "terminated normally is missing"


