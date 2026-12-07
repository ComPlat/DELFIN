"""A search goes where a person would look: the manual, earlier questions.

Measured on twenty everyday questions from the cluster on 2026-12-04, where
DuckDuckGo refuses every automated query: the two keyless indexes answered
"how to cancel a slurm job" with Futurama, "CREST conformer search command
line" with the Republic of Singapore Air Force and every ORCA keyword question
with papers instead of the manual. These tests hold the sources that answer
such questions (search_sources) and the order of what they find, with the
network replaced by recorded answers.
"""

from __future__ import annotations

import gzip
import json
import socket
import time
import urllib.parse

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import web_tools as w


@pytest.fixture(autouse=True)
def _resolvable_hosts(monkeypatch):
    """``_check_url`` resolves every host to reject private IPs (DNS
    rebinding); this file's doubles replace ``_fetch_bytes`` and
    ``_fetch_index`` only, so the resolver reaches the real DNS and every
    answer dies as ``DNS lookup failed`` in a caged sandbox. A recorded
    public address keeps the address checks running, offline."""
    def fake(host, *args, **kwargs):
        return [(socket.AF_INET, socket.SOCK_STREAM, 6, "",
                 ("93.184.216.34", 443 if not args else args[0]))]

    monkeypatch.setattr(socket, "getaddrinfo", fake)

_CHALLENGE = (b"<html>challenge</html>", "text/html", 202)
_REAL_METASEARCH = ss.metasearch

_ORCA_INDEX = "Search.setIndex(" + json.dumps({
    "docnames": ["contents/spectroscopyproperties/tddft",
                 "contents/spectroscopyproperties/mcd",
                 "contents/essentialelements/solvationmodels"],
    "titles": ['<span class="section-number">5.6. </span>Excited States via TD-DFT',
               "5.31. Magnetic Circular Dichroism",
               "2.13. Implicit Solvation"],
    "terms": {"nroot": [0, 1], "keyword": [0, 1, 2], "tddft": [1],
              "cpcm": 2, "solvent": [2], "list": [0, 2]},
    "titleterms": {"excit": 0, "solvat": 2, "implicit": 2},
    "alltitles": {"%tddft or %cis block keywords": [[0, "keyword-list"]],
                  "Complete keyword list for the %cpcm block": [[2, "cpcm-keywords"]]},
}) + ")"


def _gz(obj) -> bytes:
    return gzip.compress(json.dumps(obj).encode())


def _se(*titles, site="unix"):
    return _gz({"items": [{"title": t, "link": f"https://{site}.stackexchange.com/q/{i}",
                           "is_answered": True, "score": 5, "tags": ["slurm"]}
                          for i, t in enumerate(titles)], "quota_remaining": 290})


def _fake_web(answers):
    """A _fetch_bytes / _fetch_index double answering by host."""
    sent = []

    def fetch(url, timeout_s, want_status=False, headers=None):
        sent.append(url)
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        if "api.duckduckgo.com" in url:
            return (b"{}", "application/json", 200)
        host = urllib.parse.urlparse(url).netloc
        for key, body in answers.items():
            if key in url:
                return (body, "application/json", 200)
        if "wikipedia.org" in host:
            q = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)
            if q.get("list") == ["search"]:
                return (json.dumps({"query": {"search": []}}).encode(), "application/json", 200)
            return (json.dumps([q.get("search", [""])[0], [], [], []]).encode(), "application/json", 200)
        if "openalex" in host:
            return (b'{"results": []}', "application/json", 200)
        raise TimeoutError("no recorded answer")
    return fetch, sent


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    ss._INDEX_CACHE.clear()
    monkeypatch.setattr(w, "_keyed_search", lambda q, m, t: ([], "", ""))
    monkeypatch.setattr(ss, "metasearch", lambda q, t, m=6: [])


def _use(monkeypatch, answers):
    fetch, sent = _fake_web(answers)
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    return sent


def test_a_slurm_question_is_answered_by_earlier_questions_not_by_a_tv_series(monkeypatch):
    _use(monkeypatch, {"site=unix": _se("How to cancel a Slurm job by name",
                                        "Cancel slurm job range in zsh")})
    out = w.web_search("how to cancel a slurm job")
    assert out["results"], out
    assert out["results"][0]["url"].startswith("https://unix.stackexchange.com/")
    assert "stackexchange" in out["source"]


def test_an_orca_keyword_question_lands_in_the_manual_at_its_section(monkeypatch):
    _use(monkeypatch, {"faccts.de/docs/orca": _ORCA_INDEX.encode()})
    out = w.web_search("ORCA TDDFT nroots keyword")
    top = out["results"][0]
    assert top["source"] == "docs"
    assert top["url"].endswith("tddft.html#keyword-list")
    assert "<span" not in top["title"]


def test_the_manual_is_only_asked_about_its_own_program(monkeypatch):
    sent = _use(monkeypatch, {})
    w.web_search("how to cancel a slurm job")
    assert not any("faccts.de" in u or "xtb-docs" in u for u in sent)


def test_a_manual_index_is_downloaded_once_per_process(monkeypatch):
    sent = _use(monkeypatch, {"faccts.de/docs/orca": _ORCA_INDEX.encode()})
    w.web_search("ORCA CPCM solvent list")
    w.web_search("ORCA TDDFT nroots keyword")
    assert sum("searchindex.js" in u for u in sent) == 1


def test_hits_that_name_nothing_asked_are_left_out():
    hits = [{"title": "Futurama", "url": "https://en.wikipedia.org/wiki/Futurama",
             "snippet": "an animated series", "source": "wikipedia"},
            {"title": "scancel", "url": "https://slurm.schedmd.com/scancel.html",
             "snippet": "cancel a slurm job", "source": "web"}]
    ranked = ss.rank("how to cancel a slurm job", hits, 5)
    assert [h["title"] for h in ranked] == ["scancel"]


def test_no_source_crowds_out_the_others():
    hits = [{"title": f"slurm cancel {i}", "url": f"https://a.example/{i}",
             "snippet": "", "source": "stackexchange:unix"} for i in range(6)]
    hits.append({"title": "slurm cancel manual", "url": "https://b.example/",
                 "snippet": "", "source": "github"})
    ranked = ss.rank("slurm cancel", hits, 4)
    assert "github" in [h["source"] for h in ranked]


def test_ranking_keeps_no_private_fields():
    ranked = ss.rank("slurm", [{"title": "slurm", "url": "https://x.example/",
                                "source": "github", "_quality": 1.0}], 3)
    assert all(not k.startswith("_") for h in ranked for k in h)


def test_without_the_metasearch_library_the_web_source_is_silent(monkeypatch):
    import builtins
    real = builtins.__import__

    def no_ddgs(name, *a, **k):
        if name == "ddgs":
            raise ImportError("not installed")
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", no_ddgs)
    monkeypatch.delenv("DELFIN_WEB_METASEARCH", raising=False)
    assert _REAL_METASEARCH("anything", 1) == []


def test_the_metasearch_can_be_switched_off(monkeypatch):
    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "off")
    assert _REAL_METASEARCH("anything", 1) == []


def test_every_source_shares_the_search_s_one_time_limit(monkeypatch):
    """The sources are asked at once; slow ones are not waited for past the
    limit of the whole search (2 * timeout_s)."""
    def fetch(url, timeout_s, want_status=False, headers=None):
        if "duckduckgo.com/html" in url:
            return _CHALLENGE
        time.sleep(timeout_s)
        raise TimeoutError("slow")
    monkeypatch.setattr(w, "_fetch_bytes", fetch)
    monkeypatch.setattr(w, "_fetch_index", lambda url, t: fetch(url, t)[:2])
    t0 = time.monotonic()
    w.web_search("ORCA xtb how to cancel a slurm job", timeout_s=1)
    assert time.monotonic() - t0 < 2 * 1 + 1.5


def test_a_question_only_the_old_indexes_know_is_still_answered_by_them(monkeypatch):
    article = json.dumps({"query": {"search": [
        {"title": "Handschuhkasten", "snippet": "Eine Glovebox ist ein Behälter"}]}}).encode()
    _use(monkeypatch, {"de.wikipedia.org/w/api.php?action=query&list=search": article})
    out = w.web_search("Was ist eine Glovebox")
    assert out["results"] and out["results"][0]["title"] == "Handschuhkasten"
