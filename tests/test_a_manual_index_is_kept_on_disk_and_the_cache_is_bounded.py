"""A manual's search index is kept on disk, and the cache is bounded.

Review item 11 of #1070. ``search_sources._load_index`` memoises a manual's
Sphinx ``searchindex.js`` in a process-global dict and nothing else, so the
index survives only as long as one agent process: measured on the base by
starting a child interpreter with the network refused, a question about ORCA
keywords cannot be answered at all, although the same question one process
earlier had downloaded the index. Each new session -- and DELFIN starts one
per turn of the CLI -- downloaded every manual's index again: the ORCA manual's
index alone is a few megabytes.

What is cached is the INDEX (a JSON document the manual publishes), never a
question and never an answer, so this changes nothing about the privacy rule
of w197: the only thing that reaches a host is the index URL, which is the
same URL every time and carries no part of a question.

Bounded in both directions: an index is written through
``state_paths.write_text_atomic`` (one file, replaced whole, so a reader never
sees half of one), the file is capped by the same ``_INDEX_MAX_BYTES`` the
fetch is capped by, and the whole directory is capped at
``_INDEX_DISK_MAX_BYTES`` with the oldest entries dropped first -- a cache that
grows without bound on a shared login home is a full disk waiting for the user
of the smallest quota.

The cache lives under the user's state tree (``state_paths.state_root()``), so
the suite's existing redirect reaches it through ``USER_STATE_RESOLVERS``; the
tests below point it at ``tmp_path`` explicitly and never write into a home.
"""

from __future__ import annotations

import json
import os
import socket
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

from conftest import child_env

from delfin.agent import search_sources as ss
from delfin.agent import state_paths
from delfin.agent import web_tools as w


def _sphinx_index(*, docnames, titles, terms_, titleterms=None, alltitles=None) -> bytes:
    body = {"docnames": list(docnames), "titles": list(titles), "terms": terms_,
            "titleterms": titleterms or {}, "alltitles": alltitles or {}}
    return ("Search.setIndex(" + json.dumps(body) + ")").encode()


_ORCA = _sphinx_index(
    docnames=["tddft"], titles=["Excited States via TD-DFT"],
    terms_={"tddft": [0], "nroot": [0]}, titleterms={"tddft": 0},
    alltitles={"TDDFT": [[0, "tddft"]]})


@pytest.fixture(autouse=True)
def _cache_in_tmp(tmp_path, monkeypatch, request):
    """The cache directory of this test, and no DNS.

    One test is about where the cache lives when nobody redirects it, so it
    keeps the module's own directory (it writes nothing there).
    """
    if "test_the_cache_lives_under_the_state_tree" not in request.node.name:
        monkeypatch.setattr(ss, "_index_cache_dir",
                            lambda: tmp_path / "index_cache")
    ss._INDEX_CACHE.clear()
    monkeypatch.setattr(w.socket, "getaddrinfo", lambda host, port, *a, **k: [
        (socket.AF_INET, socket.SOCK_STREAM, 6, "", ("93.184.216.34", port or 443))])
    yield
    ss._INDEX_CACHE.clear()


def _fetch_returning(payload: bytes, sent: list[str] | None = None):
    def fetch(url, timeout_s):
        if sent is not None:
            sent.append(url)
        return (payload, "application/javascript")
    return fetch


# -- it is written, and it is read ------------------------------------------

def test_a_downloaded_index_is_written_to_disk(tmp_path):
    """RED on the base: ``_load_index`` kept the parsed index in memory only."""
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    assert ss._load_index(base, _fetch_returning(_ORCA), 15) is not None
    files = list((ss._index_cache_dir()).glob("*.json"))
    assert files, f"nothing was written under {ss._index_cache_dir()}"


def test_a_second_process_answers_from_the_disk(tmp_path):
    """RED on the base, and the measurement the item is about.

    A real child interpreter, pointed at this cache directory, is given the
    network refused. It must still answer a question from a manual index the
    parent downloaded -- that is what "kept on disk" buys: the next agent
    process (the next ``delfin-agent chat``, the next dashboard kernel) does
    not download a multi-megabyte index again.
    """
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    assert ss._load_index(base, _fetch_returning(_ORCA), 15) is not None

    child = textwrap.dedent(f"""
        import sys
        from pathlib import Path
        from delfin.agent import search_sources as ss

        ss._index_cache_dir = lambda: Path({str(ss._index_cache_dir())!r})
        ss._INDEX_CACHE.clear()

        def refuse(url, timeout_s):
            raise AssertionError("a request was made: " + url)

        hits = ss.docs_search("tddft nroots", "ORCA manual", {base!r},
                              refuse, 15)
        print("HITS", len(hits))
        print("URL", hits[0]["url"] if hits else "")
    """)
    # ``child_env`` is the suite's own answer to "a child inherits none of
    # the in-memory redirects": without it this child would resolve its
    # ~/.delfin sinks against the real home of whoever runs the tests.
    env = dict(child_env(tmp_path))
    root = str(Path(__file__).resolve().parent.parent)
    env["PYTHONPATH"] = root + os.pathsep + env.get("PYTHONPATH", "")
    done = subprocess.run([sys.executable, "-c", child], capture_output=True,
                          text=True, timeout=120, env=env, cwd=root)
    assert done.returncode == 0, done.stderr
    assert "HITS 1" in done.stdout, done.stdout + done.stderr
    assert "tddft" in done.stdout, done.stdout


def test_an_expired_index_is_downloaded_again(tmp_path):
    """The other half: a cached index is not kept forever.

    A manual is revised; an index from a year ago answers with pages that no
    longer exist. ``_INDEX_DISK_TTL_S`` bounds it, and an expired entry is
    re-fetched rather than served.
    """
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    assert ss._load_index(base, _fetch_returning(_ORCA), 15) is not None
    path = ss._index_disk_path(base)
    assert path.exists(), path
    old = time.time() - float(ss._INDEX_DISK_TTL_S) - 60
    os.utime(path, (old, old))

    # A fresh process (empty memory) must not serve it.
    ss._INDEX_CACHE.clear()
    sent: list[str] = []
    assert ss._load_index(base, _fetch_returning(_ORCA, sent), 15) is not None
    assert sent, "the expired entry was served without asking the manual"


def test_a_failed_fetch_is_not_written_and_not_served(tmp_path):
    """A failure is not an answer: nothing is cached when the fetch raised."""
    base = "https://xtb-docs.readthedocs.io/en/latest/"

    def refuse(url, timeout_s):
        raise TimeoutError("no index")

    assert ss._load_index(base, refuse, 15) is None
    assert not ss._index_disk_path(base).exists()
    assert not ss._INDEX_CACHE.get(base)


def test_a_body_over_the_cap_is_not_written(tmp_path):
    """The fetch cap and the cache cap are ONE number (``_INDEX_MAX_BYTES``).

    A body that got past the fetch (a replacement fetch double, a proxied
    reader that strips the cap) must not then be written to disk uncapped: the
    cache would become the unbounded copy the fetch refuses to make.
    """
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    huge = _ORCA + b" " * (w._INDEX_MAX_BYTES + 1)
    assert ss._load_index(base, _fetch_returning(huge), 15) is None
    assert not ss._index_disk_path(base).exists()


# -- the directory is bounded ----------------------------------------------

def test_the_cache_drops_the_oldest_when_it_is_over_its_budget(monkeypatch, tmp_path):
    """RED on the base: there was no directory to bound. Now a third manual's
    index pushes the directory over its cap and the least recently used entry
    goes -- the directory stays inside ``_INDEX_DISK_MAX_BYTES``."""
    # Two entries fit, the third does not: the cap is set just under the size
    # of three, so the third one really is over budget.
    monkeypatch.setattr(ss, "_INDEX_DISK_MAX_BYTES", 2 * len(_ORCA) + 1)
    bases = ["https://a.example/manual/", "https://b.example/manual/",
             "https://c.example/manual/"]
    # Written directly, so the ages are the ones this test states and the
    # load-time prune does not delete the first entry mid-setup.
    now = time.time()
    for i, base in enumerate(bases):
        path = ss._index_disk_path(base)
        state_paths.write_text_atomic(path, _ORCA.decode())
        os.utime(path, (now - 300 + i, now - 300 + i))   # a is the oldest
    assert len(list(ss._index_cache_dir().glob("*.json"))) == len(bases)

    ss._prune_index_disk()

    kept = {p.name for p in ss._index_cache_dir().glob("*.json")}
    assert len(kept) < len(bases), kept
    # Least recently USED goes first, which is the oldest entry ("a"), not
    # whichever file the directory listing happens to return first.
    assert ss._index_disk_path(bases[0]).name not in kept, kept
    total = sum(p.stat().st_size for p in ss._index_cache_dir().glob("*.json"))
    assert total <= ss._INDEX_DISK_MAX_BYTES, total


def test_the_budget_is_not_enforced_by_deleting_a_live_index(tmp_path, monkeypatch):
    """The control: under the cap nothing is dropped."""
    monkeypatch.setattr(ss, "_INDEX_DISK_MAX_BYTES", 100 * len(_ORCA))
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    assert ss._load_index(base, _fetch_returning(_ORCA), 15) is not None
    ss._prune_index_disk()
    assert ss._index_disk_path(base).exists()


# -- what the cache file holds ---------------------------------------------

def test_the_cached_file_is_owner_only_and_holds_only_the_index(tmp_path):
    """A cache file under the user's home is theirs alone, and it holds the
    manual's index -- nothing about a question, a person or an answer."""
    base = "https://xtb-docs.readthedocs.io/en/latest/"
    assert ss._load_index(base, _fetch_returning(_ORCA), 15) is not None
    path = ss._index_disk_path(base)
    mode = path.stat().st_mode & 0o777
    assert mode == 0o600, oct(mode)
    stored = path.read_text(encoding="utf-8")
    assert "docnames" in stored, stored[:200]
    assert "tddft nroots" not in stored


def test_the_cache_lives_under_the_state_tree(monkeypatch, tmp_path):
    """Where it is, so the suite's redirect and the retention sweep reach it:
    ``state_paths.state_root()`` is the one place the user's state lives.

    Stated as the contract: the cache directory FOLLOWS the state root, so
    whatever home the product resolves, the cache is a ``cache/manual_index``
    directory inside it. A test that moves ``Path.home`` moves the cache with
    it -- which is what the suite's redirect relies on, and what was missing
    while a fixture index from one test could answer the next one.
    """
    moved = tmp_path / "moved_home"
    monkeypatch.setattr(Path, "home", lambda: moved)
    real = ss._index_cache_dir()
    assert real == moved / ".delfin" / "cache" / "manual_index", real
    assert str(real).startswith(str(state_paths.state_root())), real
