"""web_search keeps its whole-call limit, and asks Stack Overflow and GitHub
only about code.

Review of #1046 (2026-12-05), both measured on main:
* ``search_sources.gather`` waited in a ``with ThreadPoolExecutor`` block,
  whose exit waits for every worker: a source that overran (ddgs walks
  engines in turn) held a search 8 s against a 4 s limit.
* Stack Overflow and GitHub were asked for every question, a compound name
  or a person's plan included -- two more third parties for nothing they
  answer.
"""
from __future__ import annotations

import time

import pytest

from delfin.agent import search_sources as ss


def _no_net(url, t):
    raise AssertionError(f"no request may leave a test: {url}")


@pytest.fixture
def asked(monkeypatch):
    """Which programming places a search asks, without asking them."""
    calls: list[str] = []
    monkeypatch.setattr(ss, "github_search",
                        lambda q, fetch, t: calls.append("github") or [])
    monkeypatch.setattr(ss, "stackexchange_search",
                        lambda q, site, fetch, t: calls.append(site) or [])
    monkeypatch.setattr(ss, "metasearch", lambda q, t, n=6: [])
    monkeypatch.setattr(ss, "DOCS", ())
    return calls


def test_a_source_that_overruns_does_not_hold_the_search(asked):
    """Red on main: the slow source held gather for its whole 3 s."""
    deadline = time.monotonic() + 0.5

    def timeout_for():
        left = deadline - time.monotonic()
        return None if left <= 0 else min(1.0, left)

    def slow(t):
        time.sleep(3.0)                     # ignores the time it was given
        return [{"title": "late", "url": "https://x.test", "source": "slow"}]

    def quick(t):
        return [{"title": "on time", "url": "https://y.test", "source": "quick"}]

    start = time.monotonic()
    found = ss.gather("energy of caffeine", _no_net, timeout_for,
                      extra={"slow": slow, "quick": quick})
    wall = time.monotonic() - start
    assert wall < 1.5, wall
    assert "quick" in found and "slow" not in found, found


@pytest.mark.parametrize("query", ["Was ist eine Glovebox",
                                   "energy of caffeine with B3LYP-D3(BJ)",
                                   "conformers of my Pt complex"])
def test_a_question_that_is_not_about_code_stays_off_the_programming_places(
        asked, query):
    """Red on main: stackoverflow and github were asked for each of these."""
    ss.gather(query, _no_net, lambda: 1.0)
    assert "github" not in asked and "stackoverflow" not in asked, asked


@pytest.mark.parametrize("query", ["ORCA aborting the run: error termination",
                                   "xtb --gfn2 fails on start",
                                   "numpy.linalg.LinAlgError in my script"])
def test_a_code_question_still_reaches_them(asked, query):
    ss.gather(query, _no_net, lambda: 1.0)
    assert "github" in asked and "stackoverflow" in asked, asked


def test_a_topic_place_is_still_asked_for_its_topic(asked):
    """mattermodeling for a comp-chem question, as before."""
    ss.gather("ORCA TDDFT basis set choice", _no_net, lambda: 1.0)
    assert "mattermodeling" in asked, asked
