"""An expired per-site pause must not hide an active global Stack Exchange backoff.

Red on origin/main (3d5d8a2c6) for the reason it names:
``stack_exchange_paused`` read
``_SE_BACKOFF_UNTIL.get(site or "") or _SE_BACKOFF_UNTIL.get("")``. When the
site had an EXPIRED entry (a truthy timestamp in the past) and a
``throttle_violation`` had paused ALL sites through the ``""`` key, the
truthy site entry won and the lookup answered None, so the site was asked
again during the global backoff. The fix takes the later of the two entries
(``delfin/common/pause_registry.py``).
"""
from __future__ import annotations

import json
import time

import pytest

from delfin.agent import search_sources as ss


@pytest.fixture(autouse=True)
def _fresh():
    ss.forget_stackexchange_pause()
    yield
    ss.forget_stackexchange_pause()


def _move_monotonic(monkeypatch, value: float) -> None:
    monkeypatch.setattr(time, "monotonic", lambda: value)


def _fetch_returning(*payloads):
    """A fetch double answering each call with the next JSON payload."""
    calls: list[str] = []
    queue = list(payloads)

    def fetch(url, timeout_s):
        calls.append(url)
        body = queue.pop(0) if queue else {"items": []}
        return json.dumps(body).encode("utf-8"), "application/json"
    return fetch, calls


def test_an_expired_site_backoff_does_not_hide_an_active_global_pause(monkeypatch):
    """RED on main: chemistry's expired entry won over the active "" pause."""
    _move_monotonic(monkeypatch, 1000.0)
    ss._note_se_answer("chemistry", {"backoff": 1})
    _move_monotonic(monkeypatch, 1002.0)          # chemistry's 1 s entry expired
    ss._note_se_answer("physics",
                       {"backoff": 100, "error_name": "throttle_violation"})

    paused = ss.stack_exchange_paused("chemistry")
    assert paused and paused.startswith("backing off"), (
        "chemistry was asked again while the global pause was active: "
        f"{paused!r}")


def test_the_product_entry_point_asks_no_chemistry_during_the_global_pause(
        monkeypatch):
    """The same defect through the entry point that runs a real search."""
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    fetch, calls = _fetch_returning(
        {"backoff": 1, "items": []},
        {"backoff": 100, "error_name": "throttle_violation", "items": []},
        {"items": []},
    )
    ss.stackexchange_search("spin", "chemistry", fetch, 2.0)
    clock[0] = 1002.0
    ss.stackexchange_search("spin", "physics", fetch, 2.0)
    before = len(calls)

    ss.stackexchange_search("spin", "chemistry", fetch, 2.0)
    assert len(calls) == before, "chemistry was fetched during the global backoff"


def test_a_later_site_entry_still_wins_over_an_earlier_global_pause(monkeypatch):
    """A site with a longer pause than the global one keeps its own."""
    _move_monotonic(monkeypatch, 1000.0)
    ss._note_se_answer("physics",
                       {"backoff": 100, "error_name": "throttle_violation"})
    ss._note_se_answer("chemistry", {"backoff": 500})
    _move_monotonic(monkeypatch, 1150.0)          # global expired, chemistry not
    assert ss.stack_exchange_paused("chemistry")
    assert ss.stack_exchange_paused("physics") is None


def test_an_expired_site_entry_alone_is_asked_again(monkeypatch):
    """Control that passes on both trees: nothing active -> no pause."""
    _move_monotonic(monkeypatch, 1000.0)
    ss._note_se_answer("chemistry", {"backoff": 1})
    _move_monotonic(monkeypatch, 1002.0)
    assert ss.stack_exchange_paused("chemistry") is None
