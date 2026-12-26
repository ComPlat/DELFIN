"""The pause gate keeps each caller's answer after the two dicts moved.

Both pause-until dicts (``scholarly_sources._COOLDOWN`` after an HTTP 429 and
``search_sources._SE_BACKOFF_UNTIL`` for Stack Exchange backoff) became
instances of ``delfin/common/pause_registry.PauseRegistry``, one per caller.
Each caller's exact answer -- the text a person sees in a search status, the
message the source raises, and the reset ``forget_stackexchange_pause``
performs -- is pinned here, because nothing pinned it before the move; those
pins pass on origin/main too. The registry tests and the isolation of the two
callers are red there (the module does not exist, the dicts are plain dicts).
"""
from __future__ import annotations

import time
import urllib.error

import pytest

from delfin.agent import search_sources as ss
from delfin.agent import scholarly_sources as sch


@pytest.fixture(autouse=True)
def _fresh():
    ss.forget_stackexchange_pause()
    sch._COOLDOWN.clear()
    yield
    ss.forget_stackexchange_pause()
    sch._COOLDOWN.clear()


def test_both_callers_hold_a_registry_of_their_own():
    """The two dicts are PauseRegistry instances -- one class, one lookup
    rule -- but not one instance: Stack Exchange's whole-API key ("") must
    not reach the literature sources' cooldown."""
    from delfin.common.pause_registry import PauseRegistry
    assert isinstance(ss._SE_PAUSES, PauseRegistry)
    assert isinstance(sch._COOLDOWN, PauseRegistry)
    assert ss._SE_PAUSES is not sch._COOLDOWN
    assert not hasattr(ss, "_SE_BACKOFF_UNTIL")


def test_a_stack_exchange_throttle_does_not_pause_the_literature_sources(
        monkeypatch):
    """A throttle_violation pauses every Stack Exchange site, and nothing
    else: a literature source with no 429 of its own is still asked."""
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    sch.source_apis.clear_cache()
    ss._note_se_answer("physics",
                       {"backoff": 300, "error_name": "throttle_violation"})
    monkeypatch.setitem(sch.SOURCES, "semantic_scholar", _Later())
    assert sch._run_source("semantic_scholar", "q", 5, 2.0) == [
        {"title": "ok"}]


def test_a_literature_cooldown_does_not_pause_a_stack_exchange_site(
        monkeypatch):
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    sch._COOLDOWN.pause_for("semantic_scholar", 60.0)
    assert ss.stack_exchange_paused("semantic_scholar") is None


def test_the_registry_takes_the_later_of_key_and_global_and_never_shortens():
    from delfin.common.pause_registry import ALL_KEYS, PauseRegistry
    reg = PauseRegistry()
    reg.pause_until("a", 105.0)
    reg.pause_until(ALL_KEYS, 150.0)
    assert reg.until("a", now=110.0) == 150.0     # a expired, global not
    reg.pause_until("b", 200.0)
    reg.pause_until("b", 120.0)                   # a shorter report
    assert reg.until("b", now=110.0) == 200.0
    # At the instant itself the pause is over: the caller's ``until > now``
    # is False, and both entries the instant reached are pruned.
    assert not reg.until("b", now=200.0) > 200.0
    assert reg.until("b", now=0.0) == 0.0
    reg.pause_until("c", 300.0)
    reg.clear()
    assert reg.until("c", now=0.0) == 0.0


def test_a_scholarly_source_keeps_its_exact_429_pause_message(monkeypatch):
    """The status text a person sees after a 429 is unchanged by the move."""
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(sch.web_tools, "outbound_secret_reason", lambda t: None)

    class _Src:
        def search(self, query, max_results, timeout_s):
            raise urllib.error.HTTPError("u", 429, "Too Many Requests", {}, None)

    monkeypatch.setitem(sch.SOURCES, "semantic_scholar", _Src())
    source_apis_clear_cache = sch.source_apis.clear_cache
    source_apis_clear_cache()
    out = sch.federated_search("spin", sources=["semantic_scholar"],
                               unpaywall=False)
    assert out["status"]["semantic_scholar"] == (
        "error: rate limited (HTTP 429), try again later")

    # The source is paused for a minute, and the next call says so.
    clock[0] = 1030.0
    with pytest.raises(sch.SourceError) as exc:
        sch._run_source("semantic_scholar", "other", 5, 2.0)
    assert str(exc.value) == "rate limited (HTTP 429), paused for a minute"

    # After the minute, a fresh source object is asked again.
    monkeypatch.setitem(sch.SOURCES, "semantic_scholar", _Later())
    clock[0] = 1061.0
    sch._run_source("semantic_scholar", "other", 5, 2.0)


class _Later:
    def search(self, query, max_results, timeout_s):
        return [{"title": "ok"}]


def test_the_stack_exchange_backoff_text_is_unchanged(monkeypatch):
    """The wording ``backing off for another N s`` is what callers show."""
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    ss._note_se_answer("unix", {"backoff": 30})
    clock[0] = 1010.0
    assert ss.stack_exchange_paused("unix") == "backing off for another 20 s"


def test_forget_clears_every_site_and_the_global_pause(monkeypatch):
    """A fresh key clears the registry through the existing forget call."""
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    ss._note_se_answer("unix", {"backoff": 30})
    ss._note_se_answer("physics",
                       {"backoff": 300, "error_name": "throttle_violation"})
    assert ss.stack_exchange_paused("unix")
    ss.forget_stackexchange_pause()
    assert ss.stack_exchange_paused("unix") is None
    assert ss.stack_exchange_paused("math") is None


def test_a_source_is_asked_again_at_the_exact_end_of_its_pause(monkeypatch):
    """At the pause's expiry instant the source is asked, not refused.

    Kills the ``>`` -> ``>=`` mutant of ``_run_source``'s cooldown check:
    an instant equal to the expiry is *past* the pause, never inside it.
    """
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    sch.source_apis.clear_cache()

    class _Once:
        calls = 0

        def search(self, query, max_results, timeout_s):
            type(self).calls += 1
            if type(self).calls == 1:
                raise urllib.error.HTTPError(
                    "u", 429, "Too Many Requests", {}, None)
            return [{"title": "ok"}]

    monkeypatch.setitem(sch.SOURCES, "semantic_scholar", _Once())
    with pytest.raises(sch.SourceError):
        sch._run_source("semantic_scholar", "q", 5, 2.0)
    clock[0] = 1000.0 + sch._COOLDOWN_S       # exactly the pause's expiry
    assert sch._run_source("semantic_scholar", "q", 5, 2.0) == [
        {"title": "ok"}]


def test_a_site_is_asked_again_at_the_exact_end_of_its_backoff(monkeypatch):
    """The exact expiry instant is no longer a backoff, not a 0 s one.

    Kills the ``>`` -> ``>=`` mutant of ``stack_exchange_paused``'s check.
    """
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    ss._note_se_answer("unix", {"backoff": 30})
    clock[0] = 1030.0
    assert ss.stack_exchange_paused("unix") is None


def test_a_zero_backoff_records_no_pause(monkeypatch):
    """``backoff: 0`` means no pause; nothing is recorded for the site.

    Kills the ``backoff > 0`` -> ``backoff >= 0`` mutant of ``_note_se_answer``.
    """
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    ss._note_se_answer("unix", {"backoff": 0})
    assert ss._SE_PAUSES.until("unix") == 0.0


def test_a_spent_quota_is_remembered_until_the_utc_midnight(monkeypatch):
    """``quota_remaining: 0`` pauses every site with the quota message.

    Kills the ``is not None`` negation and the ``<= 0`` negation / ``<`` swap
    mutants of ``_note_se_answer``'s quota branch.
    """
    clock = [1000.0]
    monkeypatch.setattr(time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(time, "time", lambda: 1000.0)
    ss._note_se_answer("unix", {"quota_remaining": 0})
    paused = ss.stack_exchange_paused("unix")
    assert paused is not None
    assert paused.startswith("the API quota is spent until the next UTC midnight")
