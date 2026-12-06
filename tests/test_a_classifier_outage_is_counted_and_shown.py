"""A classifier outage must be visible as an outage, with counts.

S8: an action the watcher (the model's second opinion behind the permission
rules) could not judge is held, not refused. On the base, the session's record
kept only ``failures`` (one number for every kind of failure) and a ``down``
flag, and the status line said ``last failure: <text>``. So "held for a
classifier outage" and "held because the action was judged and doubted" looked
the same, and an operator could not tell a proxy hiccup from a real refusal --
the friction S8 names.

This module counts the four shapes an outage takes, per session, and puts them
on the session's status line:

  * ``timeout``  -- no verdict inside the watcher's bound
                    (a model that stalls, or is latched as stalled);
  * ``latched``  -- the call was skipped because the model had already timed
                    out inside the probe interval, so it was never asked;
  * ``429``      -- the server rate-limited the watcher;
  * ``empty``    -- a reply arrived and carried no decision.

See ``scratch/api_client.py.patch`` -- the module this lives in is on the
self-modification guard, so a person applies it in review.
"""

from __future__ import annotations

import delfin.agent.api_client as A
from delfin.agent import security_events


def _patched() -> bool:
    return hasattr(A, "watcher_outage_counts") and \
        hasattr(A, "_watcher_outage")


def test_the_patch_is_what_this_file_measures():
    assert _patched(), (
        "scratch/api_client.py.patch is not applied: run "
        "`git apply scratch/api_client.py.patch` (a person applies it in "
        "review; an agent session may not edit this module)")


class _Perms:
    """The session record the gate keeps on its permissions object."""

    classifier_runner = staticmethod(lambda prompt, model: "ALLOW")

    def __init__(self):
        self.classifier_health = {}


def test_each_shape_is_counted_separately():
    perms = _Perms()
    for shape in ("timeout", "timeout", "latched", "429", "empty"):
        A._watcher_outage(perms, shape)
    counts = A.watcher_outage_counts(perms)
    assert counts == {"timeout": 2, "latched": 1, "429": 1, "empty": 1}, counts


def test_a_fresh_session_counts_nothing():
    assert A.watcher_outage_counts(_Perms()) == {}


def test_an_unknown_shape_is_not_silently_dropped():
    """Fail closed on the counter itself: a new shape is still counted."""
    perms = _Perms()
    A._watcher_outage(perms, "something-new")
    assert A.watcher_outage_counts(perms).get("something-new") == 1


def test_a_rate_limit_is_recognised_from_the_exception():
    """The 429 branch of the retry rule and the counter agree on one test."""
    class RateLimited(Exception):
        status_code = 429

    assert A._classifier_retry_delay(RateLimited("slow down")) is not None
    assert A._watcher_failure_shape(RateLimited("slow down")) == "429"

    class Timeout(Exception):
        pass

    assert A._watcher_failure_shape(Timeout("no verdict")) == "timeout"
    assert A._watcher_failure_shape(Timeout("")) != "429"


def test_the_status_line_names_the_counts():
    perms = _Perms()
    A._watcher_outage(perms, "timeout")
    A._watcher_outage(perms, "timeout")
    A._watcher_outage(perms, "empty")
    line = A.watcher_status_line(perms)
    assert "outage" in line.lower(), line
    assert "timeout 2" in line.replace("=", " "), line
    assert "empty 1" in line.replace("=", " "), line


def test_the_status_line_says_nothing_about_an_outage_when_there_was_none():
    line = A.watcher_status_line(_Perms())
    assert "outage" not in line.lower(), line


def test_an_outage_is_a_security_event_on_the_channel_that_already_exists():
    """Reuse security_events; no second channel. The kind is labelled."""
    assert "classifier_outage" in security_events.known_kinds(), (
        "the new kind has no label, so the panel would show an unlabelled "
        "bullet for the loudest kind of friction")
    security_events.clear()
    perms = _Perms()
    A._watcher_outage(perms, "429")
    kinds = [e.kind for e in security_events.recent(20)]
    assert "classifier_outage" in kinds, kinds


def test_the_counts_survive_on_the_session_not_in_a_module_global():
    """Two sessions in one process must not share an outage count."""
    a, b = _Perms(), _Perms()
    A._watcher_outage(a, "timeout")
    assert A.watcher_outage_counts(b) == {}
