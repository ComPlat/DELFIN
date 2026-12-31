"""Characterization for the shell-word / security-event move.

Pins today's behaviour BEFORE the move: every name moved to a leaf module
(delfin/agent/shell_words.py, delfin/agent/security_events.py) is the SAME
object when imported from the old place (delfin.agent.api_client) and the
new place, and importing the leaf alone never pulls the 39k-line api_client
into sys.modules.
"""
import os
import subprocess
import sys
from pathlib import Path

from conftest import child_env

# The helpers other modules import from api_client that this PR moves to
# delfin.agent.shell_words.py (a leaf importing only stdlib).
SHELL_NAMES = [
    "_split_shell_segments",
    "_shell_segments",
    "_with_shell_bodies",
    "_command_words",
]
CONSTANTS = [
    "_consume_heredoc",
    "_strip_heredoc_bodies",
    "_lines_from",
    "_heredoc_delimiter",
    "_heredoc_close",
    "_heredoc_unclosed",
    "_quote_aware_commands",
    "_line_split_commands",
    "_reader_gave_up",
    "_SHELL_BODY_RE",
    "_GH_SEGMENT_SPLIT_RE",
    "_COMMAND_WRAPPERS",
    "_GH_OPTS_WITH_VALUE",
]


def test_record_security_event_is_the_same_object_from_old_and_new():
    import delfin.agent.api_client as A
    import delfin.agent.security_events as S
    assert A._record_security_event is S._record_security_event


def test_shell_word_helpers_are_the_same_object_from_old_and_new():
    import delfin.agent.api_client as A
    import delfin.agent.shell_words as W
    for name in SHELL_NAMES + CONSTANTS:
        assert getattr(A, name) is getattr(W, name), name


def test_importing_the_leaf_does_not_pull_api_client(tmp_path):
    # A fresh interpreter: this test process may already hold api_client.
    code = (
        "import sys;"
        "import delfin.agent.shell_words as W;"
        "assert W._split_shell_segments('a; b') == ['a', 'b'];"
        "assert 'delfin.agent.api_client' not in sys.modules, "
        "'api_client imported by the leaf';"
        "import delfin.agent.security_events as S;"
        "S.clear();"
        "S._record_security_event('x-test', 'bash', 'd', blocked=True);"
        "assert any(e.kind == 'x-test' for e in S.recent());"
        "assert 'delfin.agent.api_client' not in sys.modules, "
        "'api_client imported via security_events'"
    )
    root = Path(__file__).resolve().parents[1]
    # The child records a security event, which resolves its ~/.delfin sink
    # at import time against its own environment: a private HOME, not the
    # operator's (conftest.child_env).
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(root) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONNOUSERSITE"] = "1"
    p = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       text=True, cwd=str(root), env=env)
    assert p.returncode == 0, p.stderr


# --- the retry-timing seam (delfin/agent/transport_retry.py) -----------------
# Added when the retry arithmetic moved out of api_client. Same question as
# above, for names that are not about shell words at all: the file is named
# for the first move it characterised, and a second file asking the same
# question of a different seam would be the second mechanism this project
# does not allow. ``_STREAM_RETRY_MAX`` is deliberately NOT moved: it is read
# from the environment at import time, and
# tests/test_a_transient_outage_of_minutes_is_ridden_out.py reloads
# api_client under a changed environment and expects the new value. A
# re-export would freeze it at the seam's first import, so it stays in
# api_client where a reload still re-reads it.
RETRY_NAMES = [
    "_RETRY_AFTER_MAX_S",
    "_RETRY_AFTER_MIN_S",
    "_retry_after_stated_seconds",
    "_retry_after_seconds",
    "_retry_after_outlasts_patience",
    "_transient_retry_delay",
    "_QUOTA_429_MARKER",
    "_QUOTA_RESET_MAX_S",
    "_quota_429_reset",
    "_TRANSIENT_API_STATUS",
    "_INFRA_EXHAUSTION_MARKERS",
    "_MODEL_UNAVAILABLE_PHRASES",
    "_CONTEXT_LENGTH_HINTS",
    "_is_context_length_error",
    "_env_count",
]


def test_retry_timing_is_the_same_object_from_old_and_new():
    import delfin.agent.api_client as A
    import delfin.agent.transport_retry as R
    for name in RETRY_NAMES:
        assert getattr(A, name) is getattr(R, name), name


def test_the_retry_constant_that_a_reload_must_re_read_stays_in_api_client():
    """The reload contract, stated where it could be broken.

    ``_STREAM_RETRY_MAX`` is computed from DELFIN_STREAM_RETRY_MAX at import
    time. Moving it to the seam and re-exporting would bind api_client's
    name once, when the seam was first imported, and a later
    ``importlib.reload(api_client)`` under a different environment would
    keep the old number.
    """
    import delfin.agent.api_client as A
    import delfin.agent.transport_retry as R
    assert hasattr(A, "_STREAM_RETRY_MAX")
    assert not hasattr(R, "_STREAM_RETRY_MAX"), (
        "the reload-sensitive constant was moved to the seam; "
        "api_client would stop re-reading its environment on reload")


def test_importing_the_retry_leaf_does_not_pull_api_client(tmp_path):
    code = (
        "import sys;"
        "import delfin.agent.transport_retry as R;"
        "assert R._transient_retry_delay(1) == 1.5, R._transient_retry_delay(1);"
        "assert 503 in R._TRANSIENT_API_STATUS;"
        "assert R._retry_after_seconds(_NoRetryAfter()) is None;"
        "assert 'delfin.agent.api_client' not in sys.modules, "
        "'api_client imported by the retry leaf'"
    )
    root = Path(__file__).resolve().parents[1]
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(root) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONNOUSERSITE"] = "1"
    # The suite runs with DELFIN_STREAM_RETRY_DELAY_SCALE=0 so it never
    # sleeps; this child needs the real ladder, so it sets the scale before
    # the module is imported (the value is read at call time, not import
    # time, but setting it first keeps the assertion independent of that).
    prelude = (
        "import os\n"
        "os.environ['DELFIN_STREAM_RETRY_DELAY_SCALE'] = '1'\n"
        "class _NoRetryAfter(Exception):\n"
        "    pass\n"
    )
    p = subprocess.run([sys.executable, "-c", prelude + code],
                       capture_output=True, text=True, cwd=str(root), env=env)
    assert p.returncode == 0, p.stderr


def test_the_moved_arithmetic_still_answers_when_now_is_not_given():
    """The default `now=None` path works in the leaf, not only in api_client.

    A verbatim move of a function can leave a name behind in the module it
    came from. Measured when the retry arithmetic moved out of api_client:
    the leaf imported `time as _time` while the body called `time.time()`,
    and the surrounding `except Exception: return None` swallowed the
    NameError -- so a Retry-After HTTP-date and a quota 429 with no explicit
    `now` both answered None while the same calls on main answered a wait.
    The suite's other retry tests all pass `now=` explicitly, which is why
    they stayed green over it.

    Red on a tree where the leaf is missing the name (or missing at all):
    the first call has to return a number, not None.
    """
    import delfin.agent.transport_retry as R

    class _RetryAfter(Exception):
        def __init__(self, headers):
            self.response = type("_Response", (), {"headers": headers})()

    # An HTTP-date in the past -> the floor, never None (None means "the
    # ladder decides" and the server's own Retry-After is ignored).
    seconds = R._retry_after_stated_seconds(
        _RetryAfter({"retry-after": "Wed, 21 Oct 2015 07:28:00 GMT"}))
    assert seconds == R._RETRY_AFTER_MIN_S, (
        f"the default now=None path answered {seconds!r} in the leaf module")

    # The quota reset's absolute time, likewise with no `now` passed.
    got = R._quota_429_reset(
        "hourly token quota exceeded: 1/2; quota resets at 2026-11-09 22:00 UTC")
    assert got is not None, (
        "the quota reset answered None with the default now=None in the leaf")
    assert got[1:] == (1, 2), got


def _retry_after_exc(headers=None):
    class _E(Exception):
        def __init__(self):
            self.response = type("_Response", (), {"headers": headers})()
    return _E()


def test_the_stated_wait_is_capped_and_a_quota_is_not():
    """The Retry-After ceiling and the quota 429 reset, boundary included.

    Each line below is one decision of the moved arithmetic: a wait at the
    ceiling is sleepable, one second over it is not, and an hour-quota reset
    is clamped to the window's edge.
    """
    import delfin.agent.transport_retry as R

    now = 1445400000.0
    assert R._retry_after_stated_seconds(
        _retry_after_exc({"retry-after": "10"}), now=now) == 10.0
    assert R._retry_after_seconds(
        _retry_after_exc({"retry-after": "300"}), now=now) == 300.0, (
        "a wait exactly at the ceiling must stay sleepable")
    assert R._retry_after_seconds(
        _retry_after_exc({"retry-after": "301"}), now=now) is None
    assert R._retry_after_outlasts_patience(
        _retry_after_exc({"retry-after": "301"}), now=now) == 301.0
    assert R._retry_after_outlasts_patience(
        _retry_after_exc({"retry-after": "10"}), now=now) is None
    assert R._retry_after_outlasts_patience(
        _retry_after_exc({"retry-after": "300"}), now=now) is None, (
        "a wait exactly at the ceiling is slept, not called outlasting")


def test_an_http_date_is_shifted_by_its_own_zone_and_read_as_utc_when_naive():
    """An aware HTTP-date carries its offset; a naive one is UTC.

    RFC 9110 dates are UTC. Python's parsedate_to_datetime leaves a -0000
    date naive, and the function gives that UTC rather than the box's zone.
    """
    import delfin.agent.transport_retry as R

    now = 1445400000.0
    aware = R._retry_after_stated_seconds(
        _retry_after_exc({"retry-after": "Wed, 21 Oct 2015 07:28:00 +0200"}),
        now=now)
    assert aware == 5280.0, aware
    naive = R._retry_after_stated_seconds(
        _retry_after_exc({"retry-after": "Wed, 21 Oct 2015 07:28:00"}), now=now)
    assert naive == 12480.0, naive


def test_the_quota_reset_reads_both_spellings_and_clamps_to_the_window():
    import delfin.agent.transport_retry as R

    now = 1445400000.0
    rel = R._quota_429_reset(
        "hourly token quota exceeded: 1/2; resets in 30s", now=now)
    assert rel == (now + 30, 1, 2), rel
    par = R._quota_429_reset(
        "hourly token quota exceeded: 1/2; Resets at 22:00 (in 30s)", now=now)
    assert par == (now + 30, 1, 2), par
    far = R._quota_429_reset(
        "hourly token quota exceeded: 1/2; quota resets at 2099-01-01 00:00 UTC",
        now=now)
    assert far == (now + R._QUOTA_RESET_MAX_S, 1, 2), far
    # The absolute instant wins over a relative one in the same body.
    both = R._quota_429_reset(
        "hourly token quota exceeded: 1/2; quota resets at 2099-01-01 00:00 "
        "UTC (in 30s)", now=now)
    assert both == (now + R._QUOTA_RESET_MAX_S, 1, 2), both
    assert R._quota_429_reset("not a quota body", now=now) is None


def test_the_transient_ladder_matches_its_documented_schedule(monkeypatch):
    import random
    import delfin.agent.transport_retry as R

    monkeypatch.setenv("DELFIN_STREAM_RETRY_DELAY_SCALE", "1")
    monkeypatch.setattr(random, "uniform", lambda a, b: 1.0)
    assert R._transient_retry_delay(3) == 6.0
    assert R._transient_retry_delay(7) == 240.0, (
        "a long outage backs off to the 240 s ceiling")
    # Jitter starts at attempt 4: the first three are fixed short waits.
    monkeypatch.setattr(random, "uniform", lambda a, b: 0.5)
    assert R._transient_retry_delay(3) == 6.0, (
        "attempt 3 is not jittered")
    assert R._transient_retry_delay(4) == 15.0


def test_the_context_and_unavailable_predicates_read_every_phrase():
    import delfin.agent.transport_retry as R
    import delfin.agent.api_client as A

    assert R._is_context_length_error(RuntimeError("prompt is too long"))
    assert R._is_context_length_error(RuntimeError("input is too long")), (
        "the last context-length hint is still in the tuple")
    assert not R._is_context_length_error(RuntimeError("invalid api key"))
    class _E(Exception):
        status_code = 400
        def __init__(self, phrase):
            super().__init__(f"Model 'x' {phrase}")

    for phrase in R._MODEL_UNAVAILABLE_PHRASES:
        assert A._is_model_unavailable_error(_E(phrase)), phrase
    assert A._is_model_unavailable_error(_E("is not available")), (
        "the last unavailable phrase is still in the tuple")
