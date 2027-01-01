"""The missing usage counters: failed requests, and child CPU per session.

The per-request ledger already exists — ``delfin/agent/turn_metrics.py``
``record_request`` writes one line per model round (tokens, cached, tool
calls, attribution) and ``OpenAIClient.stream_message`` already calls it.
Two record kinds the ledger could not express so far live here, written
THROUGH that same recorder so there is one ledger, not two:

``retry_rate_limited`` / ``retry_timeout``
    A request the endpoint refused with a 429, a 5xx or a timeout. The
    count lands when the failure ARRIVES — the round may then be retried,
    or given up on because the server stated a wait the round will not
    sit out; either way the failure happened, and the per-agent-hour rate
    a 500-agent swarm is sized from needs it.
    ``classify_transient_error`` decides the class from the exception
    (status_code / class name), never from the notice text the user reads,
    so rewording that text cannot move a count.

``session_end``
    One line per finished session carrying the CPU core-seconds of the
    session's child processes (the tests it ran). The scaling arithmetic
    needs core-seconds per agent-hour, and no store held them.

Rows carry a ``purpose`` key, which is how the ledger already separates
the classifier's side calls from the turn's requests:
``budget_ledger._requests_taken`` and ``format_requests`` skip every
purpose-marked row, so none of these lines is counted as a model request
against the run budget.

Nothing here raises into the path that records: a metrics write must
never break the turn or the session it describes.
"""

from __future__ import annotations

import os
import threading
import time
from typing import Any

#: The purposes this module writes. A reader that wants only real model
#: requests filters ``not row.get("purpose")`` — exactly the filter the
#: run-budget gate applies to the classifier's rows.
PURPOSE_PREFIX = "retry_"
PURPOSE_SESSION_END = "session_end"


def classify_transient_error(exc: BaseException) -> str:
    """The ledger class of an endpoint failure: ``"rate_limited"``,
    ``"timeout"``, or ``""`` when it is neither (then it is not counted).

    A 429 (status_code, or the SDK's RateLimitError class name) is rate
    limiting; a 5xx or a timeout-class exception is a timeout. A 400/401
    or a model-not-found is a deterministic rejection: neither class, no
    row — counting it would fold the user's own bad request into the
    endpoint's failure rate.
    """
    status = getattr(exc, "status_code", None)
    try:
        status_i = int(status) if status is not None else None
    except (TypeError, ValueError):
        status_i = None
    name = type(exc).__name__.lower()
    if status_i == 429 or "ratelimit" in name or "rate_limit" in name:
        return "rate_limited"
    if "timeout" in name:
        return "timeout"
    if status_i is not None and 500 <= status_i <= 599:
        # 5xx rides with the timeouts: the endpoint failed to answer.
        # Checked after the timeout-name test so a class named
        # TimeoutError that carries a stray status still reads as a
        # timeout.
        return "timeout"
    return ""


def record_transient_error(client: Any, exc: BaseException,
                           kind: str, round_started_mono: float) -> None:
    """Ledger one failed request through the ONE per-request store.

    ``kind`` comes from :func:`classify_transient_error`; an empty kind
    (a deterministic rejection: 400/401, model-not-found) writes no row.
    ``total_ms`` is the time the request spent failing before the retry
    ladder slept — the wall this round lost to the endpoint. Called from
    the streaming client's except branch, so it swallows everything: an
    error escaping here would replace the provider's error with the
    recorder's.
    """
    try:
        if not kind:
            return
        session = getattr(client, "metrics_session", "")
        if not isinstance(session, str) or not session:
            return
        from . import turn_metrics as _tm
        _tm.record_request(
            session,
            model=str(getattr(client, "model", "") or ""),
            ttft_ms=None,
            total_ms=int((time.monotonic() - round_started_mono) * 1000),
            purpose=f"{PURPOSE_PREFIX}{kind}",
            finish_reason=type(exc).__name__,
        )
    except Exception:
        pass


def record_stream_refusal(client: Any, exc: BaseException,
                          round_started_mono: float) -> None:
    """The streaming client's one call when the endpoint refuses a request.

    Classifies and ledgers in one step, so the call site in
    ``OpenAIClient.stream_message`` stays a single line. It runs when the
    failure ARRIVES, before any retry sleep or give-up, so a member killed
    mid-wait still owes its 429s. Never raises: the provider's error must
    survive the recorder.
    """
    try:
        record_transient_error(client, exc, classify_transient_error(exc),
                               round_started_mono)
    except Exception:
        pass


def usage_child_seconds() -> float | None:
    """CPU core-seconds (user+sys) of every child THIS process has waited.

    ``os.times()``' ``children_user+children_system`` accumulates every
    child the process
    ever waited on, and the kernel keeps that sum after the wait — which
    is where a reaped child's rusage lives: a later ``wait4`` answers
    ECHILD, so rusage-per-reap reaches nobody twice, and the accumulated
    figure reaches every reader once. A test suite a member ran exits and
    is waited by the tool that ran it, so it is in this sum.

    Stated limitation: a child the session started and never waited (a
    backgrounded job still running at session end) is not in the sum;
    counting a running child would need /proc, and reading /proc would
    need to name the pids the session actually owns. That half is left
    unmeasured and named, not folded into the figure.

    None when the host cannot say (no os.times): an unmeasured share is
    stated as None, never as 0, which would read as "the member ran no
    tests."
    """
    try:
        t = os.times()
        return round(float(t.children_user) + float(t.children_system), 3)
    except Exception:
        return None


#: The children total (core-seconds) at the previous session_end written by
#: THIS process. ``os.times()`` accumulates over the process, and a process
#: that ends several sessions (the dashboard: one per session switch) would
#: otherwise write a running total into every row, which the report sums.
#: Read, compared and moved under one lock, and moved only once the row is
#: written: two threads ending sessions together cannot move it backwards,
#: and a failed write leaves the delta to the next session_end.
_CHILD_BASELINE_S = 0.0
_BASELINE_LOCK = threading.Lock()


def _reset_baseline_in_child() -> None:
    """A forked child starts with children counters of 0 but would inherit
    the parent's baseline (its first delta clamped to 0): start it at 0.
    A fresh lock too, in case the fork happened while a thread held it."""
    global _CHILD_BASELINE_S, _BASELINE_LOCK
    _CHILD_BASELINE_S = 0.0
    _BASELINE_LOCK = threading.Lock()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_reset_baseline_in_child)


def record_session_end(session_id: str) -> None:
    """Ledger the session's child-process core-seconds at its end.

    Called from ``session_end.learn_at_session_end`` — the session-end
    stage every CLI/REPL session passes through (the swarm member's
    one-shot ``chat -p`` path included, through ``cli._end_session``).
    Written through ``turn_metrics.record_request`` with
    ``purpose="session_end"`` so it lands in the same per-session ledger,
    invisible to the run-budget request count and the request table.
    ``total_ms`` carries the core-seconds in milliseconds — the ledger's
    own unit for a wall time, reused rather than a new column spelled.

    The figure is the increase since the previous session_end of the same
    process (since process start, or the fork, for the first), so two
    sessions ended by one process never count a child twice.
    """
    global _CHILD_BASELINE_S
    try:
        if not session_id:
            return
        from . import turn_metrics as _tm
        with _BASELINE_LOCK:
            cpu = usage_child_seconds()
            if cpu is None:
                return
            delta = round(max(0.0, cpu - _CHILD_BASELINE_S), 3)
            if _tm.record_request(str(session_id), purpose=PURPOSE_SESSION_END,
                                  total_ms=int(delta * 1000),
                                  child_cpu_s=delta):
                _CHILD_BASELINE_S = cpu
    except Exception:
        pass


class StreamUsage:
    """The usage counts one streamed request adds, chunk by chunk.

    An OpenAI-compatible stream reports ``usage`` either once (on the last
    chunk) or on every chunk (vLLM ``continuous_usage_stats`` and several
    proxies), and a repeated report is the running total of the request so
    far, not an increment: the prompt count repeats unchanged, the completion
    count grows. Summing every report counted the prompt once per chunk, and
    that sum feeds the real-token compaction trigger, the input-token cap and
    the cost. ``step`` returns only what a report adds over the highest count
    this request reported before, so a request is charged its largest report:
    identical to the sum when usage arrives once, and the true count when it
    arrives on every chunk. One instance per request; a retried request is a
    new request and starts at zero.
    """

    __slots__ = ("_seen",)

    def __init__(self) -> None:
        self._seen = (0, 0, 0)

    def step(self, usage: Any, cached_of: Any) -> tuple[int, int, int]:
        """Added ``(prompt, completion, cached)`` tokens of one chunk's
        ``usage``; ``(0, 0, 0)`` for a chunk without usage."""
        if not usage:
            return (0, 0, 0)
        now = (usage.prompt_tokens or 0, usage.completion_tokens or 0,
               cached_of(usage))
        added = tuple(max(0, n - s) for n, s in zip(now, self._seen))
        self._seen = tuple(max(n, s) for n, s in zip(now, self._seen))
        return added  # type: ignore[return-value]
