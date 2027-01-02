"""The usage ledger for scaling: refused requests, child CPU, the report.

Red on origin/main for the reason each test names:
* usage.py, swarm/usage_report.py and the ``child_cpu_s`` column do not
  exist on the base (ImportError / unexpected keyword);
* the base has no ``swarm usage`` verb (cli_swarm answers 2).

The counters reproduce EXACTLY what a fake provider delivers: the row a
refused request writes, the session row a known child's CPU writes, and
the report that groups both and divides by the PRs the lander opened.
"""

from __future__ import annotations

import json
import subprocess
import sys
import time

import pytest

from delfin.agent import turn_metrics as tm
from conftest import child_env


@pytest.fixture()
def ledger(tmp_path, monkeypatch):
    """A private request-ledger directory (same redirect the store's own
    tests use), and no process identity: a run adopted by an earlier test
    in the same worker (``attribution.adopt_process``, a module global)
    would otherwise stamp every row written here with its workflow id."""
    from delfin.agent import attribution
    monkeypatch.setattr(tm, "_DIR", tmp_path)
    monkeypatch.setattr(attribution, "_PROCESS", attribution.EMPTY)
    return tmp_path


# -- the classifier: what counts as 429 vs timeout vs nothing ----------

class _RateLimit(Exception):
    status_code = 429


class _Timeout(Exception):
    pass


TimeoutError_ = type("APITimeoutError", (Exception,), {})


class _BadRequest(Exception):
    status_code = 400


class _Server(Exception):
    status_code = 503


def test_a_429_classifies_as_rate_limited_a_timeout_as_timeout():
    from delfin.agent.usage import classify_transient_error
    assert classify_transient_error(_RateLimit("slow down")) == "rate_limited"
    assert classify_transient_error(TimeoutError_("no bytes")) == "timeout"
    assert classify_transient_error(_Server("gone")) == "timeout"


def test_a_deterministic_rejection_is_not_an_endpoint_failure():
    """The input that would make the count wrong: a 400 the user caused
    folded into the endpoint's failure rate."""
    from delfin.agent.usage import classify_transient_error
    assert classify_transient_error(_BadRequest("bad model")) == ""


# -- the request row a refusal writes, through the ONE ledger -----------

def test_a_refused_request_lands_exactly_one_ledger_row(ledger):
    from types import SimpleNamespace
    from delfin.agent.usage import classify_transient_error, \
        record_transient_error
    client = SimpleNamespace(metrics_session="s1", model="m-1")
    exc = _RateLimit("429 too many requests")
    record_transient_error(client, exc, classify_transient_error(exc),
                           time.monotonic() - 3.0)
    record_transient_error(client, _BadRequest("x"), "", time.monotonic())
    rows = tm.read_requests("s1")
    kinds = [r.get("purpose") for r in rows]
    assert kinds == ["retry_rate_limited"], (
        f"expected exactly one refusal row, got {kinds}")
    row = rows[0]
    assert row["model"] == "m-1"
    assert row["finish_reason"] == "_RateLimit"
    # The wall the refusal cost: ~3 s, and the assertion is on seconds,
    # not on the sub-millisecond remainder.
    assert 2 <= row["total_ms"] // 1000 <= 4
    assert "child_cpu_s" not in row


def test_a_refusal_without_a_session_writes_nothing(ledger):
    """Fail-closed the other way: an unattributable refusal is not
    invented into some session's file."""
    from types import SimpleNamespace
    from delfin.agent.usage import record_transient_error
    record_transient_error(SimpleNamespace(metrics_session=""),
                           _RateLimit("x"), "rate_limited", time.monotonic())
    assert list(ledger.glob("*.jsonl")) == []


# -- the session row: a known child's CPU within 5 % of /proc -----------

_BURN_CHILD = """\
import os
def _mine():
    f = open("/proc/" + str(os.getpid()) + "/stat").read().split(") ")[1].split()
    return (int(f[11]) + int(f[12])) / os.sysconf("SC_CLK_TCK")
x = 0
start = _mine()
while _mine() - start < %r:
    for _ in range(200000):
        x += 1
assert x > 0
print(_mine())
"""


def _spawn_child_burn(seconds: float, env: dict) -> float:
    """Burn >= ``seconds`` of CPU in one child; return what the CHILD
    reports of its own utime+stime, read from proc's per-PID stat line.

    The reference is independent of the product: the child reads its own
    kernel accounting; the product's number is the parent's accumulated
    children times. Scaling the work to the target (not a fixed loop)
    keeps the assertion machine-speed independent, per the timing rule.
    """
    p = subprocess.run([sys.executable, "-c", _BURN_CHILD % seconds],
                       capture_output=True, text=True, env=env)
    assert p.returncode == 0, p.stderr
    return float(p.stdout.strip())


def test_a_known_childs_core_seconds_match_the_kernels_accounting(ledger, tmp_path):
    """The ledger's core-seconds agree with the child's own /proc
    accounting within 5 % (best of 3 repeats)."""
    from delfin.agent.usage import usage_child_seconds
    best = None
    for _ in range(3):
        before = usage_child_seconds()
        burn = _spawn_child_burn(1.5, child_env(tmp_path))
        after = usage_child_seconds()
        assert before is not None and after is not None
        delta = after - before
        assert delta > 0, "the child burned no measured CPU"
        rel = abs(delta - burn) / burn
        best = rel if best is None else min(best, rel)
    assert best is not None and best <= 0.05, (
        f"best of 3: ledger and /proc differ by {best:.1%} (> 5 %)")


def test_the_session_end_row_lands_in_the_same_ledger(ledger, tmp_path):
    """Driven through the product's session-end hook, not the helper."""
    from delfin.agent import session_end
    _spawn_child_burn(0.2, child_env(tmp_path))
    session_end.learn_at_session_end([], session_id="sess-x")
    rows = [r for r in tm.read_requests("sess-x")
            if r.get("purpose") == "session_end"]
    assert len(rows) == 1
    row = rows[0]
    assert row["child_cpu_s"] >= 0.1, (
        "no waited-for child measured; the burn above proves one ran")
    assert row["total_ms"] == pytest.approx(row["child_cpu_s"] * 1000,
                                            abs=1)


# -- the report: exact counts per model/role, and the per-PR division ---

def _write_request_row(session, *, run=None, **kw):
    """One ledger row; ``run`` stands in for the member attribution a
    swarm member's environment publishes as ``workflow_id``."""
    tm.record_request(session, **kw)
    if run is not None:
        p = tm.requests_path(session)
        rows = p.read_text().splitlines()
        last = json.loads(rows[-1])
        last["workflow_id"] = run
        rows[-1] = json.dumps(last)
        p.write_text("\n".join(rows) + "\n")


def test_the_report_reproduces_the_exact_counts(ledger, tmp_path):
    from delfin.agent.swarm.usage_report import collect
    now = time.time()
    # 2 turns on m-A (one reports cached, one does not), 1 on m-B,
    # one 429 and one timeout, one session row. Roles from attribution.
    for model, cached, tools, sub in (
            ("m-A", 500, 2, "t1-a1"), ("m-A", None, 1, "t1-a1"),
            ("m-B", None, 0, "rev-a1")):
        kw = dict(model=model, ttft_ms=100, total_ms=1000,
                  input_tokens=1000, output_tokens=100, tool_calls=tools)
        _write_request_row("s1", **kw)
        if cached is not None:
            p = tm.requests_path("s1")
            rows = p.read_text().splitlines()
            last = json.loads(rows[-1])
            last["cached_tokens"] = cached
            last["subagent_name"] = sub
            rows[-1] = json.dumps(last)
            p.write_text("\n".join(rows) + "\n")
        else:
            p = tm.requests_path("s1")
            rows = p.read_text().splitlines()
            last = json.loads(rows[-1])
            last["subagent_name"] = sub
            rows[-1] = json.dumps(last)
            p.write_text("\n".join(rows) + "\n")
    _write_request_row("s1", model="m-A", purpose="retry_rate_limited",
                       total_ms=5000)
    _write_request_row("s1", model="m-A", purpose="retry_timeout",
                       total_ms=900)
    _write_request_row("s1", purpose="session_end", child_cpu_s=3.5,
                       total_ms=3500)
    # outside the window: must not count
    old = tm.requests_path("s1")
    rows = old.read_text().splitlines()
    first = json.loads(rows[0])
    first["ts"] = now - 90000
    rows[0] = json.dumps(first)
    old.write_text("\n".join(rows) + "\n")

    data = collect(since_s=now - 3600, events_root=tmp_path / "waves")
    ma = data["models"]["m-A"]
    assert ma["requests"] == 1, (
        "the pre-window request must not count; m-A has one inside")
    # NB: the two m-A rows inside the window are rows 2 and 3 by ts; row
    # 1 was aged out above, which is exactly what is being pinned.
    tot = data["totals"]
    assert tot["requests"] == 2
    assert tot["input_tokens"] == 2000 and tot["output_tokens"] == 200
    assert tot["rate_limited"] == 1 and tot["timeouts"] == 1
    assert tot["child_cpu_s"] == pytest.approx(3.5)
    assert data["roles"]["t1-a1"]["requests"] == 1
    assert data["roles"]["rev-a1"]["requests"] == 1
    # One session wrote every row: counted once, not once per model.
    assert tot["sessions"] == 1
    assert data["models"]["m-A"]["sessions"] == 1
    # ...the no-PR denominator says so instead of claiming zero cost.
    assert data["prs_opened"] == 0 and data["per_pr"] is None


def test_cost_per_landed_change_divides_by_prs_the_lander_opened(
        ledger, tmp_path):
    from delfin.agent.swarm.usage_report import collect
    now = time.time()
    _write_request_row("s9", model="m-A", ttft_ms=10, total_ms=10,
                       input_tokens=900, output_tokens=100, tool_calls=0,
                       run="w1")
    _write_request_row("s9", purpose="session_end", child_cpu_s=7200.0,
                       total_ms=7_200_000, run="w1")
    # A dashboard session in the same window names no wave run: it is in
    # the tables but not in the cost of the PR.
    _write_request_row("dash", model="m-A", ttft_ms=10, total_ms=10,
                       input_tokens=50_000, output_tokens=0, tool_calls=0)
    waves = tmp_path / "waves" / "w1"
    waves.mkdir(parents=True)
    (waves / "events.jsonl").write_text(json.dumps(
        {"t": now, "run": "w1", "kind": "land_opened", "id": "t1-a1",
         "why": "https://example.invalid/pull/7"}) + "\n" + json.dumps(
        {"t": now, "run": "w1", "kind": "land_refused", "id": "t2",
         "why": "no PR.md"}) + "\n", encoding="utf-8")
    data = collect(since_s=now - 3600, events_root=tmp_path / "waves")
    assert data["prs_opened"] == 1
    assert data["per_pr"]["tokens_per_pr"] == 1000, (
        "the dashboard session's 50,000 tokens are not the PR's cost")
    assert data["totals"]["input_tokens"] == 50_900
    assert data["per_pr"]["core_hours_per_pr"] == pytest.approx(2.0)
    assert data["per_pr"]["model_requests_per_pr"] == 1.0


def test_a_pr_opened_before_the_window_is_not_in_the_denominator(
        ledger, tmp_path):
    """Numerator and denominator cover one window: the tokens counted
    since the cutoff are not divided by a PR the lander opened earlier."""
    from delfin.agent.swarm.usage_report import collect
    now = time.time()
    _write_request_row("s8", model="m-A", ttft_ms=10, total_ms=10,
                       input_tokens=900, output_tokens=100, tool_calls=0,
                       run="w2")
    run = tmp_path / "waves" / "w2"
    run.mkdir(parents=True)
    (run / "events.jsonl").write_text("\n".join(json.dumps(
        {"t": t, "run": "w2", "kind": "land_opened", "id": tid,
         "why": f"https://example.invalid/pull/{n}"})
        for n, (t, tid) in enumerate(((now - 90000, "old"),
                                      (now, "new")))) + "\n",
        encoding="utf-8")
    data = collect(since_s=now - 3600, events_root=tmp_path / "waves")
    assert data["prs_opened"] == 1
    assert data["pr_urls"] == ["https://example.invalid/pull/1"]
    assert data["per_pr"]["tokens_per_pr"] == 1000


def test_ten_digit_columns_do_not_run_together(ledger, tmp_path):
    """A day of a large swarm sums to ten-digit token counts; the table
    must still read as one figure per column."""
    from delfin.agent.swarm.usage_report import collect, format_text
    _write_request_row("big", model="m-Z", ttft_ms=10, total_ms=10,
                       input_tokens=2_868_876_033,
                       cached_tokens=2_822_601_600,
                       output_tokens=49_374_294_123, tool_calls=1)
    text = format_text(collect(since_s=time.time() - 3600,
                               events_root=tmp_path / "waves"))
    row = next(ln for ln in text.splitlines() if ln.startswith("m-Z"))
    assert row.split()[1:5] == ["1", "2868876033", "49374294123",
                                "2822601600"], row


def test_two_sessions_ended_by_one_process_each_own_their_children(ledger, tmp_path):
    """A process that ends several sessions (the dashboard) writes each
    session's own children, not the running total of the process."""
    from delfin.agent import session_end
    _spawn_child_burn(0.2, child_env(tmp_path))
    session_end.learn_at_session_end([], session_id="first")
    burn = _spawn_child_burn(0.3, child_env(tmp_path))
    session_end.learn_at_session_end([], session_id="second")
    first, second = (
        [r for r in tm.read_requests(s) if r.get("purpose") == "session_end"]
        for s in ("first", "second"))
    assert len(first) == 1 and len(second) == 1
    got = second[0]["child_cpu_s"]
    assert abs(got - burn) <= max(0.1, 0.2 * burn), (
        f"second session wrote {got}s for a {burn}s child: the process "
        f"total, not the session's own share")


def _session_end_cpu(session):
    rows = [r for r in tm.read_requests(session)
            if r.get("purpose") == "session_end"]
    return sum(r["child_cpu_s"] for r in rows)


def test_two_threads_ending_sessions_together_count_each_second_once(
        ledger, monkeypatch):
    """The forced interleave: thread A has read its children total (10)
    and waits; thread B then reads 12. The reading is taken under the
    baseline lock, so B waits for A instead of racing it, and the three
    rows sum to the true total of 12 (a reading outside the lock wrote
    14: B's 12, A's 0 moving the baseline back to 10, then 2)."""
    import threading
    from delfin.agent import usage
    monkeypatch.setattr(usage, "_CHILD_BASELINE_S", 0.0)
    values = iter([10.0, 12.0, 12.0])
    b_reading = threading.Event()

    def fake():
        v = next(values)
        if threading.current_thread().name == "A":
            b_reading.wait(0.5)          # never set while A holds the lock
        else:
            b_reading.set()
        return v

    monkeypatch.setattr(usage, "usage_child_seconds", fake)
    ta = threading.Thread(target=usage.record_session_end, args=("ta",),
                          name="A")
    ta.start()
    time.sleep(0.05)
    tb = threading.Thread(target=usage.record_session_end, args=("tb",),
                          name="B")
    tb.start()
    ta.join()
    tb.join()
    usage.record_session_end("tc")
    total = sum(_session_end_cpu(s) for s in ("ta", "tb", "tc"))
    assert total == pytest.approx(12.0), total


def test_a_forked_child_counts_its_own_children(ledger, tmp_path):
    """A fork inherits the parent's baseline, but its own children
    counters start at 0: without the reset its first row clamps to 0."""
    import os
    from delfin.agent import session_end
    _spawn_child_burn(0.3, child_env(tmp_path))
    session_end.learn_at_session_end([], session_id="parent")
    pid = os.fork()
    if pid == 0:                                  # the child
        try:
            _spawn_child_burn(0.2, child_env(tmp_path))
            session_end.learn_at_session_end([], session_id="forked")
        finally:
            os._exit(0)
    os.waitpid(pid, 0)
    got = _session_end_cpu("forked")
    assert got >= 0.1, f"the forked child's own 0.2 s child wrote {got}"


def test_a_failed_write_leaves_the_seconds_to_the_next_session(
        ledger, monkeypatch):
    """The baseline moves only once the row is written: a write that
    failed (and was swallowed) does not drop its seconds."""
    from delfin.agent import usage
    monkeypatch.setattr(usage, "_CHILD_BASELINE_S", 0.0)
    readings = iter([5.0, 8.0])
    monkeypatch.setattr(usage, "usage_child_seconds", lambda: next(readings))
    real = tm.record_request
    monkeypatch.setattr(tm, "record_request", lambda *a, **k: False)
    usage.record_session_end("lost")
    monkeypatch.setattr(tm, "record_request", real)
    usage.record_session_end("next")
    assert _session_end_cpu("next") == pytest.approx(8.0)


def test_a_malformed_event_time_is_skipped_not_a_traceback(ledger, tmp_path):
    from delfin.agent.swarm.usage_report import opened_prs
    run = tmp_path / "waves" / "w3"
    run.mkdir(parents=True)
    (run / "events.jsonl").write_text("\n".join(json.dumps(e) for e in (
        {"t": "not-a-time", "run": "w3", "kind": "land_opened", "id": "a",
         "why": "https://example.invalid/pull/1"},
        {"t": time.time(), "run": "w3", "kind": "land_opened", "id": "b",
         "why": "https://example.invalid/pull/2"})) + "\n", encoding="utf-8")
    got = opened_prs(tmp_path / "waves", since_s=time.time() - 3600)
    assert [p["url"] for p in got] == ["https://example.invalid/pull/2"]


def test_no_cache_figure_reads_absent_and_classifier_only_rows_drop(
        ledger, tmp_path):
    from delfin.agent.swarm.usage_report import collect, format_text
    _write_request_row("c1", model="m-nocache", ttft_ms=10, total_ms=10,
                       input_tokens=10, output_tokens=1, tool_calls=0)
    _write_request_row("c1", model="m-cls", purpose="classifier",
                       total_ms=10)
    data = collect(since_s=time.time() - 3600,
                   events_root=tmp_path / "waves")
    assert data["models"]["m-nocache"]["cached_tokens"] is None
    assert "m-cls" not in data["models"]
    row = next(ln for ln in format_text(data).splitlines()
               if ln.startswith("m-nocache"))
    assert row.split()[4] == "-", row


def test_a_member_name_is_kept_apart_per_run(ledger, tmp_path):
    from delfin.agent.swarm.usage_report import collect
    for sess, run in (("l1", "run-a"), ("l2", "run-b")):
        _write_request_row(sess, model="m", ttft_ms=10, total_ms=10,
                           input_tokens=1, tool_calls=0, run=run)
        p = tm.requests_path(sess)
        last = json.loads(p.read_text().splitlines()[-1])
        last["subagent_name"] = "zz-land"
        p.write_text(json.dumps(last) + "\n")
    roles = collect(since_s=time.time() - 3600,
                    events_root=tmp_path / "waves")["roles"]
    assert set(roles) == {"run-a/zz-land", "run-b/zz-land"}


def test_a_file_last_written_before_the_window_is_not_read(ledger):
    import os
    from delfin.agent.swarm.usage_report import read_usage_rows
    _write_request_row("old", model="m", ttft_ms=10, total_ms=10,
                       input_tokens=1, tool_calls=0)
    p = tm.requests_path("old")
    past = time.time() - 90000
    os.utime(p, (past, past))
    assert read_usage_rows(since_s=time.time() - 3600) == []


# -- the live hook: the streaming client writes the refusal row ---------

def test_the_streaming_client_ledgers_a_refused_request(ledger, monkeypatch,
                                                         tmp_path):
    """Driven through OpenAIClient.stream_message with a faked create():
    one timeout, then an answer. The refusal row is written by the
    product's own except branch, not by the test."""
    from tests.test_transient_retry import (APITimeoutError, _FakeRegistry,
                                            _final_text)
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    import delfin.agent.api_client as A
    caps = mc.ModelCapabilities(model="m", provider="ollama",
                                context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: caps)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _FakeRegistry())
    monkeypatch.setattr(A.time, "sleep", lambda *a, **k: None)
    client = A.create_client(backend="api", provider="ollama",
                             model="qwen2.5-coder:7b", cwd=str(tmp_path))
    client.metrics_session = "live-1"
    calls = {"n": 0}

    def _create(**kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            raise APITimeoutError("upstream timed out")
        return _final_text("done")

    client.client.chat.completions.create = _create
    list(client.stream_message("sys", [{"role": "user", "content": "go"}],
                               max_tokens=100))
    assert calls["n"] == 2
    rows = tm.read_requests("live-1")
    kinds = [r.get("purpose") for r in rows if r.get("purpose")]
    assert kinds == ["retry_timeout"], kinds
    assert [r["finish_reason"] for r in rows
            if r.get("purpose")] == ["APITimeoutError"]


# -- the product verb ----------------------------------------------------

def test_the_swarm_usage_verb_reports_the_ledger(capsys, tmp_path,
                                                 monkeypatch):
    from delfin.agent import cli_swarm
    from delfin.agent.swarm import wave
    monkeypatch.setattr(tm, "_DIR", tmp_path / "state")
    (tmp_path / "state").mkdir()
    # The waves root is the test's own: no reader of the host's runs.
    (tmp_path / "waves").mkdir()
    monkeypatch.setattr(wave, "root", lambda: tmp_path / "waves")
    tm.record_request("v1", model="m-V", ttft_ms=10, total_ms=10,
                      input_tokens=7, output_tokens=1, tool_calls=0)
    rc = cli_swarm.main(["usage", "--since", "1h"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "m-V" in out and "1 request(s)" not in out  # the row is in the table
    assert "Cost per landed change" in out


def test_the_verb_rejects_an_unparseable_window(capsys, monkeypatch,
                                                tmp_path):
    from delfin.agent import cli_swarm
    monkeypatch.setattr(tm, "_DIR", tmp_path)
    assert cli_swarm.main(["usage", "--since", "yesterday-ish"]) == 2


# -- the consumers the new rows must NOT distort -------------------------

def test_a_session_end_row_is_not_counted_as_a_model_request_or_a_stall(
        ledger):
    """The rule-8 pair: the run budget counts requests by purpose filter,
    and the turn roll-up must not flag a long roll-up row as a stall."""
    from delfin.agent.budget_ledger import BudgetLedger
    from types import SimpleNamespace
    _write_request_row("b1", purpose="session_end", child_cpu_s=91.0,
                       total_ms=91_000)
    _write_request_row("b1", model="m", ttft_ms=10, total_ms=10,
                       input_tokens=5, tool_calls=0)
    bl = BudgetLedger(SimpleNamespace(session_id="b1",
                                      run_budget_requests=0))
    assert bl._requests_taken() == 1, (
        "the session_end row must not count against the run's request "
        "budget")
    stats = tm.aggregate_turn_stats(window_days=7)
    assert stats["stalls"] == 0, (
        "the 91 s session_end row must not read as a backend stall")


def test_the_request_table_labels_usage_rows_apart_from_classifier(ledger):
    _write_request_row("f1", model="m", purpose="classifier", total_ms=10)
    _write_request_row("f1", purpose="session_end", child_cpu_s=1.0,
                       total_ms=1000)
    text = tm.format_requests(tm.read_requests("f1"))
    # No turn request: the head counts each side kind under its own label,
    # never one combined "classifier" figure (2) that would miscount the
    # endpoint's quota spend.
    assert "; 1 classifier request(s)" in text
    assert "; 1 usage-ledger row(s)" in text
    assert "2 classifier" not in text
    # With the turn's own request present, the pinned "+N" form carries
    # both apart-labels too (tests/test_classifier_requests_are_counted.py
    # pins "+3 classifier request(s)"; that substring must survive).
    _write_request_row("f1", model="m", total_ms=50)
    text2 = tm.format_requests(tm.read_requests("f1"))
    head2 = text2.splitlines()[0]
    assert head2.startswith("1 request(s)")
    assert "+1 classifier request(s)" in head2
    assert "+1 usage-ledger row(s)" in head2
