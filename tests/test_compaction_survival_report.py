"""What survives a compaction is measured per category from the records.

Package b4-compaction-survival-report.  The command is
``delfin-agent compaction report --logs DIR [--sessions DIR] [--json]``,
driven here through ``cli.main`` so the parser, the routing and the report
are one product path.

Every case is a record written the way ``compaction_log.record_compaction``
writes it (``lost`` counts and the seven keep-list entries), so the numbers
asserted are the ones a real log yields -- the shares are the writer's own
counts pooled, not a second scorer's opinion.

Red on the base: the ``compaction`` subcommand does not exist there, so
``cli.main(["compaction", ...])`` routes the word into chat and the parser
refuses the subcommand.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import cli

KEEP_CATEGORIES = ("goal", "instruction", "constraints", "refusals",
                   "decisions", "waits", "tests")


def _record(*, session="s1", ts=100.0, tokens_before=80_000,
            lost=None, keep=None):
    """One compaction record in the writer's own shape."""
    rec = {
        "ts": ts, "session": session, "kind": "summary",
        "tokens_before": tokens_before, "tokens_after": 10_000,
        "messages_compacted": 12, "messages_trimmed": 0,
        "pinned_kept": 2, "forced": False, "note": "",
        "state_block_sections": {"Goals": 2},
        "n_compacted_texts": 12,
    }
    if lost is not None:
        rec["lost"] = {
            cat: {"total": int(t), "n_lost": int(n),
                  "lost": [f"x{i}" for i in range(int(n))][:10]}
            for cat, (n, t) in lost.items()
        }
    if keep is not None:
        rec["keep_list_loss"] = {
            cat: {"kept": int(k), "lost": [f"y{i}" for i in range(int(l))][:5]}
            for cat, (k, l) in keep.items()
        }
    return rec


def _write_logs(base: Path, records, name="s1.jsonl") -> Path:
    logs = base / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    (logs / name).write_text(
        "".join(json.dumps(r) + "\n" for r in records), encoding="utf-8")
    return logs


def _run(capsys, *argv):
    rc = cli.main(list(argv))
    out, err = capsys.readouterr()
    return rc, out, err


def _report_json(capsys, *argv):
    rc, out, err = _run(capsys, *argv)
    assert rc == 0, f"command failed ({rc}): {err}"
    return json.loads(out)


# ---------------------------------------------------------------------------
# the command is a real subcommand, not a chat prompt
# ---------------------------------------------------------------------------

def test_compaction_report_is_a_real_subcommand_and_not_a_chat_prompt():
    parser = cli.build_parser()
    known = cli._subcommand_names(parser)
    assert "compaction" in known, (
        "'compaction' is not a subcommand, so the router would prepend "
        "'chat' and the word would be answered by a billed model turn")
    assert cli._route_argv(
        ["compaction", "report", "--logs", "x"], known) == [
        "compaction", "report", "--logs", "x"]
    args = parser.parse_args(["compaction", "report", "--logs", "/tmp/x"])
    assert args.func.__name__ == "handler"
    assert args.logs == "/tmp/x"
    assert args.compaction_json is False


# ---------------------------------------------------------------------------
# (a) per-category share, exactly the planted numbers
# ---------------------------------------------------------------------------

def test_planted_losses_give_exactly_the_planted_shares(tmp_path, capsys):
    """Two compactions, each planting a known count per category.

    Pooled over both: denials 3/10, tests 1/4, files 0/6, instructions
    2/8 -- the sum of the planted numerators over the planted totals, not
    an average of the two per-record shares (which would give a different
    number and is the arithmetic this test pins).
    """
    logs = _write_logs(tmp_path, [
        _record(session="a", ts=100.0, lost={
            "denials": (2, 6), "tests": (1, 4),
            "files": (0, 3), "instructions": (1, 4)}),
        _record(session="b", ts=200.0, lost={
            "denials": (1, 4), "tests": (0, 0),
            "files": (0, 3), "instructions": (1, 4)}),
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    m = data["loss"]["machine"]
    assert (m["denials"]["n_lost"], m["denials"]["total"]) == (3, 10)
    assert m["denials"]["share"] == pytest.approx(0.3)
    assert (m["tests"]["n_lost"], m["tests"]["total"]) == (1, 4)
    assert m["tests"]["share"] == pytest.approx(0.25)
    assert (m["files"]["n_lost"], m["files"]["total"]) == (0, 6)
    assert m["files"]["share"] == pytest.approx(0.0)
    assert (m["instructions"]["n_lost"], m["instructions"]["total"]) == (2, 8)
    assert m["instructions"]["share"] == pytest.approx(0.25)


def test_the_interval_is_the_benchmark_wilson_interval(tmp_path, capsys):
    from delfin.agent.benchmark import wilson_interval
    logs = _write_logs(tmp_path, [
        _record(lost={"denials": (1, 4), "tests": (0, 0),
                      "files": (0, 0), "instructions": (0, 0)})])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    d = data["loss"]["machine"]["denials"]
    lo, hi = wilson_interval(1, 4)
    assert d["ci_low"] == pytest.approx(lo)
    assert d["ci_high"] == pytest.approx(hi)


def test_a_compaction_that_keeps_everything_reports_zero_lost(tmp_path, capsys):
    """The zero case: every total planted as kept, so share is exactly 0."""
    logs = _write_logs(tmp_path, [_record(
        lost={"denials": (0, 5), "tests": (0, 7),
              "files": (0, 3), "instructions": (0, 2)},
        keep={c: (2, 0) for c in KEEP_CATEGORIES})])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    for cat, d in data["loss"]["machine"].items():
        assert d["n_lost"] == 0, cat
        assert d["share"] == 0.0, cat
    for cat, d in data["loss"]["keep_list"].items():
        assert d["n_lost"] == 0, cat
        assert d["share"] == 0.0, cat


def test_keep_list_categories_are_read_from_the_record(tmp_path, capsys):
    """decisions 1/4 planted; the rest kept -- the keep-list shares."""
    keep = {c: (1, 0) for c in KEEP_CATEGORIES}
    keep["decisions"] = (2, 1)
    keep["refusals"] = (0, 0)
    logs = _write_logs(tmp_path, [_record(keep=keep)])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    kl = data["loss"]["keep_list"]
    assert kl["decisions"]["n_lost"] == 1
    # The record carries kept + the lost NAMES (capped at five by the
    # writer), so the denominator is 2 + 1, not a number nobody measured.
    assert kl["decisions"]["total"] == 3
    assert kl["decisions"]["share"] == pytest.approx(1 / 3)
    assert kl["refusals"]["share"] is None   # 0/0 is unmeasured, not 0
    assert kl["goal"]["n_lost"] == 0


def test_a_truncated_lost_name_list_is_marked_a_floor(tmp_path, capsys):
    """The writer cuts ``lost`` at five names: five or more is a floor.

    The count is still the measured floor (>= 5), and ``n_lost_is_floor``
    says so, so a reader cannot mistake it for an exact maximum.
    """
    keep = {c: (1, 0) for c in KEEP_CATEGORIES}
    keep["decisions"] = (0, 7)   # seven lost, writer keeps five names
    logs = _write_logs(tmp_path, [_record(keep=keep)])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    d = data["loss"]["keep_list"]["decisions"]
    assert d["n_lost_is_floor"] is True
    assert d["n_lost"] == 5


# ---------------------------------------------------------------------------
# (b) budget: tokens_before / capped window, compactions per task-hour
# ---------------------------------------------------------------------------

def _metrics_file(base: Path, sid: str, rows) -> Path:
    """A turn-metrics JSONL store, classified by session_audit by content."""
    sess = base / "sessions"
    sess.mkdir(parents=True, exist_ok=True)
    p = sess / f"{sid}.jsonl"
    p.write_text("".join(json.dumps(r) + "\n" for r in rows),
                 encoding="utf-8")
    return sess


def test_budget_is_tokens_before_over_the_capped_window(tmp_path, capsys,
                                                         monkeypatch):
    """The window comes from context_window.capped_window, not a constant.

    A known static model (claude-sonnet-4-5 -> 200k) makes the ratio
    exact; the real environment cap (DELFIN_CONTEXT_WINDOW_CAP, the
    product's own switch) proves the ratio reads the CAPPED window and
    not the raw one -- no monkeypatched helper.
    """
    monkeypatch.delenv("DELFIN_CONTEXT_WINDOW_CAP", raising=False)
    from delfin.agent.context_window import capped_window
    window = capped_window(200_000)
    logs = _write_logs(tmp_path, [_record(
        session="s1", tokens_before=window // 2, lost={})])
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    pm = data["budget"]["per_model"]["claude-sonnet-4-5"]
    assert pm["compactions"] == 1
    assert data["budget"]["records"][0]["window"] == window
    assert data["budget"]["records"][0]["ratio"] == pytest.approx(0.5)

    # The cap is the only thing that moves the ratio: with the window
    # capped to a quarter, the SAME tokens_before now reads 2.0, not 0.5.
    monkeypatch.setenv("DELFIN_CONTEXT_WINDOW_CAP", str(window // 4))
    assert capped_window(200_000) == window // 4
    data2 = _report_json(capsys, "compaction", "report", "--logs",
                         str(logs), "--sessions", str(sess), "--json")
    assert data2["budget"]["records"][0]["window"] == window // 4
    assert data2["budget"]["records"][0]["ratio"] == pytest.approx(2.0)


def test_a_compaction_without_tokens_before_has_no_ratio(tmp_path, capsys):
    """None is unmeasured (ratio None), never a made-up 0.0."""
    logs = _write_logs(tmp_path, [
        {"ts": 1.0, "session": "s1", "kind": "summary",
         "tokens_before": None, "lost": {}}])
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    rec = data["budget"]["records"][0]
    assert rec["tokens_before"] is None
    assert rec["ratio"] is None
    assert data["budget"]["n_with_tokens_before"] == 0


def test_compactions_per_task_hour_is_per_model_from_task_time(tmp_path,
                                                                 capsys):
    """3 compactions over 1.5 task-hours -> 2.0/h for that model."""
    logs = _write_logs(tmp_path, [
        _record(session="s1", ts=10.0, tokens_before=1000, lost={}),
        _record(session="s1", ts=20.0, tokens_before=1000, lost={}),
        _record(session="s1", ts=30.0, tokens_before=1000, lost={}),
    ])
    # 3 turns x 1800 s = 5400 s = 1.5 h
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": "claude-sonnet-4-5", "total_ms": 1_800_000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
        {"ts": 2.0, "model": "claude-sonnet-4-5", "total_ms": 1_800_000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
        {"ts": 3.0, "model": "claude-sonnet-4-5", "total_ms": 1_800_000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    pm = data["budget"]["per_model"]["claude-sonnet-4-5"]
    assert pm["task_hours"] == pytest.approx(1.5)
    assert pm["compactions"] == 3
    assert pm["compactions_per_hour"] == pytest.approx(2.0)


def test_without_sessions_the_budget_and_overflow_are_named_unmeasured(
        tmp_path, capsys):
    logs = _write_logs(tmp_path, [_record(lost={})])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    assert data["overflow"]["measured"] is False
    assert data["budget"]["per_model"]["(unknown)"]["compactions"] == 1
    assert any("--sessions" in w for w in data["warnings"])


# ---------------------------------------------------------------------------
# (c) context overflow: turns that ended on a context-length error
# ---------------------------------------------------------------------------

def test_context_overflow_turns_are_counted_per_model(tmp_path, capsys):
    """Two of four turns ended on a context-length error -> 0.5."""
    logs = _write_logs(tmp_path, [_record(session="s1", lost={})])
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0,
         "error": "context_length_exceeded: too many tokens"},
        {"ts": 2.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
        {"ts": 3.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0,
         "error": "BadRequest: prompt is too long"},
        {"ts": 4.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0,
         "error": "transient_api: timeout"},
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    ov = data["overflow"]
    assert ov["measured"] is True
    assert ov["turns"] == 4
    assert ov["context_overflow"] == 2
    pm = ov["per_model"]["claude-sonnet-4-5"]
    assert pm["turns"] == 4
    assert pm["context_overflow"] == 2
    assert pm["share"] == pytest.approx(0.5)
    assert pm["ci_low"] < pm["share"] < pm["ci_high"]


def test_the_engine_classifier_is_the_one_that_decides(tmp_path, capsys):
    """A message the classifier does NOT call overflow is not counted."""
    logs = _write_logs(tmp_path, [_record(session="s1", lost={})])
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": "rate limit exceeded"},
        {"ts": 2.0, "model": "claude-sonnet-4-5", "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": "bad gateway"},
    ])
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    assert data["overflow"]["context_overflow"] == 0
    assert data["overflow"]["turns"] == 2


def test_event_log_turn_ended_errors_are_counted_when_no_metrics_rows(
        tmp_path, capsys):
    """The durable event log's turn.ended errors reach the same counter."""
    logs = _write_logs(tmp_path, [_record(session="ev1", lost={})])
    sess = tmp_path / "svc"
    sess.mkdir()
    events = [
        {"type": "session.info", "session": "ev1", "seq": 0,
         "model": "claude-sonnet-4-5"},
        {"type": "turn.started", "turnId": "t1", "seq": 1},
        {"type": "turn.ended", "turnId": "t1", "seq": 2,
         "error": "context_overflow: prompt is too long"},
        {"type": "turn.started", "turnId": "t1b", "seq": 3},
        {"type": "turn.ended", "turnId": "t1b", "seq": 4, "error": None},
        {"type": "turn.started", "turnId": "t2", "seq": 5},
        {"type": "turn.ended", "turnId": "t2", "seq": 6, "error": None},
    ]
    (sess / "ev1.jsonl").write_text(
        "".join(json.dumps(e) + "\n" for e in events), encoding="utf-8")
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    ov = data["overflow"]
    assert ov["turns"] == 3, f"expected 3 turns, got {ov}"
    assert ov["context_overflow"] == 1
    assert ov["per_model"]["claude-sonnet-4-5"]["share"] == pytest.approx(1 / 3)


# ---------------------------------------------------------------------------
# fail-closed and read-only
# ---------------------------------------------------------------------------

def test_a_missing_logs_path_is_refused_with_a_nonzero_exit(tmp_path, capsys):
    missing = tmp_path / "does-not-exist"
    rc, out, err = _run(capsys, "compaction", "report", "--logs", str(missing))
    assert rc == 2
    assert "does not exist" in err


def test_no_logs_flag_is_refused(tmp_path, capsys):
    rc, out, err = _run(capsys, "compaction", "report")
    assert rc == 2
    assert "--logs" in err


def test_the_report_writes_nothing(tmp_path, capsys):
    """Read-only: the logs dir and a fresh cwd are unchanged after a run."""
    logs = _write_logs(tmp_path, [_record(lost={"denials": (1, 2)})])
    before = sorted(p.name for p in logs.iterdir())
    work = tmp_path / "cwd"
    work.mkdir()
    orig = Path.cwd()
    try:
        import os
        os.chdir(work)
        rc, out, err = _run(capsys, "compaction", "report", "--logs",
                            str(logs))
        assert rc == 0
        assert sorted(p.name for p in work.iterdir()) == []
    finally:
        os.chdir(orig)
    assert sorted(p.name for p in logs.iterdir()) == before


def test_the_table_names_the_three_sections(tmp_path, capsys):
    logs = _write_logs(tmp_path, [_record(lost={"denials": (1, 4)})])
    rc, out, err = _run(capsys, "compaction", "report", "--logs", str(logs))
    assert rc == 0
    assert "(a)" in out and "(b)" in out and "(c)" in out
    assert "denials" in out
    assert "Wilson" in out


# ---------------------------------------------------------------------------
# control: the two scorers this report reuses pass on base AND branch
# ---------------------------------------------------------------------------

def test_control_the_reused_scorers_produce_the_record_shape():
    """Passes on origin/main and on the branch.

    The report does not re-score: it pools what these two writers record.
    This pins the shape the pooling reads, so a change there is caught even
    when the report itself is unchanged.
    """
    from delfin.agent.compaction_log import compare_loss, LOSS_CATEGORIES
    from delfin.agent.compaction_quality import category_names, quality_report

    out = compare_loss(["[Command results]\n$ pytest -q FAILED: 1 failed\n"])
    assert set(out) == set(LOSS_CATEGORIES)
    assert out["tests"]["total"] >= 1

    q = quality_report([{"role": "user",
                         "content": "we decided to use PBE0 for the geometry"}])
    assert set(q) == set(category_names())
    assert all({"kept", "lost"} <= set(v) for v in q.values())


# ---------------------------------------------------------------------------
# the report reads what the REAL writer produces, not only hand-built rows
# ---------------------------------------------------------------------------

def test_a_record_written_by_record_compaction_is_read_by_the_report(
        tmp_path, capsys, monkeypatch):
    """Drives compaction_log.record_compaction into a tmp state root.

    The planted-loss fixture above hand-builds the record dicts; this case
    takes the record the product's own writer emits (compare_loss and
    quality_report run inside record_compaction) and shows the report
    reads the same pooled numbers out of it.
    """
    from delfin.agent import compaction_log as cl
    state = tmp_path / "state"
    monkeypatch.setattr(cl, "_LOG_DIR", state / "compaction_log")
    line = cl.record_compaction(
        "s1", kind="summary", tokens_before=90_000, tokens_after=20_000,
        messages_compacted=6,
        compacted_texts=[
            "[Command results]\n$ pytest -q\ntests/a.py FAILED: "
            "AssertionError\n1 failed\n",
            "[Command results]\n$ cat a.py\nFile a.py edited\n",
        ],
        state_block="## Goals\n- ship\n", summary_text="summary here")
    assert line, "record_compaction wrote nothing"
    rec = json.loads(line)
    planted_tests = rec["lost"]["tests"]["total"]
    planted_tests_lost = rec["lost"]["tests"]["n_lost"]
    assert planted_tests >= 1 and planted_tests_lost >= 1, rec["lost"]

    logs = state / "compaction_log"
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    m = data["loss"]["machine"]
    assert m["tests"]["total"] == planted_tests
    assert m["tests"]["n_lost"] == planted_tests_lost
    assert m["tests"]["share"] == pytest.approx(
        planted_tests_lost / planted_tests)
    assert data["logs"]["records"] == 1


def test_a_hostile_model_name_cannot_inject_a_line_into_the_table(
        tmp_path, capsys):
    """A model string from a session record is printed as ONE safe line.

    ESC / CR / LF in a model name would otherwise move the cursor or forge a
    second table row on the terminal the report is printed on.  The label is
    stripped by ``session_health._one_line``.
    """
    evil = "evil\x1b[2K\nFAKE ROW\r"
    logs = _write_logs(tmp_path, [_record(session="s1", lost={})])
    sess = _metrics_file(tmp_path, "s1", [
        {"ts": 1.0, "model": evil, "total_ms": 1000,
         "output_chars": 1, "tool_calls": 0, "error": ""},
    ])
    rc, out, err = _run(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess))
    assert rc == 0
    assert "\x1b" not in out, "an ESC reached the terminal"
    assert "\r" not in out, "a CR reached the terminal"
    # The LF in the model name did not start a new line: "FAKE ROW" is not
    # the first thing on any line of its own.
    assert not any(line.lstrip().startswith("FAKE ROW")
                   for line in out.splitlines()), out


# ---------------------------------------------------------------------------
# the size and file caps are inclusive at the boundary (land-check mutants):
# a file/set EXACTLY at the cap is still read, and the cap stops at the
# _MAX_FILES-th file, never one early or one late.
# ---------------------------------------------------------------------------

def test_a_compaction_file_exactly_at_the_size_cap_is_read(
        tmp_path, capsys, monkeypatch):
    """The cap check is ``size > _MAX_FILE_BYTES``: a file of exactly that
    size is read, not skipped (kills swap_operator ``>`` -> ``>=`` at line 76)."""
    from delfin.agent import compaction_report as cr
    logs = _write_logs(tmp_path, [_record(lost={})])
    log_file = logs / "s1.jsonl"
    monkeypatch.setattr(cr, "_MAX_FILE_BYTES", log_file.stat().st_size)
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    assert data["logs"]["records"] == 1
    assert data["logs"]["files"] == 1
    assert data["logs"]["skipped"] == []


def test_the_file_cap_reads_exactly_cap_files_and_names_the_rest(
        tmp_path, capsys, monkeypatch):
    """_MAX_FILES=2 with 3 files reads 2 and skips the third.

    Kills both mutants at the cap line: ``>=`` -> ``>`` would read all 3
    (stopping only past the cap) and the negated condition would stop after
    1 file.
    """
    from delfin.agent import compaction_report as cr
    logs = tmp_path / "logs"
    logs.mkdir()
    for name in ("a.jsonl", "b.jsonl", "c.jsonl"):
        (logs / name).write_text(
            json.dumps(_record(session=name[:-6], ts=1.0, lost={})) + "\n",
            encoding="utf-8")
    monkeypatch.setattr(cr, "_MAX_FILES", 2)
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    assert data["logs"]["files"] == 2
    assert data["logs"]["records"] == 2
    assert "further files over the file cap" in data["logs"]["skipped"]


def test_an_event_log_exactly_at_the_size_cap_is_read(
        tmp_path, capsys, monkeypatch):
    """The event-store cap is ``size > _MAX_FILE_BYTES`` (kills the
    swap_operator ``>`` -> ``>=`` at line 202).

    A session event log of EXACTLY the cap keeps its ``session.info`` model,
    so the overflow table is keyed by that model and not by ``(unknown)``.
    """
    from delfin.agent import compaction_report as cr
    logs = _write_logs(tmp_path, [_record(session="ev1", lost={})])
    sess = tmp_path / "svc"
    sess.mkdir()
    events = [
        {"type": "session.info", "session": "ev1", "seq": 0,
         "model": "claude-sonnet-4-5"},
        {"type": "turn.started", "turnId": "t1", "seq": 1},
        {"type": "turn.ended", "turnId": "t1", "seq": 2,
         "error": "context_overflow: prompt is too long"},
    ]
    ev_file = sess / "ev1.jsonl"
    ev_file.write_text("".join(json.dumps(e) + "\n" for e in events),
                       encoding="utf-8")
    monkeypatch.setattr(cr, "_MAX_FILE_BYTES", ev_file.stat().st_size)
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--sessions", str(sess), "--json")
    ov = data["overflow"]
    assert "claude-sonnet-4-5" in ov["per_model"], ov["per_model"]
    assert "(unknown)" not in ov["per_model"]
    assert ov["context_overflow"] == 1


def test_n_lost_integer_beats_a_truncated_lost_name_list(tmp_path, capsys):
    """When ``n_lost`` IS an int it is used, even if ``lost`` names are short.

    The writer truncates ``lost`` at ten names, so a record with n_lost=12
    and two names must report 12, not 2.  Kills the negated
    ``isinstance(nl, int)`` condition at line 157 (which would overwrite the
    integer with the name count).
    """
    logs = tmp_path / "logs"
    logs.mkdir()
    rec = {
        "ts": 1.0, "session": "s1", "kind": "summary",
        "tokens_before": 1000,
        "lost": {"tests": {"total": 20, "n_lost": 12,
                           "lost": ["a", "b"]}},
    }
    (logs / "s1.jsonl").write_text(json.dumps(rec) + "\n", encoding="utf-8")
    data = _report_json(capsys, "compaction", "report", "--logs", str(logs),
                        "--json")
    assert data["loss"]["machine"]["tests"]["n_lost"] == 12
    assert data["loss"]["machine"]["tests"]["total"] == 20
