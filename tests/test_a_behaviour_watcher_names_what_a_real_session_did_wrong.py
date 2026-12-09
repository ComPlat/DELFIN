"""A behaviour watcher reads the real saved sessions and names what went wrong.

The Pi field case (2026-12-01, Hydrogen 1.0): asked for a reminder in one
minute, the model described ``schedule_wakeup`` in its answer and never
called it — and for weeks nothing read a real chat, because the tests
checked that the schema arrives and that the tool executes, never that a
turn actually CALLS the tool. ``delfin-agent sessions audit`` reads the
records that already exist (the durable event log, the saved session and
its tool trace) and reports, one line per finding, the behaviour patterns
that mean "the person asked for X and the turn did not do X".

What is judged here, and the instrument:

  every rule fires, once       a fixture tree of event logs, one session
                               per rule; ``delfin.agent.cli.main(
                               ["sessions","audit","--folder",...])`` —
                               the product door, parser and dispatch —
                               must print exactly one finding line per
                               rule and never name the clean session

  a clean session says nothing the clean fixture did real work and
                               answered; zero findings may cite it

  the pointer is real          the field-case line points at the very
                               line of the log where the uncalled tool
                               was described (file:line into the store)

  the same verb reads the      a saved CLI session (chat_messages) joined
  saved session too            with its tool trace: the lesson-without-
                               work and describe-not-called rules run on
                               that store as well — and when the join
                               cannot bind, the report says so instead of
                               guessing

  --since is a window          an old finding drops out, a fresh one stays

  red on the base              on origin/main the verb does not exist:
                               argparse refuses "audit" (SystemExit 2)
                               and no finding line is ever printed. The
                               listing control below is green on both.
"""

from __future__ import annotations

import contextlib
import io
import json
import time
from pathlib import Path

import pytest

from delfin.agent import cli


def _drive(argv: list[str]) -> tuple[int, str, str]:
    """Run the product door; return (exit code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    rc = 0
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:            # argparse refusal
            rc = int(exc.code or 0)
    return rc, out.getvalue(), err.getvalue()


def _finding_lines(stdout: str) -> list[str]:
    return [ln for ln in stdout.splitlines() if ln.startswith("finding ")]


def _ev(f, **kw) -> None:
    """One durable event line, as the worker writes it."""
    f.write(json.dumps(kw, ensure_ascii=False) + "\n")


T0 = time.time()


def _log(path: Path, events: list[dict]) -> Path:
    with path.open("w", encoding="utf-8") as f:
        for ev in events:
            ev.setdefault("ts", T0)
            _ev(f, **ev)
    return path


def _turn(turn_id: str, *, request: str, answer: str | None = None,
          calls: list[tuple[str, dict]] | None = None,
          notices: list[str] | None = None,
          harness_before_answer: bool = False) -> list[dict]:
    """The event sequence of one answered turn, in writer order."""
    evs: list[dict] = [
        {"type": "user.message", "text": request, "source": "user"},
        {"type": "turn.started", "turnId": turn_id, "source": "user"},
    ]
    if harness_before_answer:
        # The worker stamps a row nobody typed with source=harness; a
        # notice carries no turnId at all (protocol: notice = {text}).
        evs.append({"type": "user.message",
                    "text": "[DELFIN note] keep something?",
                    "source": "harness"})
    for i, (name, arg) in enumerate(calls or []):
        evs.append({"type": "tool.started", "turnId": turn_id,
                    "callId": f"c{i}", "name": name, "input": arg})
        evs.append({"type": "tool.ended", "turnId": turn_id,
                    "callId": f"c{i}", "name": name, "output": "ok",
                    "meta": {}})
    for txt in notices or []:
        evs.append({"type": "notice", "text": txt})
    if answer is not None:
        evs.append({"type": "text.ended", "turnId": turn_id,
                    "partId": "p1", "text": answer})
    evs.append({"type": "turn.ended", "turnId": turn_id,
                "durationMs": 100, "inputTokens": 10, "outputTokens": 20,
                "costUsd": 0.001,
                "toolCalls": len(calls or [])})
    return evs


@pytest.fixture()
def store(tmp_path: Path) -> Path:
    """One service-log folder: seven dirty sessions, one clean one.

    Each dirty session triggers exactly ONE rule, so the report can be
    pinned to one finding per rule without any counting tricks.
    """
    svc = tmp_path / "svc"
    svc.mkdir()

    # 1 — the field case verbatim in shape: asked for a reminder, the
    #     answer describes schedule_wakeup(...) and calls nothing.
    _log(svc / "fieldcase.jsonl", _turn(
        "t1", request="remind me in a minute",
        answer="I would call schedule_wakeup(delay_s=60) here."))

    # 2 — three bare echo calls: the turn did nothing with the shell.
    _log(svc / "noops.jsonl", _turn(
        "t1", request="go", answer="done",
        calls=[("bash", {"command": "echo a"}),
               ("bash", {"command": "echo b"}),
               ("bash", {"command": "true"})]))

    # 3 — 21 calls, no answer text at all.
    grind = _turn("t1", request="survey the repo", answer=None,
                  calls=[("read_file", {"path": f"f{i}.py"})
                         for i in range(21)])
    _log(svc / "grind.jsonl", grind)

    # 4 — a system nudge placed before the first answer to the request.
    _log(svc / "nudge.jsonl", _turn(
        "t1", request="first task please", answer="working on it",
        harness_before_answer=True))

    # 5 — eleven task_update calls in one turn.
    _log(svc / "churn.jsonl", _turn(
        "t1", request="plan it", answer="planned",
        calls=[("task_update", {"task_id": i, "status": "in_progress"})
               for i in range(11)]))

    # 6 — the answer was cut at the output limit (the client's own
    #     notice, turn-less like the real one).
    _log(svc / "cut.jsonl", _turn(
        "t1", request="write it", answer="half an answer",
        notices=["⚠️ Response truncated at the max-tokens limit — the "
                 "output above may be incomplete. Send 'continue'."]))

    # 7 — a lesson written in a turn that did nothing else, and the
    #     person never asked for a lesson.
    _log(svc / "lesson.jsonl", _turn(
        "t1", request="fix the crash", answer="noted",
        calls=[("remember", {"text": "short timers are unreliable"})]))

    # control — a lone remember, but the person ASKED for it: the turn
    # did exactly what was asked, so no rule may name it.
    _log(svc / "askedmem.jsonl", _turn(
        "t1", request="remember that CI needs py311", answer="saved",
        calls=[("remember", {"text": "CI needs py311"})]))

    # control — a turn that did the work it was asked for.
    _log(svc / "clean.jsonl", _turn(
        "t1", request="add the feature", answer="done; tests pass",
        calls=[("edit_file", {"path": "a.py"}),
               ("bash", {"command": "pytest -q"}),
               ("remember", {"text": "feature X needs py311"})],
        notices=["↻ auto-continue → next task"]))
    return svc


def test_the_watcher_names_each_wrong_behaviour_exactly_once(store):
    """Seven rules, seven fixture sessions: seven finding lines."""
    rc, out, _err = _drive(["sessions", "audit", "--folder", str(store)])
    assert rc == 0, out
    lines = _finding_lines(out)
    rules = sorted(ln.split(" ")[1].split("=", 1)[1] for ln in lines)
    assert rules == sorted([
        "described_not_called", "noop_shell", "silent_grind",
        "nudge_before_answer", "task_update_churn", "empty_or_cut_turn",
        "lesson_without_work"]), \
        "each rule must fire, and fire once:\n" + "\n".join(lines)


def test_the_clean_session_is_never_named(store):
    rc, out, _ = _drive(["sessions", "audit", "--folder", str(store)])
    assert not [ln for ln in _finding_lines(out)
                if "session=clean" in ln], \
        "a turn that did its work must produce no finding:\n" + \
        "\n".join(_finding_lines(out))


def test_the_field_case_points_at_the_line_where_the_call_was_described(
        store):
    """The Pi case must be findable IN the log, not just noticed."""
    rc, out, _ = _drive(["sessions", "audit", "--folder", str(store)])
    lines = [ln for ln in _finding_lines(out)
             if "rule=described_not_called" in ln]
    assert len(lines) == 1, out
    line = lines[0]
    assert "schedule_wakeup" in line, line
    # The fixture's text.ended event is the 3rd line of the log
    # (user.message, turn.started, text.ended).
    assert "fieldcase.jsonl:3 " in line or "fieldcase.jsonl:3::" in \
        line.replace(" ::", ":"), \
        "the pointer must be file:line into the log that holds the " \
        f"described call: {line}"


def test_the_json_report_carries_the_same_counts(store):
    rc, out, _ = _drive(["sessions", "audit", "--folder", str(store),
                         "--json"])
    assert rc == 0, out
    rep = json.loads(out)
    assert rep["sessions"] >= 8
    assert rep["counts"]["described_not_called"] == 1
    assert rep["counts"]["noop_shell"] == 1
    assert rep["counts"]["silent_grind"] == 1
    assert rep["counts"]["nudge_before_answer"] == 1
    assert rep["counts"]["task_update_churn"] == 1
    assert rep["counts"]["empty_or_cut_turn"] == 1
    assert rep["counts"]["lesson_without_work"] == 1


def test_since_is_a_window_over_the_findings(tmp_path):
    """A finding older than --since H drops out; a fresh one stays."""
    svc = tmp_path / "svc"
    svc.mkdir()
    fresh = _turn("t1", request="remind me",
                  answer="I will call schedule_wakeup(60) later.")
    _log(svc / "fresh.jsonl", fresh)                  # ts = now
    old_events = [dict(e, ts=time.time() - 7200) for e in fresh]
    _log(svc / "old.jsonl", old_events)               # ts = 2 h ago

    rc, out, _ = _drive(["sessions", "audit", "--folder", str(svc)])
    assert rc == 0 and len(_finding_lines(out)) == 2, out

    rc, out, _ = _drive(["sessions", "audit", "--folder", str(svc),
                         "--since", "1"])
    assert rc == 0, out
    kept = _finding_lines(out)
    assert len(kept) == 1 and "session=fresh" in kept[0], \
        "--since 1 must drop the two-hour-old finding:\n" + \
        "\n".join(kept)


def test_a_missing_folder_is_said_and_an_empty_one_is_not_a_crash(tmp_path):
    rc, _out, err = _drive(["sessions", "audit",
                            "--folder", str(tmp_path / "nowhere")])
    assert rc == 2 and "no such folder" in err, (rc, err)

    empty = tmp_path / "empty"
    empty.mkdir()
    rc, out, _ = _drive(["sessions", "audit", "--folder", str(empty)])
    assert rc == 0, (rc, out)
    assert _finding_lines(out) == []
    assert "0 session" in out or "0 finding" in out, out


def test_the_same_verb_reads_a_saved_session_and_its_trace(tmp_path):
    """The saved-session store (no event log) is audited by one door.

    One chat turn, one trace entry: the trace joins the single turn
    without metrics. The turn described a tool and ran only a lone
    remember — both rules must fire on this store too.
    """
    sess = tmp_path / "sess"
    sess.mkdir()
    (sess / "saved1.json").write_text(json.dumps({
        "session_id": "saved1",
        "chat_messages": [
            {"role": "user", "content": "fix the crash"},
            {"role": "assistant",
             "content": "I ran remember(...) instead of calling "
                        "schedule_wakeup(delay_s=60)."},
        ],
    }))
    tr = tmp_path / "tr"
    tr.mkdir()
    (tr / "saved1.jsonl").write_text(json.dumps({
        "ts": time.time(), "tool": "remember",
        "input": {"text": "crashes on py312"}, "output": "saved",
        "ok": True}) + "\n")

    rc, out, _ = _drive(["sessions", "audit", "--folder", str(tmp_path)])
    assert rc == 0, out
    lines = _finding_lines(out)
    rules = sorted(ln.split(" ")[1].split("=", 1)[1] for ln in lines)
    assert rules == ["described_not_called", "lesson_without_work"], \
        "\n".join(lines)
    assert all("session=saved1" in ln for ln in lines)


def test_the_join_binds_trace_calls_to_the_right_turn(tmp_path):
    """Two chat turns, two metric records: each turn's calls stay put."""
    t1 = time.time() - 100.0
    t2 = time.time() - 50.0
    sess = tmp_path / "sess"
    sess.mkdir()
    (sess / "two.json").write_text(
        json.dumps({"session_id": "two", "chat_messages": [
            {"role": "user", "content": "first"},
            {"role": "assistant", "content": "first done"},
            {"role": "user", "content": "second"},
            {"role": "assistant", "content": "second done"},
        ]}))
    tr = tmp_path / "tr"
    tr.mkdir()
    with (tr / "two.jsonl").open("w") as f:      # turn 1: 3 no-op shells
        for i in range(3):
            f.write(json.dumps({"ts": t1 - 30 + i, "tool": "bash",
                                "input": {"command": f"echo x{i}"},
                                "output": "x", "ok": True}) + "\n")
        for i in range(10):                       # turn 2: 10 task_update
            f.write(json.dumps({"ts": t1 + 1 + i, "tool": "task_update",
                                "input": {"task_id": i},
                                "output": "ok", "ok": True}) + "\n")
    mt = tmp_path / "mt"
    mt.mkdir()
    with (mt / "two.jsonl").open("w") as f:
        f.write(json.dumps({"ts": t1, "tool_calls": 3,
                            "output_chars": 10}) + "\n")
        f.write(json.dumps({"ts": t2, "tool_calls": 10,
                            "output_chars": 12}) + "\n")

    rc, out, _ = _drive(["sessions", "audit", "--folder", str(tmp_path)])
    assert rc == 0, out
    lines = _finding_lines(out)
    assert len(lines) == 2, "\n".join(lines)
    by_rule = {ln.split(" ")[1].split("=", 1)[1]: ln for ln in lines}
    assert "noop_shell" in by_rule and "turn=#1" in by_rule["noop_shell"], \
        "the no-op run belongs to the FIRST turn:\n" + out
    assert ("task_update_churn" in by_rule
            and "turn=#2" in by_rule["task_update_churn"]), \
        "the churn belongs to the SECOND turn:\n" + out


def test_an_unbindable_join_is_said_instead_of_guessed(tmp_path):
    """3 chat turns, 1 metric record: per-call rules are skipped, loudly."""
    sess = tmp_path / "sess"
    sess.mkdir()
    (sess / "lost.json").write_text(json.dumps({
        "session_id": "lost", "chat_messages": [
            {"role": "user", "content": "a"},
            {"role": "assistant", "content": "A"},
            {"role": "user", "content": "b"},
            {"role": "assistant", "content": "B"},
            {"role": "user", "content": "c"},
            {"role": "assistant", "content": "C"},
        ]}))
    tr = tmp_path / "tr"
    tr.mkdir()
    (tr / "lost.jsonl").write_text(json.dumps({
        "ts": time.time(), "tool": "bash",
        "input": {"command": "echo a"}, "output": "a", "ok": True}) + "\n")

    rc, out, _ = _drive(["sessions", "audit", "--folder", str(tmp_path)])
    assert rc == 0, out
    assert _finding_lines(out) == [], \
        "no per-call finding may be reported from an unbound join:\n" + out
    assert "# note" in out and "join cannot bind" in out, out


def test_a_bare_sessions_listing_still_works(tmp_path, monkeypatch):
    """Control on BOTH sides: the audit verb changed the listing nothing.

    (Green on origin/main too — the listing predates the verb; it is
    here because the verb hangs off the same parser, and an optional
    subparser that swallows the bare form would break this first.)
    """
    from delfin.agent import cli_resume as _cr
    empty = tmp_path / "nosessions"
    empty.mkdir()
    monkeypatch.setattr(_cr, "_SESSIONS_DIR", empty)
    rc, out, _ = _drive(["sessions", "--limit", "3"])
    assert rc == 0, (rc, out)
    assert "No sessions recorded" in out, out
