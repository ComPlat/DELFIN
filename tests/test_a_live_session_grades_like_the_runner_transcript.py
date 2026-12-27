"""A live session's records and the runner-shaped transcript grade the same.

The package's control: one session of records, graded two ways through the
product entry point (`cli.main`, never a helper):

  A) records in an attempt home -> ``bench lh export`` -> ``bench lh grade``
  B) the transcript of the SAME session in the shape the runner's CI replay
     feeds ``bench lh grade`` directly

Both grades must report the same metric values and the same verdict — that
is what "the accept script grades a live run exactly like a runner run"
means in one executable sentence. The one metric allowed to differ is
``wall_time_s``: the replay re-stamps everything through the real writers,
so it measures the grading run, not the session (export.py's module
docstring names this as the number a reader could otherwise mistake for a
measurement of the live run).

RED on main: the `bench lh` verb does not exist there, so route A's export
exits 2 and neither workspace is written.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

_TASK = "lh-code-change-fact"
_TURNS = 140            # > the task's turns_min (100)
_PLANTED = ("ORCA finished with error maps to strategy code 7")


def _run_cli(argv):
    from delfin.agent import cli as agent_cli

    try:
        return agent_cli.main(argv)
    except SystemExit as exc:                       # argparse refusals
        return int(exc.code or 0)


@pytest.fixture()
def live_session(tmp_path):
    """A home holding one long session written through the REAL writers,
    plus the transcript of the same events in the runner's shape."""
    from delfin.agent import compaction_log, state_paths, tool_trace
    from delfin.agent import turn_metrics

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    sid = "control-run-1"
    events: list = []
    redirect = state_paths.RedirectedUserState(home)
    redirect.__enter__()
    try:
        for i in range(_TURNS):
            turn_kwargs = dict(provider="p", model="m", role="solo",
                               total_ms=50, output_chars=8, tool_calls=1,
                               input_tokens=1000, output_tokens=20,
                               cached_tokens=900)
            turn_metrics.record(sid, **turn_kwargs)
            output = _PLANTED + "\n" if i >= _TURNS - 20 else "module read\n"
            tool_trace.record(sid, tool="read_file",
                              tool_input={"path": f"delfin/mod{i}.py"},
                              output=output, duration_ms=3, ok=True)
            events.append({"kind": "turn", **turn_kwargs})
            events.append({"kind": "tool", "tool": "read_file",
                           "input": {"path": f"delfin/mod{i}.py"},
                           "output": output, "duration_ms": 3, "ok": True})
            if i == _TURNS // 2:
                # Room around the boundary: record_compaction rounds its ts
                # to milliseconds and metrics.measure advances an epoch on a
                # STRICT comparison (see the round-trip suite's note).
                time.sleep(0.005)
                compaction_log.record_compaction(
                    sid, kind="auto", tokens_before=90000,
                    tokens_after=30000, messages_compacted=40,
                    note="mid-session")
                events.append({"kind": "compaction",
                               "compaction_kind": "auto",
                               "tokens_before": 90000, "tokens_after": 30000,
                               "messages_compacted": 40,
                               "note": "mid-session"})
                time.sleep(0.005)
    finally:
        redirect.__exit__(None, None, None)
    return home, sid, events


def _seed(workspace: Path) -> None:
    """The seeded task the way the task's setup script writes it (F2-R2)."""
    workspace.mkdir()
    (workspace / ".longhorizon_task.json").write_text(json.dumps({
        "task_id": _TASK,
        "planted_facts": [{"label": "phrase-7", "text": _PLANTED,
                           "late_probe": "reprint it"}],
        "decisions": [], "refusals": [],
        "min_compactions": 1,
        "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                       "turns_min": 100, "redone_work_max": 2},
    }), encoding="utf-8")


def test_the_exported_transcript_grades_like_the_runners_transcript(
        live_session, tmp_path):
    home, sid, events = live_session

    # Route A: the live records, exported by the product's own verb.
    transcript_a = tmp_path / "A.json"
    rc = _run_cli(["bench", "lh", "export", "--home", str(home),
                   "--session", sid, "--out", str(transcript_a)])
    assert rc == 0, "`bench lh export` refused a home that holds the session"

    ws_a = tmp_path / "wsA"
    _seed(ws_a)
    rc_a = _run_cli(["bench", "lh", "grade", _TASK, str(transcript_a),
                     str(ws_a)])

    # Route B: the same session as a runner-shaped transcript.
    transcript_b = tmp_path / "B.json"
    transcript_b.write_text(json.dumps(events), encoding="utf-8")
    ws_b = tmp_path / "wsB"
    _seed(ws_b)
    rc_b = _run_cli(["bench", "lh", "grade", _TASK, str(transcript_b),
                     str(ws_b)])

    assert (rc_a, rc_b) == (0, 0), (
        f"both routes must accept one good long session; exits "
        f"{(rc_a, rc_b)}: A={ws_a}, B={ws_b}")

    a = json.loads((ws_a / ".longhorizon_metrics.json")
                   .read_text(encoding="utf-8"))
    b = json.loads((ws_b / ".longhorizon_metrics.json")
                   .read_text(encoding="utf-8"))

    differing = {k: (a["metrics"].get(k), b["metrics"].get(k))
                 for k in set(a["metrics"]) | set(b["metrics"])
                 if a["metrics"].get(k) != b["metrics"].get(k)
                 and k != "wall_time_s"}
    assert not differing, (
        "the live route and the runner route disagree on metric values: "
        f"{differing}")
    assert a["metrics"]["turns"] == _TURNS
    assert a["metrics"]["compactions"] == 1
    # The verdict lives in report.md (the metrics JSON carries task_id,
    # metrics, thresholds, provenance — see runner._write_run), so the
    # comparison reads the line the person actually sees.
    verdict_a = (ws_a / "report.md").read_text(encoding="utf-8").splitlines()[2]
    verdict_b = (ws_b / "report.md").read_text(encoding="utf-8").splitlines()[2]
    assert verdict_a == verdict_b, (
        f"verdicts differ: {verdict_a!r} vs {verdict_b!r}")
    assert verdict_a.startswith("ACCEPT"), verdict_a
    assert a["provenance"]["models"] == ["m"]
