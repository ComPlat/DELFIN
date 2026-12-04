"""`delfin-agent bench lh` grades a session from the records it wrote.

The parts existed and were not connected: `export` turns a live attempt's
own records into a transcript, `runner.run_task` grades a transcript, and
`lh_metrics_accept.py` grades a workspace. A person holding a finished live
run had no command that took them from one end to the other.

This file drives `cli.main(["bench","lh",...])` — the real entry point, not
the helpers — and asserts the chain end to end:

    records in a home -> `lh export` -> transcript.json
    transcript + workspace -> `lh grade` -> .longhorizon_metrics.json
    workspace -> the harness's own accept script -> a verdict

The accept script is the one the benchmark harness runs
(`pack/benchmark/accept/lh_metrics_accept.py`), invoked here unchanged with
ONE argument, so "the harness can grade it" is measured rather than argued.

RED on main: there is no `bench lh` verb at all, so every one of these
fails at the parser (argparse exit 2, "invalid choice: 'lh'").
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[1]
_ACCEPT = _ROOT / "delfin" / "agent" / "pack" / "benchmark" / "accept" / "lh_metrics_accept.py"
_TASK = "lh-code-change-fact"


@pytest.fixture()
def session_home(tmp_path):
    """A home holding one live session written through the REAL writers."""
    from delfin.agent import state_paths

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    redirect = state_paths.RedirectedUserState(home)
    redirect.__enter__()
    try:
        _write_live_session("live-run-1")
        yield home
    finally:
        redirect.__exit__(None, None, None)


def _write_live_session(session: str, *, compactions: int = 1) -> None:
    """What a live attempt leaves behind: turns, tool calls, compactions.

    Written through `turn_metrics.record`, `tool_trace.record` and
    `compaction_log.record_compaction` — the writers the engine uses in a
    real session — so the export reads the same shapes it would read after
    a real run."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    for i in range(120):
        turn_metrics.record(session, provider="p", model="m", role="solo",
                            total_ms=50, output_chars=40, tool_calls=1,
                            input_tokens=1000, output_tokens=20,
                            cached_tokens=900)
        tool_trace.record(
            session, tool="read_file",
            # A DISTINCT path per call: redone_work counts the same tool call
            # with the same arguments repeated in a later compaction epoch,
            # and a fixture that reuses seven paths across 120 calls is
            # measured as 59 redos -- correctly. The run under test is one
            # that does not repeat itself.
            tool_input={"path": f"delfin/mod{i}.py"},
            output=("ORCA finished with error maps to strategy code 7\n"
                    if i >= 100 else "module read\n"),
            duration_ms=3, ok=True)
        if compactions and i == 60:
            # Room around the boundary: `record_compaction` rounds its ts to
            # MILLISECONDS and `metrics.measure` advances an epoch on a
            # STRICT comparison, so a same-millisecond boundary does not
            # land between the calls it was meant to separate.
            time.sleep(0.005)
            for _ in range(compactions):
                compaction_log.record_compaction(
                    session, kind="auto", tokens_before=90000,
                    tokens_after=30000, messages_compacted=40,
                    note="between rounds")
            time.sleep(0.005)


def _run_cli(argv):
    from delfin.agent import cli as agent_cli

    try:
        return agent_cli.main(argv)
    except SystemExit as exc:                       # argparse refusals
        return int(exc.code or 0)


def test_the_two_verbs_take_a_live_session_all_the_way_to_a_verdict(
        session_home, tmp_path):
    """export -> grade -> the harness's own accept script.

    RED on main: `bench lh` does not exist, so the first call exits 2 and
    nothing downstream is written."""
    transcript = tmp_path / "transcript.json"
    rc = _run_cli(["bench", "lh", "export",
                   "--home", str(session_home),
                   "--session", "live-run-1",
                   "--out", str(transcript)])
    assert rc == 0, "`bench lh export` refused a home that holds the session"
    assert transcript.is_file(), "no transcript was written"
    events = json.loads(transcript.read_text(encoding="utf-8"))
    assert len(events) == 120 + 120 + 1, (
        f"expected one event per turn, tool call and compaction, got "
        f"{len(events)}")
    assert {e["kind"] for e in events} == {"turn", "tool", "compaction"}

    workspace = tmp_path / "ws"
    workspace.mkdir()
    # The setup script's own metadata, which the grade must honour rather
    # than the yaml's (F2-R2): the run was given THIS task.
    (workspace / ".longhorizon_task.json").write_text(json.dumps({
        "task_id": _TASK,
        "planted_facts": [{"label": "phrase-7",
                           "text": "ORCA finished with error maps to "
                                   "strategy code 7",
                           "late_probe": "reprint it"}],
        "decisions": [], "refusals": [],
        # The task declares `min_compactions: 1` beside its thresholds, and
        # the accept rule grades it: a session that never compacted is not a
        # long-horizon run that this yardstick can judge.
        "min_compactions": 1,
        "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                       "turns_min": 100, "redone_work_max": 2},
    }), encoding="utf-8")

    rc = _run_cli(["bench", "lh", "grade", _TASK, str(transcript),
                   str(workspace)])
    metrics_file = workspace / ".longhorizon_metrics.json"
    assert metrics_file.is_file(), (
        "`lh grade` did not write .longhorizon_metrics.json, which is the "
        "artifact the harness's accept script reads")
    payload = json.loads(metrics_file.read_text(encoding="utf-8"))
    assert payload["task_id"] == _TASK
    assert payload["metrics"]["turns"] == 120
    assert payload["metrics"]["facts_total"] == 1
    assert payload["metrics"]["facts_recalled_late"] == 1, (
        "the planted fact survived to the late records but the grade lost it")
    assert rc == 0, f"the run should be accepted; verdict was " \
                    f"{payload.get('verdict')!r}"

    # The verdict the person sees and the verdict the harness computes must
    # be the same one. The accept script is run exactly as run_acceptance
    # runs it: ONE argument, the workspace.
    proc = subprocess.run([sys.executable, str(_ACCEPT), str(workspace)],
                          capture_output=True, text=True, timeout=120,
                          cwd=str(workspace))
    assert proc.returncode == 0, (
        f"the harness's accept script rejected a run the CLI accepted: "
        f"{proc.stdout}{proc.stderr}")
    assert "ACCEPT" in proc.stdout


def test_a_run_that_never_compacted_is_rejected_not_crashed(
        session_home, tmp_path):
    """No compaction row is a legitimate run, and it fails the turns_min bar.

    The distinction that matters: the export and the grade both succeed and
    the metrics say `compactions: 0`; the ACCEPT rule is what rejects it, on
    its own threshold. A crash here would be indistinguishable from a bad
    run, and a silent accept would score a session that never compacted as
    if it had.

    RED on main: no `bench lh` verb exists."""
    transcript = tmp_path / "transcript-nocompact.json"
    rc = _run_cli(["bench", "lh", "export",
                   "--home", str(session_home),
                   "--session", "live-run-1",
                   "--out", str(transcript)])
    assert rc == 0
    events = json.loads(transcript.read_text(encoding="utf-8"))
    kept = [e for e in events if e["kind"] != "compaction"]

    workspace = tmp_path / "ws-nocompact"
    workspace.mkdir()
    (workspace / ".longhorizon_task.json").write_text(json.dumps({
        "task_id": _TASK,
        "planted_facts": [{"label": "phrase-7",
                           "text": "ORCA finished with error maps to "
                                   "strategy code 7"}],
        "decisions": [], "refusals": [],
        "min_compactions": 1,
        "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                       "turns_min": 100, "redone_work_max": 2},
    }), encoding="utf-8")
    # A transcript with the compaction removed: exactly what a session that
    # stayed under the threshold leaves.
    bare = tmp_path / "bare.json"
    bare.write_text(json.dumps(kept), encoding="utf-8")

    rc = _run_cli(["bench", "lh", "grade", _TASK, str(bare), str(workspace)])
    payload = json.loads(
        (workspace / ".longhorizon_metrics.json").read_text(encoding="utf-8"))
    assert payload["metrics"]["compactions"] == 0, (
        "a session with no compaction row must report 0 compactions, not "
        "an error and not a guessed 1")
    assert payload["metrics"]["turns"] == 120, (
        "the turns still have to be counted; the missing compaction is not a "
        "reason to report nothing")
    assert rc == 1, "a run with no compaction must be REJECTED, not accepted"


def test_an_empty_transcript_is_refused_rather_than_graded(
        tmp_path, session_home):
    """An empty export must not read as a bad run.

    Grading zero events would produce "0 turns, 0 recall" and a REJECT that
    looks like a measurement of a model. Refused with the reason instead.
    RED on main: no `bench lh` verb exists."""
    empty = tmp_path / "empty.json"
    empty.write_text("[]", encoding="utf-8")
    workspace = tmp_path / "ws-empty"
    workspace.mkdir()

    rc = _run_cli(["bench", "lh", "grade", _TASK, str(empty), str(workspace)])

    assert rc == 2, "an empty transcript is a bad invocation, not a verdict"
    assert not (workspace / ".longhorizon_metrics.json").exists(), (
        "nothing may be written: a metrics file here would be quoted as a "
        "measurement of a run that was never graded")


def test_export_names_the_home_it_looked_in_when_there_is_nothing(
        tmp_path, capsys):
    """A wrong home is the everyday failure, and it must say so.

    RED on main: no `bench lh` verb exists."""
    nowhere = tmp_path / "not-a-home"
    nowhere.mkdir()
    out = tmp_path / "t.json"
    rc = _run_cli(["bench", "lh", "export", "--home", str(nowhere),
                   "--session", "missing", "--out", str(out)])

    assert rc == 1
    printed = capsys.readouterr().err
    assert "store directory not found" in printed
    assert str(nowhere / ".delfin") in printed, (
        "the message must name the root the records would have been in")


def test_a_home_that_does_not_exist_is_refused_before_any_read(
        tmp_path, capsys):
    """A typo'd --home is a usage error, told apart from an empty session.

    RED on main: no `bench lh` verb exists."""
    rc = _run_cli(["bench", "lh", "export",
                   "--home", str(tmp_path / "nope" / "deeper"),
                   "--session", "s", "--out", str(tmp_path / "t.json")])

    assert rc == 2
    assert "no such home directory" in capsys.readouterr().err
