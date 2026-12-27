"""`bench lh grade` grades in a state home of its own, not the operator's.

The replay writes through the three REAL record writers (`turn_metrics`,
`tool_trace`, `compaction_log`), which append to whatever store the process
resolves. Graded in the operator's home, a grade therefore appended a copy of
the session's records to the store that was already there, and a SECOND grade
of the same transcript read both copies. Measured on the base before this
redirect: `tool_calls` 240 where the first grade said 120, and `redone_work`
118 -- a REJECT for work the run never redid. The stores also grew by ~142 KB
on a fixture that should write nothing of the kind.

What this file measures, through `cli.main` (the product entry point, never a
helper):

* two grades of one transcript report the SAME numbers, and the second one
  accepts -- the defect's own numbers, so the test fails on the base for the
  reason the review named;
* the operator's stores do not grow by a byte across a grade;
* the grade's private directory is gone afterwards;
* the export's session filter is real: a session id carrying `../` reads
  nothing outside its store, and the test proves the assertion CAN fail by
  mutating `_safe` into the identity function for the length of one call.

RED on origin/main: there is no `bench lh` verb at all, so the parser exits 2
and nothing downstream is written. RED on the base branch too, for the reason
above -- the numbers disagree.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

_TASK = "lh-code-change-fact"
_SESSION = "live-run-1"
_PLANTED = "ORCA finished with error maps to strategy code 7"


def _run_cli(argv):
    from delfin.agent import cli as agent_cli

    try:
        return agent_cli.main(argv)
    except SystemExit as exc:                       # argparse refusals
        return int(exc.code or 0)


def _write_live_session(session: str) -> None:
    """A finished live attempt's records, through the real writers."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    for i in range(120):
        turn_metrics.record(session, provider="p", model="m", role="solo",
                            total_ms=50, output_chars=40, tool_calls=1,
                            input_tokens=1000, output_tokens=20,
                            cached_tokens=900)
        tool_trace.record(
            session, tool="read_file",
            tool_input={"path": f"delfin/mod{i}.py"},
            output=(f"{_PLANTED}\n" if i >= 100 else "module read\n"),
            duration_ms=3, ok=True)
        if i == 60:
            # Room around the boundary: the compaction ts is rounded to
            # milliseconds and the epoch switch compares strictly.
            time.sleep(0.005)
            compaction_log.record_compaction(
                session, kind="auto", tokens_before=90000, tokens_after=30000,
                messages_compacted=40, note="between rounds")
            time.sleep(0.005)


@pytest.fixture()
def attempt_home(tmp_path):
    """A home holding one live session, written by the real writers."""
    from delfin.agent import state_paths

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    redirect = state_paths.RedirectedUserState(home)
    redirect.__enter__()
    try:
        _write_live_session(_SESSION)
        yield home
    finally:
        redirect.__exit__(None, None, None)


def _store_bytes(home: Path) -> dict:
    """Every store file under ``home/.delfin``, by byte count."""
    root = home / ".delfin"
    out = {}
    for store in ("turn_metrics", "tool_traces", "compaction_log"):
        d = root / store
        out[store] = sum(f.stat().st_size for f in d.glob("*.jsonl")) \
            if d.is_dir() else 0
    return out


def _transcript(attempt_home: Path, out: Path) -> Path:
    rc = _run_cli(["bench", "lh", "export", "--home", str(attempt_home),
                   "--session", _SESSION, "--out", str(out)])
    assert rc == 0, "the export refused a home that holds the session"
    return out


def _seed_workspace(workspace: Path) -> None:
    workspace.mkdir(parents=True, exist_ok=True)
    (workspace / ".longhorizon_task.json").write_text(json.dumps({
        "task_id": _TASK,
        "planted_facts": [{"label": "phrase-7", "text": _PLANTED,
                           "late_probe": "reprint it"}],
        "decisions": [], "refusals": [], "min_compactions": 1,
        "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                       "turns_min": 100, "redone_work_max": 2},
    }), encoding="utf-8")


def test_two_grades_of_one_transcript_report_the_same_numbers(attempt_home,
                                                              tmp_path):
    """The second grade must not see the first grade's records.

    This is the review's defect, in its own numbers: the base reported 240
    tool calls and a REJECT on the second grade of a 120-call transcript.
    """
    transcript = _transcript(attempt_home, tmp_path / "t.json")
    workspace = tmp_path / "ws"
    _seed_workspace(workspace)

    first_rc = _run_cli(["bench", "lh", "grade", _TASK, str(transcript),
                         str(workspace)])
    first = json.loads((workspace / ".longhorizon_metrics.json")
                       .read_text(encoding="utf-8"))
    _seed_workspace(workspace)
    second_rc = _run_cli(["bench", "lh", "grade", _TASK, str(transcript),
                          str(workspace)])
    second = json.loads((workspace / ".longhorizon_metrics.json")
                        .read_text(encoding="utf-8"))

    for key in ("turns", "tool_calls", "compactions", "redone_work",
                "facts_recalled_late"):
        assert second["metrics"][key] == first["metrics"][key], (
            f"the second grade of the same transcript says {key}="
            f"{second['metrics'][key]} where the first said "
            f"{first['metrics'][key]}: the replay is reading records an "
            f"earlier grade wrote")
    assert first["metrics"]["tool_calls"] == 120, first["metrics"]
    assert (first_rc, second_rc) == (0, 0), (
        f"both grades should accept the same run; exits were "
        f"{(first_rc, second_rc)} and the second verdict was "
        f"{second.get('verdict')!r}")


def test_a_grade_does_not_write_the_operators_session_stores(attempt_home,
                                                             tmp_path):
    """No store byte changes across a grade.

    The count is over files, not a claimed number: the base grew these three
    stores by ~142 KB on this fixture.
    """
    transcript = _transcript(attempt_home, tmp_path / "t.json")
    workspace = tmp_path / "ws"
    _seed_workspace(workspace)

    before = _store_bytes(attempt_home)
    rc = _run_cli(["bench", "lh", "grade", _TASK, str(transcript),
                   str(workspace)])
    after = _store_bytes(attempt_home)

    assert rc == 0, f"the grade did not accept the run: exit {rc}"
    assert after == before, (
        f"the grade wrote the operator's stores: {before} -> {after}")


def test_the_grade_leaves_no_scratch_state_behind(attempt_home, tmp_path):
    """The private state directory is removed again, with its contents.

    Asserted on the product's own view: the directory the grade creates and
    the one it is graded in are the same, so a leftover means the `finally`
    did not run.
    """
    import tempfile as _tempfile

    transcript = _transcript(attempt_home, tmp_path / "t.json")
    workspace = tmp_path / "ws"
    _seed_workspace(workspace)

    temp = Path(_tempfile.gettempdir())
    before = {p.name for p in temp.glob("delfin-lh-grade-*")}
    rc = _run_cli(["bench", "lh", "grade", _TASK, str(transcript),
                   str(workspace)])
    after = {p.name for p in temp.glob("delfin-lh-grade-*")}

    assert rc == 0, f"the grade did not accept the run: exit {rc}"
    assert after - before == set(), (
        f"the grade left its state directory behind: {sorted(after - before)}")


# ---------------------------------------------------------------------------
# the export's session filter
# ---------------------------------------------------------------------------

def test_a_session_id_cannot_read_outside_its_store(attempt_home, tmp_path):
    """`../` in a session id is sanitised, and the assertion can fail.

    The falsifying input is the mutation below: with ``_safe`` replaced by
    the identity, the planted file one level above the store IS read and the
    count is non-zero. With the shipped ``_safe`` it is zero. Same call, same
    fixture, two implementations -- so this is not an assertion that cannot
    fail.
    """
    from delfin.agent.longhorizon import export

    # A record planted one directory ABOVE tool_traces/, at the name an
    # unsanitised `../planted` would resolve to.
    root = attempt_home / ".delfin"
    planted = root / "planted.jsonl"
    planted.write_text(json.dumps({
        "kind": "tool", "tool": "read_file", "tool_input": {"path": "x"},
        "output": "planted", "duration_ms": 1, "ok": True,
        "ts": time.time(),
    }) + "\n", encoding="utf-8")

    hostile = "../planted"
    clean = export.read_records(attempt_home, hostile)
    assert clean["counts"]["tool"] == 0, (
        f"a session id carrying '../' read {clean['counts']['tool']} record(s) "
        f"from outside its store: {planted}")

    # The control: the same call with the sanitiser removed DOES read it.
    original = export._safe
    export._safe = lambda session: session          # the mutation
    try:
        mutated = export.read_records(attempt_home, hostile)
    finally:
        export._safe = original
    assert mutated["counts"]["tool"] == 1, (
        "the fixture cannot fail: even without the sanitiser the planted "
        "record was not read, so the assertion above measures nothing")
