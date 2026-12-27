"""Every caveat `bench lh` holds is a line it prints — and a line it does NOT
print when there is no caveat.

The verbs exist so a person holding a live run can tell WHY a transcript
looks thin. Each branch in cmd_export/cmd_grade decides whether one such
line appears; a flipped condition is either a lost warning (the run looks
cleaner than it is) or noise on a clean export (the warnings stop being
trusted). These tests pin BOTH sides of every branch, driven through
`cli.main(["bench","lh",...])` — the real entry point:

  per-request rows present -> said; absent -> not said           (:66)
  fields the writer drops  -> named per store; empty -> no line  (:71)
  unreadable records       -> SKIPPED block; clean -> none       (:75)
  >20 skipped              -> the "... and N more" tail; <=20 -> no tail (:84)
  replay skips an event    -> said after grading; clean -> silent (:198)
  a flat vs nested state root -> the root actually read is named (:87)

RED on main: there is no `bench lh` verb; every call here dies at the
parser (SystemExit 2, "invalid choice: 'lh'").
"""
from __future__ import annotations

import json
from pathlib import Path

_TASK = "lh-code-change-fact"


def _run_cli(argv):
    from delfin.agent import cli as agent_cli

    try:
        return agent_cli.main(argv)
    except SystemExit as exc:                       # argparse refusals
        return int(exc.code or 0)


def _turn_row(ts: float) -> str:
    return json.dumps({"ts": ts, "provider": "p", "model": "m", "role": "solo",
                       "total_ms": 5, "output_chars": 2, "tool_calls": 1,
                       "input_tokens": 1, "output_tokens": 1,
                       "cached_tokens": 1})


def _tool_row(ts: float, path: str = "a.py") -> str:
    return json.dumps({"ts": ts, "tool": "read_file",
                       "tool_input": {"path": path}, "output": "ok",
                       "duration_ms": 2, "ok": True})


def _compaction_row(ts: float) -> str:
    return json.dumps({"ts": ts, "kind": "auto", "tokens_before": 9,
                       "tokens_after": 3, "messages_compacted": 2})


def _write_store(root: Path, store: str, session: str, *lines: str) -> None:
    """File the records exactly where the store's own rule would put them.

    Plain session ids here, so the two stores' filename rules coincide and
    this helper stays about the CONTENT of the caveats, not the naming."""
    d = root / ".delfin" / store
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{session}.jsonl").write_text("\n".join(lines) + "\n",
                                        encoding="utf-8")


def _clean_home(tmp_path: Path, session: str = "rep1",
                tool_rows: list[str] | None = None) -> Path:
    """A home holding one complete, readable session (turn, tool, compaction).

    All THREE store files exist in every fixture: a store the session never
    wrote contributes one skip entry of its own ("store directory not
    found"), which would corrupt the skip counts the boundary tests pin."""
    home = tmp_path / session
    _write_store(home, "turn_metrics", session, _turn_row(100.0))
    _write_store(home, "tool_traces", session,
                 *(tool_rows or [_tool_row(101.0)]))
    _write_store(home, "compaction_log", session, _compaction_row(102.0))
    return home


def _export(home: Path, session: str, out: Path):
    rc = _run_cli(["bench", "lh", "export", "--home", str(home),
                   "--session", session, "--out", str(out)])
    return rc


# ------------------------------------------------------------------ :66
def test_per_request_rows_are_said_when_present_and_quiet_when_not(
        tmp_path, capsys):
    """`record_request` rows are counted apart — and SAID, or their absence
    is not printed when there are none.

    The count line alone would let a reader multiply the session by the
    request rows; the line exists to stop that. On the negated branch the
    warning is lost exactly when it is needed (and printed when not)."""
    home = _clean_home(tmp_path, "rep66")
    req = home / ".delfin" / "turn_metrics" / "rep66.requests.jsonl"
    req.write_text(json.dumps({"ts": 100.5, "model": "m", "input_tokens": 5,
                               "output_tokens": 2}) + "\n"
                   + json.dumps({"ts": 100.7, "model": "m", "input_tokens": 6,
                                 "output_tokens": 3}) + "\n",
                   encoding="utf-8")
    rc = _export(home, "rep66", tmp_path / "t66.json")
    out = capsys.readouterr().out
    assert rc == 0
    assert "2 per-request row(s) not exported" in out, (
        "two per-request rows were exported past without saying so — the "
        "reader cannot tell the session is not 3 turns over 2 requests")

    capsys.readouterr()
    clean = _clean_home(tmp_path, "rep66b")
    rc = _export(clean, "rep66b", tmp_path / "t66b.json")
    captured = capsys.readouterr()
    assert rc == 0
    assert "per-request row(s)" not in captured.out, (
        "a session with no per-request rows must not claim any")
    assert "SKIPPED" not in captured.err, (
        "every store of this session was read whole; a SKIPPED header on a "
        "clean export is noise that makes the real warnings untrusted")


# ------------------------------------------------------------------ :71
def test_dropped_fields_are_named_per_store_and_not_when_empty(
        tmp_path, capsys):
    """Every store whose records lose a field the writer cannot take gets
    exactly one named line; a store that dropped nothing gets none.

    The ts each writer stamps is never reproducible through the writer, so
    a session that exists always has at least ts in the dropped list — but
    a store with NO records has an empty list and must stay quiet; on the
    negated branch it would print a line naming no fields, which reads like
    a parser bug."""
    home = _clean_home(tmp_path, "rep71")
    rc = _export(home, "rep71", tmp_path / "t71.json")
    out = capsys.readouterr().out
    assert rc == 0
    for store in ("turn", "tool", "compaction"):
        assert f"{store}: not passed on" in out, (
            f"{store} records carry fields the writer drops (ts included) "
            "and the line naming them is missing")
    assert "ts" in out.split("not passed on")[1]

    capsys.readouterr()
    lone = tmp_path / "rep71b"
    _write_store(lone, "turn_metrics", "rep71b", _turn_row(100.0))
    rc = _export(lone, "rep71b", tmp_path / "t71b.json")
    out = capsys.readouterr().out
    assert rc == 0
    lines = [ln for ln in out.splitlines() if "not passed on" in ln]
    assert len(lines) == 1, (
        "the tool and compaction stores hold no records for this session; "
        f"only the turn store may name dropped fields, got: {lines}")


# ------------------------------------------------------------------ :75, :84
def test_unreadable_records_are_skipped_aloud(tmp_path, capsys):
    """One garbage line is a SKIPPED block naming it — on stderr, counts
    untouched on stdout."""
    home = _clean_home(tmp_path, "rep75",
                       tool_rows=[_tool_row(101.0), "NOT JSON"])
    rc = _export(home, "rep75", tmp_path / "t75.json")
    captured = capsys.readouterr()
    assert rc == 0
    assert "SKIPPED 1 record(s)" in captured.err, (
        "a record the export could not read was not said out loud")
    assert "tool_traces" in captured.err
    assert "SKIPPED" not in captured.out, (
        "the caveat belongs on stderr, not in the counts a script pipes")


def test_exactly_twenty_skips_have_no_more_tail(tmp_path, capsys):
    """:84 boundary, lower side: 20 skipped are all listed, no "... and N
    more" line. On the `>=` mutant a phantom "and 0 more" appears."""
    home = _clean_home(tmp_path, "rep84a",
                       tool_rows=[_tool_row(101.0)] + ["NOT JSON"] * 20)
    rc = _export(home, "rep84a", tmp_path / "t84a.json")
    captured = capsys.readouterr()
    assert rc == 0
    assert "SKIPPED 20 record(s)" in captured.err
    assert "more" not in captured.err.split("SKIPPED")[1], (
        "all twenty records are listed individually; a tail line is wrong "
        "and on the >= mutant says 'and 0 more'")


def test_twenty_one_skips_are_tailed_by_name(tmp_path, capsys):
    """:84 boundary, upper side: the 21st skip is counted in the tail line.
    On the negated branch the tail vanishes and a reader believes the block
    is complete at twenty."""
    home = _clean_home(tmp_path, "rep84b",
                       tool_rows=[_tool_row(101.0)] + ["NOT JSON"] * 21)
    rc = _export(home, "rep84b", tmp_path / "t84b.json")
    captured = capsys.readouterr()
    assert rc == 0
    assert "SKIPPED 21 record(s)" in captured.err
    assert "... and 1 more" in captured.err, (
        "the block lists 20 of 21; the tail naming the 21st is the only "
        "thing that keeps the reader from trusting the block is complete")


# ------------------------------------------------------------------ :198
def test_the_graders_skip_notice_is_printed_only_when_replay_skipped(
        tmp_path, capsys):
    """A transcript event the replay cannot write is said after grading;
    a transcript the replay writes whole is silent about it.

    The unknown-kind event is exactly what an older transcript can carry;
    folding it into the verdict would blame the run for a transcript shape,
    so it is printed and the grade stands — this pins that the print
    happens (and that it does not happen when skipped is empty)."""
    dirty = tmp_path / "dirty.json"
    dirty.write_text(json.dumps([
        {"kind": "turn", "total_ms": 50, "tool_calls": 1,
         "input_tokens": 10, "output_tokens": 5},
        {"kind": "tool", "tool": "read_file", "input": {"path": "a"},
         "output": "ok", "duration_ms": 2, "ok": True},
        {"kind": "definitely-not-a-kind"},
    ]), encoding="utf-8")
    ws = tmp_path / "ws-dirty"
    rc = _run_cli(["bench", "lh", "grade", _TASK, str(dirty), str(ws)])
    out = capsys.readouterr().out
    assert rc in (0, 1), "a grade with a skip still ends in a verdict"
    assert "event(s) the replay skipped" in out, (
        "the replay skipped one event and the grade said nothing — the "
        "reader cannot tell the transcript was rejected in part")
    assert "definitely-not-a-kind" in out, (
        "the notice names the skipped events; a count alone cannot be "
        "traced back to the transcript")

    capsys.readouterr()
    clean = tmp_path / "clean.json"
    clean.write_text(dirty.read_text(encoding="utf-8").replace(
        ', {"kind": "definitely-not-a-kind"}', ""), encoding="utf-8")
    rc = _run_cli(["bench", "lh", "grade", _TASK, str(clean),
                   str(tmp_path / "ws-clean")])
    out = capsys.readouterr().out
    assert rc in (0, 1)
    assert "replay skipped" not in out, (
        "a whole transcript must not print a skip notice — noise here is "
        "what makes the warning untrusted when it reappears")


# ------------------------------------------------------------------ export:87
def test_a_flat_state_root_is_read_and_named_as_read(tmp_path, capsys):
    """`--home` may point at a copy of a `.delfin` directory itself (the
    layout an archive holds), not only at a home that CONTAINS one. The
    report line names the root the stores were actually read from; a root
    quietly changed under the caller is how a session looks empty."""
    flat = tmp_path / "state-copy"
    d = flat / "turn_metrics"          # store dirs at the TOP level: no
    d.mkdir(parents=True)              # .delfin between them and the root
    (d / "rep87.jsonl").write_text(_turn_row(100.0) + "\n", encoding="utf-8")
    rc = _export(flat, "rep87", tmp_path / "t87.json")
    out = capsys.readouterr().out
    assert rc == 0, (
        "a state root handed over flat was not read: the report would say "
        "no records for a session that exists")
    assert f"from {flat}" in out, (
        "the header must name the root that was read, not one inferred")


def test_a_home_holding_both_layouts_prefers_the_nested_root(
        tmp_path, capsys):
    """home/.delfin AND stray store dirs at top level: the attempt home is
    the documented layout, so the nested root wins — and the line says so.
    On the mutant the stray top level wins and the real session reads as
    empty."""
    home = _clean_home(tmp_path, "rep88")
    (home / "turn_metrics").mkdir()          # the stray, empty, top level
    rc = _export(home, "rep88", tmp_path / "t88.json")
    out = capsys.readouterr().out
    assert rc == 0, (
        "a home with a stray empty store dir at top level made the real "
        "session unreadable")
    assert f"from {home / '.delfin'}" in out


# ------------------------------------------------------------------ :243
def test_a_missing_session_file_in_an_existing_store_dir_is_said(
        tmp_path, capsys):
    """A store directory that EXISTS but holds no file for the session gets
    its "no records for session" skip entry — the caveat the reporter
    prints, not a silent empty list.

    RED on the negated-condition mutant at export.py:243: the guard around
    this reason is exactly the line the mutation flips, so the entry is
    suppressed for the home a reader would most plausibly have — stores
    that exist, a session whose records were never written there. The
    absent-directory case is already pinned by
    test_an_absent_store_is_reported_with_its_reason; this is the other
    branch of the same caveat."""
    home = tmp_path / "rep89"
    # The store directory exists and is readable, but holds no file for
    # this session: `.delfin/turn_metrics/` is present, `rep89.jsonl` is
    # not. This is the branch whose reason the mutant drops.
    (home / ".delfin" / "turn_metrics").mkdir(parents=True)
    rc = _export(home, "rep89", tmp_path / "t89.json")
    captured = capsys.readouterr()
    assert rc == 1, (
        "nothing was exported for this session, and the verb must say so "
        "in its exit code, not write a transcript of zero events")
    assert "[turn_metrics] no records for session 'rep89'" in captured.err, (
        "a store directory that exists but holds no records for the "
        "session was exported as a silent empty list — the reader cannot "
        "tell a real empty session from a wrong session id")
