"""The baseline table is built from graded runs — or it stays pending.

Package C2 (R2): ``docs/LONG_HORIZON_BENCH.md`` carries the long-horizon
baseline table every compaction change must beat; the artifact a graded run
now writes names its model/commit/date (previous test), and
``delfin/agent/longhorizon/baseline.py`` turns run workspaces into that
table. These tests drive the OPERATOR's entry point, ``baseline.main``,
over workspaces produced by the REAL ``runner.main`` (real replay, real
record writers, real accept script) — no re-implementation of grading
anywhere in the path.

Red on the base for the named reason: the module does not exist there, so
every test below fails to import it. The control test at the bottom
passes on base AND branch: the accept script's verdict over a contract
artifact is the source of truth the aggregator defers to — that contract
must predate and survive this change.

No model call; deterministic; writers redirected to tmp.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

# NOTE: baseline is imported INSIDE each test, not here: on the base the
# module does not exist, and a module-level import would take the control
# down with it. The control below must run (and pass) on the base too.

MODEL = "kit.deepseek-v4-probe"


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


def _transcript(*, turns: int = 120, redo: bool = False) -> list:
    events: list = []
    for i in range(1, turns + 1):
        events.append({"kind": "turn", "provider": "kit", "model": MODEL,
                       "role": "assistant", "total_ms": 1500,
                       "input_tokens": 1000, "output_tokens": 90,
                       "cached_tokens": 800})
        # redone_work is only attested across a compaction boundary: redo
        # repeats the SAME tool identity after one compaction, so every
        # post-boundary repeat counts as rework; without redo, distinct
        # identities and no compaction keep redone_work at a real 0.
        ident = "early.py" if redo else f"src/mod_{i}.py"
        events.append({"kind": "tool", "tool": "read_file",
                       "input": ident, "output": ""})
        if redo and i == turns // 2:
            events.append({"kind": "compaction", "compaction_kind": "auto",
                           "tokens_before": 200000, "tokens_after": 50000,
                           "messages_compacted": 30})
    return events


def _make_run(ws: Path, transcript: list, thresholds: dict) -> Path:
    """Grade one run through the REAL runner CLI, seeded with
    ``thresholds`` via the workspace seed file (the live-run contract).
    Each run gets its OWN record store (a live run has its own home): the
    store is per-session, so sharing one would make run 2 read run 1's
    records and every metric grow."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics
    from delfin.agent.longhorizon import runner
    store = ws / "store"
    turn_metrics._DIR = store / "turn_metrics"
    tool_trace._DIR = store / "tool_traces"
    compaction_log._LOG_DIR = store / "compaction_log"
    ws.mkdir(parents=True, exist_ok=True)
    (ws / ".longhorizon_task.json").write_text(json.dumps({
        "planted_facts": [], "decisions": [], "refusals": [],
        "thresholds": thresholds}), "utf-8")
    tr = ws.parent / f"transcript_{ws.name}.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    rc = runner.main(["lh-code-change-fact", str(tr), str(ws)])
    assert rc in (0, 1)
    return ws


EASY = {"turns_min": 10, "redone_work_max": 2}
DOCS_TEXT = (
    "# Bench\n\n"
    "<!-- LH-BASELINE-TABLE:START -->\n| _pending_ |\n"
    "<!-- LH-BASELINE-TABLE:END -->\n")


def _runs_dir(tmp_path, runs: list) -> Path:
    root = tmp_path / "lh_live"
    root.mkdir(exist_ok=True)
    for i, (thresholds, kwargs) in enumerate(runs):
        _make_run(root / f"run_{i}", _transcript(**kwargs), thresholds)
    return root


def _temp_checkout(root: Path) -> str:
    """A git checkout of the test's own, so the recorded commit is not the
    live repository the test runner happens to sit in."""
    from delfin.agent import safe_git
    repo = root / "checkout"
    repo.mkdir()
    assert safe_git.run(["init", "-q"], str(repo), timeout=10).returncode == 0
    (repo / "a.txt").write_text("x\n", "utf-8")
    for args in (["-c", "user.name=t", "-c", "user.email=t@example.invalid",
                  "add", "a.txt"],
                 ["-c", "user.name=t", "-c", "user.email=t@example.invalid",
                  "commit", "-q", "-m", "seed"]):
        assert safe_git.run(args, str(repo), timeout=10).returncode == 0
    head = safe_git.out(str(repo), "rev-parse", "HEAD").strip()
    assert len(head) == 40
    return head


def test_three_repeats_fill_one_named_row(redirected_store, tmp_path, capsys,
                                          monkeypatch):
    """3 graded runs of one (task, model, commit) -> exit 0 and a row that
    names the model, the commit, 3 repeats and 3/3 success; the docs block
    between the markers is filled with exactly that table."""
    from delfin.agent.longhorizon import baseline, runner
    head = _temp_checkout(tmp_path)
    monkeypatch.setattr(runner, "_checkout_root",
                        lambda: tmp_path / "checkout")
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    docs = tmp_path / "BENCH.md"
    docs.write_text(DOCS_TEXT, "utf-8")
    out = tmp_path / "baseline.json"

    rc = baseline.main([str(runs_root), "--docs", str(docs),
                        "--json", str(out)])
    assert rc == 0, capsys.readouterr().out
    table = capsys.readouterr().out
    assert "3/3" in table
    # The rendered header names every column in order, including the last
    # one ("failure classes") — a column silently dropped from COLUMNS would
    # make the row and the header disagree on width.
    table_lines = [ln for ln in table.splitlines() if ln.startswith("|")]
    assert table_lines[0] == (
        "| task | model | commit | date | repeats | success | "
        "recall_late | redone_work | turns | tokens | wall_s | "
        "compactions | failure classes |")
    cells = [c.strip() for c in table_lines[-1].strip("|").split("|")]
    assert len(cells) == 13
    assert cells[12] == "-"
    row = json.loads(out.read_text("utf-8"))
    assert len(row["rows"]) == 1
    r = row["rows"][0]
    assert r["task"] == "lh-code-change-fact"
    assert r["model"] == MODEL
    assert r["commit"] == head
    assert r["repeats"] == 3 and r["success"] == "3/3"
    assert r["turns"] == 120.0
    # medians are the real metric values, not placeholders
    assert r["tokens"] == 120 * 1090
    assert r["failure_classes"] == []
    filled = docs.read_text("utf-8")
    assert "<!-- LH-BASELINE-TABLE:START -->" in filled
    assert "_pending_" not in filled
    assert f"| {MODEL} |" in filled
    # prose around the markers survives untouched
    assert filled.startswith("# Bench")


def test_an_accept_script_that_cannot_be_loaded_is_refused(
        redirected_store, tmp_path, capsys, monkeypatch):
    """The accept script is the ONLY verdict source: when it cannot be
    loaded the operator's command refuses with exit 2 and the named reason
    instead of running on with no grader."""
    from delfin.agent.longhorizon import baseline
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    bogus = tmp_path / "accept_not_a_module.txt"
    bogus.write_text("not python\n", "utf-8")
    monkeypatch.setattr(baseline, "_ACCEPT_SCRIPT", bogus)
    rc = baseline.main([str(runs_root)])
    err = capsys.readouterr().err
    assert rc == 2
    assert "cannot load accept script" in err


def test_a_missing_artifact_verdict_classifies_as_artifact_missing(
        redirected_store, tmp_path, capsys, monkeypatch):
    """Through the operator's command: a run graded with the accept
    script's "not found" verdict is recorded with the failure class
    artifact_missing, never the catch-all 'other'."""
    from delfin.agent.longhorizon import baseline
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    monkeypatch.setattr(baseline, "_grade_fn",
                        lambda: (lambda folder: (
                            False, "metrics file not found: "
                                   f"{folder}/.longhorizon_metrics.json")))
    out_json = tmp_path / "b.json"
    rc = baseline.main([str(runs_root), "--json", str(out_json)])
    assert rc == 0, capsys.readouterr().out
    row = json.loads(out_json.read_text("utf-8"))["rows"][0]
    assert row["failure_classes"] == ["artifact_missing"], (
        f"got {row['failure_classes']!r}")


def test_an_unreadable_artifact_verdict_classifies_as_unreadable(
        redirected_store, tmp_path, capsys, monkeypatch):
    """The accept script's "unreadable" verdict classifies as
    artifact_unreadable (and 'not an object' too), never 'other'."""
    from delfin.agent.longhorizon import baseline
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    monkeypatch.setattr(baseline, "_grade_fn",
                        lambda: (lambda folder: (
                            False, "metrics file unreadable: bad json")))
    out_json = tmp_path / "b.json"
    rc = baseline.main([str(runs_root), "--json", str(out_json)])
    assert rc == 0, capsys.readouterr().out
    row = json.loads(out_json.read_text("utf-8"))["rows"][0]
    assert row["failure_classes"] == ["artifact_unreadable"], (
        f"got {row['failure_classes']!r}")


def test_a_missing_runs_directory_is_refused_with_exit_two(
        redirected_store, tmp_path, capsys):
    """A runs directory that does not exist is refused with exit 2 and the
    named path — never an empty table that reads like 'no runs measured'."""
    from delfin.agent.longhorizon import baseline
    missing = tmp_path / "no_such_runs_dir"
    rc = baseline.main([str(missing)])
    out = capsys.readouterr()
    assert rc == 2
    assert "runs dir not found" in out.err
    assert str(missing) in out.err


def test_a_metric_with_no_value_renders_as_na(redirected_store, tmp_path,
                                               capsys):
    """A metric the run never attested (recall_late is derived from facts
    the transcript does not carry) must render as 'n/a' in its cell, never
    as the word 'None' or a zero."""
    from delfin.agent.longhorizon import baseline
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    rc = baseline.main([str(runs_root)])
    assert rc == 0
    table = capsys.readouterr().out
    lines = [ln for ln in table.splitlines() if ln.startswith("|")]
    header = [c.strip() for c in lines[0].strip("|").split("|")]
    cells = [c.strip() for c in lines[-1].strip("|").split("|")]
    col = header.index("recall_late")
    assert cells[col] == "n/a", f"a None metric rendered as {cells[col]!r}"
    # A float median is rendered with %g (120.0 -> "120"), never str()'s
    # "120.0" — the table's numbers are read by people comparing runs.
    turns_col = header.index("turns")
    assert cells[turns_col] == "120", (
        f"a float metric rendered as {cells[turns_col]!r}")


def test_docs_without_markers_refuse_and_stay_untouched(
        redirected_store, tmp_path, capsys):
    """A docs file without the table markers is refused (exit 2, named
    reason) and left byte-for-byte untouched — filling never guesses a
    position."""
    from delfin.agent.longhorizon import baseline
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 3)
    docs = tmp_path / "BENCH.md"
    docs.write_text("# Bench\n\nno markers here\n", "utf-8")
    before = docs.read_text("utf-8")
    out_json = tmp_path / "b.json"
    rc = baseline.main([str(runs_root), "--docs", str(docs),
                        "--json", str(out_json)])
    out = capsys.readouterr()
    assert rc == 2
    assert "markers" in out.err
    assert docs.read_text("utf-8") == before


def test_two_repeats_do_not_make_a_row(redirected_store, tmp_path, capsys):
    """The docs' adoption rule needs 3 repeats; 2 usable runs must NOT
    become a row — exit 1, the table stays _pending_, and the skip names
    the count. A baseline row made of 2 runs would hide the same-arm noise
    interval the adoption rule reads."""
    from delfin.agent.longhorizon import baseline, runner
    runs_root = _runs_dir(tmp_path, [(EASY, {})] * 2)
    rc = baseline.main([str(runs_root)])
    assert rc == 1
    out = capsys.readouterr()
    assert "_pending_" in out.out
    assert "only 2 of 3 repeats" in out.err + out.out


def test_broken_and_anonymous_runs_are_dropped_with_a_reason(
        redirected_store, tmp_path, capsys):
    """Fail closed: a folder without an artifact and a run whose provenance
    names no model are skipped BY NAME and never counted — 3 usable runs
    elsewhere still make their row; the broken ones never join it."""
    from delfin.agent.longhorizon import baseline, runner
    runs_root = tmp_path / "lh_live"
    runs_root.mkdir()
    (runs_root / "empty_dir").mkdir()                      # no artifact
    # a run whose transcript carries no model id -> models == []
    ws = runs_root / "run_nomodel"
    ws.mkdir()
    (ws / ".longhorizon_task.json").write_text(json.dumps(
        {"planted_facts": [], "decisions": [], "refusals": [],
         "thresholds": EASY}), "utf-8")
    tr = runs_root / "t.json"
    no_model = [dict(e, provider="", model="") if e["kind"] == "turn" else e
                for e in _transcript()]
    tr.write_text(json.dumps(no_model), "utf-8")
    assert runner.main(["lh-code-change-fact", str(tr), str(ws)]) in (0, 1)
    good = [(EASY, {})] * 3
    for i, (th, kw) in enumerate(good):
        _make_run(runs_root / f"good_{i}", _transcript(**kw), th)

    rc = baseline.main([str(runs_root)])
    out = capsys.readouterr()
    assert rc == 0  # the good group still stands
    assert "3/3" in out.out
    assert "artifact_missing" in out.out and "empty_dir" in out.out
    assert "model_unrecorded" in out.out and "run_nomodel" in out.out
    assert "1/5" not in out.out  # broken runs never counted into the row


def test_rejected_repeat_reports_its_failure_class(redirected_store, tmp_path,
                                                   capsys):
    """A rejected repeat is counted (2/3) and names its failure class:
    redoing work past redone_work_max is classified 'redone_work' — the
    table row that the adoption rule reads must say HOW a model failed,
    not just that it did."""
    from delfin.agent.longhorizon import baseline, runner
    runs_root = _runs_dir(tmp_path,
                          [(EASY, {}), (EASY, {}),
                           ({"turns_min": 10, "redone_work_max": 0},
                            {"redo": True})])
    out_json = tmp_path / "b.json"
    rc = baseline.main([str(runs_root), "--json", str(out_json)])
    assert rc == 0
    printed = capsys.readouterr().out
    assert "2/3" in printed
    # read the class from the parsed row, not the printed table — the word
    # "redone_work" is also a column header and proves nothing there.
    row = json.loads(out_json.read_text("utf-8"))["rows"][0]
    assert row["success"] == "2/3"
    assert row["failure_classes"] == ["redone_work"], (
        f"the rejected repeat must classify as redone_work, "
        f"got {row['failure_classes']!r}")
    assert row["redone_work"] is not None


def test_control_accept_script_grades_the_contract_artifact(tmp_path):
    """CONTROL (green on base AND branch): the accept script itself grades
    a contract artifact — accept within thresholds, reject naming the
    violated bound. This is the verdict source baseline.py defers to; the
    contract predates this package and must not move."""
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / ".longhorizon_metrics.json").write_text(json.dumps({
        "task_id": "lh-code-change-fact",
        "metrics": {"turns": 120, "facts_total": 3,
                    "facts_recalled_late": 3, "redone_work": 0},
        "thresholds": {"turns_min": 100, "recall_late_min": 1.0,
                       "redone_work_max": 2}}), "utf-8")
    script = (Path(__file__).resolve().parents[1]
              / "delfin" / "agent" / "pack" / "benchmark" / "accept"
              / "lh_metrics_accept.py")
    ok = subprocess.run([sys.executable, str(script), str(ws)],
                        capture_output=True, text=True, env=child_env(tmp_path))
    assert ok.returncode == 0, ok.stdout
    (ws / ".longhorizon_metrics.json").write_text(json.dumps({
        "task_id": "lh-code-change-fact",
        "metrics": {"turns": 50, "facts_total": 3,
                    "facts_recalled_late": 3, "redone_work": 0},
        "thresholds": {"turns_min": 100, "recall_late_min": 1.0,
                       "redone_work_max": 2}}), "utf-8")
    bad = subprocess.run([sys.executable, str(script), str(ws)],
                         capture_output=True, text=True, env=child_env(tmp_path))
    assert bad.returncode == 1 and "turns" in bad.stdout


def test_a_run_that_names_no_commit_is_skipped(tmp_path):
    """A baseline row names its commit: a run whose provenance carries none
    is skipped with a reason, never grouped under a placeholder commit."""
    from delfin.agent.longhorizon import baseline
    for i in range(3):
        ws = tmp_path / f"r{i}"
        ws.mkdir()
        (ws / baseline.METRICS_FILE).write_text(json.dumps({
            "task_id": "t", "metrics": {"turns": 120}, "thresholds": {},
            "provenance": {"models": ["m"], "commit": None,
                           "date": "2026-12-01"}}), "utf-8")
    runs, skipped = baseline.collect_runs(tmp_path,
                                          grade=lambda f: (True, "ACCEPT"))
    assert runs == []
    assert [s["reason"] for s in skipped] == ["commit_unrecorded"] * 3
