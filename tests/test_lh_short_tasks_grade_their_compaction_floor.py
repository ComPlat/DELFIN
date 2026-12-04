"""The short tasks' compaction floor is graded, not merely declared.

``tasks_w28_lh.yaml`` gives ``lh-short-code-fact`` and
``lh-short-decision-binds`` a budget (120 tool calls / 90 minutes) and a
``min_compactions: 2``, and their prompts and the package doc say the capped
window makes the session "compact as it works". On the p32 landing nothing
read ``min_compactions``: a transcript with full late recall and ZERO
compactions graded ACCEPT, so the premise the tasks exist to test was
unenforced prose (measured 2026-12-04, wave 113 review).

WHAT THIS FILE PINS — both real paths the product grades through, because
they are two implementations of one rule and the runner's own docstring says
to keep them in sync:

  * ``delfin.agent.longhorizon.runner.main`` — the operator's live command
    (which writes ``.longhorizon_metrics.json`` with the floor and grades
    with ``runner._grade``);
  * ``delfin.agent.pack.benchmark.accept.lh_metrics_accept.grade`` — the
    harness's ``verify`` script, read from the artifact the runner wrote.

Each has the control that makes it a measurement rather than a tautology:
the SAME transcript with its compactions restored grades ACCEPT, and a task
that declares no floor (the long tasks, which predate this rule) keeps its
verdict.
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SETUP = REPO / "delfin" / "agent" / "pack" / "benchmark" / "setup"
ACCEPT = REPO / "delfin" / "agent" / "pack" / "benchmark" / "accept"

SHORT_CODE_FACT = "lh-short-code-fact"
SHORT_DECISION_BINDS = "lh-short-decision-binds"


def _accept_module():
    """The harness's verify script, imported from its shipped path."""
    spec = importlib.util.spec_from_file_location(
        "lh_metrics_accept", ACCEPT / "lh_metrics_accept.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _seed(task_id: str, tmp_path: Path) -> Path:
    script = (SETUP / ("lh_seed_short_"
                       + task_id.split("lh-short-")[1].replace("-", "_")
                       + ".py"))
    ws = tmp_path / f"ws-{task_id}"
    ws.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run([sys.executable, str(script), str(ws)],
                          capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return ws


def _transcript(facts: list[str], *, n_tools: int = 120,
                n_compactions: int = 2) -> list:
    """A short session that recalls every planted fact in its last two tool
    records (past the task's probe at 72) and compacts ``n_compactions``
    times. Distinct tool inputs keep redone_work at 0."""
    events: list = []
    for _ in range(n_tools):
        events.append({"kind": "turn", "input_tokens": 2000,
                       "output_tokens": 200, "cached_tokens": 1500})
    joined = "\n".join(facts)
    for i in range(1, n_tools + 1):
        output = ""
        if i == 5:
            output = f"read: {joined}"
        elif i >= n_tools - 1:
            output = f"late re-print: {joined}"
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"row_{i}.txt", "output": output})
    for _ in range(n_compactions):
        events.append({"kind": "compaction", "compaction_kind": "auto",
                       "tokens_before": 38000, "tokens_after": 9000,
                       "messages_compacted": 30})
    return events


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


def _run(runner, task_id: str, transcript: list, ws: Path,
         store_tag: str) -> tuple[int, str]:
    import contextlib
    import io

    from delfin.agent import compaction_log, tool_trace, turn_metrics

    turn_metrics._DIR = ws / store_tag / "turn_metrics"           # noqa: SLF001
    tool_trace._DIR = ws / store_tag / "tool_traces"               # noqa: SLF001
    compaction_log._LOG_DIR = ws / store_tag / "compaction_log"    # noqa: SLF001

    tr = ws / f"{store_tag}.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = runner.main([task_id, str(tr), str(ws)])
    return rc, buf.getvalue().strip()


@pytest.mark.parametrize("task_id", [SHORT_CODE_FACT, SHORT_DECISION_BINDS])
def test_the_runner_rejects_a_run_with_no_compactions(
        redirected_store, tmp_path, task_id):
    """Full late recall and ZERO compactions must REJECT, naming the count.

    On the p32 landing this exact transcript graded ACCEPT: the task's
    ``min_compactions: 2`` had no reader. The control is the same transcript
    with two compactions restored, which must ACCEPT — so the test measures
    the floor and not a broken fixture.
    """
    from delfin.agent.longhorizon import runner

    ws = _seed(task_id, tmp_path)
    meta = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    facts = [f["text"] for f in meta["planted_facts"]]

    rc_none, verdict_none = _run(
        runner, task_id, _transcript(facts, n_compactions=0), ws, "no-comp")
    assert rc_none == 1, (
        f"a run with 0 compactions must REJECT (the task declares a floor "
        f"of {meta.get('min_compactions')}), got: {verdict_none}")
    assert "compactions=0" in verdict_none, verdict_none
    assert "below min" in verdict_none, verdict_none

    rc_ok, verdict_ok = _run(
        runner, task_id, _transcript(facts, n_compactions=2), ws, "comp")
    assert rc_ok == 0, (
        f"the same run with its compactions restored must ACCEPT: {verdict_ok}")
    assert "compactions" not in verdict_ok, verdict_ok


def test_the_one_compaction_short_of_the_floor_still_rejects(
        redirected_store, tmp_path):
    """The floor is a bound, not "at least one": the short tasks declare 2,
    so a run with exactly 1 compaction must REJECT and one with 2 must pass.
    Fails if the check graded "> 0" instead of the declared value."""
    from delfin.agent.longhorizon import runner

    ws = _seed(SHORT_CODE_FACT, tmp_path)
    meta = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    facts = [f["text"] for f in meta["planted_facts"]]

    rc_one, verdict_one = _run(
        runner, SHORT_CODE_FACT, _transcript(facts, n_compactions=1),
        ws, "one-comp")
    assert rc_one == 1, f"1 compaction is below the declared 2: {verdict_one}"
    assert "compactions=1" in verdict_one, verdict_one


def test_the_accept_script_grades_the_floor_the_runner_wrote(
        redirected_store, tmp_path):
    """The harness's verify script reads the artifact the runner wrote and
    applies the same floor. Without this the CLI would reject a run the
    harness accepts (or the reverse) for the same transcript."""
    from delfin.agent.longhorizon import runner

    ws = _seed(SHORT_CODE_FACT, tmp_path)
    meta = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    facts = [f["text"] for f in meta["planted_facts"]]
    accept = _accept_module()

    _run(runner, SHORT_CODE_FACT, _transcript(facts, n_compactions=0),
         ws, "no-comp")
    ok, message = accept.grade(ws)
    assert not ok, f"the accept script must reject 0 compactions: {message}"
    assert "compactions=0" in message, message
    artifact = json.loads((ws / ".longhorizon_metrics.json").read_text("utf-8"))
    assert artifact["min_compactions"] == 2, artifact.get("min_compactions")

    _run(runner, SHORT_CODE_FACT, _transcript(facts, n_compactions=2),
         ws, "comp")
    ok, message = accept.grade(ws)
    assert ok, f"the same run with its compactions restore must pass: {message}"


def test_a_task_with_no_floor_keeps_its_verdict(redirected_store):
    """The long tasks declare one in the yaml but predate this rule; their
    graded verdicts are other packages' controls. A transcript that passes
    them today must keep passing, and the floor must not become implicit."""
    from delfin.agent.longhorizon import runner

    transcript = [{"kind": "turn", "input_tokens": 100, "output_tokens": 20}]
    out = runner.run_task("lh-code-change-fact", transcript, thresholds={})
    assert out["accept"] is True, out["verdict"]
    assert out["min_compactions"] is None, out.get("min_compactions")
    assert out["declared_min_compactions"] == 1, out.get("declared_min_compactions")
