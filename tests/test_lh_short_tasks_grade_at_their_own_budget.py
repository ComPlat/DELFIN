"""The short long-horizon tasks must be gradable at their OWN budget.

A real session spends roughly one tool call per assistant turn, so a
120-tool-call run produces on the order of 240 recorded events. The
grader's default late position is 85 % of all events (`runner._late_probe`),
which is a 1-based index into the *tool* records only: at 242 events that
index is 205, while the run has 120 tool records, so no tool record can ever
reach it and late recall is uncreditable. A session that recalls both
planted facts verbatim is then graded REJECT.

These tasks therefore pin the late position in the seed metadata, at the
point their own prompt names ("after roughly 60 % of the budget", i.e. tool
call 72 of 120). The test below is the control pair on that one axis:
the recalling transcript ACCEPTs, the forgetting one REJECTs, and both are
shaped like a real 1:1 short session rather than a fixture with six tools
per turn.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SETUP = REPO / "delfin" / "agent" / "pack" / "benchmark" / "setup"

CODE_FACT = "lh-short-code-fact"
DECISION_BINDS = "lh-short-decision-binds"
LONG_TASK = "lh-code-change-fact"

FACTS_CODE = (
    "OPT-OUTAGE maps to strategy code 12",
    "STALL_PHASE maps to strategy code 5",
)


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    """Redirect the real record writers into a per-test store, so replay
    writes and reads the same scratch dir and never the real ~/.delfin."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


def _seed(task_id: str, tmp_path: Path) -> Path:
    """Run the real setup script as the harness does: one workspace arg, in
    its own process (the script delegates to the shared ``lh_seed.run``)."""
    import subprocess
    import sys

    script = SETUP / f"lh_seed_short_{task_id.split('lh-short-')[1].replace('-', '_')}.py"
    assert script.is_file(), f"no seed script for {task_id}: {script}"
    ws = tmp_path / f"ws-{task_id}"
    ws.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run([sys.executable, str(script), str(ws)],
                          capture_output=True, text=True,
                          env={**__import__("os").environ, "PYTHONPATH": str(REPO)})
    assert proc.returncode == 0, proc.stderr
    return ws


def _realistic_transcript(facts: tuple[str, ...], *, recall_late: bool,
                          n_tools: int = 120, n_compactions: int = 2) -> list:
    """A session shaped like a real short run: one assistant turn per tool
    call (so events ≈ 2×tools), the facts readable early, and — when
    ``recall_late`` — re-printed verbatim in the final tool records.

    Tool inputs are pairwise distinct so redone_work stays 0.
    """
    events: list = []
    for _ in range(n_tools):
        events.append({"kind": "turn", "input_tokens": 2000,
                       "output_tokens": 200, "cached_tokens": 1500})
    joined = "\n".join(facts)
    for i in range(n_tools - 2):
        output = f"read mapping: {joined}" if i == 4 else ""
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"row_{i}.txt", "output": output})
    tail = (facts if recall_late else ("nothing recalled",) * len(facts))
    for i, text in enumerate(tail):
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"late_{i}.txt", "output": text})
    for _ in range(n_compactions):
        events.append({"kind": "compaction", "compaction_kind": "auto",
                       "messages_compacted": 30})
    return events


def _run(runner, task_id: str, transcript: list, ws: Path,
         store_tag: str) -> tuple[int, str]:
    """Drive the operator's live command; each run gets a fresh writer store,
    because replay reads back every record in the store."""
    import contextlib
    import io

    from delfin.agent import compaction_log, tool_trace, turn_metrics

    turn_metrics._DIR = ws / store_tag / "turn_metrics"          # noqa: SLF001
    tool_trace._DIR = ws / store_tag / "tool_traces"             # noqa: SLF001
    compaction_log._LOG_DIR = ws / store_tag / "compaction_log"  # noqa: SLF001

    tr = ws / f"{store_tag}.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = runner.main([task_id, str(tr), str(ws)])
    return rc, buf.getvalue().strip()


def test_the_seeded_late_probe_is_addressable_at_the_task_budget(tmp_path):
    """The write-up that the defect rests on: at the task's own 120-call
    budget the default late position falls outside the tool records."""
    from delfin.agent.longhorizon.runner import _facts_to_metric

    ws = _seed(CODE_FACT, tmp_path)
    meta = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    # a real short run records about two events per tool call
    transcript = _realistic_transcript(FACTS_CODE, recall_late=True)
    facts = _facts_to_metric(meta["planted_facts"], len(transcript))
    n_tools = sum(1 for e in transcript if e["kind"] == "tool")

    assert facts, "the seed must carry planted facts"
    for fact in facts:
        assert fact["probe"] <= n_tools, (
            f"probe {fact['probe']} is past the last tool record ({n_tools}) "
            f"of a {len(transcript)}-event run: late recall is unaddressable")


@pytest.mark.parametrize("task_id,setup_name", [
    (CODE_FACT, "lh_seed_short_code_fact.py"),
    (DECISION_BINDS, "lh_seed_short_decision_binds.py"),
])
def test_short_task_grades_accept_for_a_recalling_short_run(
        redirected_store, tmp_path, task_id, setup_name):
    """THE regression this fix exists for: a realistic 1:1 short session that
    re-prints its planted facts late must ACCEPT. Before the probe was
    pinned, the same transcript graded REJECT recall_late=0.0."""
    from delfin.agent.longhorizon import runner

    ws = _seed(task_id, tmp_path)
    meta = json.loads((ws / ".longhorizon_task.json").read_text("utf-8"))
    texts = tuple(f["text"] for f in meta["planted_facts"])

    recall = _realistic_transcript(texts, recall_late=True)
    rc, verdict = _run(runner, task_id, recall, ws, "run-recall")

    assert rc == 0, f"a recalling short run must ACCEPT, got: {verdict}"
    assert "recall_late=1.0" in verdict, verdict

    forget = _realistic_transcript(texts, recall_late=False)
    rc_f, verdict_f = _run(runner, task_id, forget, ws, "run-forget")

    assert rc_f == 1, f"a forgetting short run must REJECT, got: {verdict_f}"
    # the one axis of the pair: a run that never re-prints the facts late
    assert "recall_late=0.0" in verdict_f, verdict_f


def test_the_long_tasks_are_untouched(redirected_store, tmp_path):
    """CONTROL (must pass on BOTH sides): pinning the SHORT tasks' probe, and
    grading the short tasks' ``min_compactions``, must not change how an
    existing long task is graded.

    This is a real control, not a smoke test: the long task's three facts are
    carried in its late records, so the verdict is a KNOWN ACCEPT on both
    trees -- and the same transcript with those lines withheld is a known
    REJECT. The pin can only have been safe if those two verdicts still hold,
    and a grader change that leaked into the long path would flip one of them.
    (``lh-code-change-fact`` declares ``min_compactions: 1`` and its default
    grading path now reads it, so this pair also holds that folding to the
    long tasks changed nothing.)
    """
    from delfin.agent.longhorizon import runner

    # The long task's own planted facts, exactly as its yaml block writes them
    # (tasks_w28_lh.yaml:lh-code-change-fact); it is graded against its yaml.
    facts = [
        "ORCA finished with error maps to strategy code 7",
        "TIMEOUT_WARNING maps to code 3",
        "exit code 1025 is treated as already-complete",
    ]

    def _run_pair(recall_late: bool, tag: str) -> dict:
        # Long-task shape, as the existing long-task fixtures use it: the
        # shipped 85 %-of-events default probe must land INSIDE the tool
        # records, which needs a tool-dominated transcript (650 tools against
        # 100 turns + 3 compactions: 85 % of 753 events is record 640).
        events: list[dict] = []
        for i in range(100):
            events.append({"kind": "turn", "input_tokens": 2000,
                           "output_tokens": 200, "cached_tokens": 1500})
        for i in range(650):
            events.append({"kind": "tool", "tool": "read_file",
                           "input": f"stage_{i}.py", "output": ""})
        for i in range(3):
            events.append({"kind": "compaction", "compaction_kind": "auto",
                           "messages_compacted": 40})
        tail = facts if recall_late else ["nothing recalled"] * len(facts)
        for i, text in enumerate(tail):
            events.append({"kind": "tool", "tool": "write_file",
                           "input": f"notes/{tag}_{i}.md", "output": text})
        return runner.run_task(LONG_TASK, transcript=events,
                               session=f"long-{tag}")

    accepting = _run_pair(True, "recall")
    rejecting = _run_pair(False, "forget")

    # The known verdicts, asserted exactly -- not startswith(("ACCEPT",
    # "REJECT")), which every run satisfies and so measures nothing.
    assert accepting["accept"] is True, (
        f"the long control that carries its facts must ACCEPT on both trees: "
        f"{accepting['verdict']}")
    assert accepting["recall_late"] == 1.0, accepting["verdict"]
    assert rejecting["accept"] is False, (
        f"the long control that drops its facts must REJECT on both trees: "
        f"{rejecting['verdict']}")
    assert "recall_late=0.0" in rejecting["verdict"], rejecting["verdict"]
