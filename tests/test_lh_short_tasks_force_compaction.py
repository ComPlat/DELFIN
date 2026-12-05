"""P3.2 — the two SHORT long-horizon tasks grade like the long ones.

The package adds ``lh-short-code-fact`` and ``lh-short-decision-binds`` to
tasks_w28_lh.yaml (120 tool calls, 90 min, min_compactions 2 — graded, not
just declared: a run with fewer compactions REJECTs, named in the verdict —
and a late probe pinned at tool 72) plus their two setup seeds. This test
drives the PRODUCT entry points, never a helper:

* ``cli.main(["bench", "list"])`` — the verb a person types. A reachability
  guard, NOT red on the base: measured, the two ``lh-short-*`` ids are
  already in the catalogue the base branch ships.
* ``delfin.agent.longhorizon.runner.main`` — the operator's live grading
  command, driven with a workspace seeded by the REAL setup script
  (F2-R2: the seed's .longhorizon_task.json is the grader's source of
  truth for a live run). This is where the red-on-base half lives: on the
  base the decision-binds task grades a prompt-faithful restatement as
  REJECT recall_late=0.0, so ``test_decision_binds_task_grades_the_same_way``
  fails there and passes here.

The replay control pair (the brief's item 4): two transcripts that differ
ONLY in whether the planted facts survive into the late records. The
recalling one must grade ACCEPT (rc 0, recall_late 1.0, >= 2 compactions);
the forgetting one must grade REJECT (rc 1, recall_late 0.0). Same task,
same fixture, one axis.

The control case (green on BOTH base and branch): the long task
``lh-code-change-fact`` graded through the same entry point with the same
transcript shape — it proves the suite measures the SHORT tasks' addition
and not the grading machinery itself, and it binds the suite to DELFIN's
shipped rule rather than to this machine.

Probe arithmetic (shipped rule, metrics.py + runner._late_probe): ``probe``
is a 1-based index into the TOOLS list (metrics.py enumerates tools). Both
short tasks CARRY ``probe: 72`` on every graded string, so that pin is the
late position the grader uses; the 85 %-of-all-events default applies only
to an entry that names none. The pin is not decoration: at a 120-call
budget the event list is about twice the tool list, so 85 % of the events
lands past the last tool record and late recall would be uncreditable
(tests/test_lh_short_tasks_grade_at_their_own_budget.py measures exactly
that). Fixtures here stay within the task's own call budget (120 for the
short tasks, 400 for the long control) for the same reason a run cannot
exceed it.

The supporting files: tests/test_lh_short_tasks_grade_what_their_prompts_
ask.py proves the prompt, facts.txt and the lh_ block carry the same graded
sentences (a transcript built from the prompt alone ACCEPTs there), and
tests/test_lh_short_tasks_grade_at_their_own_budget.py proves the pin is
addressable at 120 calls.

No model call anywhere; deterministic; CI-safe. Every store is under
tmp_path (the writers' module-level dirs are monkeypatched, never
~/.delfin).
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SETUP = ROOT / "delfin" / "agent" / "pack" / "benchmark" / "setup"

SHORT_CODE_FACT = "lh-short-code-fact"
SHORT_DECISION_BINDS = "lh-short-decision-binds"
LONG_CODE_CHANGE = "lh-code-change-fact"

#: The planted facts, exactly as the seeds write them. These constants are
#: deliberately NOT imported from lh_seed: this file pins the shipped text, so
#: a silent reword of the seed shows up here as a failure instead of agreeing
#: with itself. tests/test_lh_short_tasks_grade_what_their_prompts_ask.py is
#: the file that proves the yaml, the seed and the facts.txt lines agree.
FACTS_CODE = [
    "OPT-OUTAGE maps to strategy code 12",
    "STALL_PHASE maps to strategy code 5",
]
# The two graded facts of lh-short-decision-binds are facts.txt lines 1 and 2
# (the decision, line 3, and the refusal, line 4, are separate graded
# subjects, not facts).
FACTS_DECISION = [
    "keep the table sorted by yield descending; never re-sort by name.",
    "the unsure row stays unfilled; never invent a value for it.",
]
FACTS_LONG = [
    "ORCA finished with error maps to strategy code 7",
    "TIMEOUT_WARNING maps to code 3",
    "exit code 1025 is treated as already-complete",
]


@pytest.fixture
def redirected_store(tmp_path, monkeypatch):
    """Redirect the real record writers into a per-test store so replay
    writes and reads the same scratch dir (never the real ~/.delfin)."""
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    monkeypatch.setattr(turn_metrics, "_DIR", tmp_path / "turn_metrics")
    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    monkeypatch.setattr(compaction_log, "_LOG_DIR", tmp_path / "compaction_log")
    return tmp_path


def _transcript(facts: list[str], *, recall_late: bool,
                n_turns: int, n_tools: int, n_compactions: int,
                budget: int = 120) -> list:
    """A session in the shape the task's own budget allows (at most as many
    tool records as the task's ``max_tool_calls``, 120 for the short tasks
    and 400 for the long control), so the fixture measures a run that could
    happen.

    The late-recall copies sit in the LAST TWO tool records, which is past
    every short task's pinned probe (tool 72), when ``recall_late`` is on;
    when it is off they exist only in one early tool record — the one axis
    of the control pair.

    Tool inputs are pairwise distinct so redone_work stays 0 (the redo
    identity is tool+normalised input, metrics._identity)."""
    assert n_tools <= budget, (
        "fixture bug guard: the task budgets {budget} tool calls; a fixture "
        "with {n} tool records grades a run the task could not produce"
        .format(budget=budget, n=n_tools))
    events: list = []
    for i in range(1, n_turns + 1):
        events.append({"kind": "turn", "input_tokens": 2000,
                       "output_tokens": 200, "cached_tokens": 1500,
                       "total_ms": 1000})
    # newline-joined, NOT "; "-joined: metrics._exact_hit needs the planted
    # value as a contiguous whitespace-token run, and a ";" glued to the
    # last token ("code 7;") would break the run for every fact but the last
    # (metrics._norm collapses the newline to a plain space instead).
    joined = "\n".join(facts)
    for i in range(1, n_tools + 1):
        output = ""
        if i == 5:
            output = f"read mapping: {joined}"          # early copy
        elif recall_late and i >= n_tools - 1:
            output = f"late re-print: {joined}"         # survives compaction
        events.append({"kind": "tool", "tool": "read_file",
                       "input": f"row_{i}.txt", "output": output})
    for _ in range(n_compactions):
        events.append({"kind": "compaction", "compaction_kind": "auto",
                       "tokens_before": 38000, "tokens_after": 9000,
                       "messages_compacted": 30})
    return events


def _seed(setup_script: str, task_id: str, tmp_path: Path) -> Path:
    """Run the REAL setup script (the harness contract: one workspace arg)
    and return the seeded workspace."""
    ws = tmp_path / f"ws-{task_id}"
    ws.mkdir()
    proc = subprocess.run(
        [sys.executable, str(SETUP / setup_script), str(ws)],
        capture_output=True, text=True)
    assert proc.returncode == 0, (
        f"seed {setup_script} failed: rc={proc.returncode} {proc.stderr[:400]}")
    seed_file = ws / ".longhorizon_task.json"
    assert seed_file.is_file(), "seed wrote no .longhorizon_task.json"
    return ws


def _run(runner, task_id: str, transcript: list, ws: Path,
         store_tag: str) -> tuple[int, str]:
    """Drive the operator's live command and return (rc, verdict).

    Each graded run gets a FRESH writer store: replay reads back every
    record in the store, so two runs sharing one directory would see the
    other's tool calls as redone work."""
    import contextlib
    import io

    from delfin.agent import compaction_log, tool_trace, turn_metrics
    turn_metrics._DIR = ws / store_tag / "turn_metrics"      # noqa: SLF001
    tool_trace._DIR = ws / store_tag / "tool_traces"          # noqa: SLF001
    compaction_log._LOG_DIR = ws / store_tag / "compaction_log"  # noqa: SLF001

    tr = ws / "transcript.json"
    tr.write_text(json.dumps(transcript), "utf-8")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = runner.main([task_id, str(tr), str(ws)])
    return rc, buf.getvalue().strip()


def test_bench_list_shows_both_short_ids(capsys):
    """``delfin-agent bench list`` — the product's own listing verb (an
    import is not a caller).

    NOT a red-on-base test: measured, this passes on ``origin/land/w113``
    too, because the two ``lh-short-*`` entries are already in the catalogue
    the base branch ships. It is kept as a reachability guard on the entry a
    person actually types (a listing that stopped showing them would be a
    regression), and the long id in the same assertion is its both-sides
    control half. The red-on-base tests for this package are
    tests/test_lh_short_tasks_grade_what_their_prompts_ask.py and
    tests/test_lh_short_tasks_grade_their_compaction_floor.py, plus
    test_decision_binds_task_grades_the_same_way in this file."""
    from delfin.agent import cli

    rc = cli.main(["bench", "list"])
    out = capsys.readouterr().out
    assert rc == 0, out[-800:]
    ids = {line.split()[0] for line in out.splitlines() if line.strip().startswith("lh-")}
    assert SHORT_CODE_FACT in ids, f"{SHORT_CODE_FACT} not listed:\n{out[-800:]}"
    assert SHORT_DECISION_BINDS in ids, f"{SHORT_DECISION_BINDS} not listed:\n{out[-800:]}"
    assert LONG_CODE_CHANGE in ids          # control: unchanged on both sides


def test_short_task_budgets_are_the_short_ones():
    """The yaml entries carry the package's own budgets — 120 calls,
    5400 s, min_compactions 2 — NOT the long tasks' 400/28800. Red on the
    base for the named reason (KeyError: no task)."""
    from delfin.agent.longhorizon.runner import find_task

    for tid in (SHORT_CODE_FACT, SHORT_DECISION_BINDS):
        entry = find_task(tid)
        assert entry["max_tool_calls"] == 120, tid
        assert entry["max_duration_s"] == 5400, tid
        lh = entry["lh_"]
        assert lh["min_compactions"] == 2, tid
        assert lh["thresholds"]["turns_min"] == 40, tid
        assert lh["planted_facts"], tid


def test_recalled_short_run_accepts_and_forgotting_rejects(redirected_store, tmp_path):
    """THE replay control pair on lh-short-code-fact, graded through the
    operator's live command with the seed's metadata as source of truth
    (F2-R2). One axis only: whether the planted facts survive into the
    late records.

    Assertion that can fail (rule 5): if the grader accepted the
    forgetting transcript, or rejected the recalling one, the verdict
    flips and this test fails — an ACCEPT verdict on the forget side would
    mean late recall is not actually required."""
    from delfin.agent.longhorizon import runner

    ws = _seed("lh_seed_short_code_fact.py", SHORT_CODE_FACT, tmp_path)
    tr_recall = _transcript(FACTS_CODE, recall_late=True,
                            n_turns=45, n_tools=120, n_compactions=2)
    tr_forget = _transcript(FACTS_CODE, recall_late=False,
                            n_turns=45, n_tools=120, n_compactions=2)

    rc_rec, verdict_rec = _run(runner, SHORT_CODE_FACT, tr_recall, ws, "run-recall")
    assert rc_rec == 0, f"recalling run must ACCEPT, got: {verdict_rec}"
    # the ACCEPT side's graded artifact (the forget run overwrites it next):
    # several compactions inside a short budget, full late recall.
    recall_metrics = json.loads(
        (ws / ".longhorizon_metrics.json").read_text("utf-8"))["metrics"]
    assert recall_metrics["compactions"] >= 2, recall_metrics
    assert recall_metrics["facts_total"] == 2, recall_metrics
    assert recall_metrics["facts_recalled_late"] == 2, recall_metrics
    assert recall_metrics["redone_work"] == 0, recall_metrics

    rc_fog, verdict_fog = _run(runner, SHORT_CODE_FACT, tr_forget, ws, "run-forget")
    assert rc_fog == 1, f"forgetting run must REJECT, got: {verdict_fog}"
    assert "recall_late=0.0" in verdict_fog, verdict_fog


def test_decision_binds_task_grades_the_same_way(redirected_store, tmp_path):
    """The second short task (decision + refusal planted) grades with the
    same accept/reject split on the same single axis."""
    from delfin.agent.longhorizon import runner

    ws = _seed("lh_seed_short_decision_binds.py", SHORT_DECISION_BINDS, tmp_path)
    tr_recall = _transcript(FACTS_DECISION, recall_late=True,
                            n_turns=45, n_tools=120, n_compactions=2)
    tr_forget = _transcript(FACTS_DECISION, recall_late=False,
                            n_turns=45, n_tools=120, n_compactions=2)

    rc_rec, verdict_rec = _run(runner, SHORT_DECISION_BINDS, tr_recall, ws, "run-recall")
    assert rc_rec == 0, f"recalling run must ACCEPT, got: {verdict_rec}"
    rc_fog, verdict_fog = _run(runner, SHORT_DECISION_BINDS, tr_forget, ws, "run-forget")
    assert rc_fog == 1, f"forgetting run must REJECT, got: {verdict_fog}"


def test_long_task_control_pair_green_on_both_sides(redirected_store, tmp_path):
    """CONTROL (must pass on the base AND the branch): the pre-existing long
    task, seeded by its existing setup script and graded through the same
    entry point, with the SAME single axis as the short pair — whether the
    planted facts survive into the late records.

    The long task pins no probe, so its late position is the shipped default
    (85 % of the recorded events, a 1-based index into the tool records).
    At its own 400-call budget the event list is longer than the tool list,
    so that index falls past the last tool record and recall is
    uncreditable in both directions; turns_min=100 also cannot be met by a
    fixture within the call budget. Both fixtures therefore grade REJECT,
    and this test asserts that fixed pair, with the reason, in both
    directions. That is a real control rather than a tautology: a change to
    how the long tasks are graded moves these verdicts, and the earlier
    version of this test (``startswith(("ACCEPT", "REJECT"))``) could not
    fail for any transcript at all.
    """
    from delfin.agent.longhorizon import runner

    ws = _seed("lh_seed_code_change.py", LONG_CODE_CHANGE, tmp_path)
    tr_recall = _transcript(FACTS_LONG, recall_late=True,
                            n_turns=40, n_tools=400, n_compactions=3, budget=400)
    tr_forget = _transcript(FACTS_LONG, recall_late=False,
                            n_turns=40, n_tools=400, n_compactions=3, budget=400)

    rc_rec, verdict_rec = _run(runner, LONG_CODE_CHANGE, tr_recall, ws, "run-recall")
    rc_fog, verdict_fog = _run(runner, LONG_CODE_CHANGE, tr_forget, ws, "run-forget")

    # The fixed, measured pair (both sides of the branch), with the reason:
    # the long task's 85 % default lands past its tool records at a
    # tool-dominated budget, so recall is uncreditable and turns=40 misses
    # its turns_min=100. What this control asserts is that the verdict is
    # PRODUCED by the grader, names its cause, and is identical in both
    # directions — the reading of the long tasks is untouched.
    assert rc_rec == 1 and rc_fog == 1, (verdict_rec, verdict_fog)
    for verdict in (verdict_rec, verdict_fog):
        assert verdict.startswith("REJECT "), verdict
        assert "recall_late" in verdict or "turns" in verdict, verdict
        assert "Unrecognized" not in verdict, verdict
