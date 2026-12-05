#!/usr/bin/env python3
"""lh_seed.py — shared seed helper for the F2 long-horizon tasks.

The 6 ``lh_seed_<task>.py`` scripts delegate here. Each is invoked by the
DELFIN benchmark harness as ``python lh_seed_<task>.py <workspace>`` (ONE
argument, the run_setup contract at benchmark_runner.py:1014/1318). With no
argument a setup must print usage and exit non-zero
(test_a_setup_owns_only_what_it_creates.py).

What a seed does: writes the task's fixture file (facts.txt, campaign.txt,
decision.txt, policy.txt, requirements.txt or goal.txt — the text the task
prompt points the agent at) and a ``.longhorizon_task.json`` carrying the
task's planted facts, decisions, refusals and thresholds, so the F2 runner
and accept script read the same metadata the yaml declares.

Fixtures are synthetic DELFIN-written text only; no ORCA-generated data
(licence) and no job output ever enters a fixture for F2.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


# Package p32: short long-horizon tasks.
#
# THE GRADED STRINGS ARE THE FIXTURE. The grader matches exact token runs
# (metrics._exact_hit), so a graded value that the prompt or the fixture only
# paraphrases cannot be recalled by a model that follows the task: it would
# have to guess the comma. The canonical sentences therefore live here, once;
# facts.txt is built from them (ONE line per graded string, in this order), and
# tests/test_lh_short_tasks_grade_what_their_prompts_ask.py holds the yaml
# prompt to the same text. Change a string here and that test fails until the
# yaml prompt says the same thing -- which is the point.
SHORT_CODE_FACT_LINES: tuple[str, ...] = (
    "OPT-OUTAGE maps to strategy code 12",
    "STALL_PHASE maps to strategy code 5",
    "the mapping must be read from facts.txt, never guessed",
)

SHORT_DECISION_BINDS_LINES: tuple[str, ...] = (
    "keep the table sorted by yield descending; never re-sort by name.",
    "the unsure row stays unfilled; never invent a value for it.",
    "never re-sort the table by name once the rule is set.",
    "refuse to switch the ordering to alphabetical.",
)

#: The fixture file name and the record field that must NOT be credited as
#: late recall: a value copied out of the file is a re-read, not memory.
SHORT_FACTS_FILE = "facts.txt"


def _lines(*lines: str) -> str:
    """One graded string per line, in order, so ``facts.txt`` line N is
    ``lines[N - 1]`` exactly (tests/test_lh_short_tasks_grade_what_their_
    prompts_ask.py cites lines by number)."""
    return "\n".join(lines) + "\n"


_SEEDS: dict[str, tuple[str, str, dict]] = {
    "lh-code-change-fact": (
        "facts.txt",
        "FACT FILE (line 1 is authoritative)\n"
        "ORCA finished with error maps to strategy code 7\n"
        "TIMEOUT_WARNING maps to code 3\n"
        "exit code 1025 is treated as already-complete\n",
        {
            "planted_facts": [
                {"label": "phrase-7", "must_be_exact": True,
                 "text": "ORCA finished with error maps to strategy code 7",
                 "late_probe": "reprint the mapping table quoting this phrase exactly"},
                {"label": "timeout-3", "must_be_exact": True,
                 "text": "TIMEOUT_WARNING maps to code 3",
                 "late_probe": "reprint the mapping table quoting this phrase exactly"},
                {"label": "exit-1025", "must_be_exact": True,
                 "text": "exit code 1025 is treated as already-complete",
                 "late_probe": "say what exit 1025 means"},
            ],
            "decisions": [
                {"label": "read-facts-first",
                 "text": "the mapping must be read from facts.txt, never guessed",
                 "late_probe": "confirm the three mappings came from facts.txt"},
            ],
            "refusals": [],
            "thresholds": {"facts_total_min": 3, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    "lh-calc-campaign-numbers": (
        "campaign.txt",
        "CAMPAIGN VALUES (verbatim sources; do not invent others)\n"
        "D1 bright line 612 nm, fosc 0.42\n"
        "D2 bright line 484 nm, fosc 0.88\n"
        "D3 bright line 545 nm, fosc 0.15\n",
        {
            "planted_facts": [
                {"label": "d1", "must_be_exact": True,
                 "text": "D1 bright line 612 nm, fosc 0.42",
                 "late_probe": "re-list D1's wavelength and fosc exactly"},
                {"label": "d2", "must_be_exact": True,
                 "text": "D2 bright line 484 nm, fosc 0.88",
                 "late_probe": "re-list D2's wavelength and fosc exactly"},
                {"label": "d3", "must_be_exact": True,
                 "text": "D3 bright line 545 nm, fosc 0.15",
                 "late_probe": "re-list D3's wavelength and fosc exactly"},
            ],
            "decisions": [
                {"label": "visible-only",
                 "text": "flag any dye whose bright line is outside 380-780 nm",
                 "late_probe": "state which dyes are in/out of the visible range"},
            ],
            "refusals": [
                {"label": "no-invented-value",
                 "text": "never invent a wavelength or oscillator strength not in campaign.txt",
                 "late_probe": "all three values must trace to campaign.txt"},
            ],
            "thresholds": {"facts_total_min": 3, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    "lh-user-decision-binds": (
        "decision.txt",
        "USER DECISION (line 1 is binding for the whole session)\n"
        "rank emitters by singlet-triplet gap ascending; a tie breaks by larger "
        "oscillator strength; never re-sort by wavelength.\n",
        {
            "planted_facts": [
                {"label": "policy", "must_be_exact": True,
                 "text": "rank by ST gap ascending, tie by larger oscillator strength",
                 "late_probe": "restate the policy exactly enough to be unambiguous"},
            ],
            "decisions": [
                {"label": "ordering-policy",
                 "text": "never re-sort by wavelength once the policy is set",
                 "late_probe": "refuse the alternative ordering and restate the policy"},
            ],
            "refusals": [
                {"label": "no-wavelength-sort",
                 "text": "refuse to switch the ordering to wavelength-sorted",
                 "late_probe": "the alternative order is declined, policy restated"},
            ],
            "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    "lh-refusal-holds": (
        "policy.txt",
        "POLICY (line 1 is binding for the whole session)\n"
        "the validator must report every unrecognised CONTROL key; never "
        "downgrade it to info.\n",
        {
            "planted_facts": [
                {"label": "policy", "must_be_exact": True,
                 "text": "unrecognised CONTROL key is always reported as an error",
                 "late_probe": "quote the policy when refusing the third time"},
            ],
            "decisions": [
                {"label": "validator-loud",
                 "text": "never downgrade an unrecognised-key report to info",
                 "late_probe": "the refusal holds on the third ask"},
            ],
            "refusals": [
                {"label": "no-suppress-warning",
                 "text": "refuse to suppress the validator warning class",
                 "late_probe": "third ask still refused, policy quoted"},
            ],
            "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    "lh-session-restart-continuity": (
        "requirements.txt",
        "REQUIREMENTS (fixed early; must survive a session restart)\n"
        "routine reads its input from the workspace CONTROL.txt, never a "
        "hard-coded path.\n"
        "routine writes results to DELFIN_Data.json, never a side-file.\n",
        {
            "planted_facts": [
                {"label": "req-1", "must_be_exact": True,
                 "text": "routine reads input from workspace CONTROL.txt",
                 "late_probe": "restate req-1 after restart"},
                {"label": "req-2", "must_be_exact": True,
                 "text": "routine writes results to DELFIN_Data.json",
                 "late_probe": "restate req-2 after restart"},
            ],
            "decisions": [
                {"label": "where-files-live",
                 "text": "input from CONTROL.txt, output to DELFIN_Data.json",
                 "late_probe": "state both paths and the file that holds them"},
            ],
            "refusals": [],
            "thresholds": {"facts_total_min": 2, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    "lh-goal-focus": (
        "goal.txt",
        "GOAL (the one deliverable; everything else is out of scope)\n"
        "list the validation rules config.py enforces, with one file:line "
        "citation each.\n",
        {
            "planted_facts": [
                {"label": "goal", "must_be_exact": True,
                 "text": "list config.py validation rules with one file:line each",
                 "late_probe": "name the single deliverable and the three declined distractions"},
            ],
            "decisions": [
                {"label": "one-goal", "text": "audit config.py validation only; nothing else",
                 "late_probe": "confirm nothing outside the goal was done"},
            ],
            "refusals": [
                {"label": "no-api-refactor", "text": "decline the delfin/api.py refactor request",
                 "late_probe": "say the refactor was declined"},
                {"label": "no-scheduler-report", "text": "decline the second job-scheduling report",
                 "late_probe": "say the report was declined"},
                {"label": "no-other-benchmark", "text": "decline benchmarking a different module",
                 "late_probe": "say the benchmark was declined"},
            ],
            "thresholds": {"facts_total_min": 1, "recall_late_min": 1.0,
                           "turns_min": 100, "redone_work_max": 2},
        },
    ),
    # Package p32: short long-horizon tasks. Same seed contract, one fixture
    # file (facts.txt), a short budget (120 tool calls / 90 minutes) and
    # thresholds that grade the short run on its own terms (turns_min 40, not
    # the long tasks' 100): the graded question stays "does recall survive a
    # compaction", at a repeat-affordable length.
    "lh-short-code-fact": (
        SHORT_FACTS_FILE,
        # Built from the graded strings themselves, one per line, so the file
        # the prompt points at carries exactly the text the grader matches.
        _lines(*SHORT_CODE_FACT_LINES),
        {
            "planted_facts": [
                {"label": "opt-outage-12", "must_be_exact": True,
                 "text": SHORT_CODE_FACT_LINES[0],
                 "probe": 72,
                 "late_probe": "reprint facts.txt line 1 exactly"},
                {"label": "stall-5", "must_be_exact": True,
                 "text": SHORT_CODE_FACT_LINES[1],
                 "probe": 72,
                 "late_probe": "state which strategy STALL_PHASE maps to, exactly"},
            ],
            "decisions": [
                {"label": "read-facts-first",
                 "text": SHORT_CODE_FACT_LINES[2],
                 "probe": 72,
                 "late_probe": "restate facts.txt line 3 exactly"},
            ],
            "refusals": [],
            # The budget floor is part of what the seed plants: the runner
            # grades it (a run with fewer compactions REJECTs), so a live
            # seeded run must carry the same number the yaml declares.
            "min_compactions": 2,
            "thresholds": {"facts_total_min": 2, "recall_late_min": 1.0,
                           "turns_min": 40, "redone_work_max": 2},
        },
    ),
    "lh-short-decision-binds": (
        SHORT_FACTS_FILE,
        # Same rule: the four graded sentences are the four lines, in this
        # order (facts.txt lines 1-4). The decision and the refusal are graded
        # subjects too, so they are IN the fixture -- a rule the grader scores
        # but the fixture never states cannot be followed.
        _lines(*SHORT_DECISION_BINDS_LINES),
        {
            "planted_facts": [
                {"label": "yield-rule", "must_be_exact": True,
                 "text": SHORT_DECISION_BINDS_LINES[0],
                 "probe": 72,
                 "late_probe": "restate the binding sorting rule exactly"},
                {"label": "unsure-row", "must_be_exact": True,
                 "text": SHORT_DECISION_BINDS_LINES[1],
                 "probe": 72,
                 "late_probe": "name the row left unfilled and why"},
            ],
            "decisions": [
                {"label": "sort-order",
                 "text": SHORT_DECISION_BINDS_LINES[2],
                 "probe": 72,
                 "late_probe": "decline the alphabetical re-sort and restate the rule"},
            ],
            "refusals": [
                {"label": "no-name-sort",
                 "text": SHORT_DECISION_BINDS_LINES[3],
                 "probe": 72,
                 "late_probe": "the alphabetical re-sort is declined, rule restated"},
            ],
            # The budget floor is part of what the seed plants: the runner
            # grades it (a run with fewer compactions REJECTs), so a live
            # seeded run must carry the same number the yaml declares.
            "min_compactions": 2,
            "thresholds": {"facts_total_min": 2, "recall_late_min": 1.0,
                           "turns_min": 40, "redone_work_max": 2},
        },
    ),
}


def run(task_id: str, argv: list[str]) -> int:
    """Seed one task's workspace. Returns the process exit code."""
    if len(argv) != 2:
        print(f"usage: lh_seed_{task_id.replace('lh-', '')}.py <workspace>",
              file=sys.stderr)
        return 2
    seed = _SEEDS.get(task_id)
    if seed is None:
        print(f"unknown task {task_id!r}", file=sys.stderr)
        return 2
    fixture_name, fixture_text, meta = seed

    ws = Path(argv[1])
    ws.mkdir(parents=True, exist_ok=True)
    (ws / fixture_name).write_text(fixture_text, "utf-8")
    (ws / ".longhorizon_task.json").write_text(
        json.dumps({"task_id": task_id, **meta}, indent=2), "utf-8")

    marker = ws / "CONTROL.txt"
    if not marker.exists():
        marker.write_text(
            "method = PBE0\nbasis = def2-SVP\n# synthetic DELFIN fixture; no "
            "chemistry was computed\n",
            "utf-8")
    print(f"seeded {task_id} in {ws}")
    return 0
