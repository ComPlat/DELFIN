"""The nightly coverage summary names the split it actually measured.

Input: the `Combine and report` step of `.github/workflows/ci.yml`, read out of
the workflow the way CI runs it, and the `coverage-shard` job's matrix beside
it.

Output: the summary line's shard count is the number of shard REPORTS that
arrived, and it is not a literal typed into the step.

The defect this guards: the step printed

    ### Coverage (${#data[@]} of 4 shards, statements and branches)

-- the string "4", which had been true at some earlier shard count and was not
updated when the matrix went to six. A summary that names a split nothing
measured is worse than a summary with no count: it reads as a fact about the
run. The line now counts ``coverage-shard-*/shard-report`` directories, which
is the same population the combining step copies into ``shard-reports/`` and
hands to ``ci_shards.py verify`` -- so the number in the summary and the number
the gate verifies cannot drift apart.

RED on the base: the step's text contains "of 4 shards" and mentions no report
count, so ``test_the_summary_counts_the_reports_it_received`` fails there.
"""

from __future__ import annotations

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"


def _jobs() -> dict:
    return yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]


def _combine_run() -> str:
    steps = _jobs()["coverage"]["steps"]
    hits = [s for s in steps if "Combine" in s.get("name", "")]
    assert len(hits) == 1, [s.get("name") for s in steps]
    return hits[0]["run"]


def _coverage_line(run: str) -> str:
    """The ``echo`` that writes the summary's Coverage heading."""
    hits = [l for l in run.splitlines() if "### Coverage" in l]
    assert len(hits) == 1, hits
    return hits[0]


def test_the_summary_counts_the_reports_it_received():
    run = _combine_run()
    line = _coverage_line(run)
    assert "shard reports" in line, line
    # The count is a shell expansion over the report directories, not a number.
    assert "shard-report)" in run, (
        "the summary must count the shard-report directories that arrived:\n"
        + run)
    assert re.search(r"\$\{#\w+\[@\]\}", line), line


def test_the_summary_names_no_hard_coded_shard_count():
    """A literal here is how the line came to say "of 4" at six shards."""
    run = _combine_run()
    line = _coverage_line(run)
    literals = re.findall(r"\bof\s+(\d+)\s+shards?\b", line)
    assert literals == [], (
        f"the coverage summary names a typed shard count {literals}: {line}")


def test_the_count_comes_from_the_same_population_the_gate_verifies():
    """The reports counted are the ones copied into shard-reports/ for verify."""
    run = _combine_run()
    assert "coverage-shard-*/shard-report" in run, run
    verify = [s for s in _jobs()["coverage"]["steps"]
              if "exactly once" in s.get("name", "")]
    assert len(verify) == 1
    assert "shard-reports" in verify[0]["run"], verify[0]["run"]
    assert "coverage-shard-*/shard-report" in verify[0]["run"], (
        "verify copies a different population than the summary counts")
