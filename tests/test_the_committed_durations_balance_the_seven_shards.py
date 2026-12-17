"""The committed durations name their source, and balance the seven shards.

Input: .github/ci/test-durations.json (the measured seconds per test file
CI plans from) and the `test-shard` matrix in .github/workflows/ci.yml.

RED on the base: the committed durations file carried no ``date`` and no
``run_ids``, so a reader could not tell which run (or which day) the
numbers came from. The provenance test names both and fails there on the
missing keys; the two property tests are controls that pass on both trees
(the red is the provenance, not a broken assertion).

Mutation proof: the changed lines are the ``date`` / ``run_ids`` keys in
the committed artifact. Removing either key, corrupting the date, or
swapping the run id for a label or a different run makes the provenance
test fail.
"""

from __future__ import annotations

import importlib.util
import json
import re
from datetime import date
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"
DURATIONS = CI_DIR / "test-durations.json"


def _ci_shards():
    spec = importlib.util.spec_from_file_location(
        "ci_shards_duration_balance", CI_DIR / "ci_shards.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _ci_shards()


def _matrix_shards() -> int:
    jobs = yaml.safe_load(
        (ROOT / ".github" / "workflows" / "ci.yml").read_text(
            encoding="utf-8"))["jobs"]
    return len(jobs["test-shard"]["strategy"]["matrix"]["shard"])


def test_the_durations_name_the_date_and_the_runs_they_were_measured_on():
    """The committed artifact carries its measurement date and run ids.

    Red on the base: both keys are absent there (``KeyError``), so a
    reader cannot tell how old the weights are. The exact values pin the
    measurement: a mutant that corrupts the date fails ``fromisoformat``,
    one that moves it to another day fails the equality, and one that
    swaps the run id for a label or a different run fails the digit check
    or the equality.
    """
    data = json.loads(DURATIONS.read_text(encoding="utf-8"))
    assert data["files"], "the durations file measured nothing"
    # The date is ISO and parses: a bare label would read as provenance
    # without being one.
    when = data["date"]
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", when), when
    date.fromisoformat(when)
    assert when == "2026-12-15", when
    # The GitHub Actions run ids are integers naming runs a reader can
    # fetch; the exact value pins which run was measured.
    runs = data["run_ids"]
    assert runs and all(isinstance(r, int) and r > 0 for r in runs), runs
    assert runs == [49527979293], runs


def test_every_measured_file_lands_in_exactly_one_shard():
    """Control (green on both trees): the plan covers the artifact once.

    A mutant that drops a file from the plan, assigns one outside the
    shard range, or mis-sizes the loader's output fails this.
    """
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    assert set(plan) == set(files)
    assert set(plan.values()) <= set(range(1, n + 1))
    assert len(durations) == len(files)


def test_the_committed_durations_balance_the_shards():
    """Control (green on both trees): max/min shard time stays <= 1.15.

    A mutant that skews the assignment toward one shard fails the ratio.
    """
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    load = [sum(durations[f] for f in files if plan[f] == k)
            for k in range(1, n + 1)]
    assert min(load) > 0
    assert max(load) <= 1.15 * min(load), load
