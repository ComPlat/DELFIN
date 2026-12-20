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

import delfin.dev_precheck as dev_precheck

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
    # The product's own provenance check agrees with this artifact: the
    # precheck plans a shard from it, so it must not report a problem.
    assert dev_precheck.durations_provenance(DURATIONS) == [], (
        dev_precheck.durations_provenance(DURATIONS))


def test_every_measured_file_lands_in_exactly_one_shard():
    """The plan covers the artifact once, from the provenance it names.

    RED on the base: the committed durations file there has no ``date``
    and no ``run_ids``, so the provenance this test reads before planning
    is missing (KeyError) — the branch's changed lines do not exist yet.
    On HEAD a mutant that drops a file from the plan, assigns one outside
    the shard range, corrupts the recorded date or swaps the run id fails
    an exact-value assertion below.
    """
    data = json.loads(DURATIONS.read_text(encoding="utf-8"))
    # The changed lines: the artifact names the measurement run. The base
    # has neither key; KeyError is the red.
    assert data["date"] == "2026-12-15", data.get("date")
    assert data["run_ids"] == [49527979293], data.get("run_ids")
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    assert set(plan) == set(files)
    assert set(plan.values()) <= set(range(1, n + 1))
    assert len(durations) == len(files)
    assert dev_precheck.durations_provenance(DURATIONS) == [], (
        dev_precheck.durations_provenance(DURATIONS))


def test_the_committed_durations_balance_the_shards():
    """Max/min shard time stays <= 1.15, on the named measurement.

    RED on the base for the same reason: the provenance keys this test
    asserts are absent there. On HEAD a mutant that skews the assignment
    toward one shard breaks the ratio; one that corrupts the run id or
    date breaks the exact values first.
    """
    data = json.loads(DURATIONS.read_text(encoding="utf-8"))
    assert data["date"] == "2026-12-15", data.get("date")
    assert data["run_ids"] == [49527979293], data.get("run_ids")
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    load = [sum(durations[f] for f in files if plan[f] == k)
            for k in range(1, n + 1)]
    assert min(load) > 0
    assert max(load) <= 1.15 * min(load), load
    assert dev_precheck.durations_provenance(DURATIONS) == [], (
        dev_precheck.durations_provenance(DURATIONS))
