"""The committed durations name their source, and balance the seven shards.

Input: .github/ci/test-durations.json (the measured seconds per test file
CI plans from), .github/ci/ci_shards.py (load_durations, plan) and the
`test-shard` matrix in .github/workflows/ci.yml.

RED on the base: the committed durations file carried no ``date`` and no
``run_ids``, so a reader could not tell which run (or which day) the
numbers came from; this test names both and fails there on the missing
keys. It then checks the property the split exists for -- every test file
the durations file knows lands in exactly one shard, and the shards differ
by at most 15 % on the committed durations (a control that passes on both
trees, so the red is the provenance and not a broken assertion).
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
    data = json.loads(DURATIONS.read_text(encoding="utf-8"))
    assert data["files"], "the durations file measured nothing"
    # The date is ISO and parses: a bare label would read as provenance
    # without being one.
    when = data["date"]
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", when), when
    date.fromisoformat(when)
    # The GitHub Actions run ids are integers; the values are only
    # reproducible if a reader can fetch the run that produced them.
    runs = data["run_ids"]
    assert runs and all(isinstance(r, int) and r > 0 for r in runs), runs


def test_every_measured_file_lands_in_exactly_one_shard():
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    assert set(plan) == set(files)
    assert set(plan.values()) <= set(range(1, n + 1))
    assert len(durations) == len(files)


def test_the_committed_durations_balance_the_shards():
    durations = cs.load_durations(DURATIONS)
    files = sorted(durations)
    n = _matrix_shards()
    plan = cs.plan(files, durations, n)
    load = [sum(durations[f] for f in files if plan[f] == k)
            for k in range(1, n + 1)]
    assert min(load) > 0
    assert max(load) <= 1.15 * min(load), load
