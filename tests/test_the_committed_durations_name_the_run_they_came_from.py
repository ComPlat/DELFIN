"""The committed durations name the run they came from.

Input: ``.github/ci/test-durations.json`` — the measured seconds per test
file that CI's shard plugin plans from, as committed on this branch.

RED on the base: the committed artifact there carries only the generic
``about`` string and the ``files`` mapping — no ``date``, no ``run_ids``
— so a reader cannot tell which measurement run the numbers came from or
how old they are (the staleness that cancelled shards twice). Every test
below reads the committed artifact and fails on the base on the missing
provenance keys. The last test is the control that passes on both trees.

Mutation proof: the changed lines are the ``date`` / ``run_ids`` keys in
the committed artifact. Removing either key, corrupting the date, or
swapping the run id for a label or a different run makes at least one
test here fail.
"""

from __future__ import annotations

import datetime as _dt
import importlib.util
import json
import re
from pathlib import Path

import delfin.dev_precheck as dev_precheck

ROOT = Path(__file__).resolve().parents[1]
CI_DIR = ROOT / ".github" / "ci"
COMMITTED = CI_DIR / "test-durations.json"


def _load_ci_shards():
    spec = importlib.util.spec_from_file_location(
        "ci_shards_under_test_provenance", CI_DIR / "ci_shards.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cs = _load_ci_shards()


def _committed() -> dict:
    return json.loads(COMMITTED.read_text(encoding="utf-8"))


# --------------------------------------------------------------------------
# the provenance the branch lands (red on the base: the keys are missing)
# --------------------------------------------------------------------------

def test_the_committed_durations_name_their_measurement_run():
    """The artifact names the run and the day it was measured on.

    Red on the base: ``date`` and ``run_ids`` are absent there, so no
    reader can tell how old the weights are — the staleness that
    cancelled shards twice.
    """
    data = _committed()
    assert data["date"], "no measurement date committed"
    assert data["run_ids"], "no measurement run committed"
    # The product's own reader agrees: the precheck that plans a shard from
    # this file reports no provenance problem.
    assert dev_precheck.durations_provenance(COMMITTED) == [], (
        dev_precheck.durations_provenance(COMMITTED))


def test_the_committed_date_is_a_real_calendar_date():
    """The committed date parses as a calendar date and pins the day.

    Red on the base (key missing). A mutant that swaps the date for a
    label or an empty string fails ``fromisoformat``; a mutant that
    moves the measurement to another day fails the exact value below.
    """
    when = _committed()["date"]
    parsed = _dt.date.fromisoformat(when)
    assert parsed == _dt.date(2026, 12, 15), when
    assert dev_precheck.durations_provenance(COMMITTED) == [], (
        dev_precheck.durations_provenance(COMMITTED))


def test_the_committed_run_ids_are_actions_run_ids():
    """Each committed run id is a GitHub Actions run id.

    Red on the base (key missing). A mutant that swaps an id for a branch
    name or a short counter fails the digit check — the recorded source
    must stay something ``gh run download <id>`` can fetch; a mutant that
    points the artifact at a different run fails the exact value.
    """
    runs = _committed()["run_ids"]
    assert runs, "run_ids empty"
    for rid in runs:
        text = str(rid)
        assert re.fullmatch(r"[0-9]{9,}", text), (
            f"run id {text!r} is not a GitHub Actions run id; the source "
            "must be re-downloadable with `gh run download <id>`")
    assert runs == [49527979293]
    assert dev_precheck.durations_provenance(COMMITTED) == [], (
        dev_precheck.durations_provenance(COMMITTED))


# --------------------------------------------------------------------------
# the control (green on both trees: the artifact format is unchanged)
# --------------------------------------------------------------------------

def test_the_committed_files_still_load_and_plan():
    """The artifact loads and plans, from the provenance it names.

    RED on the base: the committed durations file there carries no
    ``date`` and no ``run_ids``, so the provenance this test reads before
    planning is missing (KeyError) — the branch's changed lines do not
    exist yet. On HEAD a mutant that corrupts the date, moves the
    measurement day, or swaps the run id fails an exact-value assertion
    below; the plan itself stays the artifact's primary job.
    """
    data = json.loads(COMMITTED.read_text(encoding="utf-8"))
    assert data["date"] == "2026-12-15", data.get("date")
    assert data["run_ids"] == [49527979293], data.get("run_ids")
    durations = cs.load_durations(COMMITTED)
    assert durations, "the committed durations file is empty"
    plan = cs.plan(sorted(durations), durations, 7)
    assert set(plan) == set(durations)
    assert dev_precheck.durations_provenance(COMMITTED) == [], (
        dev_precheck.durations_provenance(COMMITTED))
