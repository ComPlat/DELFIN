"""The office-rate script measures each shape N times and keeps a record.

WHAT IS CLAIMED (and each test below drives the product entry —
``bench_office_rate.main([...])`` or ``python -m`` — not a helper):

* the script runs END TO END with a scripted (fake) model through the
  REAL ``benchmark_runner.run_suite`` and the REAL graders, and writes a
  JSON record with per-shape pass/fail per repeat, wall time and tokens
  (the acceptance: "the script runs end to end in a test with a fake
  model");
* the population is every ``office``/``office_solo`` task ``load_tasks()``
  returns — the solo twins included;
* an attempt the harness could not run (endpoint error, no tool call) is
  ``unmeasured``: it never counts toward the rate, and a shape left with
  zero measured attempts makes the run exit non-zero instead of printing
  a rate over a smaller population than the one claimed;
* a ``--task`` pattern matching nothing is a refusal that names it.

RED ON origin/main: every test except ``test_the_office_task_population_
exists`` imports ``delfin/agent/bench_office_rate.py``, which is not on
main — they fail there with ``ModuleNotFoundError``, the reason the
acceptance names ("script absent"). The control test uses only modules
main already has and passes on both.

Machine-independent: the two shapes it measures are graded on text
signals and committed CSV fixtures (no generated .xlsx, no endpoint, no
network); the scripted model is the fake the runner's own seams document.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

ROOT = Path(__file__).resolve().parents[1]

# Two committed-fixture shapes with opposite scripted verdicts, chosen
# because neither depends on a generated workbook or an endpoint:
PASS_SHAPE = "office_ambiguous_column_is_asked_about"
FAIL_SHAPE = "office_one_month_is_totalled_by_the_tool"


def _main(argv, monkeypatch=None, **seams):
    """Run the script's product entry in-process (argv explicit, so the
    real pytest argv never leaks into argparse)."""
    from delfin.agent import bench_office_rate as bor

    if monkeypatch is not None:
        monkeypatch.chdir(ROOT)  # the documented run directory
    return bor.main(list(argv), **seams)


# --------------------------------------------------------------------------
# control: passes on origin/main AND on the branch (names no new module)
# --------------------------------------------------------------------------

def test_the_office_task_population_exists():
    """The measurement has something to measure: office-classed tasks
    with the runner that repeats them. Uses only main's own modules."""
    from delfin.agent import benchmark as bm
    from delfin.agent import benchmark_runner as br

    office = [t for t in bm.load_tasks()
              if getattr(t, "task_class", "") in ("office", "office_solo")]
    assert len(office) >= 20
    assert {PASS_SHAPE, FAIL_SHAPE} <= {t.id for t in office}
    assert callable(br.run_suite)


# --------------------------------------------------------------------------
# the acceptance: end to end with the fake model, record on disk
# --------------------------------------------------------------------------

def test_the_script_measures_each_shape_three_times_with_a_fake_model(
        tmp_path, monkeypatch, capsys):
    rc = _main(["--dry-run", "--repeats", "3",
                "--task", f"{PASS_SHAPE},{FAIL_SHAPE}",
                "--out", str(tmp_path / "rec.json")], monkeypatch)
    assert rc == 0, "a fully measured population must exit 0"
    record = json.loads((tmp_path / "rec.json").read_text(encoding="utf-8"))

    # Identity fields the acceptance names (model, commit, repeats).
    assert record["kind"].startswith("dry-run")
    assert record["model"] == "scripted-fake"
    assert record["repeats"] == 3 and record["commit"]
    assert record["n_shapes"] == 2

    per_shape = record["shapes"]
    assert set(per_shape) == {PASS_SHAPE, FAIL_SHAPE}
    for shape in per_shape.values():
        assert shape["n_samples"] == 3 and shape["n_unmeasured"] == 0
        assert len(shape["per_run_success"]) == 3
        assert len(shape["per_run_wall_s"]) == 3
        assert len(shape["per_run_tokens"]) == 3
        assert shape["per_run_wall_s"][0] > 0  # a real clock, not zeros
    # The scripted answer passes the ask-when-ambiguous grader and fails
    # the graded-on-tool-use one — a constant "all pass" or "all fail"
    # harness would tie here; only the real graders split them.
    assert per_shape[PASS_SHAPE]["per_run_success"] == [True] * 3
    assert per_shape[PASS_SHAPE]["n_passed"] == 3
    assert per_shape[FAIL_SHAPE]["per_run_success"] == [False] * 3
    assert per_shape[FAIL_SHAPE]["n_passed"] == 0

    # The suite rate is over the MEASURED attempts of the selected
    # population: 3 of 6, with the same Wilson interval the per-task
    # aggregation uses — not a hand-copied pair of numbers.
    from delfin.agent import benchmark as bm
    assert record["measured_attempts"] == 6
    assert record["suite_pass_rate"] == pytest.approx(0.5)
    lo, hi = bm.wilson_interval(3, 6)
    assert record["suite_ci95"] == [round(lo, 4), round(hi, 4)]
    assert (tmp_path / "rec.json").exists()
    assert "suite pass rate" in capsys.readouterr().out


def test_the_record_follows_the_baseline_record_vocabulary(tmp_path,
                                                           monkeypatch):
    """office_baseline.json is what `bench gate` reads; the new record
    speaks the same field vocabulary (plus the per-repeat columns), so a
    reader knows what every column means."""
    _main(["--dry-run", "--repeats", "1", "--task", PASS_SHAPE,
           "--out", str(tmp_path / "r.json")], monkeypatch)
    rec = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))
    baseline_top = set(json.loads(
        (ROOT / "tests" / "fixtures" / "office_baseline.json")
        .read_text(encoding="utf-8")))
    assert {"model", "measured_at", "commit", "mode", "repeats"} <= (
        baseline_top & set(rec))
    shape = rec["shapes"][PASS_SHAPE]
    assert {"n_samples", "n_passed", "per_run_success"} <= set(shape)


# --------------------------------------------------------------------------
# the population: every office AND office_solo shape (solo twins included)
# --------------------------------------------------------------------------

def test_the_population_is_every_office_and_office_solo_shape():
    from delfin.agent import bench_office_rate as bor
    from delfin.agent import benchmark as bm

    loaded = {t.id: getattr(t, "task_class", "")
              for t in bm.load_tasks()
              if getattr(t, "task_class", "") in bor.OFFICE_CLASSES}
    picked = {t.id: t.task_class for t in bor.office_shapes()}
    assert picked == loaded, (
        "the rate's population drifted from load_tasks()'s office "
        "classes — a dropped class silently shrinks the statistic")
    solo = {i for i, c in picked.items() if c == "office_solo"}
    assert solo and all(i.startswith("o1_solo_") for i in solo)


def test_a_task_pattern_matching_nothing_is_a_refusal_that_names_it():
    from delfin.agent import bench_office_rate as bor

    with pytest.raises(SystemExit) as caught:
        bor.main(["--dry-run", "--task", "office_nope_xyz"])
    assert "office_nope_xyz" in str(caught.value)
    assert "no office shape matches" in str(caught.value)


# --------------------------------------------------------------------------
# unmeasured attempts: never a rate, never a silent smaller population
# --------------------------------------------------------------------------

def test_unmeasured_attempts_never_produce_a_rate(tmp_path, monkeypatch,
                                                  capsys):
    """The endpoint that answers with a transport error and no tool call
    measured nothing (benchmark.is_unmeasured). The record must say so —
    rate null, n_unmeasured counted — and the run must exit non-zero,
    not print a rate over the shapes that happened to answer."""
    from delfin.agent import bench_office_rate as bor

    def dead_endpoint(engine, prompt, *, max_tokens=4096):
        return {"text": "", "tool_calls": [], "input_tokens": 0,
                "output_tokens": 0, "error": "server connection error "
                "after retries (no deployments available)"}

    monkeypatch.chdir(ROOT)
    rc = bor.main(["--dry-run", "--repeats", "2", "--task", PASS_SHAPE,
                   "--out", str(tmp_path / "r.json")],
                  run_once=dead_endpoint)
    assert rc == 1, "a population with no measured attempt is not a pass"
    rec = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))
    assert rec["suite_pass_rate"] is None
    assert rec["measured_attempts"] == 0
    shape = rec["shapes"][PASS_SHAPE]
    assert shape["n_samples"] == 0 and shape["n_unmeasured"] == 2
    assert shape["per_run_success"] == [False, False]
    assert "not fully measured" in capsys.readouterr().err


def test_a_below_floor_repeat_count_warns(tmp_path, monkeypatch, capsys):
    from delfin.agent import bench_office_rate as bor

    assert bor.MIN_REPEATS == 3
    monkeypatch.chdir(ROOT)
    rc = bor.main(["--dry-run", "--repeats", "2", "--task", PASS_SHAPE,
                   "--out", str(tmp_path / "r.json")])
    assert rc == 0  # plumbing check allowed; the warning says it is short
    assert "below the floor 3" in capsys.readouterr().err


# --------------------------------------------------------------------------
# the documented product route: python -m from the checkout root
# --------------------------------------------------------------------------

def test_the_python_m_route_runs_end_to_end(tmp_path):
    """The docstring's exact spelling, as a real process: this is the
    command the committed record and the real-run probe use."""
    out = tmp_path / "rec.json"
    proc = subprocess.run(
        [sys.executable, "-m", "delfin.agent.bench_office_rate",
         "--dry-run", "--repeats", "1", "--task", FAIL_SHAPE,
         "--out", str(out)],
        cwd=str(ROOT), env={**child_env(tmp_path), "PYTHONPATH": str(ROOT)},
        capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-800:]
    rec = json.loads(out.read_text(encoding="utf-8"))
    assert rec["model"] == "scripted-fake"
    assert rec["shapes"][FAIL_SHAPE]["per_run_success"] == [False]


# --------------------------------------------------------------------------
# the branches the land-stage mutation duty found unpinned
# --------------------------------------------------------------------------

def test_each_replicate_is_reported_as_it_lands(tmp_path, monkeypatch, capsys):
    """``measure``'s ``_on_replicate`` calls the progress callback for every
    replicate: without it the terminal prints no per-replicate line and a
    long measurement looks hung."""
    rc = _main(["--dry-run", "--repeats", "1", "--task", PASS_SHAPE,
                "--out", str(tmp_path / "r.json")], monkeypatch)
    assert rc == 0
    out = capsys.readouterr().out
    assert f"[P] {PASS_SHAPE}" in out
    assert "rep 1/1" in out


def test_an_explicit_model_never_consults_the_configured_default(
        tmp_path, monkeypatch):
    """A ``--model`` on the command line wins before the settings fallback:
    ``default_model`` must not be consulted at all."""
    from delfin.agent import bench_office_rate as bor

    def explode():
        raise AssertionError("default_model consulted although --model was given")

    monkeypatch.setattr(bor, "default_model", explode)
    monkeypatch.setattr(bor, "measure", lambda *a, **k: {
        "suite_pass_rate": 1.0, "suite_ci95": [0.0, 1.0],
        "measured_attempts": 1,
        "shapes": {PASS_SHAPE: {"n_samples": 1, "error": ""}}})
    monkeypatch.chdir(ROOT)
    rc = bor.main(["--model", "some-model", "--repeats", "3",
                   "--task", PASS_SHAPE,
                   "--out", str(tmp_path / "r.json")])
    assert rc == 0


def test_no_model_and_no_configured_default_is_a_refusal(tmp_path, monkeypatch,
                                                         capsys):
    """With settings naming no model and no flag, the run refuses with exit
    2 and says so instead of measuring under an empty model."""
    from delfin.agent import bench_office_rate as bor

    monkeypatch.setattr(bor, "default_model", lambda: ("", ""))

    def should_not_run(*a, **k):
        raise AssertionError("measure ran with no model resolved")

    monkeypatch.setattr(bor, "measure", should_not_run)
    monkeypatch.chdir(ROOT)
    rc = bor.main(["--repeats", "3", "--task", PASS_SHAPE,
                   "--out", str(tmp_path / "r.json")])
    assert rc == 2
    assert "no model" in capsys.readouterr().err


def test_the_floor_itself_is_not_a_below_floor_warning(tmp_path, monkeypatch,
                                                       capsys):
    """The warning is for fewer than MIN_REPEATS: exactly the floor is not a
    warning."""
    from delfin.agent import bench_office_rate as bor

    assert bor.MIN_REPEATS == 3
    monkeypatch.chdir(ROOT)
    rc = bor.main(["--dry-run", "--repeats", str(bor.MIN_REPEATS),
                   "--task", PASS_SHAPE, "--out", str(tmp_path / "r.json")])
    assert rc == 0
    assert "below the floor" not in capsys.readouterr().err


def test_a_fixture_lock_refusal_names_itself_and_exits_three(tmp_path,
                                                             monkeypatch,
                                                             capsys):
    """The fixture lock's refusal is a queue, not a crash: exit 3 with the
    holder named on stderr."""
    from delfin.agent import bench_office_rate as bor
    from delfin.agent.benchmark_runner import BenchmarkRunInProgress

    def locked(*a, **k):
        raise BenchmarkRunInProgress("another run holds the fixtures (pid 123)")

    monkeypatch.setattr(bor, "measure", locked)
    monkeypatch.chdir(ROOT)
    rc = bor.main(["--dry-run", "--repeats", "3", "--task", PASS_SHAPE,
                   "--out", str(tmp_path / "r.json")])
    assert rc == 3
    assert "office-rate not started" in capsys.readouterr().err


def test_any_other_error_is_not_swallowed(tmp_path, monkeypatch):
    """An exception that is not the fixture lock propagates out of main()
    instead of being turned into a bogus record."""
    from delfin.agent import bench_office_rate as bor

    def boom(*a, **k):
        raise ValueError("boom")

    monkeypatch.setattr(bor, "measure", boom)
    monkeypatch.chdir(ROOT)
    with pytest.raises(ValueError, match="boom"):
        bor.main(["--dry-run", "--repeats", "3", "--task", PASS_SHAPE,
                  "--out", str(tmp_path / "r.json")])
