"""Archive mode: same seed -> same bytes; the budget is still the only meter.

RED ON THE BASE FOR THE REASON IT NAMES: the base's ``RunConfig`` raises
``TypeError: unexpected keyword argument 'mode'``, so every test here fails
there. The control passes on both trees.

What is asserted, and what would make each assertion fail:

* determinism through the PRODUCT: ``delfin chemdarwin run --mode archive``
  twice into two directories writes identical bytes (the same check
  ``test_chemdarwin_run_reaches_the_delfin_entry_point`` makes for the GA;
  a run record that embedded a wall clock or walked a set would differ);
* the GA's bytes are untouched: with the default mode, the record contains
  no ``mode`` and no ``archive`` key -- if the new record section leaked
  into GA mode, the shipped determinism pins would silently widen;
* budget ceiling: ``budget_used <= budget`` at budgets 4, 8, 12 and 40 in
  archive mode; the loop uses the same ``oracle.exhausted`` condition;
* a repeat is a cache hit: the duplicate seed list scores ``CCO`` once,
  ``cache_hits >= 1``, and the budget still bounds real calls;
* the archive never scores: it holds no oracle, and the ONLY thing in
  archive mode that consumes budget is the run's own BudgetedOracle --
  asserted by counting budget against oracle_calls directly.
"""

from __future__ import annotations

import io
import json
from contextlib import redirect_stderr, redirect_stdout

import pytest

from delfin.chemdarwin.archive import NicheMap  # noqa: F401  (file-level
# import of the new module keeps this whole file red on the base at
# collection, not merely at run time: ModuleNotFoundError on the archive)
from delfin.chemdarwin.run import Run, RunConfig
from delfin.main import main as delfin_main

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]


def test_control_the_delfin_entry_point_still_runs_the_ga(tmp_path):
    """No archive name anywhere; passes on base and branch alike."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = delfin_main(["chemdarwin", "run", "--oracle", "qed",
                            "--budget", "5", "--seed", "3",
                            "--out", str(tmp_path)])
    assert code == 0
    assert (tmp_path / "run.json").exists()


def _cli_archive(argv_extra, out_dir):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = delfin_main(["chemdarwin", "run", "--oracle", "qed",
                            "--budget", "16", "--seed", "3",
                            "--out", str(out_dir), "--mode", "archive",
                            "--archive-bins", "8", *argv_extra])
    assert code == 0, out.getvalue() + err.getvalue()
    return (out_dir / "run.json").read_bytes()


def test_archive_mode_through_the_cli_is_byte_deterministic(tmp_path):
    """The acceptance criterion's words: same seed, same record bytes."""
    a = _cli_archive([], tmp_path / "a")
    b = _cli_archive([], tmp_path / "b")
    assert a == b, "two archive runs with one seed wrote different bytes"
    record = json.loads(a)
    assert record["mode"] == "archive"
    assert record["archive"]["empty_cells"], "map with no empty cells proves nothing"


def test_the_archive_flags_reach_the_run_and_the_record(tmp_path):
    raw = _cli_archive(["--archive-axis", "logp"], tmp_path / "c")
    record = json.loads(raw)
    assert record["archive"]["axes"] == ["logp"], (
        "the CLI flag was parsed but never reached the map")


def test_ga_mode_writes_no_archive_section_at_all():
    record = Run(RunConfig(seed=3, budget=9, oracle="qed",
                           seeds=SEEDS)).execute()
    assert "mode" not in record and "archive" not in record, (
        "the archive section leaked into the shipped GA record")


def test_an_unknown_mode_is_refused_by_name():
    """The ValueError names the shipped modes; the CLI's argparse never
    lets a bad --mode through, but a library caller gets the same answer."""
    with pytest.raises(ValueError) as caught:
        RunConfig(seed=1, budget=4, oracle="qed", seeds=SEEDS,
                  mode="qual")
    assert "qual" in str(caught.value)
    assert "archive" in str(caught.value)


@pytest.mark.parametrize("budget", [4, 8, 12, 40])
def test_the_budget_is_never_exceeded_in_archive_mode(budget):
    record = Run(RunConfig(seed=1, budget=budget, oracle="qed",
                           seeds=SEEDS, mode="archive",
                           archive_bins=8)).execute()
    assert record["budget_used"] <= budget
    real = [c for c in record["oracle_calls"] if not c["cached"]]
    assert len(real) == record["budget_used"], (
        "the record's budget_used drifted from its own real-call list")


def test_a_repeat_is_a_cache_hit_in_archive_mode():
    record = Run(RunConfig(seed=1, budget=40, oracle="qed",
                           seeds=["CCO", "CCO"] + SEEDS[1:],
                           mode="archive", archive_bins=8)).execute()
    assert record["cache_hits"] >= 1, (
        "a duplicated seed was scored twice: BudgetedOracle bypassed")


def test_the_archive_itself_holds_no_oracle_and_draws_no_rng():
    """No second scoring or entropy source, by construction.

    The rule 'the archive decides WHERE, never WHAT' is structural, not a
    promise -- but the module's PROSE names an oracle to deny scoring, so
    the check reads the code, not the docstrings: no import of random, and
    no name or attribute anywhere in the executable tree containing either
    word. An import of ``random`` or an ``oracle.score`` call would appear
    here; the sentence saying it never happens would not.
    """
    import ast
    import inspect

    tree = ast.parse(inspect.getsource(
        __import__("delfin.chemdarwin.archive", fromlist=["NicheMap"])))
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = ([a.name for a in node.names]
                     + [getattr(node, "module", "") or ""])
            assert not any("random" in n or "oracle" in n for n in names), (
                f"the archive imports {names}: scoring or a second RNG "
                f"crept into the placement layer")
        if isinstance(node, ast.Attribute):
            assert "oracle" not in node.attr.lower()
        if isinstance(node, ast.Name):
            assert "random" not in node.id.lower() and \
                   "oracle" not in node.id.lower()
