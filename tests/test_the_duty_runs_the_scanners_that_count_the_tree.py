"""The lander's test duty includes the repo's ENUMERATOR scanners.

The field case (PR #1012, w113, found by the deep review and NOT by the
lander): the member branch added two benchmark tasks. Two repo-wide scanners
that COUNT the benchmark pack --
``tests/test_every_capability_is_measured.py`` and
``tests/test_every_task_that_writes_writes_where_it_belongs.py`` -- went red
asserting their own totals, and CI found it, not the lander.

Why the duty missed it, three ways and each one mechanical:

  * both files are UNCHANGED by the branch, so the "changed tests" rule
    cannot select them;
  * both READ the tree instead of importing the changed benchmark setup, so
    the import/dotted-path needle scan cannot select them either;
  * ``land.INVARIANT_SUITES`` is a hand-written list of seven, and neither
    was on it.

The product fix: ``land.ENUMERATOR_GLOB`` (``tests/test_every_*.py``),
selected from the branch's own listing beside ``INVARIANT_SUITES``. Measured
on the five real replay branches, selection goes 451->476 (w62), 44->82
(w67), 11->50 (w113), 9->48 (w112), 44->82 (w126): 25-39 files, ~1% of the
suite, not the whole-suite run a directory needle would give.

A HARDER NEEDLE WAS MEASURED AND REFUTED, and the first test below is what
refuses it: neither defect file names
``delfin/agent/pack/benchmark/setup/``, and the coarser form that would match
(``delfin/agent/``) selects 367-413 of ~3500 test files. The scenario is
planted at the SHAPE (a scanner that counts a tree the diff grows and that
names none of the changed modules), which is what the rule has to catch.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w113e", "zz-enum"

#: The changed product path, deliberately in a package the planted scanner
#: does NOT name -- the whole point of the field case.
CHANGED = "delfin/agent/pack/benchmark/tasks_w113.yaml"
CHANGED_DIR = "delfin/agent/pack/benchmark"

#: The repo convention the fix selects on, planted verbatim in the mini tree.
SCANNER = "tests/test_every_capability_is_measured.py"

#: A scanner that counts the benchmark pack and asserts a total -- and that
#: names NEITHER ``delfin/agent/pack/benchmark`` nor any module the diff
#: touches. Written from the real file's shape: it reads the tree, it does not
#: import the product, and its assertion is a number.
PLANTED_SCANNER = '''\
"""Planted scanner: counts the benchmark pack, names no product module."""

from pathlib import Path

TASKS = Path(__file__).resolve().parents[1] / "delfin" / "agent" / "pack" / \\
    "benchmark"


def test_the_number_of_tasks_is_the_one_that_was_measured():
    """The input that fails it: one more task file than the recorded total."""
    got = len(sorted(TASKS.glob("tasks_*.yaml")))
    assert got == 2, f"{got} task files, the measured total was 2"
'''

BASE_CALLER = '''\
"""A plant so the mini tree has a product module the diff can change."""


def pack_size():
    return 1
'''


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def planted_tree(tmp_path, monkeypatch):
    """A member worktree that adds a benchmark task its scanner counts.

    Base: two task files and a GREEN planted scanner (total 2), a caller
    module, nothing else. The branch adds the THIRD task file and changes
    nothing else: no test of its own, and the scanner's TEXT never names the
    changed directory. That is exactly w113's shape, reduced to two files.
    """
    wt = tmp_path / "wt"
    pack = wt / CHANGED_DIR
    pack.mkdir(parents=True)
    (wt / "tests").mkdir()
    for d in ("delfin", "delfin/agent", "delfin/agent/swarm"):
        (wt / d).mkdir(parents=True, exist_ok=True)
        (wt / d / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "caller.py").write_text(BASE_CALLER)
    (pack / "tasks_one.yaml").write_text("id: one\n")
    (pack / "tasks_two.yaml").write_text("id: two\n")
    (wt / SCANNER).write_text(PLANTED_SCANNER)
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person",
           "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    # The branch: one more task file. The scanner is untouched.
    (pack / "tasks_three.yaml").write_text("id: three\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a benchmark task", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main"}}}}))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(wave, "_state_path", lambda r: run / "state.json")
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _land_test(tree, capsys, expect_code=None, no_selfcheck=True):
    """The product entry: `delfin-agent swarm wave land-test RUN MEMBER`.

    ``--no-selfcheck`` (the route's own switch) is the default HERE: these
    suites measure the CONSUMING-test duty, and the self-check is a second,
    independent duty with its own suite. Without it the command also runs
    ``land.land_check``, and on a host where the cage CAN be built (this one
    cannot) that adds its own pytest runs -- the ``len(seen) == 2`` assertions
    below then measured the cage, not the comparison, and the test was red
    exactly where the product works. Machine-independent: the duty under test
    is the only one that runs, on every host.
    """
    argv = ["swarm", "wave", "land-test", tree["run"], tree["tid"]]
    if no_selfcheck:
        argv.append("--no-selfcheck")
    ns = build_parser().parse_args(argv)
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr().out
    if expect_code is not None:
        assert code == expect_code, out
    return code, out


def _real_pytest_runner(monkeypatch, seen):
    """Replace ONLY the cage call with an uncaged real pytest run.

    ``test_duty`` runs branch code through ``run_branch_code`` (the cage); a
    unit sandbox cannot build a bwrap namespace, so the suite replaces that
    one boundary and runs the selected tests for REAL on the tree it is
    handed. Selection, archiving, comparison and the event record all run
    their product code.
    """
    def run(cmd, tree, *, env=None, timeout=1800, write=()):
        seen.append([str(tree), list(cmd)])
        return subprocess.run(cmd, cwd=str(tree), capture_output=True,
                              text=True, timeout=timeout)
    monkeypatch.setattr(pr_bot, "run_branch_code", run)
    return seen


# -- the selection rule ---------------------------------------------------------


def test_the_scanner_that_counts_the_changed_tree_is_selected(planted_tree):
    """Red on the base, for the named reason: there the selection for this
    diff is EMPTY -- no test imports the changed directory and the scanner
    names no module at all, so the suite the diff breaks is never run. On
    this branch the scanner is in the selection.

    Failing input: a selection that needs the changed path to appear in the
    scanner's text (the refuted directory-needle rule), or one that leaves
    the enumerators out of the constant."""
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "origin/main")
    assert why == "", why
    assert SCANNER in got, (
        f"the duty selected {got} for a diff that adds a benchmark task: the "
        "enumerator that counts the pack is not in its own test duty")


def test_the_planted_scanner_really_goes_red_on_the_branch(planted_tree):
    """The assertion above is worthless if the planted scanner is not
    actually red on the branch. Plain pytest, nonzero exit -- the total must
    no longer hold."""
    r = subprocess.run(
        [os.environ.get("PYTHON", "python3"), "-m", "pytest", "-q",
         "-p", "no:cacheprovider", SCANNER],
        cwd=str(planted_tree["wt"]), capture_output=True, text=True)
    assert r.returncode != 0, (
        "the planted scanner did not go red on a branch that grows the pack, "
        "so the scenario proves nothing:\n" + r.stdout)
    assert "task files" in r.stdout, r.stdout


def test_the_planted_scanner_is_green_on_the_base(planted_tree):
    """Control, green on BOTH sides: on the base commit the same scanner
    passes. Together with the test above this is the red/green pair that
    makes the failure the BRANCH's own rather than pre-existing."""
    base = planted_tree["root"] / "base-check"
    shutil.copytree(planted_tree["wt"], base)
    _git("checkout", "-q", "origin/main", cwd=base)
    r = subprocess.run(
        [os.environ.get("PYTHON", "python3"), "-m", "pytest", "-q",
         "-p", "no:cacheprovider", SCANNER],
        cwd=str(base), capture_output=True, text=True)
    assert r.returncode == 0, (
        "the planted scanner is not green on the base, so its red on the "
        "branch is not the branch's doing:\n" + r.stdout)


def test_the_duty_reports_the_scanner_as_the_branchs_own(
        planted_tree, capsys, monkeypatch):
    """Red on the base, for the named reason: there ``land-test`` answers this
    member with ZERO consuming test files -- a branch that breaks a repo-wide
    enumerator passes a duty that never ran it. Here the duty runs the
    scanner on both trees and files its failure as THIS branch's own (green
    on the base archive, red on the branch).

    Failing input: a selection without the enumerator, or a comparison that
    files the branch's own red away as pre-existing."""
    seen = _real_pytest_runner(monkeypatch, [])
    code, out = _land_test(planted_tree, capsys, expect_code=1)
    assert "1 consuming test file(s)" in out, out
    assert "THIS BRANCH" in out, out
    assert "test_the_number_of_tasks_is_the_one_that_was_measured" in out, out
    assert "pre-existing" not in out, out
    # It really ran pytest twice: branch tree, then the base archive.
    assert len(seen) == 2, seen
    assert str(planted_tree["wt"]) in seen[0][0]
    assert "delfin-land-duty-base" in seen[1][0]


# -- controls, green on BOTH sides ------------------------------------------------


def test_control_a_branch_that_changes_nothing_still_selects_nothing(
        planted_tree):
    """The enumerator rule must not turn the duty into a suite run: a member
    whose HEAD equals the base selects NOTHING and says so -- on the base
    code and on the branch code alike."""
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "HEAD")
    assert got == [] and "changes nothing" in why, (got, why)


def test_control_a_clean_bundle_selects_but_reports_no_findings(
        planted_tree, capsys, monkeypatch):
    """Control, green on BOTH sides: a bundle whose scanner still passes is
    selected and runs clean -- no row is filed against the branch. This is
    the never-worse case: the extra files cost wall time, they do not invent
    a failure on a clean branch.

    The exit code is NOT pinned here: with the cage unavailable the stage
    holds every bundle regardless of its tests (``self-check: NOT MADE``), so
    the code says that, not the cleanliness. The claim under test is the one
    that must hold either way -- the enumerator is selected, and it is not
    reported as the branch's own failure.
    """
    (planted_tree["wt"] / CHANGED_DIR / "tasks_three.yaml").unlink()
    (planted_tree["wt"] / CHANGED_DIR / "notes.md").write_text("a doc\n")
    _git("add", "-A", cwd=planted_tree["wt"])
    _git("commit", "-qm", "a change the pack total survives", cwd=planted_tree["wt"])
    _real_pytest_runner(monkeypatch, [])
    code, out = _land_test(planted_tree, capsys)
    # Still selected (the rule did not drop it) ...
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "origin/main")
    assert SCANNER in got, (why, got)
    # ... and it runs clean, so nothing is filed against the branch.
    assert "THIS BRANCH" not in out, out
    assert "1 consuming test file(s)" in out, out
    assert "green on the branch" in out, out


# -- the constant is a real file pattern of this repo -----------------------------


def test_the_enumerator_glob_names_files_this_repo_has():
    """A glob no file matches is a capability nothing reaches: vacuously true
    on the base (no constant), non-vacuously true here. The input that fails
    it is a renamed convention or a typo'd pattern."""
    import fnmatch
    glob = getattr(pr_bot, "ENUMERATOR_GLOB", "")
    tracked = subprocess.run(
        ["git", "ls-files", "tests/"],
        cwd=str(__import__("pathlib").Path(__file__).resolve().parents[1]),
        capture_output=True, text=True).stdout.split()
    hits = [t for t in tracked if fnmatch.fnmatchcase(t, glob)] if glob else []
    assert len(hits) >= 5, (
        f"ENUMERATOR_GLOB={glob!r} matches {len(hits)} tracked test files; the "
        "repo's convention is `test_every_*.py` and it selects dozens")
