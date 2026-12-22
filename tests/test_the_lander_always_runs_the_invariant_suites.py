"""The lander's test duty ALWAYS includes the repo-wide invariant suites.

The field case (PR #969, 2026-12-01, measured): a member branch grew
``delfin/agent/swarm/land.py`` by 187 lines; a row in
``tests/fixtures/unmounted_capabilities.txt`` still anchored its definition
at the old line, so
``tests/test_the_unmounted_ledger_points_at_live_code.py`` went red -- and
CI found it, not the lander. Why: ``land.consuming_tests`` selects the
tests that CONSUME the diff, and that suite imports nothing of land.py --
no diff can ever select it, while the diff is exactly what breaks it.

The product fix (this branch): ``land.INVARIANT_SUITES`` names the repo-wide
suites in one place, and ``consuming_tests`` adds the ones the branch's own
tree holds to every non-empty selection. These tests drive the SAME entry
the lander runs -- ``cli_swarm.run_args`` over ``build_parser``, the route
``delfin-agent swarm wave land-test RUN MEMBER`` takes -- on a planted mini
repo whose branch shifts a ledger-anchored definition WITHOUT touching the
ledger. On the base the duty selects nothing for that branch and reports a
clean pass it never tested; on the branch it selects the ledger suite, runs
it for real, and names the failure as the branch's own.

Each test states the input that would make it fail. The controls (an
empty-diff member; a tests-only member) are green on BOTH sides -- they
show the fix did not turn the duty into a full-suite run and did not break
the old selection.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w98i", "zz-plant"

#: The real repo's ledger suite, planted verbatim into the mini tree so the
#: duty runs the SAME code CI runs -- not a stand-in that mimics it.
LEDGER_TEST = "tests/test_the_unmounted_ledger_points_at_live_code.py"

#: The planted product module: ``calibration_record`` is its one definition.
#: The branch RENAMES it and leaves the ledger row naming the old name (it
#: used to prepend three comment lines and leave the row's ``:5`` stale -- a
#: line anchor, which the ledger no longer reads: 2026-12-08 the row's anchor
#: became the symbol's NAME, so only a rename or a move can break a row now,
#: and a plain line shift must NOT. That line-shift case is pinned by
#: ``tests/test_the_ledger_anchors_a_row_by_the_symbols_name.py``.)
PLANTED_LAND = """\
# planted copy of a product module
from __future__ import annotations


def calibration_record(model: str):
    \"\"\"Planted definition; the ledger anchors this name.\"\"\"
    return None
"""
RENAME = "calibration_record"
RENAMED_TO = "calibration_record_v2"

PLANTED_LEDGER = (
    "# A planted ledger with the SAME row format as the real one.\n"
    "test-only\tcalibration_record\tdelfin/agent/swarm/land.py\n"
)


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def planted_tree(tmp_path, monkeypatch):
    """A member worktree whose ONLY change renames a ledger-anchored symbol.

    Base commit: planted ``delfin/agent/swarm/land.py`` (calibration_record
    its one definition), a ledger fixture naming it, a verbatim copy of the
    real ledger suite, and one old green test. The branch commit RENAMES the
    definition and touches NOTHING else -- no test of the branch's own, no
    consumer of land anywhere. A row is anchored by the symbol's NAME now, so
    a rename is what breaks it (a plain line shift must not; pinned in
    ``tests/test_the_ledger_anchors_a_row_by_the_symbols_name.py``). The
    input that would break the old duty and not the new one is exactly this
    shape: a product-only diff that no ``tests/`` file imports.
    """
    wt = tmp_path / "wt"
    (wt / "delfin" / "agent" / "swarm").mkdir(parents=True)
    (wt / "tests" / "fixtures").mkdir(parents=True)
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person",
           "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "delfin" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "swarm" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "swarm" / "land.py").write_text(PLANTED_LAND)
    (wt / "tests" / "fixtures" / "unmounted_capabilities.txt").write_text(
        PLANTED_LEDGER)
    shutil.copyfile(Path(__file__).resolve().parents[1] / LEDGER_TEST,
                    wt / LEDGER_TEST)
    (wt / "tests" / "test_old.py").write_text("def test_old():\n    assert True\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    # The branch: RENAME the definition and leave the ledger row naming the
    # old name. That is the rot a name anchor catches; a line shift is no
    # longer one.
    land_p = wt / "delfin" / "agent" / "swarm" / "land.py"
    land_p.write_text(land_p.read_text().replace(RENAME, RENAMED_TO))
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "rename the definition, forget the ledger", cwd=wt)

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

    ``test_duty`` runs branch code through ``run_branch_code`` (the cage);
    the unit sandbox here cannot build a bwrap namespace -- measured on this
    host in this session: ``bwrap: loopback: Failed RTM_NEWADDR: Permission
    denied`` -- so the unit suite replaces that one boundary, exactly as the
    sibling suite does, but runs the selected tests for REAL on the tree it
    is handed (worktree or base archive) instead of faking the report.
    Nothing else is stubbed: selection, archiving, comparison and the
    event record all run their product code.
    """
    def run(cmd, tree, *, env=None, timeout=1800, write=()):
        seen.append([str(tree), list(cmd)])
        return subprocess.run(cmd, cwd=str(tree), capture_output=True,
                              text=True, timeout=timeout)
    monkeypatch.setattr(pr_bot, "run_branch_code", run)
    return seen


# -- the selection rule ---------------------------------------------------------


def test_a_product_only_diff_still_selects_the_ledger_suite(planted_tree):
    """Red on the base, for the named reason: there the selection for this
    diff is EMPTY -- no test consumes the planted module, so the suite that
    the diff actually breaks is never run. On the branch the ledger suite
    is in the selection, and it is the only thing in it."""
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "origin/main")
    assert why == "", why
    assert LEDGER_TEST in got, (
        f"the duty selected {got} for a diff that renames a ledger-anchored "
        "symbol: the suite the diff breaks is not in its own test duty")
    assert got == [LEDGER_TEST], got


def test_the_planted_shift_really_breaks_the_selected_suite(planted_tree):
    """The assertion above is worthless if the planted tree is not actually
    red: run the selected suite on the branch with plain pytest and require
    a nonzero exit -- the ledger row must no longer resolve."""
    r = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
         LEDGER_TEST],
        cwd=str(planted_tree["wt"]), capture_output=True, text=True)
    assert r.returncode != 0, "the planted shift did not break the ledger " \
        "suite, so the scenario proves nothing"
    assert "calibration_record" in r.stdout


# -- the duty through the product entry ------------------------------------------


def test_the_duty_reports_the_ledger_shift_as_the_branchs_own(
        planted_tree, capsys, monkeypatch):
    """Red on the base, for the named reason: there ``land-test`` answers
    this member with ZERO consuming test files -- a branch that breaks a
    repo-wide invariant passes a duty that never ran it. On the branch the
    duty runs the ledger suite on both trees and reports its case as a
    failure THIS branch causes (green on the base archive, red on the
    branch). Failing input: selection without the invariant, or a
    comparison that files the branch's own red away as pre-existing."""
    seen = _real_pytest_runner(monkeypatch, [])
    code, out = _land_test(planted_tree, capsys, expect_code=1)
    assert "1 consuming test file(s)" in out, out
    assert "THIS BRANCH" in out, out
    assert "test_a_row_anchor_lands_on_its_definition" in out, out
    assert "pre-existing" not in out, out
    # It really ran pytest twice: branch tree, then the base archive.
    assert len(seen) == 2, seen
    assert str(planted_tree["wt"]) in seen[0][0]
    assert "delfin-land-duty-base" in seen[1][0]


# -- controls, green on BOTH sides ------------------------------------------------


def test_control_a_branch_that_changes_nothing_still_selects_nothing(
        planted_tree):
    """The invariant list must not turn the duty into a suite run: a member
    whose HEAD equals the base selects NOTHING and says so -- on the base
    code and on the branch code alike."""
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "HEAD")
    assert got == [] and "changes nothing" in why, (got, why)


def test_control_a_tests_only_branch_still_selects_its_own_test(planted_tree):
    """The old rule keeps working: a branch that only adds a test file
    selects that file on both sides (the branch additionally rides the
    invariant suite -- asserted as a superset, never required)."""
    t = planted_tree["wt"] / "tests" / "test_member_added.py"
    t.write_text("def test_added():\n    assert True\n")
    _git("add", "-A", cwd=planted_tree["wt"])
    _git("commit", "-qm", "add a test", cwd=planted_tree["wt"])
    got, why = pr_bot.consuming_tests(planted_tree["wt"], "origin/main")
    assert why == "", why
    assert "tests/test_member_added.py" in got, got


def test_a_listed_test_the_worktree_no_longer_has_is_not_a_read_error(planted_tree):
    """A replay measures an older tip (``rev``) in a worktree that has moved
    on: a test file the tip lists and a later commit deleted is not in the
    worktree. The guard derivation reads the listed files the worktree HAS;
    handing it the missing one raised "cannot read tests/..." and ended the
    whole selection."""
    wt = planted_tree["wt"]
    tip = _git("rev-parse", "HEAD", cwd=wt).strip()
    _git("rm", "-q", "tests/test_old.py", cwd=wt)
    _git("commit", "-qm", "a later commit deletes a listed test", cwd=wt)
    assert not (wt / "tests" / "test_old.py").exists()
    selected, why = pr_bot.consuming_tests(wt, "origin/main", rev=tip)
    assert why == ""
    assert LEDGER_TEST in selected
    assert "tests/test_old.py" not in selected


def test_the_named_invariant_suites_are_files_of_the_repo():
    """The list may not name a suite that does not exist (a name nothing
    runs is the field case one layer up). Vacuously true where the product
    has no such list yet (the base); non-vacuously true here -- the input
    that fails it is an INVARIANT_SUITES entry not tracked in tests/."""
    tracked = set(subprocess.run(
        ["git", "ls-files", "tests/"],
        cwd=str(Path(__file__).resolve().parents[1]),
        capture_output=True, text=True).stdout.split())
    named = set(getattr(pr_bot, "INVARIANT_SUITES", ()))
    missing = sorted(named - tracked)
    assert not missing, f"INVARIANT_SUITES names untracked files: {missing}"
    assert LEDGER_TEST in named or not named
