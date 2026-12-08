"""The lander's test duty is the tests that consume the change, not the suite.

The field case (w85, 2026-11-30): a lander of a ten-package wave ran the
FULL fast suite itself, in chunks, several times -- hours of the wave's
critical path, over 1000 result files in its scratch -- while CI runs the
same suite on the PR anyway. The land stage now provides the duty as code:

* ``land.consuming_tests`` selects the test files that consume the change,
  mechanically from the diff (the branch's own test files plus every test
  whose text imports or names a changed product module);
* ``land.test_duty`` runs them once on the branch and once on the base
  (a ``git archive``), compares test by test, and records the phase's
  wall-clock seconds into the run's event log (kind ``land_tests``);
* ``delfin-agent swarm wave land-test RUN MEMBER`` is the product entry
  point that reaches both.

Every test drives the product entry point the lander runs --
``cli_swarm.run_args`` over ``build_parser`` (the route
``delfin-agent swarm wave land-test`` takes) -- or, for the selection
rules, the stage function the CLI calls. Each states the input that would
make it fail. The control case (a pre-existing failure on both sides) is
what shows the comparison is not a blanket.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import cli_swarm
from delfin.agent.cli import build_parser
from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w96t", "zz-land"

_BASE_TEST = "def test_old():\n    assert True\n"
#: The branch's own test, green wherever it exists.
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"
#: A test that fails on EVERY tree: the pre-existing failure the comparison
#: must report as the base's, not the branch's.
_ALWAYS_RED = "def test_pre_existing():\n    assert False, 'red on the base too'\n"
#: A fixture whose name begins ``test``: pytest never collects it, but a naive
#: walk of ``test*`` defs did, and the node id it emitted aborted the run.
_WITH_FIXTURE = (
    "\n\nimport pytest\n"
    "\n\n@pytest.fixture\ndef tests_only_tree():\n    return {}\n")
#: The same name as a member of a ``Test*`` class. pytest does not collect it
#: either, but the walker has a SECOND branch for class bodies, and a guard
#: only on the module-level branch leaves this one emitting the same
#: unresolvable id -- measured: the class-branch mutant alone survived.
_WITH_CLASS_FIXTURE = (
    "\n\nimport pytest\n"
    "\n\nclass TestGroup:\n"
    "    @pytest.fixture\n"
    "    def tests_only_tree(self):\n"
    "        return {}\n"
    "\n"
    "    def test_inside_the_class(self):\n"
    "        assert 1 + 1 == 2\n")
#: A fixture spelled with the DIRECT import, ``from pytest import fixture``,
#: so the decorator is a bare ``ast.Name`` and not a ``pytest.fixture``
#: attribute. ``_is_fixture`` names both spellings, and a suite that only ever
#: writes ``@pytest.fixture`` leaves the bare-name branch untested -- measured:
#: that branch alone was the mutant the stage reported as surviving.
_WITH_BARE_FIXTURE = (
    "\n\nfrom pytest import fixture\n"
    "\n\n@fixture\ndef tests_only_tree():\n    return {}\n")


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def _member_product(*lines: str) -> str:
    return "".join(line + "\n" for line in lines)


@pytest.fixture
def wave_tree(tmp_path, monkeypatch):
    """A member worktree on a branch, a run directory, every path redirected.

    The base commit holds ``delfin/agent/swarm/keeper.py`` (no consumer) and
    ``tests/test_old.py``; the branch changes ``keeper.py``, adds
    ``tests/test_new.py`` (green) and ``tests/test_pre_existing.py`` (red
    everywhere) and a consuming test naming the changed module. This is the
    planted case the proof measures on: exactly one product file with ONE
    consuming test file plus the branch's own tests -- and everything else
    of the suite left unselected.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "delfin" / "agent" / "swarm").mkdir(parents=True)
    (wt / "delfin" / "other").mkdir(parents=True)
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person",
           "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"), "HOME": str(tmp_path),
           "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "delfin" / "agent" / "swarm" / "__init__.py").write_text("")
    (wt / "delfin" / "other" / "__init__.py").write_text("")
    (wt / "delfin" / "agent" / "swarm" / "keeper.py").write_text("VALUE = 1\n")
    (wt / "delfin" / "other" / "stranger.py").write_text("VALUE = 2\n")
    (wt / "tests" / "test_old.py").write_text(_BASE_TEST)
    (wt / "tests" / "test_consumes_keeper.py").write_text(
        _member_product("from delfin.agent.swarm import keeper",
                        "def test_consumes():",
                        "    assert keeper.VALUE == 1"))
    (wt / "tests" / "test_consumes_stranger.py").write_text(
        _member_product("from delfin.other import stranger",
                        "def test_other():",
                        "    assert stranger.VALUE == 2"))
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    # The branch: changes keeper.py, adds its own green test, adds a
    # pre-existing red test, leaves stranger.py and its consumer alone.
    (wt / "delfin" / "agent" / "swarm" / "keeper.py").write_text("VALUE = 11\n")
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    (wt / "tests" / "test_pre_existing.py").write_text(_ALWAYS_RED)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "change keeper", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main"}}}}))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    monkeypatch.setattr(wave, "_state_path",
                        lambda r: run / "state.json")
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _land_test(wave_tree, capsys, expect_code=None):
    """The product entry: `delfin-agent swarm wave land-test RUN MEMBER`.

    ``--no-selfcheck``: these tests measure the CONSUMING DUTY alone. The verb
    also runs the lander's self-check (``land.land_check``), which needs the
    cage and is measured by tests/test_the_harness_runs_the_landers_self_check.py;
    here the fake ``run_branch_code`` writes JUnit reports, which is not a
    measurement the self-check could make.
    """
    ns = build_parser().parse_args(
        ["swarm", "wave", "land-test", wave_tree["run"], wave_tree["tid"],
         "--no-selfcheck"])
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr().out
    if expect_code is not None:
        assert code == expect_code, out
    return code, out


def _junit(path: Path, cases: list[tuple[str, str]]) -> None:
    """A report where the second element says the outcome: ``fail`` writes a
    ``<failure>`` child, anything else a plain (green) case."""
    rows, failures = [], 0
    for cls, name in cases:
        if name.endswith("(fail)"):
            failures += 1
            rows.append(f'<testcase classname="{cls}" name="{name[:-6]}">'
                        f"<failure>red</failure></testcase>")
        else:
            rows.append(f'<testcase classname="{cls}" name="{name}"/>')
    path.write_text(f'<testsuite tests="{len(cases)}" failures="{failures}" '
                    f'errors="0" skipped="0">{"".join(rows)}</testsuite>')


# -- the selection ------------------------------------------------------------


def test_the_selection_picks_the_changed_module_consumers_and_own_tests(wave_tree):
    """Red on the base: `consuming_tests` does not exist there. Here it must
    select the branch's own two test files plus the ONE file that imports
    keeper -- and NOT the test of the module the branch did not touch."""
    got, why = pr_bot.consuming_tests(wave_tree["wt"], "origin/main")
    assert why == "", why
    assert got == ["tests/test_consumes_keeper.py", "tests/test_new.py",
                   "tests/test_pre_existing.py"], got


def test_a_test_of_an_untouched_module_is_not_selected(wave_tree):
    """The input that would fail a blanket selector: stranger.py's consumer.
    Selecting it would be running the suite by another name."""
    got, _ = pr_bot.consuming_tests(wave_tree["wt"], "origin/main")
    assert "tests/test_consumes_stranger.py" not in got


def test_the_selection_changes_when_the_diff_changes(wave_tree):
    """A branch that also touches stranger.py must pull its consumer in:
    the selection follows the diff, not a frozen list."""
    (wave_tree["wt"] / "delfin" / "other" / "stranger.py").write_text("VALUE = 22\n")
    _git("add", "-A", cwd=wave_tree["wt"])
    _git("commit", "-qm", "also change stranger", cwd=wave_tree["wt"])
    got, _ = pr_bot.consuming_tests(wave_tree["wt"], "origin/main")
    assert "tests/test_consumes_stranger.py" in got


def test_a_branch_that_changes_nothing_selects_nothing(wave_tree):
    """The empty case: nothing beyond the base says so, it does not guess."""
    got, why = pr_bot.consuming_tests(wave_tree["wt"], "HEAD")
    assert got == [] and "changes nothing" in why


# -- the duty through the product entry ---------------------------------------


def test_the_duty_runs_the_selected_tests_and_compares_with_the_base(
        wave_tree, capsys, monkeypatch):
    """Red on the base: `land-test` is refused there as an unknown verb; on
    the branch it runs the selection on both trees and reports the red that
    is on BOTH sides as pre-existing, and the branch green."""
    reports: dict[str, list[tuple[str, str]]] = {}

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        side = "base" if "delfin-land-duty-base" in str(
            [p for p in write] and tree) or "duty-base" in str(tree) else "branch"
        xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
        reports.setdefault(side, [])
        # The branch side: every selected test. The base side: the same,
        # except test_the_change does not exist there (pytest collects it
        # as an error -- a JUnit error, which the comparison must treat as
        # a base-side red, so the branch's green is its own).
        cases = [(f"tests.test_consumes_keeper", "test_consumes"),
                 ("tests.test_new", "test_the_change"),
                 ("tests.test_pre_existing", "test_pre_existing")]
        if side == "base":
            cases = [(c, n) for c, n in cases if n != "test_the_change"]
        for c, n in cases:
            reports[side].append((c, n))
        _junit(xml, [(f"tests.{c.split('.')[-1]}", n) for c, n in cases])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    code, out = _land_test(wave_tree, capsys, expect_code=0)
    # The selection ran, not the suite: the reports carry exactly the three
    # selected files' cases, on both sides.
    assert set(reports) == {"branch", "base"}, sorted(reports)
    branch_cases = {n for _, n in reports["branch"]}
    assert branch_cases == {"test_consumes", "test_the_change",
                            "test_pre_existing"}
    assert "3 consuming test file(s)" in out
    assert "pre-existing" not in out or "pre-existing (red on" not in out


def test_a_failure_on_both_sides_is_reported_as_pre_existing(
        wave_tree, capsys, monkeypatch):
    """The control case: a red test present on both trees is the base's, and
    the duty does not refuse the branch for it. Fails on a comparison that
    treats every branch-side red as the branch's."""
    calls: list[str] = []

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        calls.append(str(tree))
        xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
        # Red on BOTH trees: the comparison must call it pre-existing.
        cases = [("tests.test_pre_existing", "test_pre_existing(fail)")]
        _junit(xml, cases)
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    code, out = _land_test(wave_tree, capsys, expect_code=0)
    assert out.count("pre-existing (red on origin/main too)") == 1, out
    assert "THIS BRANCH" not in out
    assert len(calls) == 2, calls  # once on the branch, once on the base


def test_a_failure_only_the_branch_has_is_reported_as_the_branchs(
        wave_tree, capsys, monkeypatch):
    """The red that the control clears nothing for: branch-only red is the
    branch's, and the verb exits 1."""
    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
        cases = [("tests.test_new", "test_the_change"),
                 ("tests.test_pre_existing", "test_pre_existing(fail)")]
        if "duty-base" not in str(tree):
            cases.append(("tests.test_new", "test_the_branchs_own_break(fail)"))
        _junit(xml, cases)
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    code, out = _land_test(wave_tree, capsys, expect_code=1)
    assert "THIS BRANCH" in out and "test_the_branchs_own_break" in out


def test_the_duty_records_the_wall_clock_in_the_run_events(
        wave_tree, capsys, monkeypatch):
    """Item 2: the phase's seconds reach the run's event log, written by the
    stage (wave.record), not retyped by the lander."""
    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
        _junit(xml, [("tests.test_new", "test_the_change")])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    code, out = _land_test(wave_tree, capsys, expect_code=0)
    events = json.loads((wave_tree["root"] / wave_tree["run"] /
                         "events.jsonl").read_text().splitlines()[-1])
    assert events["kind"] == "land_tests"
    assert isinstance(events["seconds"], (int, float)) and events["seconds"] >= 0
    assert events["n_tests"] == 3  # the selected FILES, not the suite


def test_a_duty_that_cannot_record_the_budget_fails_closed(
        wave_tree, capsys, monkeypatch):
    """A wall-clock number that reached no event log is not a measurement:
    the verb says so and exits 1."""
    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        xml = Path(next(c for c in cmd if c.startswith("--junitxml=")).split("=", 1)[1])
        _junit(xml, [("tests.test_new", "test_the_change")])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    monkeypatch.setattr(wave, "record",
                        lambda *a, **k: (_ for _ in ()).throw(OSError("no log")))
    code, out = _land_test(wave_tree, capsys, expect_code=1)
    assert "did not reach the run's event log" in out


def test_a_member_without_a_record_is_refused_by_name(wave_tree, capsys):
    """`land-test` on a member id that is not in the run's state names it."""
    ns = build_parser().parse_args(
        ["swarm", "wave", "land-test", wave_tree["run"], "no-such"])
    code = cli_swarm.run_args(ns)
    out = capsys.readouterr()
    assert code == 1
    assert "no member record" in out.err


# -- the control: existing behaviour, green on BOTH sides ----------------------


def test_control_the_land_verb_still_parses_and_routes():
    """A control that passes on the base and on the branch: the existing
    `swarm wave land` verb still parses and dispatches. Without it the file
    could not tell a broken parser from the new duty."""
    ns = build_parser().parse_args(["swarm", "wave", "land", "some-run"])
    assert ns.swarm_cmd == "wave" and ns.wave_cmd == "land"
    assert ns.runs == ["some-run"]


# -- the surfaces a person reads ----------------------------------------------


def test_the_event_shows_the_test_phase_seconds_to_a_reader():
    """A wave report that renders the event shows the budget: the seconds,
    the number of consuming files and the branch's own failures -- so how
    long landing took is a fact the lead can read, not a number to re-derive."""
    from delfin.agent.swarm import lead
    line = lead.format_event({"kind": "wave_land_tests", "run": RUN,
                              "member": TID, "seconds": 42.5,
                              "n_tests": 7, "own": 0})
    assert "test_phase_s=42.5" in line
    assert "consuming files: 7" in line
    # And the reader of a different event kind sees none of it.
    plain = lead.format_event({"kind": "wave_realrun", "run": RUN,
                               "member": TID, "seconds": 1})
    assert "test_phase_s" not in plain


def test_the_composed_lander_brief_says_the_duty_and_names_the_verb():
    """The lander's brief carries the duty AS ITS TEXT (what the lander
    reads), and no longer tells it to run the full suite."""
    from delfin.agent.swarm import compose
    spec = {"packages": [{"id": "p1", "title": "t", "body": "b"}],
            "arms": [{"provider": "a", "model": "m1"}],
            "integrator": {"provider": "a", "model": "m1"},
            "lander": {"provider": "a", "model": "m1"},
            "reviewer": {"provider": "b", "model": "m2"},
            "fixer": {"provider": "a", "model": "m1"},
            "base": "origin/main"}
    tasks = {t["id"]: t for t in compose.compose("w1", spec["packages"], **{
        k: spec[k] for k in ("arms", "integrator", "lander", "reviewer",
                             "fixer", "base")})}
    brief = tasks["zz-land"]["brief"]
    assert "land-test" in brief, brief[:400]
    assert "TEST DUTY" in brief
    assert "FULL test suite once" not in brief
    assert "full suite is CI's" in brief or "FULL test suite is CI's" in brief


@pytest.fixture
def member_wt(tmp_path, monkeypatch):
    """A member worktree whose branch changes ONLY ``tests/``, and deletes one.

    The field case (2026-12-07, this wave's lander): a bundle that replaces one
    repo-wide invariant suite with another touches nothing under ``delfin/``,
    so ``consuming_tests`` takes its tests-only path. ``git diff --name-only``
    lists the DELETED file, which the branch's ``tests/`` no longer holds, and
    pytest aborts the whole selection with exit 4 -- the duty then reports no
    verdict at all.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "delfin").mkdir()
    (wt / "tests").mkdir()
    env = {"GIT_AUTHOR_NAME": "person", "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person",
           "GIT_COMMITTER_EMAIL": "person@example.org",
           "GIT_CONFIG_GLOBAL": str(tmp_path / "gitconfig"),
           "HOME": str(tmp_path), "PATH": os.environ["PATH"]}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    _git("init", "-q", "-b", "main", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "delfin" / "__init__.py").write_text("")
    (wt / "tests" / "test_replaced.py").write_text(_BASE_TEST)
    (wt / "tests" / "test_kept.py").write_text(_BASE_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    # The branch: deletes one test, adds another, touches no product module.
    _git("rm", "-q", "tests/test_replaced.py", cwd=wt)
    (wt / "tests" / "test_added.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "replace a suite", cwd=wt)
    return {"root": tmp_path, "wt": wt}


def test_a_deleted_test_is_not_handed_to_the_run(member_wt, monkeypatch):
    """The SELECTION names a deleted suite; the RUN is not handed it.

    Two contracts meet here and they are not the same one. The selection keeps
    the deleted name, because naming a removal is what lets a reader see it
    (``landcheck.removed_invariants`` reports it as a finding of its own). The
    pytest argv cannot take it: the file is not in the branch's tree, so pytest
    aborts the whole run with exit 4 and the duty reports no verdict at all.

    This drives ``land.test_duty`` -- the function the land stage runs -- and
    reads the argv it hands to the run, so it measures the change rather than
    re-deriving the filter. The input that makes it fail: the run gets the
    selection verbatim, and ``tests/test_replaced.py`` is in that argv although
    the branch deleted it. Measured on this wave's bundle as "the report has no
    test case for a selection of 51 (exit 4); nothing was measured".
    """
    seen: dict[str, list[str]] = {}

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        side = "base" if "duty-base" in str(tree) else "branch"
        seen[side] = [c for c in cmd if c.startswith("tests/")]
        xml = Path(next(c for c in cmd if c.startswith("--junitxml="))
                   .split("=", 1)[1])
        _junit(xml, [("tests.test_x", "test_ok")])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    got = pr_bot.test_duty(member_wt["wt"], "origin/main")
    branch_argv = seen.get("branch") or []
    # The removed suite is named by the selection, so a reader learns of it...
    assert "tests/test_replaced.py" in got["tests"], got["tests"]
    # ...and it is not handed to the run, which is what made pytest exit 4.
    assert "tests/test_replaced.py" not in branch_argv, branch_argv
    assert "tests/test_added.py" in branch_argv, branch_argv


def test_a_fixture_is_not_counted_as_an_added_test(member_wt):
    """A ``@pytest.fixture`` named ``test_...`` is not a test function.

    INPUT THAT FAILS IT: a bundle whose new suite carries a fixture called
    ``tests_only_tree``. ``landcheck.added_tests`` walked every ``test*``
    ``def`` and emitted its node id, but pytest never COLLECTS a fixture, so
    the added-test step handed pytest ``...::tests_only_tree`` -- an id no run
    can resolve. pytest answered exit 4 and the duty reported no verdict at
    all ("the report has no test case for a selection of 11; nothing was
    measured", this wave's bundle, 2026-12-07). The walker now mirrors what
    pytest collects; the fixture stays out and the real tests stay in.
    """
    from delfin.agent.swarm import landcheck as lc

    wt = member_wt["wt"]
    (wt / "tests" / "test_added.py").write_text(_NEW_TEST + _WITH_FIXTURE)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a fixture beside the test", cwd=wt)

    got = lc.added_tests(wt, "refs/remotes/origin/main")
    assert "tests/test_added.py::tests_only_tree" not in got, got
    assert "tests/test_added.py::test_the_change" in got, got


def test_a_fixture_inside_a_test_class_is_not_counted_either(member_wt):
    """The walker has a second branch for class bodies; a guard on one is not a guard.

    INPUT THAT FAILS IT: a new suite carrying ``TestGroup`` with a
    ``@pytest.fixture`` called ``tests_only_tree`` and one real test method.
    ``added_tests`` walks class bodies through its own condition, so a fixture
    guard applied only to the module-level branch still emits
    ``tests/test_added.py::TestGroup::tests_only_tree`` -- an id pytest cannot
    resolve, which aborts the whole selection with exit 4. Measured on this
    branch: negating the class-branch guard alone left this behaviour unchanged
    until this test existed.
    """
    from delfin.agent.swarm import landcheck as lc

    wt = member_wt["wt"]
    (wt / "tests" / "test_added.py").write_text(_NEW_TEST + _WITH_CLASS_FIXTURE)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a class-nested fixture", cwd=wt)

    got = lc.added_tests(wt, "refs/remotes/origin/main")
    assert "tests/test_added.py::TestGroup::tests_only_tree" not in got, got
    assert "tests/test_added.py::TestGroup::test_inside_the_class" in got, got

def test_a_fixture_imported_by_name_is_not_counted_either(member_wt):
    """The bare ``@fixture`` spelling reaches a different branch of the guard.

    INPUT THAT FAILS IT: a new suite carrying ``from pytest import fixture`` and
    a ``tests_only_tree`` decorated with the bare name. The decorator is then an
    ``ast.Name``, not a ``pytest.fixture`` attribute, and ``_is_fixture`` names
    both spellings for that reason. Every case in this file wrote the attribute
    spelling, so negating the bare-name branch changed nothing and the stage
    reported that line as the surviving mutant.

    Measured: negating the bare-name branch leaves the walker emitting
    ``tests/test_added.py::tests_only_tree``, an id pytest cannot resolve, which
    aborts the selection with exit 4.
    """
    from delfin.agent.swarm import landcheck as lc

    wt = member_wt["wt"]
    (wt / "tests" / "test_added.py").write_text(_NEW_TEST + _WITH_BARE_FIXTURE)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add a bare-decorated fixture", cwd=wt)

    got = lc.added_tests(wt, "refs/remotes/origin/main")
    assert "tests/test_added.py::tests_only_tree" not in got, got
    assert "tests/test_added.py::test_the_change" in got, got


def test_a_listing_that_cannot_run_refuses_instead_of_running_unguarded(
        member_wt, monkeypatch):
    """A guard that cannot list the deletions must refuse, not run blind.

    The run is filtered by what git records as deleted. If that listing RAISES
    -- a git that is missing, a worktree mid-archive, a permission it does not
    have -- there is no way to tell a measurable file from one the branch
    removed, so the only honest answer is a refusal. Failing OPEN here (the
    mutant: ``except Exception: deleted = set()``) leaves every other test in
    this file green and hands pytest a name it cannot resolve, which is the
    exit 4 this whole guard exists to prevent: a gate that cannot measure
    would report a run that measured nothing.

    INPUT THAT FAILS IT: make the deleted-path listing raise; the duty must
    return ``ok: False`` with a reason and must never reach the cage (which
    would have run pytest over an unguarded selection).
    """
    reached: list[str] = []

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        reached.append(str(tree))
        raise AssertionError("the cage must not be reached when the guard "
                             "cannot list the deletions")

    real_git = pr_bot.git

    def boom(args, wt, **kwargs):
        # Only the DELETED-PATH listing fails: the selection is computed by
        # other git calls, and those must still answer, or this would measure
        # a broken worktree instead of the guard under test.
        if "--diff-filter=D" in list(args):
            raise OSError("git is not there")
        return real_git(args, wt, **kwargs)

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    monkeypatch.setattr(pr_bot, "git", boom)
    got = pr_bot.test_duty(member_wt["wt"], "origin/main")
    assert got["ok"] is False, got
    assert "cannot be listed" in (got.get("why") or ""), got
    assert not reached, reached


def test_a_listing_that_answers_with_an_error_refuses_too(member_wt, monkeypatch):
    """A git that RETURNS an error is a listing that could not run, as one that raises.

    ``land.git`` goes through ``safe_git.run`` and hands back the completed
    process; it does not raise on a non-zero exit. The guard read only
    ``stdout`` and treated an empty one as "nothing deleted", so an error exit
    -- an unknown base, a broken worktree -- passed as a clean listing.

    INPUT THAT FAILS IT: the deleted-path listing exits 128 with no output; the
    duty must refuse with the same reason as for a listing that raises, and
    must not reach the cage.
    """
    reached: list[str] = []

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        reached.append(str(tree))
        raise AssertionError("the cage must not be reached when the listing "
                             "answered with an error")

    real_git = pr_bot.git

    def failing(args, wt, **kwargs):
        if "--diff-filter=D" in list(args):
            return subprocess.CompletedProcess(list(args), 128, "",
                                               "fatal: bad revision")
        return real_git(args, wt, **kwargs)

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    monkeypatch.setattr(pr_bot, "git", failing)
    got = pr_bot.test_duty(member_wt["wt"], "origin/main")
    assert got["ok"] is False, got
    assert "cannot be listed" in (got.get("why") or ""), got
    assert not reached, reached


def test_a_control_side_with_nothing_to_run_does_not_run_the_whole_suite(
        member_wt, monkeypatch):
    """The base run is handed test paths, or it is not run at all.

    Each side is filtered by its own tree, and a test file the branch ADDS is
    not in the base's archive. When every selected file is new, the base side's
    list is empty -- and ``pytest`` with no path collects its default: the
    whole suite of the base tree, inside the cage, for up to the duty's
    timeout. The branch's failures then have no base result, which already
    counts them as the branch's own, so the control has nothing to add.

    INPUT THAT FAILS IT: a branch whose only consuming test is a file it adds;
    the base run must not be started with no test path, nor handed the new
    file (absent from the base tree: exit 4, no verdict).
    """
    wt = member_wt["wt"]
    # Back to the base, then a branch that only ADDS a test file.
    _git("reset", "-q", "--hard", "refs/remotes/origin/main", cwd=wt)
    (wt / "tests" / "test_only_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add one suite", cwd=wt)

    runs: dict[str, list[str]] = {}

    def fake_run(cmd, tree, *, env=None, timeout=1800, write=()):
        side = "base" if "duty-base" in str(tree) else "branch"
        runs[side] = [c for c in cmd if c.startswith("tests/")]
        # A path the tree does not hold is pytest's exit 4: no verdict.
        runs[side + "_absent"] = [c for c in runs[side]
                                  if not (Path(tree) / c).is_file()]
        xml = Path(next(c for c in cmd if c.startswith("--junitxml="))
                   .split("=", 1)[1])
        _junit(xml, [("tests.test_only_new", "test_the_change")])
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(pr_bot, "run_branch_code", fake_run)
    got = pr_bot.test_duty(wt, "origin/main")
    assert runs.get("branch") == ["tests/test_only_new.py"], runs
    assert "base" not in runs or runs["base"], (
        "the base run was started with no test path, which pytest answers by "
        f"collecting the whole suite: {runs}")
    assert not runs.get("base_absent"), (
        "the base run was handed a file the base tree does not hold, which "
        f"pytest answers with exit 4: {runs}")
    assert got["ok"] is True, got


def test_a_decorator_named_fixture_from_elsewhere_does_not_hide_a_test(member_wt):
    """Only pytest's own ``fixture`` takes a ``test_*`` def out of the count.

    The walker skips a fixture because pytest never collects one. It matched
    the decorator by its last NAME, so any callable called ``fixture`` -- a
    helper module's no-op, ``something.fixture`` -- took a real test out of
    ``added_tests`` while pytest still collects and runs it. The added-test
    step (a new test must be red on the base) then never judged it.

    INPUT THAT FAILS IT: a new suite defining ``def fixture(f): return f`` and
    decorating its only test with it; the test must still be counted.
    """
    from delfin.agent.swarm import landcheck as lc

    wt = member_wt["wt"]
    (wt / "tests" / "test_added.py").write_text(
        "import helpers\n\n\n"
        "def fixture(f):\n    return f\n\n\n"
        "@fixture\ndef test_hidden_by_a_local_decorator():\n    assert True\n\n\n"
        "@helpers.fixture\ndef test_hidden_by_a_module_attribute():\n"
        "    assert True\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "decorate tests with a homemade fixture", cwd=wt)

    got = lc.added_tests(wt, "refs/remotes/origin/main")
    assert "tests/test_added.py::test_hidden_by_a_local_decorator" in got, got
    assert "tests/test_added.py::test_hidden_by_a_module_attribute" in got, got


def test_pytest_fixture_under_an_alias_is_still_a_fixture(member_wt):
    """The stricter match keeps every spelling pytest itself honours.

    ``import pytest as pt`` with ``@pt.fixture``, and ``from pytest import
    fixture as fx`` with ``@fx(...)``: pytest does not collect either, so the
    walker must not emit them (an id pytest cannot resolve aborts the run).
    """
    from delfin.agent.swarm import landcheck as lc

    wt = member_wt["wt"]
    (wt / "tests" / "test_added.py").write_text(
        "import pytest as pt\nfrom pytest import fixture as fx\n\n\n"
        "@pt.fixture\ndef tests_by_alias():\n    return 1\n\n\n"
        "@fx(scope='module')\ndef tests_by_renamed_import():\n    return 2\n\n\n"
        + _NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "aliased fixtures", cwd=wt)

    got = lc.added_tests(wt, "refs/remotes/origin/main")
    assert "tests/test_added.py::tests_by_alias" not in got, got
    assert "tests/test_added.py::tests_by_renamed_import" not in got, got
    assert "tests/test_added.py::test_the_change" in got, got
