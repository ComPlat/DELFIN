"""A REWORK lands on an incremental check: the delta is measured, the rest carried.

Measured this week: the land duty takes 6000-8000 s (this week's
``zz-land.landtest_result.json`` records) and re-ran in FULL after every rework
round — even a one-function rework after a review that asked for one wording.
The full suite runs in CI on the pull request anyway; what the duty owes a
rework round is the delta, and the earlier verdicts kept.

``delfin/agent/swarm/land_delta.py`` (new on this branch — every test here is
RED on the base because that module does not exist there) decides and builds
the delta; ``landcheck.run`` runs it and records the mode. What stays FULL:
no earlier harness record, an earlier record that was not clean, a head that
does not descend from the measured one (a rebase), a base that moved more than
``land_delta.BASE_MOVED_LIMIT`` commits or moved a file of the bundle's line,
a delta touching conftest/pytest-config/the test harness, or the
``agent.swarm.land_check_incremental`` switch turned off.

The bundles run through the product's own paths: the E2E test drives
``landcheck.main`` (the argv the detached duty process runs) with
``branch_cage.available`` and ``run_caged`` replaced by real pytest, on the
planted repository the self-check suite uses (the cage cannot be built on a
test host — w131's measured finding). The mode-decision tests drive
``land_delta.decide`` on a planted git history; production reaches the same
function through ``run``.

The stated limit (accepted, item 17): a rework that breaks a test OUTSIDE the
delta's import graph is not seen by the duty — CI on the pull request is.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_the_harness_runs_the_landers_self_check import (  # noqa: E402
    RUN, TID, Repo, _git, _real_pytest,
)

from delfin.agent.swarm import landcheck  # noqa: E402
from delfin.agent.swarm import wave  # noqa: E402

#: Main's module and suite: ``flip`` EXISTS with the behaviour the bundle fixes,
#: so the bundle's test is red on the base as a FAILURE (not an import error) —
#: the shape w67 established for "red on the base".
GUARD = ('def allow(x):\n    if x > 0:\n        return "yes"\n    return "no"\n'
         '\n\ndef flip(flag):\n    if flag:\n        return True\n    return True\n')
TEST_GUARD = ("from delfin.guard import allow\n\n\n"
              "def test_allow_uses_the_bound():\n    assert allow(1) == 'yes'\n")
CORE = ('def choose(x):\n    if x >= 5:\n        return "five"\n    return "less"\n')
TEST_CORE = ("from delfin.core import choose\n\n\n"
             "def test_choose_uses_the_bound():\n    assert choose(5) == 'five'\n")

#: The bundle's change: ``flip`` returns what it is given, and its test pins
#: both answers (red on the base: flip(True) is wrong there).
GUARD_FIXED = ('def allow(x):\n    if x > 0:\n        return "yes"\n    return "no"\n'
               '\n\ndef flip(flag):\n    if flag:\n        return True\n    return False\n')
#: The rework rewrites the whole ``flip`` body: its three decisive lines (the
#: condition and both returns) are the delta's mutants, and both test lines
#: follow — every mutant of the reworked lines is killed by the reworked test.
GUARD_REWORKED = ('def allow(x):\n    if x > 0:\n        return "yes"\n    return "no"\n'
                  '\n\ndef flip(flag):\n    if flag is True:\n        return False\n'
                  '    return True\n')
CORE_EXTENDED = (CORE + '\n\ndef scale(x):\n    if x > 10:\n        return "big"\n'
                 '    return "small"\n')
TEST_BUNDLE = ("from delfin.guard import flip\n\n\n"
               "def test_flip_answers_what_it_gets():\n"
               "    assert flip(True) is True\n    assert flip(False) is False\n")
TEST_REWORKED = ("from delfin.guard import flip\n\n\n"
                 "def test_flip_answers_what_it_gets():\n"
                 "    assert flip(True) is False\n    assert flip(False) is True\n")

#: The full duty's consuming selection on the planted tree: the bundle's own
#: test file, the two suites whose text names a module the bundle touched, and
#: nothing else (the tree has no whole-tree guard).
FULL_SELECTION = ["tests/test_bundle.py", "tests/test_core.py", "tests/test_guard.py"]
#: The rework touches only guard.py and the bundle's test: test_core.py is
#: outside the delta's import graph, and its verdict is CARRIED.
DELTA_SELECTION = ["tests/test_bundle.py", "tests/test_guard.py"]


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _with_main_modules(repo) -> None:
    """Main gains both modules and their suites; the bundle branch follows."""
    repo.advance_main("delfin/guard.py", GUARD)
    repo.advance_main("tests/test_guard.py", TEST_GUARD)
    repo.advance_main("delfin/core.py", CORE)
    repo.advance_main("tests/test_core.py", TEST_CORE)
    _git("merge", "-q", "--no-edit", "main", cwd=repo.wt)


def _bundle_head(repo) -> str:
    """The first bundle head: fix ``flip``, extend ``core``, add its test."""
    repo.change("delfin/guard.py", GUARD_FIXED)
    repo.change("delfin/core.py", CORE_EXTENDED)
    repo.change("tests/test_bundle.py", TEST_BUNDLE)
    return repo.commit("the bundle fixes flip and extends scale")


def _reworked_head(repo) -> str:
    """The rework round: ONE function's answers flip, its test follows."""
    repo.change("delfin/guard.py", GUARD_REWORKED)
    repo.change("tests/test_bundle.py", TEST_REWORKED)
    return repo.commit("rework: flip returns the other way")


def _clean_record(repo, head: str) -> dict:
    """The harness's own CLEAN record for ``head``, as a finished full duty left it."""
    base_sha = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    rec = {"head": head, "base_sha": base_sha, "findings": [], "ok": True,
           "tests": list(FULL_SELECTION), "own": [], "pre_existing": [],
           "not_red": [], "pins_lines": [], "survived": [], "killed": [],
           "mutants_applied": 0, "seconds": 6400.0,
           "cage": {"available": True, "why": ""}, "mode": "full"}
    assert landcheck.write_record(RUN, TID, rec)
    return rec


def _spied_real_pytest(calls):
    def run(python, tree, tests, *, tag, limit, **kw):
        calls.append((tag, [str(t) for t in tests]))
        return _real_pytest(python, tree, tests, tag=tag, limit=limit)
    return run


def _drive_duty(repo, monkeypatch, calls):
    """Run the DETACHED DUTY's own entry (``landcheck.main`` argv) on this tree.

    The cage cannot be built here (w131), so the availability probe and the
    runner are replaced by real pytest — the substitution the self-check suite
    established; everything else (mode decision, record read/write, selection,
    findings) is the product's own code.
    """
    from delfin.agent.swarm import branch_cage
    monkeypatch.setattr(branch_cage, "available", lambda *a, **k: (True, ""))
    monkeypatch.setattr(landcheck, "run_caged", _spied_real_pytest(calls))
    code = landcheck.main(["--run", RUN, "--tid", TID,
                           "--worktree", str(repo.wt), "--base", "origin/main"])
    assert code == 0, "the duty process raised instead of answering"
    got = landcheck.read_record(RUN, TID)
    assert got is not None, "the duty wrote no harness record"
    return got


# -- the product path, end to end ---------------------------------------------


def test_a_rework_after_a_clean_record_measures_only_the_delta(repo, monkeypatch):
    """The acceptance case: clean full record, one-function rework.

    Red on main: land_delta does not exist there, and the record carries no
    ``mode`` for any head. Here: mode ``incremental``, the merged run executes
    only the suites that consume the DELTA (test_core.py never runs again),
    the mutants are the reworked lines', and the verdict says which head was
    carried.
    """
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    _clean_record(repo, h1)
    h2 = _reworked_head(repo)
    calls: list = []
    got = _drive_duty(repo, monkeypatch, calls)

    assert got["head"] == h2
    assert got["mode"] == "incremental", got.get("mode_why")
    assert got["mode_why"].startswith("incremental:")
    assert got["tests"] == DELTA_SELECTION, "the duty ran a selection wider than the delta"
    merged = [t for tag, t in calls if tag == "merged"]
    assert merged == [DELTA_SELECTION], "the merged run did not run the delta selection"
    for tag, tests in calls:
        assert not any("test_core" in t for t in tests), (tag, tests)
    # The carried verdict names the head it was measured on.
    assert got["carried"]["head"] == h1
    assert got["carried"]["tests"] == 1
    # The mutation gate measured the REWORK's lines, only those — and the
    # reworked test kills every mutant it was given.
    assert got["mutants_applied"] >= 3, got
    assert got["survived"] == [], got["survived"]
    assert all(m["file"] == "delfin/guard.py" for m in got["killed"]), got["killed"]
    # And the gate still holds the line: nothing outside the delta is claimed
    # clean by this head; what the earlier head measured is marked as such.
    blocking = [f for f in got["findings"]
                if f.startswith("fails only once merged") or f.startswith("not red")]
    assert blocking == [], got["findings"]


def test_a_first_duty_answers_full_and_says_why(repo):
    """Without an earlier record there is nothing to carry: full, with the reason.

    Red on main: the key ``mode`` is not in any duty record there.
    """
    _with_main_modules(repo)
    _bundle_head(repo)
    calls: list = []
    got = landcheck.run(repo.wt, repo.base, run=RUN, tid=TID,
                        caged_pytest=_spied_real_pytest(calls), cage=(True, ""))
    assert got["mode"] == "full"
    assert "no earlier land-check record" in got["mode_why"], got["mode_why"]
    assert got["tests"] == FULL_SELECTION
    assert "carried" not in got, "a full duty has nothing to carry"


def test_the_landers_own_entry_prints_the_mode_and_its_reason(repo, monkeypatch,
                                                              capsys):
    """REAL CALLER: `delfin-agent swarm wave land-test` reports the mode.

    Red on main: no record carries ``mode`` and the verb prints none. Here
    the lander reads, on the line the product prints, that this head was
    measured on the delta and WHY. Only the cage boundary and the separate
    consuming duty are replaced; the mode is ``landcheck.run``'s own answer,
    reached through ``land.land_check`` exactly as the verb's own path does.
    """
    from delfin.agent import cli_swarm
    from delfin.agent.cli import build_parser
    from delfin.agent.swarm import branch_cage
    from delfin.agent.swarm import land as land_mod

    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    _clean_record(repo, h1)
    _reworked_head(repo)
    calls: list = []
    monkeypatch.setattr(branch_cage, "available", lambda *a, **k: (True, ""))
    monkeypatch.setattr(landcheck, "run_caged", _spied_real_pytest(calls))
    monkeypatch.setattr(land_mod, "test_duty", lambda *a, **k: {
        "ok": True, "tests": [], "seconds": 0.0, "pre_existing": [], "own": [],
        "recorded": True, "why": ""})
    ns = build_parser().parse_args(["swarm", "wave", "land-test", RUN, TID])
    cli_swarm.run_args(ns)
    out = capsys.readouterr().out
    assert "  mode: incremental (" in out, out
    assert "incremental:" in out, out


# -- the mode decision, on a planted history ----------------------------------


def _decide(repo, prior, head=None):
    from delfin.agent.swarm import land_delta
    base_sha = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    head = head or _git("rev-parse", "HEAD", cwd=repo.wt).stdout.strip()
    return land_delta.decide(repo.wt, head, base_sha, prior)


def test_a_rework_that_touches_conftest_runs_in_full_naming_it(repo):
    """Red on main: no land_delta. Here: conftest decides what a run REPORTS."""
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    repo.change("tests/conftest.py", "MARK = 1\n")
    repo.commit("rework: the bundle ships a conftest")
    got = _decide(repo, prior)
    assert got["mode"] == "full"
    assert "conftest.py" in got["reason"], got["reason"]


def test_a_rework_that_touches_the_harness_itself_runs_in_full(repo):
    """The test harness's own modules decide what a measurement MEANS."""
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    repo.change("delfin/agent/swarm/junit_cases.py", "def cases(p):\n    return {}\n")
    repo.commit("rework: the harness's report reader changes")
    got = _decide(repo, prior)
    assert got["mode"] == "full"
    assert "junit_cases.py" in got["reason"], got["reason"]


def test_a_dirty_earlier_record_is_never_carried(repo):
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    prior["findings"] = ["not red on the base: tests/test_bundle.py::x"]
    _reworked_head(repo)
    got = _decide(repo, prior)
    assert got["mode"] == "full"
    assert "was not clean" in got["reason"], got["reason"]


def test_a_rebased_head_descends_from_nothing_measured(repo):
    """A rebase rewrites what was measured; the record may not carry across it."""
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    # Amend the rework on top of the FIRST head's parent: h1 is not an ancestor.
    parent = _git("rev-parse", "HEAD~1", cwd=repo.wt).stdout.strip()
    _git("checkout", "-q", "-B", "rewritten", parent, cwd=repo.wt)
    repo.change("delfin/guard.py", GUARD_REWORKED)
    repo.change("tests/test_bundle.py", TEST_REWORKED)
    repo.commit("rebased without the measured head")
    got = _decide(repo, prior)
    assert got["mode"] == "full"
    assert "does not descend" in got["reason"], got["reason"]


def test_a_head_that_did_not_move_measures_in_full(repo):
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    got = _decide(repo, prior, head=h1)
    assert got["mode"] == "full"
    assert "same head" in got["reason"], got["reason"]


@pytest.mark.parametrize("n_commits,expect_incremental", [(2, True), (5, False)])
def test_the_base_moving_further_than_the_limit_refuses_the_delta(
        repo, n_commits, expect_incremental):
    """A moved base is a new merge; a few commits nobody shares are not."""
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    for i in range(n_commits):
        repo.advance_main("notes/unrelated.md", f"note {i}\n")
    _reworked_head(repo)
    got = _decide(repo, prior)
    assert got["mode"] == ("incremental" if expect_incremental else "full"), got
    if not expect_incremental:
        assert f"{n_commits}" in got["reason"], got["reason"]


def test_a_base_that_moved_a_file_of_this_line_refuses_the_delta(repo):
    """ONE commit is enough when it touches a file this line also touches."""
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    repo.advance_main("delfin/core.py", CORE + "\n# a line main added\n")
    _reworked_head(repo)
    got = _decide(repo, prior)
    assert got["mode"] == "full"
    assert "delfin/core.py" in got["reason"], got["reason"]


def test_the_incremental_switch_reaches_the_decision(repo, monkeypatch):
    """``agent.swarm.land_check_incremental``: False is how a host refuses deltas."""
    from delfin.agent.swarm import land
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    _reworked_head(repo)
    assert _decide(repo, prior)["mode"] == "incremental"   # default ON
    monkeypatch.setattr(land, "_swarm_settings",
                        lambda: {"land_check_incremental": False})
    got = _decide(repo, prior)
    assert got["mode"] == "full" and "switched off" in got["reason"], got


def test_the_delta_mutants_sit_on_the_reworked_lines(repo):
    """``select`` is the product's builder (reached through run -> build_plan):

    its mutants are drawn from the DELTA's own diff (guard.py only — the
    earlier head's core.py lines are not mutated again), and its added tests
    are the ones the rework changed. Red on main: no land_delta.
    """
    from delfin.agent.swarm import land_delta
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    base_sha = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    _reworked_head(repo)
    sel = land_delta.select(repo.wt, base_sha, h1)
    assert sel["tests"] == DELTA_SELECTION
    assert sel["added"] == ["tests/test_bundle.py::test_flip_answers_what_it_gets"]
    assert sel["mutants"], "the reworked return lines have no mutant to run"
    changed = landcheck.added_lines(repo.wt, h1)
    for m in sel["mutants"]:
        assert m["file"] == "delfin/guard.py"
        assert m["line"] in changed["delfin/guard.py"], (m, sorted(changed))


# -- the merge, and the gate treating an incremental record exactly alike ------


def test_a_carried_verdict_blocks_exactly_like_a_full_one():
    """An incremental record is a record: the merged findings block the same.

    Pure-dict test of the fold (``land_delta.merge``): an earlier ``own``
    failure outside the delta re-blocks the new head; a justified ``not_red``
    rides with its reason and does NOT re-block; the mutation lists are not
    carried, because the rework's proof must be its own.
    """
    from delfin.agent.swarm import land_delta
    prior_head = "a" * 40
    prior = {"head": prior_head, "own": ["tests/test_old.py::test_x"],
             "pre_existing": ["tests/test_old.py::test_y"],
             "unmeasured_on_base": [],
             "not_red": [{"test": "tests/test_core.py::test_z", "state": "pass",
                          "reason": "a dedup pins behaviour main already has"}],
             "pins_lines": [], "killed": [{"file": "delfin/core.py", "line": 3}],
             "tests": ["tests/test_core.py"]}
    result = {"own": [], "pre_existing": [], "unmeasured_on_base": [],
              "not_red": [], "pins_lines": [], "killed": [], "killed_extra": [],
              "survived": [], "tests_run": 2}
    land_delta.merge(result, prior, ["tests/test_core.py"], prior_head,
                     {"delfin/guard.py", "tests/test_bundle.py"})
    assert result["own"] == ["tests/test_old.py::test_x"]
    assert "fails only once merged with current main: tests/test_old.py::test_x" \
        in landcheck.blocking_findings(result)
    assert result["pre_existing"] == ["tests/test_old.py::test_y"]
    carried = [n for n in result["not_red"] if n.get("carried_from") == prior_head]
    assert carried and carried[0]["reason"], result["not_red"]
    assert not [f for f in landcheck.blocking_findings(result)
                if "not red on the base" in f], landcheck.blocking_findings(result)
    assert result["killed"] == [], "the rework's mutation gate must judge its own mutants"
    assert result["carried"] == {"head": prior_head, "tests": 1,
                                 "pre_existing": 1, "not_red": 1}


def test_delta_files_inside_the_verdict_lists_are_not_carried():
    """A verdict about a file the rework touched is RE-measured, never carried."""
    from delfin.agent.swarm import land_delta
    prior = {"own": ["tests/test_bundle.py::test_flip_answers_what_it_gets"],
             "pre_existing": [], "unmeasured_on_base": [], "not_red": [],
             "pins_lines": [], "killed": [], "tests": []}
    result = {"own": [], "pre_existing": [], "unmeasured_on_base": [],
              "not_red": [], "pins_lines": [], "killed": [], "tests_run": 0}
    land_delta.merge(result, prior, [], "b" * 40,
                     {"delfin/guard.py", "tests/test_bundle.py"})
    assert result["own"] == []


# -- CONTROL (green on the base AND the branch) --------------------------------


def test_the_record_store_still_round_trips_through_the_gate_reader(repo):
    """CONTROL, green on both: the harness record's path, write and read.

    The store moved to ``land_delta`` on this branch and is re-exported, so
    every caller keeps using ``landcheck.read_record``; on main it is
    ``landcheck``'s own. Either way: the file lives under the RUN's directory,
    keyed by nothing a member can write, and a round trip returns the dict.
    """
    rec = {"head": "c" * 40, "findings": [], "mode": "full"}
    assert landcheck.write_record(RUN, TID, rec) is True
    got = landcheck.read_record(RUN, TID)
    assert got == rec
    assert landcheck.record_path(RUN, TID) == wave.run_dir(RUN) / f"{TID}.landtest_result.json"
    assert landcheck.read_record(RUN, "nobody-here") is None


# -- the survivors, each killed by one test -----------------------------------


def test_a_record_without_a_run_writes_nothing_and_says_false():
    """``write_record`` answers False when there is no run to key it to.

    Kills the ``flip_return`` at ``land_delta.write_record``'s
    ``if path is None: return False``: a record whose ``run`` is empty has no
    path (``record_path`` answers None), and the call must say so rather than
    claim a write that never happened.
    """
    from delfin.agent.swarm import land_delta
    assert land_delta.write_record("", TID, {"head": "c" * 40}) is False


def test_a_record_the_store_could_not_write_answers_false(repo, monkeypatch):
    """A write that raises is reported as not written, never as success.

    Kills the ``flip_return`` at ``write_record``'s ``except OSError: return
    False``. A harness record that silently claims to be persisted is the
    "final mark reads a clean record that was never written" path.
    """
    from delfin.agent.swarm import land_delta
    from delfin.agent import state_file

    def boom(*a, **k):
        raise OSError("disk full")

    monkeypatch.setattr(state_file, "write_json_atomic", boom)
    assert land_delta.write_record(RUN, TID, {"head": "c" * 40}) is False


def test_touched_refuses_when_git_cannot_read_the_range(repo):
    """``touched`` raises on a range git refuses; it never returns empty.

    Kills the ``drop_raise`` at ``touched``'s ``if got.returncode != 0: raise
    RuntimeError``: an empty set from a failed git call would read as "the base
    moved nothing", which is the answer the whole incremental decision rests on.
    """
    from delfin.agent.swarm import land_delta
    with pytest.raises(RuntimeError):
        land_delta.touched(repo.wt, "0" * 40, "HEAD")


def test_the_base_moved_limit_is_inclusive_of_the_limit_commit(repo):
    """At the limit the delta still runs; one past it is full.

    Kills the two ``swap_operator`` mutants at ``decide``'s ``if n_moved < 0 or
    n_moved > BASE_MOVED_LIMIT``: ``>=`` would refuse exactly
    ``BASE_MOVED_LIMIT`` commits and ``<=`` would allow one more, so both
    boundaries must be measured.
    """
    from delfin.agent.swarm import land_delta
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    for i in range(land_delta.BASE_MOVED_LIMIT):
        repo.advance_main("notes/unrelated.md", f"note {i}\n")
    _reworked_head(repo)
    at_limit = _decide(repo, prior)
    assert at_limit["mode"] == "incremental", at_limit
    repo.advance_main("notes/unrelated.md", "one more\n")
    over = _decide(repo, prior)
    assert over["mode"] == "full", over
    assert str(land_delta.BASE_MOVED_LIMIT + 1) in over["reason"], over["reason"]


def test_select_refuses_a_selection_that_cannot_be_listed(repo, monkeypatch):
    """A selection that could not be listed refuses; it never returns empty.

    Kills the ``drop_raise`` at ``select``'s ``if why: raise RuntimeError``:
    an empty ``tests`` handed to pytest collects the whole tree, which is
    neither the question asked nor affordable.
    """
    from delfin.agent.swarm import land, land_delta
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    base_sha = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    _reworked_head(repo)
    monkeypatch.setattr(land, "consuming_tests",
                        lambda *a, **k: ([], "the tree could not be listed"))
    with pytest.raises(RuntimeError, match="could not be listed"):
        land_delta.select(repo.wt, base_sha, h1)


def test_a_base_rewound_to_an_ancestor_is_not_a_moved_base(repo):
    """``n_moved == 0`` is below the limit; only a NEGATIVE count is refused.

    Kills the ``swap_operator`` at ``decide``'s ``if n_moved < 0 or n_moved >
    BASE_MOVED_LIMIT`` (``<`` -> ``<=``). ``n_moved`` is 0 when the recorded
    base is a DESCENDANT of the current one: ``rev-list --count was..base_sha``
    is empty. ``0`` is not "beyond the limit", so the delta still runs; a
    negative count (git refused, ``_count`` returns -1) is the fail-closed
    one. The first version of this test asserted only the wrong-base refusal
    and let the boundary mutant live.
    """
    from delfin.agent.swarm import land_delta
    _with_main_modules(repo)
    h1 = _bundle_head(repo)
    prior = _clean_record(repo, h1)
    main_before = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    repo.advance_main("notes/extra.md", "one more\n")
    prior["base_sha"] = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    _git("update-ref", "refs/remotes/origin/main", main_before, cwd=repo.wt)
    _reworked_head(repo)
    got = _decide(repo, prior)
    assert got["mode"] == "incremental", got
