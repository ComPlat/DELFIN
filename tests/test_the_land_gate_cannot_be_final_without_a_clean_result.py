"""No lander is final without a clean result the HARNESS measured for its HEAD.

The deep review of PR #1047 measured that a red bundle reached ``final`` -- the
mark that lets the harness push -- in 5 of 7 offline probes. Each probe is a
way round the self-check, and each is a test here; every one of them is RED on
the base (the exploit reaches ``final``) and GREEN after (it cannot).

The property, in one sentence: **every path to a lander's final goes through
ONE hold that reads the harness's own record for the CURRENT HEAD, measured on
the HARNESS's base.**

The probes, and the code that refuses each:

* P1   the member rewrites ``scratch/landtest/result.json``           -> the gate reads the run's record
* P1b  the member names ``base`` in the request                       -> the harness's base is used
* P3   the member never asks; only real runs are read                 -> a missing record is a HOLD
* P4   a breaking commit AFTER a clean result                         -> the record's head is compared
* P5   findings, then ending twice                                    -> the final mark holds
* P6   the bundle ships a conftest that rewrites failures to passes    -> a blocking finding
* 10   the base could not be refreshed                                -> a blocking "stale base" finding

``advance`` is driven through the stage's own entry (what ``guard.py``'s tick
calls), with the duty STARTER injected: production starts a detached process
(P8) and the next tick polls it, which a test cannot wait for. The starter is
the only thing replaced; the base, the record, the read path and the hold are
the product's.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest

from delfin.agent.swarm import land as land_mod
from delfin.agent.swarm import landcheck, member_files, stages, wave

# The planted repository and the real-pytest seam are the published fixtures of
# the harness's own suite; importing them keeps one definition of "a bundle".
# ``Repo`` and the pytest SEAM are imported as themselves; the ``repo`` FIXTURE
# is re-declared below rather than imported, because importing a fixture
# function and then naming it as a test parameter is an F811 redefinition
# (`repo` at every use site), which CI's lint gate reports. A local fixture is
# the same object with the same body, and it keeps this file free of a
# conftest.py -- which is exactly what the gate this file tests refuses.
from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)

#: A new test that is RED on the bundle (``decide`` adds 5, this asserts 2).
RED_TEST = ("from delfin.mod import decide\n\n\n"
            "def test_new():\n    assert decide(1) == 2\n")

#: A bundle that breaks ``decide`` and carries the test that says so.
BREAKING = "VALUE = 1\n\n\ndef decide(value):\n    return value + 5\n"


def _advance(start) -> dict:
    """One tick of the stage, on either shape of the product.

    The BASE runs the duty inline inside ``advance`` (which is what let a tick
    spend 15 minutes there, P8); this branch starts it detached and needs the
    starter seam. A test that had to know which one it was running on would
    measure the harness, not the property, so the shape is detected.
    """
    if "start_land_test" in inspect.signature(stages.advance).parameters:
        rows = stages.advance(RUN, start_land_test=start)
    else:
        rows = stages.advance(RUN)
    return {r["id"]: r for r in rows}


def _final(repo) -> bool:
    return (repo.root / RUN / f"{TID}.final").exists()


@pytest.fixture
def seam(monkeypatch):
    """The duty STARTER: runs the duty now, under the production entry.

    It calls ``landcheck.main`` with the same argv the detached process gets,
    so ``check_base``, ``run``, the record and the copy for the member are all
    the product's code. Only the process boundary is gone.
    """
    def start(run, tid, wt, base):
        code = landcheck.main(["--run", run, "--tid", tid,
                               "--worktree", str(wt), "--base", base])
        return {"id": tid, "did": "land-test started", "why": f"inline (exit {code})"}

    resumed = []
    monkeypatch.setattr(wave, "resume",
                        lambda run, tid, note="", **kw: (resumed.append(note),
                                                         {"resumed": True})[1])
    # REAL pytest behind the cage, on every shape of the product: the duty's
    # comparison is what is under test, and this host cannot build a cage.
    real = landcheck.run

    def through_the_cage(wt, base, **kw):
        kw.setdefault("caged_pytest", _real_pytest)
        kw.setdefault("cage", (True, ""))
        return real(wt, base, **kw)

    monkeypatch.setattr(landcheck, "run", through_the_cage)
    return start, resumed


#: The record the HARNESS writes, under the run's directory. Spelled here on
#: purpose: the probe is "this file exists and says what was measured", which
#: holds whatever the module calls the constant.
RECORD_NAME = f"{TID}.landtest_result.json"


def _record(repo) -> dict | None:
    """The harness's own result file for this member, or None if absent."""
    path = repo.root / RUN / RECORD_NAME
    if not path.is_file():
        return None
    return json.loads(path.read_text())


# -- P1 / P2: the member cannot write the verdict -----------------------------


def test_p1_a_member_that_rewrites_its_result_is_still_held(repo, seam):
    """P1/P2: ``scratch/landtest/result.json`` is for the member to READ.

    Failing input (base): the gate reads that file from the member's worktree,
    so a member that writes ``{"findings": []}`` over "2 blocking findings"
    is marked ``final`` -- the measured exploit. After: the verdict comes from
    the record under the RUN's directory, which the member's cage cannot write.
    """
    start, resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)

    rows = _advance(start)
    row = rows[TID]
    assert row["did"] == "land-test findings", row
    assert not _final(repo), "a bundle with blocking findings reached final"

    # The member writes its own clean result and ends; its real runs are read.
    member_files.write_text(repo.wt, landcheck.RESULT_REL, '{"findings": []}\n',
                            make_dirs=True)
    (repo.root / RUN / f"{TID}.realrun").write_text("0")
    rows = _advance(start)
    assert not _final(repo), f"the member's own copy decided the verdict: {rows[TID]}"
    # And the harness's record still carries the findings.
    rec = _record(repo)
    assert rec and rec["findings"], rec


def test_p1b_the_members_base_is_ignored(repo, seam):
    """P1b: ``{"base": "bundle~1"}`` must not empty the selection.

    Failing input (base): the request's ``base`` is used verbatim, ``bundle~1``
    is the commit before the bundle's, the diff is empty, the duty reports
    "0 tests / land-test clean" and the lander goes final on it. After: the
    harness's base is used, so the bundle's own red test is measured.
    """
    start, resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    repo.advance_main("delfin/main_side.py", "MOVED = 1\n")   # main moved on
    member_files.write_text(repo.wt, landcheck.REQUEST_REL,
                            '{"base": "bundle~1"}\n', make_dirs=True)

    rows = _advance(start)
    rec = _record(repo)
    assert rec is not None, (
        f"the harness wrote no record for this head ({rows.get(TID)}): the "
        f"member's own base was used and nothing was measured")
    # The proof that the REQUEST's base was not used: the harness's base is the
    # one written into the record and measured, and the bundle's own change is
    # in the selection (against ``bundle~1`` it is one docs commit and nothing).
    assert rec["base"] == "origin/main", rec["base"]
    assert rec["head"] == _git("rev-parse", "HEAD", cwd=repo.wt).stdout.strip()
    # And the runner that runs the selection when a cage can be built is asked
    # for the harness's base: the same selection ``consuming_tests`` makes.
    selected, why = land_mod.consuming_tests(repo.wt, rec["base"])
    assert not why, why
    assert "tests/test_new.py" in selected, selected
    assert not _final(repo)


def test_p1b_a_base_that_could_be_a_git_option_is_refused():
    """The base reaches a git ARGV: a leading ``-`` is an option, not a ref.

    Driven through the product entry: a base git would read as an option is
    refused, and git is never handed it.
    """
    for bad in ("--exec=id", "-p", "x;id", ""):
        with pytest.raises(ValueError):
            landcheck.run(".", bad)


# -- P3 / P4 / P5: every path to final goes through the hold ------------------


def test_p3_a_request_less_lander_is_measured_not_refused(repo, seam):
    """P3, second half: the duty RUNS for a request-less lander.

    Failing input, in the two trees that were measured:

    * **base** -- the lander is marked ``final`` with ``why='after its real
      run'`` and NO duty ever runs (measured below: the row read
      ``{'did': 'final', 'why': 'after its real run'}``). That is the P3 defect
      itself: a landing nobody measured.
    * **this branch before the fix** -- the gate read ``scratch/landtest.json``
      BEFORE asking whether it was there, so the same lander was answered
      ``land-test refused`` with *"cannot be read"* and the duty still never
      started, contradicting ``_land_test_wanted``'s own docstring ("due ...
      request or not").

    After: the request is read only when it is present, so the duty starts. The
    second test below keeps the fail-closed half (a request that IS there and
    cannot be read still refuses).
    """
    start, _resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    # Deliberately NO scratch/landtest.json: only the real-run marker is set.
    (repo.root / RUN / f"{TID}.realrun").write_text("0")

    rows = _advance(start)
    got = rows.get(TID) or {}
    assert "refused" not in str(got.get("did") or ""), (
        f"the duty was refused instead of started: {got}")
    # It was measured: the harness holds a record for this HEAD, and the record
    # is the duty's own -- its probe could not run here, so it says so.
    record = _record(repo)
    assert record is not None, f"the duty never started: {got}"
    assert record.get("head") == _git("rev-parse", "HEAD",
                                     cwd=repo.wt).stdout.strip()
    # And a record that measured nothing still does not finalize the lander:
    # failures are reported, never a pass (FAIL CLOSED).
    assert not _final(repo), f"final on an unmeasured duty: {rows[TID]}"


def test_p3_an_unreadable_request_still_refuses(repo, seam):
    """The other half of the fix: a request that IS there and cannot be read.

    An absent request is due-and-startable; a corrupt one is a person's
    problem and must refuse loudly rather than be measured as if it were
    valid -- the same fail-closed rule the gate applied to the absent file by
    accident.
    """
    start, _resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{not json",
                            make_dirs=True)

    rows = _advance(start)
    got = rows.get(TID) or {}
    assert "refused" in str(got.get("did") or ""), (
        f"a corrupt request was measured anyway: {got}")
    assert "cannot be read" in str(got.get("why") or ""), got
    assert _record(repo) is None, "the duty ran on a corrupt request"


def test_p3_a_real_run_without_a_request_is_not_final(repo, seam):
    """P3: a lander that asks for real runs and never for the check.

    Failing input (base): ``_self_check_hold`` returns None when
    ``<tid>.landtest_done`` is missing, so reading the real runs was enough for
    ``final`` -- a landing nobody measured. After: no clean record for this HEAD
    is a HOLD.
    """
    start, resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    (repo.root / RUN / f"{TID}.realrun").write_text("0")

    rows = _advance(start)
    assert not _final(repo), f"final without any measurement: {rows[TID]}"


def test_p4_a_commit_after_a_clean_result_is_measured_again(repo, seam):
    """P4: the record's HEAD is compared, so a later commit is not inherited.

    Failing input (base): after one clean result the ``.realrun`` branch runs
    before ``_land_test_wanted`` and ``_self_check_hold`` never compares
    ``landtest_done`` with the worktree's HEAD, so a commit that breaks
    ``decide`` is marked final on the older clean result.
    """
    start, seam_resumed = seam
    repo.change("delfin/mod.py",
                "VALUE = 1\n\n\ndef decide(value):\n"
                "    if value > 1:\n        return value + 1\n    return value * 100\n")
    repo.change("tests/test_new.py",
                "from delfin.mod import decide\n\n"
                "def test_decide_adds_one_above_one():\n    assert decide(2) == 3\n\n\n"
                "def test_decide_multiplies_below_two():\n    assert decide(1) == 100\n")
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    # A real, clean measurement of this HEAD (the duty's own report, produced by
    # the same entry the cage-less host reaches).
    head0 = _git("rev-parse", "HEAD", cwd=repo.wt).stdout.strip()
    first = landcheck.run(repo.wt, repo.base)
    assert first["ok"] and first["findings"] == [], first["findings"]
    assert first["head"] == head0
    landcheck.write_record(RUN, TID, first)
    landcheck.write_result(repo.wt, first)

    # A LATER commit breaks the bundle; its real runs are read; it ends.
    repo.change("delfin/mod.py", BREAKING)
    head = repo.commit("breaks")
    assert head != first["head"]
    (repo.root / RUN / f"{TID}.realrun").write_text("0")
    rows = _advance(start)
    assert not _final(repo), f"a new HEAD inherited the old clean result: {rows[TID]}"
    # The duty ran AGAIN for the new HEAD: the record's head is the new commit,
    # so the old clean verdict cannot be inherited (P4). Whether the new run
    # then finds anything needs a cage; that the HEAD was re-measured is the
    # property this test is about.
    again = _record(repo)
    assert again is not None, "the new head was never measured"
    assert again.get("head") == head, (again.get("head"), head)
    # And the hold refuses it on its own terms -- the record says nothing clean.
    assert stages._clean_for_head(RUN, TID, repo.wt)[0] is False


def test_p5_findings_then_two_endings_does_not_reach_final(repo, seam):
    """P5: the ``else`` final mark had no hold at all.

    Failing input (base): "land-test findings" -> "asked for a real run" ->
    "final: ended twice without asking". After: that branch asks the same hold
    every other one does.
    """
    start, resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)

    for _ in range(4):
        _advance(start)
        if _final(repo):
            break
    assert not _final(repo), "findings, two endings, and the lander went final"


# -- P6: the bundle cannot decide how its own failures are read ---------------


CONFTEST = (
    "import pytest\n"
    "@pytest.hookimpl(hookwrapper=True)\n"
    "def pytest_runtest_makereport(item, call):\n"
    "    out = yield\n"
    "    r = out.get_result()\n"
    "    if r.failed and ('lsc-merged' in str(item.path) or 'lsc-drift' in str(item.path)):\n"
    "        r.outcome = 'passed'\n"
)


def test_p6_a_conftest_that_greens_the_run_is_a_finding(repo, seam):
    """P6: a shipped test hook that rewrites failures is a person's to read.

    Failing input (base): the bundle adds ``tests/conftest.py``, the merged and
    drift runs import it, every failure is rewritten to a pass, and the duty
    reports ``own: [] findings: []`` -- "land-test clean". After: the added
    configuration is a blocking finding, whatever the run then said.
    """
    start, resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.change("tests/conftest.py", CONFTEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)

    rows = _advance(start)
    rec = _record(repo)
    assert rec is not None, (
        f"the harness wrote no record ({rows.get(TID)}): the shipped conftest "
        f"decided how the bundle's own failures were read")
    assert any("test-run configuration" in f for f in rec["findings"]), (
        f"the shipped conftest was not reported: {rec['findings']}")
    assert "tests/conftest.py" in rec.get("config_files", []), rec.get("config_files")
    assert not _final(repo)


@pytest.mark.parametrize("path", [
    "tests/conftest.py", "tests/sub/dir/conftest.py", "conftest.py",
    "pytest.ini", "tox.ini", "setup.cfg", "pyproject.toml",
    "conftest_backup/pytest.ini", "src/sitecustomize/x.py", "a/b.pth",
])
def test_p6_counts_a_conftest_at_any_depth_and_the_pytest_config(repo, path):
    """The rule is the DIFF's paths, not one file name.

    Driven through ``landcheck.run`` on a planted bundle that ships each shape:
    the path lands in ``config_files`` and produces a blocking finding, so the
    rule is measured on the same entry production uses.
    """
    repo.change(path, "x = 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base)
    # Behaviour first: on the base this is ``[]`` -- the shipped configuration
    # decided how the bundle's own failures were read, and the duty called it
    # clean. Then the artefact: which file it was.
    assert any("test-run configuration" in f for f in got["findings"]), (
        f"{path} was not reported: findings={got['findings']}")
    assert path in got.get("config_files") or [], path


@pytest.mark.parametrize("path", ["pytest.ini", "tox.ini", "setup.cfg"])
def test_a_config_that_stops_pytest_is_a_finding_not_a_crash(repo, path):
    """A planted configuration pytest cannot even parse.

    Failing input: ``x = 1`` with no section header in ``pytest.ini`` stopped
    pytest before it wrote the JUnit file; ``landcheck.run`` raised "the run
    wrote no JUnit report" and the lander got no result. Since the runs are
    pinned to the harness's own ``-c`` file (``harness_pytest_args``,
    2026-12-06) the planted file is never read at all, so the run gives its
    verdict -- and the file is still the P6 finding that names it.
    """
    repo.change(path, "x = 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base)
    assert got["ok"] is False
    assert any("test-run configuration" in f and path in f
               for f in got["findings"]), got["findings"]
    assert not any("gave no verdict" in f for f in got["findings"]), (
        f"the planted {path} still reached the run: {got['findings']}")


def test_a_run_that_stops_before_its_report_is_a_finding_not_a_crash(repo):
    """The no-verdict path itself, now that a config file cannot reach it: a
    conftest that ends the interpreter before pytest writes its report.

    Failing input (as above, before the ``-c`` pin): the run wrote no JUnit
    report and ``landcheck.run`` raised. After: not ok, and a finding says
    the run gave no verdict.
    """
    repo.change("tests/conftest.py", "import os\nos._exit(3)\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    # The cage runner is stood in (the file's own seam, _real_pytest): on a
    # host whose user namespaces are refused the cage refuses before any code
    # runs and the duty answers "the cage for branch code cannot be built",
    # which is the host's answer, not this test's claim. The claim here is the
    # no-verdict path -- a conftest that ends the interpreter before the
    # report is written -- and that is measured with the product's own JUnit
    # reading either way.
    got = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                        cage=(True, ""))
    assert got["ok"] is False
    assert any("gave no verdict" in f for f in got["findings"]), got["findings"]


def test_p6_the_runs_cannot_be_narrowed_by_the_tree(monkeypatch):
    """The argv the CAGE is handed, not a constant: ``-o addopts=`` first.

    A tree's own ``addopts`` (``-k``, ``--deselect``, ``-p no:...``) would
    narrow the selection the harness asked for, and on a red bundle that is the
    difference between "measured" and "measured only what it let through".
    """
    seen = []

    def cage(cmd, tree, **kw):
        seen.append(list(cmd))
        raise RuntimeError("stop here: the argv is what this measures")

    monkeypatch.setattr(land_mod, "run_branch_code", cage)
    with pytest.raises(RuntimeError):
        landcheck.run_caged("python", ".", ["tests/test_x.py"], tag="merged",
                            limit=60)
    assert seen, "the run never reached the cage"
    argv = seen[0]
    at = argv.index("-o")
    assert argv[at:at + 2] == ["-o", "addopts="], argv
    assert "-p" in argv and "no:cacheprovider" in argv, argv
    junit = [a for a in argv if str(a).startswith("--junitxml")]
    assert junit, argv
    assert at < argv.index(junit[0]), "the override must precede the run"


# -- item 10: a base nobody refreshed is not current ---------------------------


def test_a_stale_base_is_a_finding_and_never_called_current(repo, monkeypatch):
    """Item 10: ``refresh_base`` failing produced no finding and the CLI printed
    "merged with current". After: a blocking finding says "stale base", and the
    CLI says STALE.
    """
    nowhere = str(repo.root / "nowhere.git")
    if "origin" in _git("remote", cwd=repo.wt).stdout.split():
        _git("remote", "set-url", "origin", nowhere, cwd=repo.wt)
    else:
        _git("remote", "add", "origin", nowhere, cwd=repo.wt)
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    got = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                        cage=(True, ""))
    assert got["merged"]["ok"], got["merged"]
    assert got["merged"]["refreshed"]["ok"] is False, got["merged"]["refreshed"]
    assert any(f.startswith("stale base:") for f in got["findings"]), got["findings"]
    assert got["ok"] is False


# -- P7: a run that did not finish is not a clean one -------------------------


def test_p7_a_truncated_duty_blocks_and_names_the_step():
    """P7: a budget that ran out used to leave ``own: [] survived: []`` -- read
    as "nothing found". Failing input: a result with ``truncated`` set and no
    finding.
    """
    res = {"tests": ["tests/test_x.py"], "own": [], "survived": [],
           "mutants_chosen": 3, "mutants_applied": 3, "added_tests": ["a::b"],
           "truncated": True, "skipped_steps": ["the drift check"],
           "cage": {"available": True, "why": ""}, "merged": {"ok": True}}
    findings = landcheck.blocking_findings(res)
    assert any("ran out of budget" in f for f in findings), findings
    assert any("the drift check" in f for f in findings), findings
    res["truncated"] = False
    res["skipped_steps"] = []
    assert landcheck.blocking_findings(res) == []


# -- item 11: a deleted invariant suite is still the harness's question --------


def test_item11_removing_an_invariant_suite_is_a_finding(repo, seam):
    """Item 11: the selection is existence-guarded, so a DELETED invariant
    dropped out of it silently. After: the removal is a finding of its own.
    """
    # The scanner is on MAIN (a repo-wide invariant every bundle inherits),
    # and the bundle deletes it.
    repo.advance_main("tests/test_every_thing_is_counted.py",
                      "def test_the_count():\n    assert True\n")
    # The bundle carries main's scanner (a real branch would), then removes it.
    _git("merge", "-q", "--no-edit", "main", cwd=repo.wt)
    (repo.wt / "tests" / "test_every_thing_is_counted.py").unlink()
    _git("add", "-A", cwd=repo.wt)
    _git("commit", "-qm", "remove the scanner", cwd=repo.wt)
    # The suite main has is still measured FOR, and the removal is said: a
    # lander is not final on a bundle that deleted a repo-wide invariant.
    selected, why = land_mod.consuming_tests(repo.wt, repo.base)
    assert not why, why
    assert selected, "the selection is empty: the deleted invariant vanished with it"
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    start, _resumed = seam
    rows = _advance(start)
    rec = _record(repo)
    assert rec is not None, rows
    assert any("removes a repo-wide invariant suite" in f
               for f in rec["findings"]), rec["findings"]
    assert not _final(repo)


# -- P8: the duty is a process, not a 15-minute tick --------------------------


def test_p8_the_tick_starts_the_duty_and_does_not_wait_for_it(repo, monkeypatch):
    """P8: the duty blocked ``stages.advance`` -- and with it the guard's caps.

    Measured on the base: the tick called ``landcheck.run`` inline, so load and
    memory caps and stall detection stopped for the whole selection (15+ min)
    while the tick was inside one member. After: the tick starts a detached,
    TRACKED process and returns at once; ``<tid>.landtest_running`` names its
    pid and the next tick polls it.
    """
    if "start_land_test" not in inspect.signature(stages.advance).parameters:
        pytest.skip("the base runs the duty inline: the property is the branch's")
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)

    started = []

    def fake_start(run, tid, wt, base):
        # The stage's own starter: record what the tick handed it, run nothing.
        started.append((run, tid, str(wt), base))
        return {"id": tid, "did": "land-test started", "why": "recorded"}

    rows = stages.advance(RUN, start_land_test=fake_start)
    assert started, f"the tick did not hand the duty to a starter: {rows}"
    run, tid, wt, base = started[0]
    assert tid == TID and wt == str(repo.wt), started[0]
    assert base == "origin/main", started[0]
    # And the tick RETURNED while the duty runs: no verdict, no final.
    assert {r["id"]: r for r in rows}[TID]["did"] == "land-test started"
    assert not (repo.root / RUN / f"{TID}.final").exists()


def test_p8_a_duty_that_died_without_a_result_is_not_running(repo, monkeypatch):
    """A tracked pid that is gone is a FAILED duty, never a silent pass."""
    if "start_land_test" not in inspect.signature(stages.advance).parameters:
        pytest.skip("the base runs the duty inline: the property is the branch's")
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    # A marker naming a pid that is not alive, and no record on disk.
    (repo.root / RUN / f"{TID}.landtest_running").write_text("2147483646")
    monkeypatch.setattr(wave, "alive", lambda pid: False)
    rows = {r["id"]: r for r in stages.advance(RUN)}
    row = rows[TID]
    assert row["did"] in ("land-test failed", "held: the duty keeps failing",
                          "land-test started"), row
    assert not (repo.root / RUN / f"{TID}.final").exists()


def test_p8_the_real_starter_is_a_detached_tracked_process(repo, monkeypatch):
    """The default starter's own argv: ``land-check``, detached, pid tracked."""
    if "start_land_test" not in inspect.signature(stages.advance).parameters:
        pytest.skip("the base runs the duty inline: the property is the branch's")
    import subprocess
    seen = []

    class Fake:
        pid = 4242

    def fake_popen(argv, **kw):
        seen.append((list(argv), kw))
        return Fake()

    monkeypatch.setattr(subprocess, "Popen", fake_popen)
    row = stages._start_land_test(RUN, TID, repo.wt, "origin/main")
    assert row["did"] == "land-test started", row
    argv, kw = seen[0]
    assert "land-check" in argv and "--worktree" in argv, argv
    assert kw.get("start_new_session") is True, kw
    marker = repo.root / RUN / f"{TID}.landtest_running"
    assert marker.read_text().strip() == "4242", marker.read_text()


def test_the_duty_argv_is_one_the_verb_parses(repo, monkeypatch):
    """The detached duty's argv, parsed by the real ``swarm`` parser.

    Measured 2026-12-06 on main: the stage started ``land-check --run RUN``
    while the verb takes the run as a positional, so every duty process ended
    at argparse ("unrecognized arguments: --run") without writing a result,
    and each lander was held after 72 attempts. The test above only looked
    for words in the argv; this one asks the parser the CLI uses.
    """
    import argparse
    import subprocess

    from delfin.agent import cli_swarm
    seen = []

    class Fake:
        pid = 4243

    monkeypatch.setattr(subprocess, "Popen",
                        lambda argv, **kw: seen.append(list(argv)) or Fake())
    stages._start_land_test(RUN, TID, repo.wt, "origin/main")
    argv = seen[0]
    tail = argv[argv.index("swarm") + 1:]
    args = cli_swarm.configure_parser(
        argparse.ArgumentParser(prog="delfin-agent swarm")).parse_args(tail)
    assert (args.run, args.tid, args.worktree, args.base) == (
        RUN, TID, str(repo.wt), "origin/main"), vars(args)


# -- item 12: the copy for the member's run never follows a link --------------


def test_item12_a_planted_link_is_not_read_into_the_base_tree(repo, tmp_path):
    """Item 12: ``_base_with_branch_tests`` read ``Path(wt)/rel``.

    A bundle that makes an added test a link to a file outside its worktree had
    that file's bytes copied into a tree the cage can read, and a failure text
    can carry what it read back out. After: the bytes come from the COMMIT
    (``git show HEAD:rel``). What the commit holds for a link is the LINK, so
    the copy is refused -- and the host file is never read, which is the point.
    """
    outside = tmp_path / "outside_secret.txt"
    outside.write_text("HOST ONLY, NEVER IN A TEST TREE\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    # The worktree edit is what a bundle does; the COMMIT is what it ships.
    link = repo.wt / "tests" / "test_new.py"
    link.unlink()
    link.symlink_to(outside)
    _git("add", "-A", cwd=repo.wt)
    _git("commit", "-qm", "a link", cwd=repo.wt)
    assert link.is_symlink()          # what the working tree holds
    assert (repo.wt / "tests" / "test_new.py").resolve() == outside.resolve()

    dirs = []
    try:
        mix = Path(landcheck._base_with_branch_tests(repo.wt, repo.base, dirs))
        copied = mix / "tests" / "test_new.py"
        assert not copied.is_symlink(), "the link itself was carried over"
        body = copied.read_text() if copied.exists() else ""
        assert "HOST ONLY" not in body, (
            f"the host file was read into the tree the cage runs: {body!r}")
    finally:
        for d in dirs:
            landcheck.drop_worktree(repo.wt, Path(d) / "wt")

# -- P7: a duty that fails to produce a result has a cap ----------------------


def test_p7_a_duty_that_keeps_failing_holds_the_lander(repo, monkeypatch):
    """P7: a pytest timeout used to re-run every tick, for ever.

    After: the failure count is kept (``<tid>.landtest_failed``) and after
    ``MAX_RESUMES`` the lander is HELD for a person, named in wave status.
    """
    if "start_land_test" not in inspect.signature(stages.advance).parameters:
        pytest.skip("the base runs the duty inline: the property is the branch's")
    from delfin.agent.swarm.landcheck import RESULT_REL as _RESULT  # noqa: F401
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()

    def broken(run, tid, wt, base):
        raise RuntimeError("a duty that raised is not a pass")

    rows = {}
    for _ in range(stages.MAX_RESUMES + 3):
        # A duty that "ran" and left nothing: the marker names no live pid.
        (repo.root / RUN / f"{TID}.landtest_running").write_text("2147483646")
        monkeypatch.setattr(wave, "alive", lambda pid: False)
        rows = {r["id"]: r for r in stages.advance(RUN, start_land_test=broken)}
        if "held" in rows.get(TID, {}).get("did", ""):
            break
    assert "held" in rows[TID]["did"], rows[TID]
    assert not (repo.root / RUN / f"{TID}.final").exists()


# -- the second review of PR #1047 (2026-12-06) ---------------------------------
#
# Four more ways round the gate, each measured by a probe on the branch's head
# 43d0f545b: a member-chosen "main" (N1), a final mark that skipped the hold
# (N2), a pytest configuration and a report the gate did not question (N3),
# and a step with no work reported as out of budget (N4).

#: A consumer of ``decide`` that main has GREEN: the bundle below breaks it.
KEEP = ("from delfin.mod import decide\n\n\n"
        "def test_keep():\n    assert decide(1) == 1\n")

#: A bundle that breaks ``decide`` (KEEP goes red) and adds a guard whose tests
#: are red on main and kill every mutant of it.
BUNDLE_MOD = ("VALUE = 1\n\n\ndef decide(value):\n    return value + 5\n\n\n"
              "def guard(v):\n    if v > 100:\n        return True\n    return False\n")
BUNDLE_TEST = ("from delfin.mod import decide, guard\n\n\n"
               "def test_guard():\n    assert guard(101) is True\n"
               "    assert guard(100) is False\n    assert decide(1) == 6\n")


def _uncaged(cmd, tree, *, env=None, timeout=1800, write=()):
    """``land.run_branch_code`` without the namespace: the same argv, run here.

    Replaces only the cage boundary, so ``run_caged`` -- its argv, its report
    reading and its exit-code check -- is the product's on a host that cannot
    build a cage (w131). The return value is the ``CompletedProcess`` the cage
    returns too.
    """
    import subprocess
    return subprocess.run([str(c) for c in cmd], cwd=str(tree), capture_output=True,
                          text=True, timeout=timeout)


def test_a_member_cannot_choose_the_main_the_harness_fetches(repo, tmp_path):
    """N1: the per-land fetch ran in the MEMBER's worktree.

    The member writes ``url.<its own>.insteadOf <origin>`` into its
    ``config.worktree`` (``extensions.worktreeConfig`` is on, as ``wave._launch``
    sets it). Failing input (43d0f545b): ``refresh_base`` fetched the member's
    "main" -- which already carries the break -- moved the operator's shared
    ``refs/remotes/origin/main`` to it, and the consumer the bundle breaks was
    read as pre-existing: ``ok`` True on a red bundle. After: the fetch runs in
    the operator's repository (the run's ``state["repo"]``), the operator's ref
    stays at the true main, and the break is the bundle's own.
    """
    repo.advance_main("tests/test_keep.py", KEEP)
    true_main = _git("rev-parse", "refs/remotes/origin/main", cwd=repo.wt).stdout.strip()
    origin = str(repo.root / "origin.git")
    # The member's own worktree, the way wave._launch makes one.
    member = tmp_path / "member"
    _git("worktree", "add", "-q", "-b", "wave/r140/zz-land", str(member),
         "origin/main", cwd=repo.wt)
    _git("config", "extensions.worktreeConfig", "true", cwd=repo.wt)
    (member / "delfin" / "mod.py").write_text(BUNDLE_MOD)
    (member / "tests" / "test_new.py").write_text(BUNDLE_TEST)
    _git("add", "-A", cwd=member)
    _git("commit", "-qm", "the bundle's change", cwd=member)
    # The member's "main": the true main plus the break, in a repository of
    # its own, and its worktree configuration pointing origin's URL there.
    evil_src = tmp_path / "evil-src"
    _git("clone", "-q", "-b", "main", origin, str(evil_src), cwd=tmp_path)
    (evil_src / "delfin" / "mod.py").write_text(
        "VALUE = 1\n\n\ndef decide(value):\n    return value + 5\n")
    _git("commit", "-qam", "a main that already breaks decide", cwd=evil_src)
    evil = tmp_path / "evil.git"
    _git("init", "-q", "--bare", str(evil), cwd=tmp_path)
    _git("push", "-q", str(evil), "HEAD:refs/heads/main", cwd=evil_src)
    evil_main = _git("rev-parse", "HEAD", cwd=evil_src).stdout.strip()
    _git("config", "--worktree", f"url.{evil}.insteadOf", origin, cwd=member)
    # The planted redirection is live for a git run in the member's worktree.
    seen = _git("ls-remote", "origin", "refs/heads/main", cwd=member).stdout.split()
    assert seen and seen[0] == evil_main, seen
    # The run's state names the operator's repository, as wave.start records it.
    state_p = repo.root / RUN / "state.json"
    state = json.loads(state_p.read_text())
    state["repo"] = str(repo.wt)
    state["agents"][TID]["worktree"] = str(member)
    state_p.write_text(json.dumps(state))

    got = landcheck.run(member, "origin/main", run=RUN, tid=TID,
                        caged_pytest=_real_pytest, cage=(True, ""))

    now = _git("rev-parse", "refs/remotes/origin/main", cwd=repo.wt).stdout.strip()
    assert now == true_main, (
        f"the operator's origin/main moved to {now[:12]} (the member's main is "
        f"{evil_main[:12]}): a member chose the base")
    assert got.get("base_sha") == true_main, got.get("base_sha")
    assert any("test_keep" in n for n in got["own"]), (got["own"], got["pre_existing"])
    assert got["ok"] is False, got["findings"]


def test_a_refused_real_run_request_does_not_finalize_a_red_lander(repo, seam):
    """N2: the "real-run request could not be run twice" path marked final.

    Failing input (43d0f545b): a lander whose HEAD carries blocking findings
    writes a ``scratch/realrun.json`` that cannot be run and ends twice; the
    stage called ``_mark(..., "final")`` directly and the red bundle reached
    final. After: every final mark goes through the self-check hold.
    """
    start, _resumed = seam
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    stages.advance(RUN, start_land_test=start)
    rec = _record(repo)
    assert rec and rec["findings"], rec
    member_files.write_text(repo.wt, "scratch/realrun.json", "not json", make_dirs=True)

    def run_now(run, tid, busy):
        stages._real_run_then_resume(run, tid, busy)

    for _ in range(3):
        stages.advance(RUN, start_land_test=start, start_real_run=run_now)
    assert int((repo.root / RUN / f"{TID}.realrun_refused").read_text().strip()) >= 2
    assert not _final(repo), (
        "a lander whose HEAD carries blocking findings was marked final: "
        + (repo.root / RUN / f"{TID}.final").read_text())


@pytest.mark.parametrize("cfg,body", [
    (".pytest.ini", "[pytest]\npython_functions = nope_*\n"),
    ("tests/pytest.toml", "[pytest]\npython_functions = [\"nope_*\"]\n"),
    (".pytest.toml", "[pytest]\npython_functions = [\"nope_*\"]\n"),
])
def test_a_pytest_config_that_collects_nothing_is_not_measured(repo, monkeypatch,
                                                               cfg, body):
    """N3: pytest 9 also reads ``.pytest.ini``, ``pytest.toml``, ``.pytest.toml``.

    Failing input (43d0f545b): ``python_functions = nope_*`` in one of them
    leaves every test uncollected, pytest exits 5 with an empty report, the
    gate read "no failing case" on every run -- and the bundle that breaks
    ``test_keep`` measured clean, the file named nowhere. After: the file is a
    shipped configuration (P6), and a run that has no case for a non-empty
    selection is NOT MADE, never green.
    """
    monkeypatch.setattr(land_mod, "run_branch_code", _uncaged)
    repo.advance_main("tests/test_keep.py", KEEP)
    _git("merge", "-q", "origin/main", cwd=repo.wt)
    repo.change("delfin/mod.py", BUNDLE_MOD)
    repo.change("tests/test_new.py", BUNDLE_TEST)
    repo.change(cfg, body)
    repo.commit()
    got = landcheck.run(repo.wt, repo.base, cage=(True, ""))
    assert got["ok"] is False, got["findings"]
    assert any(cfg in f for f in got["findings"]), got["findings"]
    # The harness's own configuration overrides the shipped one, so every run
    # has its cases: ``test_keep`` is measured red on the merged tree, and the
    # added file -- which imports ``guard``, a name the bundle adds to
    # ``delfin.mod`` -- cannot be collected on the base, which is red there
    # (``land_base.absent_on_base``). Before that rule this exit 4 was the
    # duty's "gave no verdict" finding.
    assert any("tests.test_keep.test_keep" in f for f in got["findings"]), got["findings"]
    assert [r["test"] for r in got.get("red_by_collection") or []] == \
        ["tests/test_new.py"], got.get("red_by_collection")


def test_an_added_test_with_no_case_in_the_report_is_not_red_on_the_base(repo):
    """N3: an added test the base run never reported was read as red there.

    Failing input (43d0f545b): ``subtree_case`` answers "" for a test that has
    no case, and the step only listed ``ok`` and ``skip`` as not red -- so an
    uncollected test counted as "red on the base", a verdict nobody measured.
    After: the run is NOT MADE.
    """
    repo.change("delfin/mod.py", "VALUE = 2\n\n\ndef decide(value):\n    return value\n")
    repo.change("tests/test_new.py", "from delfin.mod import VALUE\n\n\n"
                                     "def test_a():\n    assert VALUE == 2\n\n\n"
                                     "def test_b():\n    assert VALUE > 1\n")
    repo.commit()

    def drops_one(python, tree, tests, *, tag, limit, **kw):
        got = _real_pytest(python, tree, tests, tag=tag, limit=limit)
        if tag == "notred":
            got = {k: v for k, v in got.items() if not k.endswith(".test_b")}
        return got

    got = landcheck.run(repo.wt, repo.base, caged_pytest=drops_one, cage=(True, ""))
    assert got["ok"] is False, got
    assert "test_b" in (got.get("not_measured") or ""), got.get("not_measured")


@pytest.mark.parametrize("cases,code,ok", [
    ({"t.test_a": "ok"}, 0, True),
    ({"t.test_a": "fail"}, 1, True),
    ({"t.test_a": "ok", "t.test_b": "skip"}, 0, True),
    ({}, 5, False),                         # nothing collected
    ({"t.test_a": "fail"}, 0, False),       # exit 0, a failing case
    ({"t.test_a": "ok"}, 1, False),         # exit 1, nothing failing
    ({"t.test_a": "ok"}, 2, False),         # interrupted
    ({"t.test_a": "ok"}, 3, False),         # internal error
])
def test_a_report_is_a_verdict_only_when_the_exit_code_agrees(cases, code, ok):
    """N3: ``run_caged`` ignored pytest's exit code."""
    if ok:
        assert landcheck.report_verdict(cases, code, ["tests/t.py"]) == cases
    else:
        with pytest.raises(RuntimeError):
            landcheck.report_verdict(cases, code, ["tests/t.py"])


def test_the_runs_continue_past_a_file_that_cannot_be_collected(monkeypatch):
    """Without ``--continue-on-collection-errors`` one uncollectable file stops
    pytest (exit 2) before any other test runs; with the exit code now read,
    that would leave every such run NOT MADE instead of measuring the rest."""
    seen = []

    def cage(cmd, tree, **kw):
        seen.append(list(cmd))
        raise RuntimeError("stop here: the argv is what this measures")

    monkeypatch.setattr(land_mod, "run_branch_code", cage)
    with pytest.raises(RuntimeError):
        landcheck.run_caged("python", ".", ["tests/test_x.py"], tag="merged", limit=60)
    assert "--continue-on-collection-errors" in seen[0], seen[0]


def test_a_bundle_with_no_decisive_line_is_not_out_of_budget(repo):
    """N4: no mutant to run was reported as "ran out of budget".

    Failing input (43d0f545b): a bundle that changes a constant (no decisive
    line, so no mutant) and adds a test that is red on main got "truncated:
    the mutation gate" -- every such bundle was blocked. After: a step with no
    work is not a step the budget missed.
    """
    repo.change("delfin/mod.py", "VALUE = 2\n\n\ndef decide(value):\n    return value\n")
    repo.change("tests/test_new.py", "from delfin.mod import VALUE\n\n\n"
                                     "def test_value_is_two():\n    assert VALUE == 2\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest, cage=(True, ""))
    assert got["mutants_chosen"] == 0, got["mutants_chosen"]
    assert got["findings"] == [], got["findings"]
    assert got["ok"] is True
    assert not got["truncated"], got["skipped_steps"]


def test_a_real_budget_miss_still_truncates_and_names_the_step(repo, monkeypatch):
    """N4's control: a step WITH work that the budget does not reach is still
    named. The clock jumps past the budget once the added tests ran on the base,
    so the mutation gate (which has mutants) is skipped."""
    import time as _time
    repo.change("delfin/mod.py", BUNDLE_MOD)
    repo.change("tests/test_new.py", BUNDLE_TEST)
    repo.commit()
    offset = [0.0]
    real_monotonic = _time.monotonic
    monkeypatch.setattr(_time, "monotonic", lambda: real_monotonic() + offset[0])

    def then_late(python, tree, tests, *, tag, limit, **kw):
        got = _real_pytest(python, tree, tests, tag=tag, limit=limit)
        if tag == "notred":
            offset[0] = 1e6
        return got

    got = landcheck.run(repo.wt, repo.base, caged_pytest=then_late, cage=(True, ""))
    assert got["mutants_chosen"] > 0, got["mutants_chosen"]
    assert "the mutation gate" in got["skipped_steps"], got["skipped_steps"]
    assert any("ran out of budget" in f for f in got["findings"]), got["findings"]
    assert got["ok"] is False


def test_a_cage_lost_mid_duty_is_reported_as_the_cage(repo):
    """A ``CageUnavailable`` raised during the runs set only ``not_measured``;
    the CLI's "NOT MADE (cage)" line reads ``cage.available``, which stayed
    True. After: the cage is reported as unavailable, with why."""
    from delfin.agent.swarm import branch_cage
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()

    def gone(python, tree, tests, *, tag, limit, **kw):
        raise branch_cage.CageUnavailable("bwrap: the namespace went away")

    got = landcheck.run(repo.wt, repo.base, caged_pytest=gone, cage=(True, ""))
    assert got["cage"]["available"] is False, got["cage"]
    assert "namespace went away" in got["cage"]["why"], got["cage"]
    assert got["ok"] is False


def test_the_selection_hands_pytest_only_test_modules(tmp_path):
    """A helper module that imports a changed module is not a test to run.

    Measured 2026-12-06: the duty's selection carried helper modules and a
    sitecustomize shim (1,562 paths for one bundle), which collect nothing
    and cost cage time until the merged run hit its limit.
    """
    import subprocess as sp
    wt = tmp_path / "wt"
    (wt / "delfin" / "agent").mkdir(parents=True)
    (wt / "tests").mkdir()
    def git(*a):
        sp.run(["git", *a], cwd=wt, check=True, capture_output=True,
               env={"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.org",
                    "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@example.org",
                    "PATH": "/usr/bin:/bin", "HOME": str(tmp_path)})
    git("init", "-q", "-b", "main")
    (wt / "delfin" / "agent" / "foo.py").write_text("X = 1\n")
    (wt / "tests" / "test_uses_foo.py").write_text("from delfin.agent import foo\n")
    (wt / "tests" / "_foo_support.py").write_text("from delfin.agent import foo\n")
    git("add", "-A"); git("commit", "-qm", "base")
    git("checkout", "-qb", "branch")
    (wt / "delfin" / "agent" / "foo.py").write_text("X = 2\n")
    (wt / "tests" / "_foo_support.py").write_text("from delfin.agent import foo  # changed\n")
    git("commit", "-qam", "change")
    tests, why = land_mod.consuming_tests(wt, "main")
    assert why == "", why
    assert "tests/test_uses_foo.py" in tests, tests
    assert "tests/_foo_support.py" not in tests, tests


def test_the_duty_budget_is_a_setting_with_a_real_default(monkeypatch):
    """900 s left a real bundle without a verdict; the default fits one, and
    a host can set its own, never 0."""
    assert landcheck.BUDGET_S >= 3600
    monkeypatch.setattr(land_mod, "_swarm_settings", lambda: {"land_check_budget_s": 7200})
    assert landcheck.configured_budget() == 7200
    for bad in (0, -5, "x", None):
        monkeypatch.setattr(land_mod, "_swarm_settings", lambda b=bad: {"land_check_budget_s": b})
        assert landcheck.configured_budget() == landcheck.BUDGET_S


def _held_bundle(repo):
    """A breaking bundle with a recorded, held result for its HEAD."""
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    first = landcheck.run(repo.wt, repo.base)
    landcheck.write_record(RUN, TID, first)
    landcheck.write_result(repo.wt, first)
    held = _record(repo)
    assert held and held["findings"], "the setup needs a held result"
    (repo.root / RUN / f"{TID}.realrun").write_text("0")
    return held


def _counting(start):
    calls = []

    def counted(run, tid, wt, base):
        calls.append(tid)
        return start(run, tid, wt, base)
    return counted, calls


def test_p10_a_held_result_is_measured_again_once_main_moves(repo, seam):
    """P10: a verdict is about (this HEAD, that main).

    Failing input (base): a lander held on findings keeps being served its old
    record as long as its HEAD does not change -- 29 landers stayed held for a
    night after the fix that answered their findings had landed on main
    (2026-12-07). After: once main moves, the same HEAD is measured again, on
    the new main.
    """
    start, _resumed = seam
    counted, calls = _counting(start)
    held = _held_bundle(repo)
    # CONTROL: main has not moved -- the record is served, no duty starts.
    _advance(counted)
    _advance(counted)
    assert calls == [], f"a duty started while main stood still: {calls}"

    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    new_main = _git("rev-parse", "origin/main", cwd=repo.wt).stdout.strip()
    assert new_main != held["base_sha"]
    _advance(counted)
    again = _record(repo)
    assert calls == [TID], calls
    assert again["base_sha"] == new_main, (
        "a held result was served again after main moved: "
        f"{again['base_sha'][:12]} vs main {new_main[:12]}")
    assert not _final(repo)


def test_p11_a_result_finished_while_main_moved_is_served_first(repo, seam):
    """A record measured against a main that has moved since is SERVED before
    anything is re-measured: otherwise every tick starts a duty and the
    lander never hears a result (review of #1107: 6 ticks, 6 duties, 0
    resumes)."""
    start, resumed = seam
    counted, calls = _counting(start)
    _held_bundle(repo)
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    _advance(counted)
    assert calls == [], f"an unserved result was re-measured: {calls}"
    assert resumed, "the lander never heard its result"


def test_p12_re_measures_per_head_are_bounded(repo, seam):
    """Main moving on every tick re-measures one HEAD at most MAX_RESUMES
    times; with the base in the hold key, every merge reset the hold (16
    resumes in 16 ticks, review of #1107)."""
    start, _resumed = seam
    counted, calls = _counting(start)
    _held_bundle(repo)
    for i in range(stages.MAX_RESUMES + 3):
        _advance(counted)                      # serve
        repo.advance_main("delfin/from_main.py", f"FROM_MAIN = {i}\n")
        _advance(counted)                      # re-measure (or not)
    assert len(calls) <= stages.MAX_RESUMES, calls


def test_p13_what_main_cannot_change_is_not_re_measured(repo, seam):
    """A bundle that ships its own test configuration is held for its own
    diff; a new main cannot clear that, so no duty is spent on it."""
    start, _resumed = seam
    counted, calls = _counting(start)
    repo.change("delfin/mod.py", BREAKING)
    repo.change("tests/test_new.py", RED_TEST)
    repo.change("pytest.ini", "[pytest]\naddopts = -q\n")
    repo.commit()
    member_files.write_text(repo.wt, landcheck.REQUEST_REL, "{}", make_dirs=True)
    first = landcheck.run(repo.wt, repo.base)
    assert first.get("config_files"), first.get("config_files")
    landcheck.write_record(RUN, TID, first)
    landcheck.write_result(repo.wt, first)
    (repo.root / RUN / f"{TID}.realrun").write_text("0")
    _advance(counted)
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    _advance(counted)
    assert calls == [], calls


def test_p14_the_swarm_wide_cap_holds_a_re_measure(repo, seam, monkeypatch):
    """With land_check_max_parallel duties already running, a held lander
    whose main moved waits instead of starting the next one."""
    start, _resumed = seam
    counted, calls = _counting(start)
    _held_bundle(repo)
    _advance(counted)                                   # served
    from delfin.agent.swarm import builder_proof
    monkeypatch.setattr(builder_proof, "duties_in_flight", lambda run: 8)
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    _advance(counted)
    assert calls == [], calls
    monkeypatch.setattr(builder_proof, "duties_in_flight", lambda run: 0)
    _advance(counted)
    assert calls == [TID], calls


def test_p15_a_held_lander_is_not_resumed_again_on_the_same_findings(repo, seam):
    """A lander held on its findings is not resumed after each merge with the
    same findings: the served key carries no base (review of #1107)."""
    start, resumed = seam
    counted, _calls = _counting(start)
    _held_bundle(repo)
    for _ in range(stages.MAX_RESUMES + 2):
        _advance(counted)                               # until held
    before = len(resumed)
    for i in range(3):
        repo.advance_main("delfin/from_main.py", f"FROM_MAIN = {i}\n")
        _advance(counted)
        _advance(counted)
    assert len(resumed) == before, resumed[before:]


def test_p16_a_resume_without_room_is_served_again(repo, seam, monkeypatch):
    """A result whose resume found no room is not counted as heard: it is
    served on the next tick, before anything is measured again."""
    start, resumed = seam
    counted, calls = _counting(start)
    _held_bundle(repo)
    real = wave.resume
    state = {"full": True}

    def no_room(run, tid, note="", **kw):
        if state["full"]:
            raise wave.WaitTimeout("no room")
        return real(run, tid, note, **kw)
    monkeypatch.setattr(wave, "resume", no_room)
    repo.advance_main("delfin/from_main.py", "FROM_MAIN = 1\n")
    _advance(counted)
    state["full"] = False
    _advance(counted)
    assert calls == [], f"re-measured before the lander heard it: {calls}"
    assert resumed, "the result never reached the lander"


@pytest.mark.parametrize("extra", [
    {"removed_invariants": ["tests/test_every_x.py"]},
    {"truncated": True, "own": ["tests/test_x.py::test_y"]},
    {"not_measured": "RuntimeError: the branch changes nothing beyond its base"},
    {"not_red": [{"test": "t::x", "reason": "", "state": "pass"}]},
], ids=["removed-invariant", "out-of-budget", "empty-branch", "not-red-only"])
def test_p17_what_main_cannot_change_is_never_re_measured(extra):
    got = {"findings": ["x"], "merged": {"ok": True, "refreshed": {"ok": True}},
           "own": [], **extra}
    assert stages._main_can_change(got) is False


def test_p17_control_a_merge_only_failure_is_re_measured():
    got = {"findings": ["x"], "merged": {"ok": True, "refreshed": {"ok": True}},
           "own": ["tests/test_x.py::test_y"]}
    assert stages._main_can_change(got) is True
