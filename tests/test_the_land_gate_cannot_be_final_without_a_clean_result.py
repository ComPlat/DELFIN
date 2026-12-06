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
    """A planted configuration pytest cannot even parse leaves no report.

    Failing input: ``x = 1`` with no section header in ``pytest.ini`` stops
    pytest before it writes the JUnit file; ``landcheck.run`` raised "the run
    wrote no JUnit report" and the lander got no result -- neither the P6
    finding nor a sentence saying nothing was measured. After: the result is
    not ok, names the shipped file, and says the run gave no verdict.
    """
    repo.change(path, "x = 1\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base)
    assert got["ok"] is False
    assert any("gave no verdict" in f for f in got["findings"]), got["findings"]
    assert any(path in f for f in got["findings"]), got["findings"]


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
