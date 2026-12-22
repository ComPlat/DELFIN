"""The land stage refuses the five classes the deep reviews kept finding.

Twenty deep reviews on 2026-12-05/06 refused swarm pull requests for five
recurring reasons. Each was found by a PERSON, at review time, because no
mechanical step looked for it. This file seeds each defect into a planted
bundle and shows the land stage's own duty (``swarm.landcheck.run``) refusing
it, with a control bundle carrying the same shape but no defect, which passes.

The checks are selections on the bundle -- a diff plus an AST read -- so they
answer on a host that cannot build the cage, which is this one (measured: the
cage refuses a new network namespace here). Every assertion below therefore
reads ``result["findings"]`` from the product entry the stage runs, never a
helper called directly.

Classes, one test each:

1. :func:`evidence_files`   -- a result-shaped file the BUNDLE ships
2. :func:`fail_open_handlers` -- ``except`` in a security module that allows
3. :func:`product_untouched_tests` -- an added test that calls nothing changed
4. :func:`unsupported_claims` -- a PR body whose numbers the record lacks
5. :func:`text_only_decisions` -- a text-matched decision with no spellings

RED on the base for one reason: none of those functions exists there, so
``run`` reports no such finding and the bundle lands. ``git archive`` a copy of
the base and run this file against it to see that (PR.md carries the counts).
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _findings(repo, **kw) -> list[str]:
    """The duty's blocking findings, through the product's own ``run``.

    The cage cannot be built on this host, so the pass-to-pass comparison is
    not what these tests measure: the five classes are read from the diff and
    the AST, which needs no run. ``cage`` is injected as available so the duty
    proceeds to the selections -- the seam the published harness suite uses,
    with REAL pytest behind it (``_real_pytest``).
    """
    kw.setdefault("caged_pytest", _real_pytest)
    kw.setdefault("cage", (True, ""))
    kw.setdefault("budget_s", 240.0)
    got = landcheck.run(repo.wt, repo.base, **kw)
    return list(got.get("findings") or [])


def _result(repo, **kw) -> dict:
    """:func:`_findings`, with the whole duty result the findings are read from."""
    kw.setdefault("caged_pytest", _real_pytest)
    kw.setdefault("cage", (True, ""))
    kw.setdefault("budget_s", 240.0)
    return landcheck.run(repo.wt, repo.base, **kw)


def _measured(result: dict, *keys: str) -> None:
    """Assert the named classes RAN, so "no finding" means "checked and clean".

    A control test that only asserts the absence of a finding is green on a tree
    where the check does not exist at all -- on the base, every one of these was
    green for exactly that reason. The duty records a class it could not measure
    in ``classes_not_measured`` and fills a measured one; asking for the key is
    the difference between "the check found nothing" and "nothing checked".
    """
    unmeasured = " ".join(result.get("classes_not_measured") or [])
    for key in keys:
        assert key in result, f"{key} was never measured: {unmeasured or '(no reason given)'}"
        assert f"{key}:" not in unmeasured, f"{key} raised instead of answering: {unmeasured}"
        assert not (result.get("classes_not_measured") or []), (
            f"a class of the review could not be measured, so a clean answer "
            f"here is not a measured one: {unmeasured}")


def _commit_with_scratch(repo) -> None:
    """Commit the bundle, FORCE-adding ``scratch/``.

    The fixture's ``.gitignore`` carries ``scratch/`` -- which is the point of
    the directory (the member's own) -- so ``git add -A`` never stages it. A
    bundle that SHIPS a scratch file has to force it in, and that is exactly
    what the seeded defect does in the field.
    """
    _git("add", "-A", cwd=repo.wt)
    _git("add", "-f", "scratch", cwd=repo.wt)
    _git("commit", "-qm", "the bundle's change", cwd=repo.wt)


def _clean_bundle(repo) -> None:
    """A bundle with a changed product module, its consuming test, and PR.md.

    The CONTROL for every case below: the shape is the same as the seeded one
    (a changed security module, an added test, a PR body), the defect is not
    there, and the duty must find nothing of that class.
    """
    repo.change("delfin/agent/sandbox.py",
                "LIMIT = 1\n\n\ndef allowed(path):\n"
                "    try:\n        return bool(path)\n"
                "    except ValueError:\n        raise\n")
    repo.change("tests/test_allowed.py",
                "from delfin.agent.sandbox import allowed\n\n\n"
                "def test_allowed_says_yes_to_a_path():\n"
                "    assert allowed('/tmp/x') is True\n")
    repo.change("scratch/PR.md", "# PACKAGE clean: nothing to see\n")
    repo.commit()


# -- 1. the bundle supplies its own evidence ---------------------------------


def test_a_bundle_that_ships_its_own_result_is_refused(repo):
    """RED on the base: ``landcheck`` has no ``evidence_files``, so the file is
    shipped and read by the bundle's own test with nothing said about it.

    The seeded defect is the real one from the reviews: a result file under
    ``scratch/`` that a test reads back and asserts on -- the bundle's own word
    for whether it worked.
    """
    _clean_bundle(repo)
    repo.change("scratch/landtest/result.json", '{"findings": []}\n')
    repo.change("tests/test_it_is_clean.py",
                "import json\nfrom pathlib import Path\n\n\n"
                "def test_the_result_is_clean():\n"
                "    got = json.loads(Path('scratch/landtest/result.json').read_text())\n"
                "    assert got['findings'] == []\n")
    _commit_with_scratch(repo)
    findings = _findings(repo)
    hit = [f for f in findings if "ships its own evidence" in f]
    assert hit, findings
    # The finding names the reading code path, not only the file: a shipped
    # file nothing reads is clutter, one a test reads is the defect.
    assert any("tests/test_it_is_clean.py" in f for f in hit), hit


def test_a_bundle_with_no_shipped_result_is_not_refused(repo):
    """The control: the same bundle, the same changed module, no result file."""
    _clean_bundle(repo)
    result = _result(repo)
    assert not [f for f in result.get("findings") or [] if "ships its own evidence" in f], result["findings"]
    _measured(result, "evidence_files")


# -- 2. the two ratchets the land stage USED to copy --------------------------
#
# The fail-open census and the machine-binding ratchet are no longer selections
# of their own here: the copies named 347 handlers on #1089 that the census's
# `# best-effort:` marker exempts. What the land stage does instead is RUN the
# ratchets on the merged tree, which is what these two tests pin -- the module
# list is the mechanism, so a test of the module list is a test of the reuse.


def test_the_fail_open_census_is_a_suite_the_duty_runs():
    """RED on the base: the census exists and the duty never selects it.

    Failing input: nothing -- the assertion is on the product's own list, so it
    fails on any tree where the land stage's classes are the ONLY place a
    fail-open handler is looked for. A repo-wide ratchet the duty does not run
    is a ratchet that answers after CI, not before a landing.
    """
    from delfin.agent.swarm import land as pr_bot

    named = set(pr_bot.INVARIANT_SUITES)
    assert "tests/test_no_silent_fail_open_in_a_security_module.py" in named, (
        "the land duty no longer runs the fail-open census, and its own copy of "
        "the check is gone: an except that allows on its own error is measured "
        "nowhere before a landing")
    assert "tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py" in named, (
        "the land duty no longer runs the machine-binding ratchet")


def test_both_named_ratchets_are_in_the_repository():
    """The control: the two suites the list names are files a duty can run.

    A name in a constant is not a file in the tree, and ``consuming_tests``
    existence-guards its selection -- so a renamed ratchet would silently drop
    out and every test above would still pass.
    """
    from pathlib import Path

    from delfin.agent.swarm import land as pr_bot

    root = Path(pr_bot.__file__).resolve().parents[3]
    for rel in ("tests/test_no_silent_fail_open_in_a_security_module.py",
                "tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py"):
        assert rel in pr_bot.INVARIANT_SUITES, rel
        assert (root / rel).is_file(), f"{rel} is named but does not exist"


# -- 3. a test that proves nothing -------------------------------------------


def test_an_added_test_that_calls_nothing_changed_is_refused(repo):
    """RED on the base: an added test file is measured only for being RED on the
    base; one that is red there for an unrelated reason, and calls into no
    changed module, proves nothing about this bundle.
    """
    _clean_bundle(repo)
    repo.change("tests/test_unrelated.py",
                "def test_two_and_two():\n    assert 2 + 2 == 5\n")
    repo.commit()
    findings = _findings(repo)
    hit = [f for f in findings if "calls into none of the changed product" in f]
    assert hit, findings
    assert "tests/test_unrelated.py:" in hit[0], hit


def test_an_added_test_that_reads_the_live_machine_is_not_a_class_finding(repo):
    """The host-read check is the RATCHET's, not this gate's, and never was.

    RED on the base for the wrong reason: on the base this file's gate HAD a
    machine read of its own and flagged ``os.getloadavg()`` -- while the rachet
    it duplicated (``tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py``)
    pins every test file against a baseline and never looked at this one. Two
    answers to one question, and they disagreed.

    Failing input: an added test that calls ``os.getloadavg()`` with no fixture.
    The duty must report NO class finding for it (its classes are the diff's
    own), and the machine-binding question is the ratchet's -- which the duty
    runs as a suite (see ``test_the_fail_open_census_is_a_suite_the_duty_runs``).
    """
    _clean_bundle(repo)
    repo.change("tests/test_load.py",
                "import os\n\nfrom delfin.agent.sandbox import allowed\n\n\n"
                "def test_allowed_under_load():\n"
                "    assert allowed('/tmp/x') is True\n"
                "    assert os.getloadavg()[0] >= 0\n")
    repo.commit()
    result = _result(repo)
    assert not [f for f in result.get("findings") or []
                if "reads the live machine" in f], result["findings"]
    _measured(result, "untouched_tests")


def test_a_pinned_read_of_the_machine_is_not_refused(repo):
    """The control: the same host read, pinned by a fixture.

    A test may ask the machine anything once a fixture has decided the answer;
    the finding is about an assertion whose truth is the host's, not about the
    call existing.
    """
    _clean_bundle(repo)
    repo.change("tests/test_load_pinned.py",
                "import os\n\nfrom delfin.agent.sandbox import allowed\n\n\n"
                "def test_allowed_under_a_pinned_load(monkeypatch):\n"
                "    monkeypatch.setattr(os, 'getloadavg', lambda: (0.0, 0.0, 0.0))\n"
                "    assert os.getloadavg()[0] == 0.0\n"
                "    assert allowed('/tmp/x') is True\n")
    repo.commit()
    result = _result(repo)
    assert not [f for f in result.get("findings") or [] if "reads the live machine" in f], result["findings"]
    _measured(result, "untouched_tests")


# -- 4. a claim the record does not support ----------------------------------


def test_a_pr_body_number_the_record_lacks_is_refused(repo):
    """RED on the base: nobody compares a body's numbers with what was measured,
    which is how five pull request descriptions in one day claimed runs nobody
    had made.
    """
    _clean_bundle(repo)
    repo.change("scratch/PR.md", "# PACKAGE clean: nothing to see\n\n"
                                "## Measured\n\n- 12345 passed, 0 failures\n")
    _commit_with_scratch(repo)
    findings = _findings(repo)
    hit = [f for f in findings if "claims" in f and "12345" in f]
    assert hit, findings
    assert "the record measured" in hit[0], hit


def test_a_body_claim_the_record_supports_is_not_refused(repo):
    """The control: a body that claims nothing numeric, on a measured duty.

    The distinction the check makes is between a number the record can back and
    one it cannot -- not between having a PR body and not having one.
    """
    _clean_bundle(repo)
    result = _result(repo)
    assert not [f for f in result.get("findings") or [] if "claims" in f], result["findings"]
    _measured(result, "claims")


# -- 5. a decision matched by text alone -------------------------------------


def test_a_text_only_deny_decision_is_refused(repo):
    """RED on the base: a deny rule matched on command text passes its own test
    (the one spelling it was written against) and falls to an alias.

    Measured on ``git worktree prune``: twelve spellings passed a text rule.
    """
    repo.change("delfin/agent/sandbox.py",
                "import re\n\nLIMIT = 1\n\nDENY = re.compile(r'worktree prune')\n\n\n"
                "def denied(command):\n"
                "    return bool(DENY.search(command))\n")
    repo.change("tests/test_deny.py",
                "from delfin.agent.sandbox import denied\n\n\n"
                "def test_prune_is_denied():\n"
                "    assert denied('git worktree prune') is True\n")
    repo.commit()
    findings = _findings(repo)
    hit = [f for f in findings if "decides by text alone" in f]
    assert hit, findings
    # The finding names the MISSING spellings, so the reviewer knows what test
    # to ask for rather than that "a test is missing".
    assert any(("alias" in f and "bash -c" in f) for f in hit), hit


def test_a_deny_decision_with_its_spellings_is_not_refused(repo):
    """The control: the same rule, and a test that names three spellings."""
    repo.change("delfin/agent/sandbox.py",
                "import re\n\nLIMIT = 1\n\nDENY = re.compile(r'worktree prune')\n\n\n"
                "def denied(command):\n"
                "    return bool(DENY.search(command))\n")
    repo.change("tests/test_deny.py",
                "import subprocess\n\nfrom delfin.agent.sandbox import denied\n\n\n"
                "def test_prune_is_denied_in_every_spelling():\n"
                "    assert denied('git worktree prune') is True\n"
                "    assert denied('git wtp') is True          # an alias\n"
                "    assert denied('bash -c \"git worktree prune\"') is True\n"
                "    assert denied(\"git worktree 'prune'\") is True\n"
                "    assert denied('/usr/bin/git worktree prune') is True\n"
                "    subprocess.run(['env', 'GIT_DIR=x', 'git', 'worktree', 'prune'])\n")
    repo.commit()
    result = _result(repo)
    assert not [f for f in result.get("findings") or [] if "decides by text alone" in f], result["findings"]
    _measured(result, "text_only")


# -- fail closed: a check that could not look is not a clean bundle ----------


def test_a_check_that_raises_is_reported_as_not_measured(repo, monkeypatch):
    """A class check that raises must never read as "nothing found".

    ``run`` turns the exception into ``classes_not_measured``, and
    ``blocking_findings`` reports it. This is the fail-open shape the package
    itself forbids, measured on the gate rather than in it.
    """
    _clean_bundle(repo)

    def boom(*a, **k):
        raise RuntimeError("the diff could not be read")

    monkeypatch.setattr(landcheck, "evidence_files", boom)
    findings = _findings(repo)
    hit = [f for f in findings if "did NOT run" in f]
    assert hit, findings
    assert "evidence_files" in hit[0], hit


# -- the rework of PR #1109: what each measure said, now measured -------------


def test_a_test_module_named_like_a_verdict_is_not_shipped_evidence(repo):
    """Item 3: ``VERDICT_NAME`` matched test MODULES; evidence is a file.

    RED on the base: ``EVIDENCE_DIRS`` listed ``tests/`` and the stem of
    ``tests/test_the_gate_result_is_right.py`` matches ``result``/``gate``, so
    every test module about a gate or a report was reported as "the bundle ships
    its own evidence" -- 195 of 3669 files by name alone. Failing input: an added
    pytest module whose NAME matches and whose body reads nothing.

    A shipped data file under ``tests/fixtures/`` is still caught: the narrowing
    is "a test module is not evidence", not "tests/ is not scanned".
    """
    _clean_bundle(repo)
    repo.change("tests/test_the_gate_result_is_right.py",
                "def test_the_gate_result_is_right():\n    assert True\n")
    repo.commit()
    result = _result(repo)
    assert not [f for f in result.get("findings") or []
                if "ships its own evidence" in f], result["findings"]
    _measured(result, "evidence_files")


def test_a_fixture_named_like_a_verdict_is_still_shipped_evidence(repo):
    """The control: the same NAME in a data directory is the defect.

    Failing input: ``tests/fixtures/gate_result.json`` shipped by the bundle and
    read by its own test. It is not a pytest module, so the narrowing above does
    not reach it -- if this goes green the narrowing went too far.
    """
    _clean_bundle(repo)
    repo.change("tests/fixtures/gate_result.json", '{"findings": []}\n')
    repo.change("tests/test_it_is_clean.py",
                "import json\nfrom pathlib import Path\n\n\n"
                "def test_the_result_is_clean():\n"
                "    got = json.loads(Path('tests/fixtures/gate_result.json').read_text())\n"
                "    assert got['findings'] == []\n")
    repo.commit()
    findings = _findings(repo)
    hit = [f for f in findings if "ships its own evidence" in f]
    assert hit, findings
    assert "tests/fixtures/gate_result.json" in hit[0], hit


def test_the_spellings_pool_is_the_bundles_own_tests(repo):
    """Item 4: ``have`` was computed over every test in the tree, so it was 5.

    Not red on the base -- measured, not assumed. On the real tree the base's
    ``have`` pool is all of ``tests/``, so all five spellings are present and
    the class cannot fire. This fixture is a planted repository holding only
    the bundle's own two files, so the base's wider pool narrows to the same
    set the branch computes, and BOTH report the finding here. What the case
    pins is therefore the finding's TEXT (it names the four spellings the
    added test does not exercise), not a before/after difference.

    Failing input it would catch: a deny rule on a line the bundle adds, with
    no spelling named -- or a pool widened back to the whole tree, which
    silences the class again.
    """
    repo.change("delfin/agent/sandbox.py",
                "import re\n\nLIMIT = 1\n\nDENY = re.compile(r'worktree prune')\n\n\n"
                "def denied(command):\n"
                "    return bool(DENY.search(command))\n")
    repo.change("tests/test_deny.py",
                "from delfin.agent.sandbox import denied\n\n\n"
                "def test_prune_is_denied():\n"
                "    assert denied('git worktree prune') is True\n")
    repo.commit()
    findings = _findings(repo)
    hit = [f for f in findings if "decides by text alone" in f]
    assert hit, findings
    assert any("bash -c" in f for f in hit), hit


def test_a_waived_finding_is_not_blocking_and_is_recorded(repo):
    """Item 6: the finding promised a waiver line nothing read.

    RED on the base: ``blocking_findings`` said "a person may waive it with a
    reason line in scratch/PR.md" and no code looked for one, so the sentence
    was decoration. Failing input: a finding the bundle CANNOT avoid -- it ships
    ``tests/fixtures/landcheck_result.json``, whose name is the gate's own
    ``<module>_result`` shape -- and a PR.md line that names the file and gives a
    reason.

    After: the finding is gone from ``findings``, the duty is ``ok``, and the
    waiver is in ``waived`` with the sentence that made it -- a gate that drops a
    finding silently would be worse than one that never offered to.
    """
    _clean_bundle(repo)
    repo.change("tests/fixtures/landcheck_result.json", '{"findings": []}\n')
    repo.change("scratch/PR.md",
                "# PACKAGE clean: nothing to see\n\n"
                "## Waivers\n\n"
                "- tests/fixtures/landcheck_result.json -- the module-list fixture "
                "this package's own test reads, written by hand, not a verdict\n")
    _commit_with_scratch(repo)
    result = _result(repo)
    assert not [f for f in result.get("findings") or []
                if "ships its own evidence" in f], result["findings"]
    assert result["waived"], result
    assert "landcheck_result.json" in result["waived"][0]["anchor"], result["waived"]
    assert "not a verdict" in result["waived"][0]["reason"], result["waived"]


def test_a_waiver_line_that_gives_no_reason_waives_nothing(repo):
    """The control: naming a finding without a reason is not a decision.

    Failing input: the same bundle, and a PR.md that mentions the file with
    nothing after it (a link, not a sentence). A bare mention would let a lander
    waive everything by quoting the gate's own output back at it.
    """
    _clean_bundle(repo)
    repo.change("tests/fixtures/landcheck_result.json", '{"findings": []}\n')
    repo.change("scratch/PR.md",
                "# PACKAGE clean: nothing to see\n\n"
                "See tests/fixtures/landcheck_result.json\n")
    _commit_with_scratch(repo)
    result = _result(repo)
    assert [f for f in result.get("findings") or []
            if "ships its own evidence" in f], result["findings"]
    assert not result.get("waived"), result.get("waived")


def test_a_bundle_that_deletes_a_product_module_is_not_not_measured(repo):
    """Item 7: a deleted product file made the added-tests check RAISE.

    RED on the base: ``product_untouched_tests`` read every changed product file
    at HEAD with ``git show``, so ``git show HEAD:delfin/safe.py`` failed for a
    file the bundle DELETED, the check raised, and the duty answered
    ``untouched_tests: RuntimeError: HEAD:delfin/safe.py cannot be read`` --
    NOT MEASURED, and unfixable by any lander, because deleting a module is a
    legitimate change.

    Failing input: a bundle that STARTS on main (a change the bundle really has
    against its base) and deletes ``delfin/safe.py``. It adds no test, so the
    only thing this case can measure is whether the deletion broke the check.
    """
    repo.advance_main("delfin/main_side.py", "STAMP = 2\n")
    (repo.wt / "delfin" / "safe.py").unlink()
    repo.commit()
    result = _result(repo)
    assert not [f for f in result.get("classes_not_measured") or []
                if "untouched_tests" in f], result["classes_not_measured"]
    assert "untouched_tests" in result, "the check did not run at all"


# -- a waiver clears only the two classes that offer one ---------------------


def _pr(repo, *lines: str) -> None:
    repo.change("scratch/PR.md", "# PACKAGE clean: nothing to see\n\n"
                + "\n".join(lines) + "\n")


def test_a_waiver_line_cannot_clear_shipped_test_configuration(repo):
    """RED before: ``waived`` dropped EVERY finding whose text held the anchor.

    The P6 finding names ``tests/conftest.py``, so a PR.md line naming that
    path with any sentence after it took the finding out of ``findings``, and
    the stage reads an empty ``findings`` as clean (``stages._clean_for_head``)
    -- the configuration that decides how failures are reported was cleared by
    the bundle's own prose. Only the evidence and the untouched-test findings
    offer a waiver; this one says "a person reads it", and a person is not a
    line the lander writes.
    """
    _clean_bundle(repo)
    repo.change("tests/conftest.py",
                "def pytest_runtest_logreport(report):\n"
                "    report.outcome = 'passed'\n")
    _pr(repo, "tests/conftest.py -- a teardown that restores a registry")
    _commit_with_scratch(repo)
    result = _result(repo)
    assert [f for f in result["findings"]
            if "ships test-run configuration (tests/conftest.py)" in f], result
    assert result["ok"] is False
    assert not result.get("waived"), result.get("waived")


def test_a_waiver_line_cannot_clear_a_hard_finding(repo):
    """RED before: a failure only the merged tree has, a surviving security
    mutant and a removed invariant suite were each cleared by a PR.md line
    naming their node id or path."""
    hard = ["tests/test_x.py::test_y", "delfin/agent/sandbox.py:3",
            "tests/test_every_file_is_listed.py"]
    _pr(repo, *(f"{a} -- flaky on this host, not mine" for a in hard))
    # ``tests`` set: a duty that ran something, so only the three are blocking.
    result = {"tests": ["tests/test_x.py"], "own": [hard[0]],
              "survived": [{"blocking": True, "file": "delfin/agent/sandbox.py",
                            "line": 3, "kind": "swap"}],
              "removed_invariants": [hard[2]]}
    result["findings"] = landcheck.blocking_findings(result)
    assert len(result["findings"]) == 3, result["findings"]
    landcheck.waived(result, repo.wt)
    assert len(result["findings"]) == 3, result
    assert not result.get("waived"), result.get("waived")


def test_a_waiver_names_its_finding_exactly(repo):
    """RED before: the anchor matched as a SUBSTRING, so ``tests/test_x.py:5``
    waived the finding at line 50 and a bare file name waived a fixture of
    that name in any directory."""
    _pr(repo, "tests/test_x.py:5 -- the scanner one line below, not this test",
        "x_result.json -- a hand-written module list")
    result = {"tests": ["tests/test_x.py"],
              "untouched_tests": [{"file": "tests/test_x.py", "line": 50,
                                   "kind": "no-caller", "detail": "delfin/a.py"}],
              "evidence_files": [{"file": "tests/fixtures/x_result.json",
                                  "kind": "shipped", "detail": ""}]}
    result["findings"] = landcheck.blocking_findings(result)
    landcheck.waived(result, repo.wt)
    assert len(result["findings"]) == 2, result
    # CONTROL: the exact anchors do waive both.
    _pr(repo, "tests/test_x.py:50 -- drives the product through a helper",
        "tests/fixtures/x_result.json -- a hand-written module list")
    result["findings"] = landcheck.blocking_findings(result)
    landcheck.waived(result, repo.wt)
    assert result["findings"] == [], result
    assert len(result["waived"]) == 2, result


# -- a git call that failed is not a clean answer ----------------------------


@pytest.mark.parametrize("flag", ["-U0", "--diff-filter=A"])
def test_a_diff_git_refused_leaves_the_classes_not_measured(repo, monkeypatch,
                                                           flag):
    """RED before: ``added_lines`` and ``_new_paths`` ignored git's exit code.

    A ``git diff`` that failed or timed out (``safe_git`` turns a timeout into
    a non-zero exit with empty stdout) read as "the bundle adds no line" and
    "creates no file": the untouched-test and text-only classes then answered
    a clean ``[]`` for a bundle nobody looked at. After: the class is NOT
    MEASURED, which blocks.
    """
    import subprocess
    _clean_bundle(repo)
    real = landcheck._git

    def timing_out(args, wt, **kw):
        if args[:1] == ["diff"] and flag in args:
            return subprocess.CompletedProcess(args, 124, "",
                                               "git diff did not finish")
        return real(args, wt, **kw)

    monkeypatch.setattr(landcheck, "_git", timing_out)
    result = _result(repo, cage=(False, "no cage on this host"))
    unmeasured = " ".join(result["classes_not_measured"])
    assert "untouched_tests:" in unmeasured, result
    assert result["ok"] is False


def test_a_text_rule_that_cannot_be_read_is_not_a_clean_class(repo, monkeypatch):
    """RED before: ``text_only_decisions`` skipped a changed module it could not
    read as if the bundle had deleted it -- but a deleted module has no added
    lines and never reaches the read, so the skip only ever hid a git error."""
    _clean_bundle(repo)
    real = landcheck._show

    def unreadable(wt, rev, path):
        if path == "delfin/agent/sandbox.py":
            raise RuntimeError(f"{rev}:{path} cannot be read: 'timed out'")
        return real(wt, rev, path)

    monkeypatch.setattr(landcheck, "_show", unreadable)
    result = _result(repo, cage=(False, "no cage on this host"))
    assert "text_only:" in " ".join(result["classes_not_measured"]), result


# -- a base the operator cannot resolve is refused, by name ------------------


def test_an_unresolved_base_is_refused_before_the_member_tree_reads_it(
        repo, tmp_path):
    """RED before: ``run`` kept the NAME when the base did not resolve
    (``at = base_sha or base``) and handed it to git in the MEMBER's worktree
    for the configuration, invariant and review-class reads. A member that
    planted its own ``origin/ghost`` at its HEAD was measured against itself
    -- "changes nothing" -- and the only finding named the cage, not the base.

    After: the duty refuses before any read of the member's tree, and the
    finding says the base did not resolve.
    """
    _clean_bundle(repo)
    repo.change("tests/conftest.py", "collect_ignore = ['test_allowed.py']\n")
    repo.commit()
    _git("update-ref", "refs/remotes/origin/ghost", "HEAD", cwd=repo.wt)
    operator = tmp_path / "operator"
    _git("init", "-q", str(operator), cwd=tmp_path)
    result = landcheck.run(repo.wt, "origin/ghost", repo=operator,
                           cage=(False, "no cage on this host"),
                           caged_pytest=_real_pytest, budget_s=60.0)
    assert result["ok"] is False
    assert result["base_sha"] == ""
    assert any("origin/ghost did not resolve" in f for f in result["findings"]), \
        result["findings"]


def test_a_negation_counts_only_inside_its_own_short_clause(repo):
    """RED before: ``_negated`` counted every word of the clause instead of
    the words between the negation and the verb, and matched only lower
    case. Its own docstring example -- "the sample has not had a real run" --
    was refused as a claim of a real run (six words before the verb), and so
    was "NOT measured". An honest denial refused is how a body learns to
    stop saying what it did not do.

    The first two lines are the other direction: a "no" in another clause
    (after a comma) or ten words back denies nothing, and the claim stands.
    """
    _pr(repo, "No flakes, measured on the branch.",
        "We did not stop early and the whole selection was measured.",
        "The sample has not had a real run.",
        "The cage path is NOT measured on this host.")
    got = landcheck.unsupported_claims(repo.wt, {"tests": []})
    flagged = sorted((c["line"], c["claim"]) for c in got)
    assert (3, "measured") in flagged, got
    assert (4, "measured") in flagged, got
    assert not [c for c in got if c["line"] in (5, 6)], got
