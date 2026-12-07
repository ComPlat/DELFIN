"""The duty's own verdict, and a base run that does not take its siblings down.

Two defects measured by the land stage on the w235 bundle (2026-12-07). Both
live in ``landcheck.run``'s return value, which ``cli_swarm`` turns straight
into an exit code -- so both are fail-open: a gate that says "nothing blocks"
about a bundle it could not measure.

Each test drives the duty itself (``landcheck.run``) on a planted repository
with real pytest, as the other self-check tests do. Both are red on the base.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck
from test_the_harness_runs_the_landers_self_check import Repo, _real_pytest


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _no_cage(python, tree, tests, **kw):
    """A cage that is not there: the run cannot be made, and says so."""
    from delfin.agent.swarm.branch_cage import CageUnavailable
    raise CageUnavailable("bubblewrap cannot build a namespace here")


def test_a_duty_with_findings_never_answers_ok(repo, monkeypatch):
    """``ok`` is derived from ``findings``, not left at its initial True.

    Failing input (before this fix): the result dict starts ``ok: True`` and
    only the three early returns ever set it False, so a duty that shipped a
    conftest -- a finding by the P6 class -- and then could not run anything
    still answered ``ok: True``. ``cli_swarm`` maps that to exit 0, so a
    person's "land it" was decided by a duty that found a blocker.

    The first assertion is what makes this test about the defect rather than
    about the sandbox: the finding must be there, and the flag must agree with
    it. Both are read from the same run.
    """
    repo.change("tests/conftest.py", "import os\nos._exit(3)\n")
    repo.change("tests/test_new.py", "def test_new():\n    assert True\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base, caged_pytest=_no_cage,
                        cage=(True, ""))
    assert got["findings"], "the conftest is a P6 finding; it cannot be clean"
    assert got["ok"] is False, got["findings"]


def test_a_file_that_cannot_run_on_the_base_does_not_stop_the_next_one(repo):
    """One uncollectable test file must not take its siblings down with it.

    Failing input (before this fix): every added test went to pytest as ONE
    selection on the base's product code. A bundle that adds a module has
    added tests that import it, and on the base that import can abort the
    whole selection -- pytest exits 4 with no report, and the RuntimeError
    from ``pytest_dir`` killed step 3, the mutation gate after it and the
    drift check after that. Measured on w235: ``not_measured`` read
    "pytest exited 4", ``mutants_applied`` was 0 and the drift check was
    absent, from one file.

    Here the bundle adds a module and two test files, exactly one importing
    it. The duty must still reach the measurements that come AFTER step 3
    (``mutants_chosen``, ``not_red``), and the file the base cannot run must
    be recorded as not measured rather than assumed red there. Whether pytest
    aborts or files a collection-error case differs by pytest version, so the
    assertion is on the outcome the gate needs, not on the exit code.
    """
    repo.change("delfin/newmod.py", "VALUE = 2\n")
    repo.change("tests/test_imports_it.py",
                "from delfin.newmod import VALUE\n\n\n"
                "def test_value():\n    assert VALUE == 2\n")
    repo.change("tests/test_standalone.py",
                "def test_alone():\n    assert True\n")
    repo.commit()
    got = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                        cage=(True, ""))
    # The duty ran to its end instead of aborting at step 3.
    assert "mutants_chosen" in got, sorted(got)
    assert "not_red" in got, sorted(got)
    # The bundle's own tests were both seen, so neither was silently dropped.
    assert any("test_standalone" in n for n in got["added_tests"]), \
        got["added_tests"]
    assert any("test_imports_it" in n for n in got["added_tests"]), \
        got["added_tests"]
