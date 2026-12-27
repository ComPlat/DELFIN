"""A refused diff does not read as "the bundle removes no invariant".

``landcheck.removed_invariants`` caught every exception around its ``git
diff`` and returned ``[]``, and it never looked at the exit code: a diff git
refused or did not finish (``safe_git`` returns a timeout as a non-zero exit
with empty stdout) read as a bundle that deletes no invariant suite (measured
on origin/main 892d55cc1: ``removed_invariants('wt', 'sha')`` -> ``[]`` with
every diff failing). Its caller, ``landcheck.run``, records a raising class
as NOT MEASURED; the swallowed refusal never reached it.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import landcheck

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    Repo, _git, _real_pytest,
)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _failing_diff(real):
    def run(args, wt, **kw):
        if args[:1] == ["diff"]:
            return subprocess.CompletedProcess(args, 124, "",
                                               "git diff did not finish")
        return real(args, wt, **kw)
    return run


def test_a_refused_diff_raises(repo, monkeypatch):
    monkeypatch.setattr(landcheck, "_git", _failing_diff(landcheck._git))
    with pytest.raises(RuntimeError, match="did not finish"):
        landcheck.removed_invariants(repo.wt, repo.base)


def test_the_duty_records_the_class_as_not_measured(repo, monkeypatch):
    """Through ``landcheck.run``: only the deletion diff fails, so the class
    that reads it is the one recorded NOT MEASURED, and the result is not ok."""
    repo.change("delfin/fresh.py", "def fresh():\n    return 1\n")
    repo.commit()
    real = landcheck._git

    def deletion_diff_fails(args, wt, **kw):
        if args[:1] == ["diff"] and "--diff-filter=D" in args:
            return subprocess.CompletedProcess(args, 124, "",
                                               "git diff did not finish")
        return real(args, wt, **kw)

    monkeypatch.setattr(landcheck, "_git", deletion_diff_fails)
    result = landcheck.run(repo.wt, repo.base, caged_pytest=_real_pytest,
                           cage=(True, ""), budget_s=240.0)
    assert "removed_invariants:" in " ".join(result["classes_not_measured"])
    assert result["ok"] is False


def test_a_deleted_invariant_suite_is_still_named(repo):
    """Control: an honest diff names the removed suite, and only that one --
    not a plain suite removed beside it, not an invariant suite changed."""
    repo.change("tests/test_every_thing_holds.py", "def test_x():\n    pass\n")
    repo.change("tests/test_every_other_holds.py", "def test_z():\n    pass\n")
    repo.change("tests/test_plain.py", "def test_y():\n    pass\n")
    _git("add", "-A", cwd=repo.wt)
    _git("commit", "-qm", "suites", cwd=repo.wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=repo.wt)
    _git("rm", "-q", "tests/test_every_thing_holds.py", "tests/test_plain.py",
         cwd=repo.wt)
    repo.change("tests/test_every_other_holds.py",
                "def test_z():\n    assert True\n")
    repo.commit("drop two, change one")
    assert landcheck.removed_invariants(repo.wt, repo.base) == [
        "tests/test_every_thing_holds.py"]
