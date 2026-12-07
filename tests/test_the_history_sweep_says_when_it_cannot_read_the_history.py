"""The history sweep says so when it cannot read the history it is handed.

`test_every_template_in_the_history_still_validates` sweeps every template that
ever stood in `delfin/define.py`. It already skipped when there was NO history
-- an `git archive` tree, or a machine without `git` -- because a count with no
entries says nothing about DELFIN.

A history of exactly ONE commit is the same shape of problem and was failing
instead. It is the shape a harness hands the test when it checks a merged tree
out of a commit made for the purpose: the files are the branch's, the log is
not. Measured on the w186 land stage, `assert 1 >= 15` on a merged tree whose
tree oid equals the branch's, where the same tree passes with its real parents.
That is a fact about the checkout, reported as a defect in the bundle.

So the sweep now states its precondition for both shapes. What this suite holds
to is that the statement is made rather than the test failing or passing
silently: a run that could not read the history must not read like a run that
read it and found nothing.

Red on the base: `origin/main` raises `AssertionError: 1 >= 15` for the
one-commit history where this asserts the skip. It is not green there for the
other reason -- the base's version has no such outcome at all.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from test_every_control_file_delfin_shipped_still_runs import (
    _templates, test_every_template_in_the_history_still_validates as sweep)


def _one_commit_repository(tmp_path: Path) -> Path:
    """A repository holding this tree's `delfin/define.py` and ONE commit."""
    root = tmp_path / "shallow"
    (root / "delfin").mkdir(parents=True)
    source = Path(__file__).resolve().parents[1] / "delfin" / "define.py"
    (root / "delfin" / "define.py").write_text(
        source.read_text(encoding="utf-8"), encoding="utf-8")
    for argv in (["git", "init", "-q"],
                 ["git", "add", "delfin/define.py"],
                 ["git", "-c", "user.name=t", "-c", "user.email=t@example.invalid",
                  "commit", "-q", "-m", "one"]):
        done = subprocess.run(argv, cwd=root, capture_output=True, text=True,
                              timeout=120)
        if done.returncode != 0:
            pytest.skip(f"git refused `{' '.join(argv)}`: {done.stderr.strip()[:120]}")
    return root


def test_a_history_of_one_commit_is_reported_not_failed(tmp_path, monkeypatch):
    """One commit cannot hold the fixtures, and the sweep must SAY so."""
    repo = _one_commit_repository(tmp_path)

    # The sweep resolves its repository from the test file's own path, so point
    # that resolution at the one-commit repository for the length of the call.
    module = __import__(
        "test_every_control_file_delfin_shipped_still_runs", fromlist=["x"])
    monkeypatch.setattr(module, "__file__",
                        str(repo / "tests" / "test_every_control_file_delfin_"
                                     "shipped_still_runs.py"))

    with pytest.raises(pytest.skip.Exception) as caught:
        sweep()

    said = str(caught.value)
    assert "1 template(s)" in said, said
    assert f"of {len(_templates())}" in said, said
    assert "not a history this sweep can read" in said, said


def test_a_full_history_runs_the_sweep_instead_of_skipping():
    """The control: where the history IS readable the sweep still runs."""
    assert len(_templates()) >= 15, (
        "the fixtures are the population this suite holds; fewer than 15 means "
        "the fixture directory is not what this test assumes")
    sweep()  # returns normally, or fails on a real regression -- never skips
