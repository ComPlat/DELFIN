"""The two path lists are one diff read, and the diff read fails closed.

``landcheck.changed_paths`` ("every path the bundle changes") and
``landcheck._new_paths`` ("the paths the bundle creates") were two bodies
around one ``git diff --name-only`` call. The copy at ``f1ba57c26`` had
drifted from the original: ``_new_paths`` split the output on whitespace
instead of on ``-z`` and skipped the failed-diff check. That drift was
already repaired on the base this branch lands on -- ``9b561004f`` gave
``_new_paths`` its own ``-z`` and exit check -- so on today's base the two
bodies AGREE, and ``_new_paths`` no longer answers a space-containing path
wrongly. What the base still lacks is a single body: the same question, with
the same two guarantees, is written out twice, and a second copy is a second
place for them to drift again.

So the tests below are of two kinds, and their docstrings say which they are:

* **RED on the base** -- the class ``config_files`` / ``removed_invariants``
  raises out of ``landcheck.run`` when a diff is refused, so the duty answers
  nothing instead of recording NOT MEASURED.
* **Green on the base, and kept as a regression guard** -- the space case and
  the two-lists-agree case already hold on the base. They are here because
  they FAIL on the drifted body (measured by planting it back), so they pin
  the guarantee the single body must keep, not a defect this branch repairs.

What is measured is the DUTY, not the helper: ``landcheck.run`` is the
function the land stage calls, and its ``untouched_tests`` and ``text_only``
classes are the two callers. Each test plants a bundle in a real git
repository and reads the class the land gate produces.

The per-test base/branch counts are in ``scratch/PR.md``.
"""

from __future__ import annotations

import pytest

from delfin.agent.swarm import landcheck

from test_the_harness_runs_the_landers_self_check import (   # noqa: F401
    RUN, TID, Repo, _git, _real_pytest,
)


@pytest.fixture
def repo(tmp_path, monkeypatch):
    return Repo(tmp_path, monkeypatch)


def _result(repo, **kw) -> dict:
    """The whole duty result, through the product's own ``run``."""
    kw.setdefault("caged_pytest", _real_pytest)
    kw.setdefault("cage", (True, ""))
    kw.setdefault("budget_s", 240.0)
    return landcheck.run(repo.wt, repo.base, **kw)


# -- the two lists agree, on one repository, path for path -------------------


def test_the_two_path_lists_come_from_one_diff(repo):
    """The created paths are exactly the changed paths git calls ``A``.

    Input: a bundle that adds a file, modifies another, and adds one whose
    name contains a space. ``_new_paths`` must equal ``changed_paths``
    narrowed by ``--diff-filter=A`` -- compared here against git itself, so
    the assertion is about the answer and not about how it is computed.
    """
    _git("checkout", "-q", "main", cwd=repo.wt)
    repo.change("delfin/existing.py", "VALUE = 1\n")
    _git("add", "-A", cwd=repo.wt)
    _git("commit", "-qm", "a file for the bundle to modify", cwd=repo.wt)
    _git("push", "-q", "origin", "main", cwd=repo.wt)
    _git("checkout", "-q", "bundle", cwd=repo.wt)
    _git("merge", "-q", "--ff-only", "main", cwd=repo.wt)

    repo.change("delfin/brand_new.py", "def fresh():\n    return 1\n")
    repo.change("delfin/existing.py", "VALUE = 2\n")
    repo.change("delfin/with space.py", "SPACED = True\n")
    repo.commit()

    every = landcheck.changed_paths(repo.wt, repo.base)
    created = landcheck._new_paths(repo.wt, repo.base)

    # git's own answer, spelled out here so the test cannot agree with a
    # wrong implementation by asking the same wrong question twice.
    assert set(every) == {"delfin/brand_new.py", "delfin/existing.py",
                          "delfin/with space.py"}
    assert set(created) == {"delfin/brand_new.py", "delfin/with space.py"}
    assert created == frozenset(p for p in every
                                if p not in {"delfin/existing.py"})


def test_a_created_path_with_a_space_survives_into_the_classes(repo):
    """A created file whose name has a space is ONE path, not two.

    GREEN on the base: ``9b561004f`` already gave ``_new_paths`` its ``-z``,
    so this passes before the branch too. It is kept because it FAILS on the
    drifted body -- the copy that split on whitespace turns
    ``delfin/with space.py`` into ``delfin/with`` and ``space.py``, neither of
    which is a path in the repository, so a module that exists was silently
    outside every selection built on it. ``text_only_decisions`` and
    ``product_untouched_tests`` both select on ``_new_paths``, so this pins
    the guarantee the single body must keep.
    """
    repo.change("delfin/with space.py",
                "def decide(text):\n"
                "    return 'yes' if text == 'ok' else 'no'\n")
    repo.commit()
    created = landcheck._new_paths(repo.wt, repo.base)
    assert created == frozenset({"delfin/with space.py"}), created
    assert "delfin/with" not in created and "space.py" not in created


# -- a diff git refused is never an empty answer ----------------------------


@pytest.mark.parametrize("filter_letters", ["", "A"])
def test_a_created_path_diff_that_fails_is_refused_not_empty(repo,
                                                              monkeypatch,
                                                              filter_letters):
    """RED on the base: a refused diff raised out of ``run``.

    A ``git diff`` that failed or timed out (``safe_git`` turns a timeout
    into a non-zero exit with empty stdout) raised straight out of
    ``landcheck.run`` from the unguarded ``config_paths`` /
    ``removed_invariants`` calls, so the duty answered nothing at all instead
    of recording NOT MEASURED. After: the class cannot be measured, which
    ``blocking_findings`` reports as NOT MEASURED and never as clean.

    Both filters are driven: ``""`` is ``changed_paths`` and ``"A"`` is the
    ``_new_paths`` selection, which now shares the one read. The ``[]`` case
    is the one that is RED on the base; ``[A]`` is GREEN there, because
    ``9b561004f`` already gave ``_new_paths`` its own exit check, and it is
    kept to pin that guarantee on the shared read.
    """
    import subprocess
    repo.change("delfin/fresh.py", "def fresh():\n    return 1\n")
    repo.commit()
    real = landcheck._git

    def timing_out(args, wt, **kw):
        wanted = (f"--diff-filter={filter_letters}" if filter_letters
                  else None)
        if args[:1] == ["diff"] and (wanted is None or wanted in args):
            return subprocess.CompletedProcess(args, 124, "",
                                               "git diff did not finish")
        return real(args, wt, **kw)

    monkeypatch.setattr(landcheck, "_git", timing_out)
    result = _result(repo)
    unmeasured = " ".join(result["classes_not_measured"])
    key = "untouched_tests" if filter_letters == "A" else "config_files"
    assert f"{key}:" in unmeasured, result
    assert result["ok"] is False


# -- the control: the same bundle, an honest diff ---------------------------


def test_a_class_that_raises_anything_is_unmeasured_not_a_crash(repo,
                                                                monkeypatch):
    """RED on the branch before this fix: only ``RuntimeError``/``OSError``
    were caught around the ``config_files`` / ``removed_invariants`` pair.

    The sibling loop below it catches ``Exception``, and its comment claims all
    the classes are fail-closed. The narrower tuple made that claim false for
    this pair: a ``TypeError`` from a shape the code did not expect -- a
    ``None`` stdout split, a handler returning the wrong type -- propagated out
    of ``run``, which left the duty unanswered instead of recording NOT
    MEASURED. A guard that cannot run must refuse and say why.

    The exception raised here is ``AttributeError``, which no ``git`` refusal
    produces: a refused diff comes back as a ``CompletedProcess`` with a
    non-zero ``returncode`` and raises ``RuntimeError``. What is injected here
    is a boundary answer of the wrong SHAPE -- the "handler returned something
    the code did not expect" case -- so the test cannot pass by the diff
    simply failing.
    """
    repo.change("delfin/fresh.py", "def fresh():\n    return 1\n")
    repo.commit()
    real = landcheck._git

    class _NotAResult:
        """No ``returncode``: reading it is the unexpected exception."""

    def malformed(args, wt, **kw):
        if args[:1] == ["diff"]:
            return _NotAResult()
        return real(args, wt, **kw)

    monkeypatch.setattr(landcheck, "_git", malformed)
    result = _result(repo)
    unmeasured = " ".join(result["classes_not_measured"])
    assert "config_files:" in unmeasured, result
    assert result["ok"] is False


def test_the_control_bundle_measures_both_classes(repo):
    """The control that must pass on BOTH trees: an honest diff, no defect.

    Without this, "the class is not measured" could be produced by a tree on
    which the class never runs at all.
    """
    repo.change("delfin/fresh.py", "def fresh():\n    return 1\n")
    repo.commit()
    result = _result(repo)
    unmeasured = " ".join(result["classes_not_measured"])
    assert not result["classes_not_measured"], unmeasured
    assert result["untouched_tests"] == []
    assert landcheck._new_paths(repo.wt, repo.base) >= {"delfin/fresh.py"}
