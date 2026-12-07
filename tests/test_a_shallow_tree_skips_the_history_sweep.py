"""The history sweep says why it could not run in a shallow tree.

``test_every_control_file_delfin_shipped_still_runs`` sweeps every CONTROL
template the repository's history holds, "wherever the repository's history is
at hand".  A tree that reaches a single commit is not such a place: a throwaway
``commit-tree`` object, a ``--depth 1`` clone, or the merged side of a land
check all yield one template, and asserting the swept count against the
fixtures then reports a failure the tree cannot avoid.  That is what a land
check measured against a bundle whose diff holds no history at all.

This file drives that guard from outside the module that carries it, so the
guard is exercised as shipped rather than as copied: the case feeds a history
of one template in and requires a SKIP out.  Without the guard the same input
reaches the count assertion and fails, which is the defect this pins.
"""

from __future__ import annotations

import pytest

import test_every_control_file_delfin_shipped_still_runs as shipped


def _one_template_history() -> list:
    """A history holding exactly one template, filled as the sweep fills them."""
    first = shipped._templates()[0]
    return [(f"2026-01-01_{'0' * 8}", shipped._filled(first.read_text(encoding="utf-8")))]


def test_a_shallow_tree_skips_the_sweep_instead_of_asserting_on_it(monkeypatch):
    """One reachable template yields a skip that names both counts; never a failure."""
    one = _one_template_history()
    kept = shipped._templates()
    assert len(one) < len(kept), "the case needs a history shorter than the fixtures"
    monkeypatch.setattr(shipped, "_templates_from_history", lambda: list(one))

    with pytest.raises(pytest.skip.Exception) as stop:
        shipped.test_every_template_in_the_history_still_validates()

    said = str(stop.value)
    assert "not at hand here" in said, said
    assert f"{len(one)} template(s) reachable" in said, said
    assert f"{len(kept)} kept beside this test" in said, said


def test_a_history_that_is_at_hand_is_still_swept(monkeypatch):
    """The guard is a floor on reach, not an excuse: a full history never skips.

    The control for the case above.  Where the sweep can run it must run, so
    the guard cannot be widened into a way of never checking anything.  The
    history here holds every fixture under its own stem, so the sweep reaches
    its verdict instead of raising a skip -- and its verdict is that these
    validate exactly as the fixtures beside the test say they do.
    """
    kept = shipped._templates()
    full = [(p.stem, shipped._filled(p.read_text(encoding="utf-8"))) for p in kept]
    monkeypatch.setattr(shipped, "_templates_from_history", lambda: list(full))

    shipped.test_every_template_in_the_history_still_validates()
