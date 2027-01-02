"""A non-numeric eval_loop setting cannot raise out of the scheduled eval.

Finding F5 (x2-11): ``maybe_run_scheduled`` calls ``eval_settings(settings)``
OUTSIDE its try (only ``run_eval`` was wrapped), and ``eval_settings`` does
``int(cfg.get("window", 200) or 200)``. A settings file holding
``agent.eval_loop.window: "soon"`` raised ValueError straight out of a
function whose docstring promises "Never raises".

RED on origin/main: maybe_run_scheduled propagates the ValueError.
GREEN after: the scheduled pass guards its own settings read and skips the
pass (the same answer an unreadable stamp gets) instead of raising.

CONTROL (passes on both): a valid setting runs the pass and writes the
report path.

The loud contract stays loud: ``eval_settings`` itself still raises for a
malformed window, so ``run_eval`` and ``main`` keep their meaning for every
caller (a changed default is a changed meaning for every caller) — the
scheduled pass is the only path whose promise is "Never raises".
"""

from __future__ import annotations

import pytest

from delfin.agent import eval_loop as ev


def _outcome():
    return {"verdict": "FAIL", "task_class": "chemistry",
            "error_type": "timeout", "mode": "solo",
            "task": "optimize the complex"}


def test_maybe_run_scheduled_never_raises_on_a_bad_setting(tmp_path, caplog):
    with caplog.at_level("WARNING", logger=ev.__name__):
        path = ev.maybe_run_scheduled(
            {"agent": {"eval_loop": {"enabled": True, "window": "soon"}}},
            reports_dir=tmp_path)
    assert path is None
    # The skipped pass says so: a disabled loop is not silent.
    assert any("scheduled eval skipped" in r.getMessage()
               and "ValueError" in r.getMessage() for r in caplog.records)


def test_a_bad_setting_does_not_skip_a_valid_pass(tmp_path, monkeypatch):
    """A malformed window means "do not run this pass" — the same answer an
    unreadable stamp gets — never a crash out of a "Never raises" function."""
    monkeypatch.setattr(
        "delfin.agent.outcome_tracker.load_outcomes",
        lambda max_entries=200: [_outcome()] * 3)
    path = ev.maybe_run_scheduled(
        {"agent": {"eval_loop": {"enabled": True, "window": "soon"}}},
        reports_dir=tmp_path)
    assert path is None


def test_eval_settings_keeps_its_loud_contract():
    """CONTROL — passes on origin/main and on the branch.

    ``eval_settings`` still raises for a malformed window: ``run_eval`` and
    ``main`` are loud entry points, and narrowing them to a silent default
    would change the meaning for every caller. Only ``maybe_run_scheduled``
    guards its own read, because only that path promises "Never raises".
    """
    with pytest.raises(ValueError):
        ev.eval_settings({"agent": {"eval_loop": {"window": "soon"}}})


def test_valid_settings_still_write_the_report(tmp_path, monkeypatch):
    """CONTROL: the unchanged case."""
    monkeypatch.setattr(
        "delfin.agent.outcome_tracker.load_outcomes",
        lambda max_entries=200: [_outcome()] * 3)
    path = ev.maybe_run_scheduled(
        {"agent": {"eval_loop": {"enabled": True, "window": 50}}},
        reports_dir=tmp_path)
    assert path is not None and path.is_file()
    assert "eval report" in path.read_text(encoding="utf-8")
