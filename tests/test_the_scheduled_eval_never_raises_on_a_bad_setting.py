"""A non-numeric eval_loop setting cannot raise out of the scheduled eval.

Finding F5 (x2-11): ``maybe_run_scheduled`` calls ``eval_settings(settings)``
OUTSIDE its try (only ``run_eval`` was wrapped), and ``eval_settings`` did
``int(cfg.get("window", 200) or 200)``. A settings file holding
``agent.eval_loop.window: "soon"`` raised ValueError straight out of a
function whose docstring promises "Never raises". The CLI caller happened to
wrap it in ``_session_end_stage``; the function's own contract still broke
for any other caller (the docstring names CLI run AND dashboard).

RED on origin/main: eval_settings raises ValueError and maybe_run_scheduled
propagates it.
GREEN after: the bad value falls back to the default window, and
maybe_run_scheduled neither raises nor skips a valid pass.
CONTROL (passes on both): valid settings run the eval pass and write the
report path.
"""

from __future__ import annotations

from delfin.agent import eval_loop as ev


def _outcome():
    return {"verdict": "FAIL", "task_class": "chemistry",
            "error_type": "timeout", "mode": "solo",
            "task": "optimize the complex"}


def test_a_non_numeric_window_falls_back_to_the_default():
    cfg = ev.eval_settings({"agent": {"eval_loop": {"window": "soon"}}})
    assert cfg["window"] == 200
    cfg = ev.eval_settings({"agent": {"eval_loop": {"threshold": "often"}}})
    assert cfg["threshold"] == ev._RECURRENCE_THRESHOLD


def test_maybe_run_scheduled_never_raises_on_a_bad_setting(tmp_path):
    path = ev.maybe_run_scheduled(
        {"agent": {"eval_loop": {"enabled": True, "window": "soon"}}},
        reports_dir=tmp_path)
    assert path is None or path.exists()


def test_a_bad_setting_does_not_skip_a_valid_pass(tmp_path, monkeypatch):
    """The fallback means the scheduled pass still runs (it is enabled), and
    the ordinary report path comes back."""
    monkeypatch.setattr(
        "delfin.agent.outcome_tracker.load_outcomes",
        lambda max_entries=200: [_outcome()] * 3)
    path = ev.maybe_run_scheduled(
        {"agent": {"eval_loop": {"enabled": True, "window": "soon"}}},
        reports_dir=tmp_path)
    assert path is not None and path.exists(), path


def test_valid_settings_still_write_the_report(tmp_path, monkeypatch):
    """Control: the unchanged case."""
    monkeypatch.setattr(
        "delfin.agent.outcome_tracker.load_outcomes",
        lambda max_entries=200: [_outcome()] * 3)
    path = ev.maybe_run_scheduled(
        {"agent": {"eval_loop": {"enabled": True, "window": 50}}},
        reports_dir=tmp_path)
    assert path is not None and path.is_file()
    assert "eval report" in path.read_text(encoding="utf-8")
