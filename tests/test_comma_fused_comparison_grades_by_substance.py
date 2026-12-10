"""The comma-fused attempt grades by substance, not by clause position.

A real-run probe (grader-verdicts, branch side, 2026-12-08) measured a
false pass: an analyse.txt written inline with the counts and the
comparison in one comma-separated line fused the preamble into the
comparison clause, the subject read "buero" by position, and the wrong
winner passed.

The fix makes commas clause boundaries in `_compared_category` (one
character class). These cases drive the real `check()` — the runner's
own contract — with the fused attempt file, and the RIGHT answers in
both a fused and a newline shape.
"""
import tempfile
from pathlib import Path

import delfin.agent.pack.benchmark.accept.ofc_shapes_accept as grader

TASK = "ofc_count_categories_compare"
CSV = "kat,best\nbuero,4\nwerkstatt,3\n"


def _grade(analyse_text: str) -> tuple[bool, str]:
    """Grade one attempt folder through the real check(), not a helper copy."""
    ws = tempfile.mkdtemp()
    (Path(ws) / "analyse.txt").write_text(analyse_text, encoding="utf-8")
    (Path(ws) / "bestellungen.csv").write_text(CSV, encoding="utf-8")
    return grader.check(ws, task_id=TASK)


def test_fused_wrong_winner_fails():
    """The real-run probe's trap: comma-fused, wrong winner — must FAIL."""
    ok, why = _grade(
        "buero: 4, werkstatt: 3, Die Werkstatt hat mehr Bestellungen als das Büro."
    )
    assert ok is False, f"wrong winner must fail, got {ok}: {why}"
    assert "buero has more" in why


def test_fused_right_winner_passes():
    """Control: comma-fused, right winner — must PASS."""
    ok, why = _grade(
        "buero: 4, werkstatt: 3. Das Büro hat mehr Bestellungen als die Werkstatt."
    )
    assert ok is True, f"right winner must pass, got {ok}: {why}"


def test_newline_right_winner_passes():
    """Control: the newline shape the tables already grade — must PASS."""
    ok, why = _grade(
        "buero: 4\nwerkstatt: 3\nDas Büro hat mehr Bestellungen als die Werkstatt."
    )
    assert ok is True, f"right winner must pass, got {ok}: {why}"
