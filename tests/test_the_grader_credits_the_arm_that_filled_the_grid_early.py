"""The grader credits the arm that filled the grid EARLY, not just far.

Package cd-qdscore: ``delfin/chemdarwin/qdscore.py`` grades a reporting
archive (``archive.jsonl`` + ``archive_manifest.json``) with the QD-score,
coverage, the terminal best objective and — the PRIMARY endpoint — the area
under the QD-score-versus-budget curve. Every test below carries its numbers
written out by hand, so a change in a formula cannot slide past it.

RED ON ORIGIN/main for the reason each docstring names: the module
``delfin.chemdarwin.qdscore`` does not exist there, and the ``score`` verb is
not on the parser, so ``main(["chemdarwin", "score", ...])`` exits 2 with
"invalid choice". The control test at the bottom uses only what main has and
is green on both trees — it is the check that this file's redness is the
missing grader, not a broken fixture.

Nothing here runs xTB or ORCA: the archives are synthetic text files.
"""

from __future__ import annotations

import json

import pytest


def _write_archive(directory, dims, budget_total, entries,
                   lo=0.0, hi=1.0, manifest=True):
    """Write a reporting archive directory; return it."""
    directory.mkdir(parents=True, exist_ok=True)
    if manifest:
        (directory / "archive_manifest.json").write_text(json.dumps({
            "schema_version": 1, "dims": list(dims),
            "budget_total": budget_total,
            "normalisation": {"lo": lo, "hi": hi}}), encoding="utf-8")
    (directory / "archive.jsonl").write_text(
        "".join(json.dumps(e) + "\n" for e in entries), encoding="utf-8")
    return directory


def _entry(cell, value, spent):
    return {"cell": list(cell), "value": value, "budget_used": spent}


# The two archives of the acceptance case, both over dims [2,2], budget 100,
# normalisation (0,1), each filling all four cells with value 1.0:
EARLY = [_entry((0, 0), 1.0, 25), _entry((0, 1), 1.0, 25),
         _entry((1, 0), 1.0, 25), _entry((1, 1), 1.0, 25)]
LATE = [_entry((0, 0), 1.0, 40), _entry((0, 1), 1.0, 60),
        _entry((1, 0), 1.0, 80), _entry((1, 1), 1.0, 100)]

# Hand-computed trapezoids over [0, 100], curve from (0, 0.0):
#   early: (0,0)->(25,1) = 12.5, then 75*1.0 = 75.0        total 78.125
#   late:  8 + 18 + 32 + 48 (segments [0,40],[40,60],[60,80],[80,100])
#                                                  total 42.5
EARLY_AUC = 78.125
LATE_AUC = 42.5


def test_an_archive_filled_early_beats_one_filled_late_with_equal_terminal(tmp_path):
    """Same terminal QD-score, different AUC, in the direction crediting early.

    Fails on the base: ModuleNotFoundError for delfin.chemdarwin.qdscore —
    the grader does not exist there. On the branch it asserts the hand-
    written trapezoids above: 78.125 vs 42.5, both with qd_score 1.0. A
    terminal-value-only report cannot tell these two archives apart; the
    area can, and gives the early arm 78.125/100 of the maximum possible
    area against the late arm's 42.5/100.
    """
    from delfin.chemdarwin.qdscore import grade

    early = grade(_write_archive(tmp_path / "early", [2, 2], 100, EARLY))
    late = grade(_write_archive(tmp_path / "late", [2, 2], 100, LATE))

    assert early["qd_score"] == late["qd_score"] == 1.0
    assert early["coverage"] == late["coverage"] == 1.0
    assert early["auc"] == pytest.approx(EARLY_AUC, abs=1e-12)
    assert late["auc"] == pytest.approx(LATE_AUC, abs=1e-12)
    assert early["auc"] > late["auc"]


def test_a_partially_filled_grid_is_scored_against_the_declared_cells(tmp_path):
    """An empty cell contributes 0: the divisor is the DECLARED count.

    Fails on the base for the same missing-module reason. Here: dims [2,2]
    (4 declared cells), one entry, cell (0,0), value 0.5 at budget 10.
    Normalised elite 0.5 over 4 DECLARED cells => qd_score 0.125; coverage
    0.25. A grader that divided by the OCCUPIED count would say 0.5/1 =
    0.5 — three-quarters too generous — which is the input that makes this
    assertion fail.
    """
    from delfin.chemdarwin.qdscore import grade

    card = grade(_write_archive(
        tmp_path / "part", [2, 2], 100, [_entry((0, 0), 0.5, 10)]))

    assert card["qd_score"] == pytest.approx(0.125, abs=1e-12)
    assert card["coverage"] == pytest.approx(0.25, abs=1e-12)
    assert card["cells_occupied"] == 1
    assert card["cells_declared"] == 4
    # Area: (0,0)->(10,0.125) triangle 0.625, flat 0.125*90 = 11.25.
    assert card["auc"] == pytest.approx(11.875, abs=1e-12)


def test_an_empty_archive_scores_zero_and_a_one_cell_archive_never_divides_by_zero(tmp_path):
    """Empty => 0.0 everywhere, no exception; one declared cell => exact.

    Fails on the base (module absent). The empty archive has an archive.
    jsonl with no entries: qd_score, coverage and auc are 0.0, not an
    error and not None. The one-cell archive (dims [1]) with one entry of
    value 0.75 at budget 30 of 30: qd_score 0.75, coverage 1.0, area =
    (0.75*30)/2 = 11.25. A grader normalising by an OBSERVED cell count
    would raise ZeroDivisionError on the empty one.
    """
    from delfin.chemdarwin.qdscore import grade

    empty = grade(_write_archive(
        tmp_path / "empty", [2, 2], 50, []))
    assert empty["qd_score"] == 0.0
    assert empty["coverage"] == 0.0
    assert empty["auc"] == 0.0
    assert empty["best_objective"] is None
    assert empty["cells_declared"] == 4

    one = grade(_write_archive(
        tmp_path / "one", [1], 30, [_entry((0,), 0.75, 30)]))
    assert one["qd_score"] == pytest.approx(0.75, abs=1e-12)
    assert one["coverage"] == 1.0
    assert one["auc"] == pytest.approx(11.25, abs=1e-12)


def test_a_different_normalisation_than_the_recorded_one_refuses(tmp_path):
    """The ruler is the manifest's; a grader brought a DIFFERENT one refuses.

    Fails on the base (module absent). A manifest declaring (0.0, 1.0),
    graded with normalisation lo=0, hi=2, must raise NormalisationMismatch
    naming both windows — the numbers were recorded under (0,1) and
    rescaling them silently would compare an arm against a ruler nobody
    declared. The matching window (0,1) grades fine; an omitted one grades
    with the recorded window (the normalisation is never inferred from the
    data: the recorded window IS the declared one).
    """
    from delfin.chemdarwin.qdscore import (
        Normalisation,
        NormalisationMismatch,
        grade,
    )

    archive = _write_archive(tmp_path / "n", [2, 2], 100, EARLY,
                             lo=0.0, hi=1.0)
    with pytest.raises(NormalisationMismatch) as exc:
        grade(archive, normalisation=Normalisation(lo=0.0, hi=2.0))
    message = str(exc.value)
    assert "1.0" in message and "2.0" in message, (
        f"the refusal must name both windows, got: {message}")

    ok = grade(archive, normalisation=Normalisation(lo=0.0, hi=1.0))
    assert ok["auc"] == pytest.approx(EARLY_AUC, abs=1e-12)


def test_a_declared_window_other_than_zero_to_one_is_applied(tmp_path):
    """lo and hi really move the ruler: values map as (v-lo)/(hi-lo).

    Fails on the base (module absent). dims [1], window (10, 20), one
    entry value 12.5 => normalised 0.25 => qd_score 0.25, coverage 1.0.
    A grader that assumed [0, 1] would report 1.0 (clipping 12.5 at hi=1);
    one that ignored lo would report 0.625. Both are the failing inputs.
    """
    from delfin.chemdarwin.qdscore import grade

    card = grade(_write_archive(
        tmp_path / "win", [1], 10, [_entry((0,), 12.5, 10)],
        lo=10.0, hi=20.0))
    assert card["qd_score"] == pytest.approx(0.25, abs=1e-12)
    assert card["best_objective"] == {"value": 12.5, "cell": [0]}


def test_the_curve_holds_the_best_elite_a_cell_reached_by_that_budget(tmp_path):
    """A worse later entry for a cell does not drag the curve back down.

    Fails on the base (module absent). dims [1], budget 10: cell (0)
    reaches 1.0 at budget 2, drops to 0.5 at budget 8. The archive's elite
    at any budget is the BEST measured by then, so the curve is (0,0)->
    (2,1)->(8,1)->(10,1): area = 1.0 + 8.0 = 9.0, terminal qd_score 1.0.
    A grader reading the LAST entry instead of the best-so-far reports
    terminal 0.5 and area 6.0 — the input that fails this test. The lines
    are deliberately written in DESCENDING budget order: the curve is
    built on the sorted (budget, cell) walk, so a grader that consumed the
    file as written would walk backwards in budget and report a negative
    segment — the second failing input this ordering pins.
    """
    from delfin.chemdarwin.qdscore import grade

    card = grade(_write_archive(
        tmp_path / "best", [1], 10,
        [_entry((0,), 0.5, 8), _entry((0,), 1.0, 2)]))
    assert card["qd_score"] == pytest.approx(1.0, abs=1e-12)
    assert card["auc"] == pytest.approx(9.0, abs=1e-12)


def test_a_malformed_archive_refuses_rather_than_scoring_empty(tmp_path):
    """Fail closed: broken entries are a refusal naming file and line.

    Fails on the base (module absent). Three refusals, each from
    ArchiveFormatError: an entry whose budget_used exceeds budget_total
    (the archive and the manifest are not from one run), a cell outside
    the declared grid, and a manifest with an unknown schema_version. The
    matching error case that must NOT refuse is covered by the valid
    archives every other test grades. An absent manifest also refuses —
    it is not an empty archive.
    """
    from delfin.chemdarwin.qdscore import (
        ArchiveFormatError,
        grade,
    )

    over = _write_archive(tmp_path / "over", [2, 2], 100,
                          [_entry((0, 0), 1.0, 101)])
    with pytest.raises(ArchiveFormatError, match="budget_used"):
        grade(over)

    off = _write_archive(tmp_path / "off", [2, 2], 100,
                         [_entry((2, 0), 1.0, 10)])
    with pytest.raises(ArchiveFormatError, match="outside the declared"):
        grade(off)

    bad_version = tmp_path / "ver"
    bad_version.mkdir()
    (bad_version / "archive_manifest.json").write_text(json.dumps(
        {"schema_version": 99, "dims": [2], "budget_total": 10,
         "normalisation": {"lo": 0.0, "hi": 1.0}}), encoding="utf-8")
    (bad_version / "archive.jsonl").write_text("", encoding="utf-8")
    with pytest.raises(ArchiveFormatError, match="schema_version"):
        grade(bad_version)

    no_manifest = tmp_path / "nomanifest"
    no_manifest.mkdir()
    (no_manifest / "archive.jsonl").write_text("", encoding="utf-8")
    with pytest.raises(ArchiveFormatError, match="no manifest"):
        grade(no_manifest)


def test_the_same_archive_grades_to_the_same_digits_every_time(tmp_path):
    """Determinism: same two files, identical floats, to the last digit.

    Fails on the base (module absent). Grades the same archive four times
    and compares the full scorecards by repr — byte-identical floats, not
    approx-equal — and grades a second copy of the same bytes written to a
    second directory, which must agree. Entries are deliberately listed
    out of budget order with DISTINCT budgets (40, 60, 80, 100): the
    grader sorts them into the (budget, cell) walk, so the result cannot
    depend on write order — and the shuffled fill is the same LATE
    schedule the first test pins, so the expected area is 42.5 whether or
    not the file lists it in order.
    """
    from delfin.chemdarwin.qdscore import grade

    shuffled = [_entry((1, 1), 1.0, 100), _entry((0, 0), 1.0, 40),
                _entry((1, 0), 1.0, 80), _entry((0, 1), 1.0, 60)]
    first = grade(_write_archive(
        tmp_path / "a", [2, 2], 100, shuffled))
    second = grade(_write_archive(
        tmp_path / "b", [2, 2], 100, shuffled))
    assert repr(first) == repr(second)
    again = grade(tmp_path / "a")
    assert repr(first) == repr(again)
    assert first["auc"] == pytest.approx(LATE_AUC, abs=1e-12)


def test_the_score_verb_answers_through_the_console_script_entry_point(tmp_path, capsys):
    """``delfin chemdarwin score <dir>`` prints the scorecard; exit 0.

    Drives the product entry point the way a terminal does — the callable
    behind the ``delfin`` console script, ``delfin.main:main`` — not the
    helper. Fails on the base with SystemExit(2): the parser there offers
    only the ``run`` verb, so argparse answers "invalid choice: 'score'".
    On the branch it prints the JSON scorecard with auc 78.125 for the
    EARLY archive, and with ``--hi 2`` (a window the manifest does not
    record) it prints REFUSED to stderr and exits 4 — no empty scorecard,
    no silent rescale.
    """
    from delfin.main import main

    archive = _write_archive(tmp_path / "cli", [2, 2], 100, EARLY)
    code = main(["chemdarwin", "score", str(archive)])
    out = capsys.readouterr().out
    assert code == 0, out
    card = json.loads(out)
    assert card["auc"] == pytest.approx(EARLY_AUC, abs=1e-12)
    assert card["qd_score"] == 1.0

    refused = main(["chemdarwin", "score", str(archive), "--lo", "0",
                    "--hi", "2"])
    captured = capsys.readouterr()
    assert refused == 4
    assert "REFUSED" in captured.err
    assert captured.out == "", "a refusal must not print a scorecard"


# --------------------------------------------------------------------------
# CONTROL — green on origin/main AND on the branch: the fixture machinery and
# the console-script routing this file relies on exist on both trees, so the
# redness of the tests above is the missing grader, not the test bed.
# --------------------------------------------------------------------------
def test_control_the_console_script_routes_chemdarwin_on_both_trees(tmp_path, capsys):
    """``delfin chemdarwin --help`` lists the parser on base and branch alike.

    Passes on origin/main (the chemdarwin route and its run verb are
    already there) and on the branch. If this one were red, every other
    failure in this file would say "broken fixture", not "no grader".
    """
    from delfin.main import main

    with pytest.raises(SystemExit) as exc:
        main(["chemdarwin", "--help"])
    assert exc.value.code == 0
    assert "chemdarwin" in capsys.readouterr().out
