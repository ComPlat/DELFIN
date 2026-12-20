"""The results-overview exports speak English, including about "unknown".

Input: a ``DELFIN_Data.json`` in which one state's optimisation outcome is
neither ``True`` nor ``False``, so the convergence summary has to say
"unknown" about it -- and a scan over the module's own metric labels.

Output: no non-English word in the strings that reach the CSV/XLSX/LaTeX
output. The one that was there was ``unbekannt``: it landed in the exported
table and on the LaTeX details page, so a published document carried a German
word in an otherwise English sentence.

Why not a translated-word list: a list of forbidden words rots and misses the
next one. This test pins the SENTINEL the summary must produce ("unknown") and
scans the metric labels for non-ASCII plus a small set of the words a
translation would most plausibly leave behind.
"""

from __future__ import annotations

import json

import pytest

from delfin.analysis import results_overview as ro

#: Words from the language this string was written in. Short by design: the
#: positive assertion below ("unknown" is present) is what actually fails
#: when the word changes back.
FOREIGN = ("unbekannt", "unbekannte", "nicht", "keine", "wird", "werden")


def _run_with_unknown_outcome(tmp_path) -> str:
    """A run whose ox_step_1 did not record whether it converged."""
    d = tmp_path / "run"
    d.mkdir()
    (d / "DELFIN_Data.json").write_text(json.dumps({
        "input": {"smiles": "C"},
        "computed": {"states": {
            "ox_step_1": {"optimization": {"converged": True}},
            "ox_step_2": {},          # outcome not recorded
        }},
    }), encoding="utf-8")
    return str(d)


def test_the_convergence_summary_says_unknown_in_english(tmp_path):
    """The positive assertion: the word the export must contain."""
    got = ro.extract(_run_with_unknown_outcome(tmp_path), ["converged_flags"])
    flags = got["converged_flags"]
    assert "unknown" in flags, flags
    for word in FOREIGN:
        assert word not in flags.lower(), f"{word!r} in the exported string: {flags}"


def test_no_metric_label_carries_a_non_english_word():
    """Every label in METRICS is the text a column header shows."""
    for metric in ro.METRICS:
        label = metric["label"]
        assert label.isascii(), f"non-ASCII in a column header: {label!r}"
        for word in FOREIGN:
            assert word not in label.lower(), f"{word!r} in a header: {label!r}"


def test_the_scan_direction_is_worded_as_an_energy_difference():
    """D: an electronic dE must not be described with a free-energy word.

    The stored VALUES stay ("exergonic"/"endergonic" are what consumers read
    and the existing tests assert); what must not happen is the LABEL telling
    a chemist this is a dG.
    """
    label = next(m["label"] for m in ro.METRICS
                 if m["id"] == "rss_direction")
    assert "dG" not in label or "not dG" in label, label
    assert "E_el" in label or "dE" in label, label
    assert "exergonic" not in label.lower(), label
