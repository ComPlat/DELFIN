"""The WEDDELL panel, easier to read (presentation only).

* Identical frames (the builder repeats them) share one row with a count
  (×3); the judgement stays per frame through the shown-frame verdict.
* Each row is named chemically -- the polyhedron at the metal plus the
  conformer or isomer number WEDDELL's own isomer key gives -- with the
  builder's label kept in a tooltip.
* The header line counts different structures and frames and says which
  order is active: problems first while checking, most realistic first
  after SORT FRAMES.
* Every finding leads with one plain sentence; the technical line sits in
  a fold-out. The ensemble line reads '4 of 5 possible isomers built,
  1 missing'; Pólya, molbar and gap sit in the details.
* No verdict, threshold or ranking changes: presentation only.
"""

from __future__ import annotations

from delfin.dashboard import weddell_check as wc

COORDANGLE = ("Cd7 coordangle rmsd / donor-M-donor angle-RMSD 29.0deg > "
              "CCDC-p95 18.5deg for square_planar")


def _finding(kind, detail, *, hard=False, severity=1.0):
    return {"type": kind, "where": "", "detail": detail, "severity": severity,
            "hard": hard, "atoms": [], "atom_names": []}


def _frame(index, label, findings, *, score=0.0, error=None):
    return {"index": index, "label": label, "realism_score": score,
            "gate_score": score, "n_findings": len(findings),
            "n_hard": sum(1 for f in findings if f["hard"]),
            "findings": findings, "error": error}


def _result(frames, isomers=None):
    full = {"frames": frames}
    result = {"smiles": "", "notes": [], "full": full}
    if isomers is not None:
        result["coverage"] = {"n_frames": len(frames),
                              "coverage": {"isomers": isomers}}
    return result


def _panel_frames():
    """The user's case, small: one clean frame and a builder repeated one
    (conf3, three times, identical result with a point to check)."""
    soft = [_frame(k, "conf3",
                   [_finding("coordangle", COORDANGLE, severity=29.0)])
            for k in range(3)]
    clean = [_frame(3, "conf1", [])]
    return soft + clean


def test_identical_frames_share_one_row_and_the_verdict_stays():
    html = wc.check_html(_result(_panel_frames()), scope_id=None, shown_index=0)
    assert "×3" in html
    # the technical line of the repeated finding appears once, not thrice
    assert html.count("donor-M-donor angle-RMSD 29.0deg") == 1
    # the judgement itself is unchanged
    assert "⚠ 1 point to check" in html
    assert "✓ looks realistic" in html
    assert "Worth a look" in html


def test_score_column_is_dropped_when_it_says_nothing():
    html = wc.check_html(_result(_panel_frames()), scope_id=None, shown_index=0)
    assert "<th>score</th>" not in html
    assert "0.0" not in html


def test_score_column_names_what_it_is_when_it_means_something():
    frames = _panel_frames()
    frames[3]["gate_score"] = 0.0
    frames[0]["gate_score"] = 0.4
    html = wc.check_html(_result(frames), scope_id=None, shown_index=0)
    assert "<th>gate score</th>" in html


def test_rows_are_named_chemically_with_the_builder_label_in_a_tooltip():
    html = wc.check_html(_result(_panel_frames()), scope_id=None, shown_index=0)
    assert "square-planar Cd, conformer 3" in html
    assert "conformer 1" in html
    assert "title='conf3'" in html
    assert "title='conf1'" in html


def test_header_counts_structures_and_says_which_order_is_active():
    html = wc.check_html(_result(_panel_frames()), scope_id=None, shown_index=0)
    assert "2 different structures (4 frames)" in html
    assert "1 realistic" in html
    assert "1 to check" in html
    assert "0 to fix" in html
    assert "problems first while checking" in html
    sorted_result = wc.reorder(_result(_panel_frames()),
                               wc.order_by_realism(_panel_frames()))
    html = wc.check_html(sorted_result, scope_id=None, shown_index=0)
    assert "most realistic first" in html


def test_findings_lead_with_a_plain_sentence_and_fold_the_technical_line():
    html = wc.check_html(_result(_panel_frames()), scope_id=None, shown_index=0)
    assert ("The angles at the Cd are 29° away from a square-planar "
            "arrangement; in crystals this is at most about 18°") in html
    assert "<details" in html
    # the technical line sits inside the fold-out, not as the first thing
    assert "donor-M-donor angle-RMSD 29.0deg" in html


def test_a_partial_finding_and_a_none_index_render_without_crashing():
    """Judge findings can be partial (the detector writes only what it
    knows) and a frame's index can be null in the record. Neither may
    crash the panel -- the row renders with what is there."""
    partial = {"where": "Cd7", "detail": "coordangle rmsd 12deg"}
    broken_index = {"index": None, "label": "conf9", "realism_score": 0.0,
                    "gate_score": 0.0, "n_findings": 1, "n_hard": 0,
                    "findings": [partial], "error": None}
    html = wc.check_html(_result([broken_index]), scope_id=None, shown_index=None)
    # a single frame renders the headline path, not the table
    assert "coordangle rmsd 12deg" in html
    html2 = wc.check_html(_result([broken_index, _frame(1, "conf1", [])]),
                          scope_id=None, shown_index=None)
    assert "2 different structures (2 frames)" in html2


def test_ensemble_line_counts_what_is_missing_and_folds_the_jargon():
    isomers = {"verdict": "INCOMPLETE-MANIFOLD", "n_built_distinct": 4,
               "n_theory": 5, "metal": "Cd", "cn": 4,
               "dedup_method": "molbar", "gap": 1}
    html = wc.check_html(_result(_panel_frames(), isomers), scope_id=None,
                         shown_index=0)
    assert "4 of 5 possible isomers built, 1 missing" in html
    assert "Pólya" in html
    assert "molbar" in html
    assert "<details" in html


# --- Review round 2: A2, A3, M1, M2, M4 ---

#: The detail the detector really writes (full_verdict.py:418-421): no
#: "coordangle" token in it -- that word lives in the finding type.
PRODUCTION_DETAIL = ("donor-M-donor angle-RMSD 29.0deg > CCDC-p95 18.5deg "
                     "for square_planar")
PRODUCTION_WHERE = "metal Cd7 square_planar CN4"


def test_production_coordangle_detail_leads_with_a_plain_sentence():
    """A2: the plain sentence must fire on the detail the detector really
    writes, not on a 'coordangle' token no producer puts in the detail."""
    f = {"type": "coordangle_rmsd", "where": PRODUCTION_WHERE,
         "detail": PRODUCTION_DETAIL, "severity": 1.9, "hard": True,
         "atoms": [6], "atom_names": []}
    sentence = wc._plain_sentence(f)
    assert sentence is not None
    assert "The angles at the Cd are 29" in sentence
    assert "square-planar" in sentence
    assert "at most about 18" in sentence
    frame = _frame(0, "conf3", [f])
    html = wc.check_html(_result([frame]), scope_id=None, shown_index=0)
    assert "The angles at the Cd are 29" in html


def test_distinct_clean_conformers_never_merge_into_one_row():
    """A3: three distinct conformers with no findings and the same score
    are three structures, not one repeated one -- the identity of what is
    on screen stays per frame."""
    frames = [_frame(0, "conf1", []), _frame(1, "conf5", []),
              _frame(2, "conf7", [])]
    html = wc.check_html(_result(frames), scope_id=None, shown_index=0)
    assert "3 different structures (3 frames)" in html
    assert "×3" not in html
    assert "conf1" in html and "conf5" in html and "conf7" in html


def test_repeated_frames_still_group_when_labels_match():
    """The builder repeats frames with the same label: ×N grouping
    survives the identity fix."""
    frames = [_frame(0, "conf3", []), _frame(1, "conf3", []),
              _frame(2, "conf3", [])]
    html = wc.check_html(_result(frames), scope_id=None, shown_index=0)
    assert "×3" in html
    assert "1 different structure (3 frames)" in html


def test_empty_label_falls_back_to_frame_number():
    """M1: a pasted trajectory frame with no label gets 'frame N' as its
    name, not an empty cell."""
    frame = _frame(0, "", [])
    html = wc.check_html(_result([frame, _frame(1, "conf1", [])]),
                         scope_id=None, shown_index=0)
    assert ">frame 1<" in html


def test_header_pluralises_one_structure():
    """M2: the summary pluralises with the count -- two groups read
    '2 different structures (2 frames)'; one merged group reads
    '1 different structure (2 frames)' with a ×2 count."""
    html = wc.check_html(_result([_frame(0, "conf1", []),
                                  _frame(1, "conf2", [])]),
                         scope_id=None, shown_index=0)
    assert "2 different structures (2 frames)" in html
    one = wc.check_html(_result([_frame(0, "conf1", [], score=0.0),
                                       _frame(1, "conf1", [], score=0.0)]),
                        scope_id=None, shown_index=0)
    assert "1 different structure (2 frames)" in one


def test_score_header_names_the_field_that_backs_it():
    """M4: when gate_score is absent and realism_score backs the column,
    the header says 'score', not 'gate score'."""
    frames = [{"index": 0, "label": "conf1", "realism_score": 0.4,
               "gate_score": None, "n_findings": 0, "n_hard": 0,
               "findings": [], "error": None},
              {"index": 1, "label": "conf2", "realism_score": 0.9,
               "gate_score": None, "n_findings": 0, "n_hard": 0,
               "findings": [], "error": None}]
    html = wc.check_html(_result(frames), scope_id=None, shown_index=0)
    assert "gate score" not in html
    assert "score" in html


def test_a_long_report_scrolls_in_its_own_box():
    """A long WEDDELL report made the Submit page very long (user, 21.12.2026)."""
    from delfin.dashboard import weddell_check as wc
    style = wc._STYLE
    assert 'max-height:420px;overflow-y:auto' in style
    assert '.delfin-weddell .wd-head{position:sticky;top:0' in style
