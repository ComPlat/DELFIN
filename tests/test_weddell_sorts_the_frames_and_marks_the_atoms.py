"""WEDDELL in the structure editor: where it can act, in words, and pointing.

* The row appears with a structure on screen (not for an empty box or a
  SMILES); the frame choice and SORT FRAMES appear with an ensemble.
* SORT FRAMES judges every frame and reorders the stepper most realistic
  first -- fewest hard findings, then the lowest score -- and starts on the
  best; the table lists them in that order with the one on screen marked.
* The verdict is a sentence (no problems / advisories / hard problems), and
  each finding marks its atoms in the viewer while the pointer rests on it.
* An answer about a structure no longer on screen does not stay standing.
"""

from __future__ import annotations

import tempfile
import time
from pathlib import Path

import pytest

from delfin.dashboard import weddell_check as wc

WATER = "3\nwater\nO 0.0 0.0 0.0\nH 0.0 0.757 0.587\nH 0.0 -0.757 0.587\n"


def _rows(shift):
    return f"O {shift} 0.0 0.0\nH {shift} 0.757 0.587\nH {shift} -0.757 0.587"


def _editor(text=""):
    pytest.importorskip("ipywidgets")
    import ipywidgets as widgets
    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    room = Path(tempfile.mkdtemp())
    for name in ("calc", "archive", "office"):
        (room / name).mkdir()
    ctx = DashboardContext(calc_dir=room / "calc", archive_dir=room / "archive",
                           office_dir=room / "office")
    scripts = []
    ctx.run_js = scripts.append
    state = {}
    coords = widgets.Textarea(value=text)
    part = structure_editor.build(
        ctx, state=state, coords_widget=coords, viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None,
        get_smiles_charge=lambda *a, **k: None)
    return part, state, coords, scripts


def _wait_for(widget, needle, timeout=30.0):
    end = time.time() + timeout
    while time.time() < end:
        if needle in widget.value:
            return True
        time.sleep(0.05)
    return False


def _frame(index, label, *, hard=0, score=0.1, atoms=()):
    findings = [{"type": "metal_decoord", "where": "", "detail": "far", "severity": 2.0,
                 "hard": True, "atoms": list(atoms), "atom_names": [f"O{a}" for a in atoms]}
                for _ in range(hard)]
    return {"index": index, "label": label, "realism_score": score, "gate_score": score,
            "n_findings": hard, "n_hard": hard, "findings": findings}


def test_the_row_appears_with_a_structure_and_the_ensemble_part_with_an_ensemble():
    part, state, coords, _scripts = _editor("")
    assert part.weddell_check_row.layout.display == "none"
    coords.value = "CCO"
    assert part.weddell_check_row.layout.display == "none"
    coords.value = WATER
    assert part.weddell_check_row.layout.display == ""
    assert part.weddell_sort_button.layout.display == "none"
    state["isomers"] = [(_rows(0.0), 3, "a"), (_rows(1.0), 3, "b")]
    coords.value = WATER + "\n"
    assert part.weddell_sort_button.layout.display == ""


def test_sort_frames_puts_the_most_realistic_first(monkeypatch):
    part, state, coords, _scripts = _editor(WATER)
    isomers = [(_rows(0.0), 3, "bad"), (_rows(1.0), 3, "good"), (_rows(2.0), 3, "meh")]
    state["isomers"] = list(isomers)
    state["isomer_index"] = 0
    coords.value = f"3\nshown\n{_rows(0.0)}"

    def fake_run_check(shown, **request):
        assert request["scope"] == "all" and len(request["isomers"]) == 3
        return {"smiles": None, "notes": [], "coverage": None, "full": {
            "config": "default", "notes": [], "frames": [
                _frame(0, "bad", hard=1, score=5.0, atoms=[0, 2]),
                _frame(1, "good", score=0.1),
                _frame(2, "meh", score=0.9)]}}

    monkeypatch.setattr(wc, "run_check", fake_run_check)
    part.weddell_sort_button.click()
    assert _wait_for(part.weddell_output, "3 different structures (3 frames)")
    assert [item[2] for item in state["isomers"]] == ["good", "meh", "bad"]
    assert state["isomer_index"] == 0 and "good" in coords.value
    page = part.weddell_output.value
    assert page.index("good") < page.index("meh") < page.index("bad")
    assert "◀ on screen" in page
    # Stepping to the worst frame lists its finding, which marks its atoms.
    part.isomer_next_btn.click()
    part.isomer_next_btn.click()
    page = part.weddell_output.value
    assert "metal decoord" in page and "__delfinWeddellMark" in page and "[0, 2]" in page


def test_a_finding_marks_its_atoms_in_this_editors_viewer(monkeypatch):
    part, _state, _coords, scripts = _editor(WATER)
    monkeypatch.setattr(wc, "run_check", lambda shown, **r: {
        "smiles": None, "notes": [], "coverage": None, "full": {
            "config": "default", "notes": [], "frames": [
                _frame(0, "", hard=1, score=3.0, atoms=[1])]}})
    part.weddell_check_button.click()
    assert _wait_for(part.weddell_output, "1 problem to fix")
    page = part.weddell_output.value
    assert part.submit_scope_id in page and "onmouseenter" in page and "onmouseleave" in page
    assert any("__delfinWeddellMark=function" in s for s in scripts)


def test_an_answer_about_another_structure_does_not_stay(monkeypatch):
    part, _state, coords, _scripts = _editor(WATER)
    monkeypatch.setattr(wc, "run_check", lambda shown, **r: {
        "smiles": None, "notes": [], "coverage": None, "full": {
            "config": "default", "notes": [], "frames": [_frame(0, "", score=0.2)]}})
    part.weddell_check_button.click()
    assert _wait_for(part.weddell_output, "no problems found")
    coords.value = f"3\nother\n{_rows(3.0)}"
    assert part.weddell_output.value == ""


def test_order_by_realism_puts_unjudged_frames_last():
    frames = [{"error": "x"}, _frame(1, "b", hard=2, score=0.1), _frame(2, "c", score=4.0)]
    assert wc.order_by_realism(frames) == [2, 1, 0]
    moved = wc.reorder({"full": {"frames": frames}}, [2, 1, 0])
    assert [f["index"] for f in moved["full"]["frames"]] == [0, 1, 2]
