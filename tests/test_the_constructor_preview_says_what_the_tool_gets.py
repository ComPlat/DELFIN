"""The preview line under the SMILES says what the chosen constructor receives.

The rule for what each tool builds best from lives once in
``delfin.common.constructor_inputs`` (``input_for``); the dashboard computes
no second copy of it. The preview for rxembed and for MANTA is produced from
``input_for`` -- here with the heavy parts (the constructor module's RDKit
parse, the tab's converter pipeline) stubbed the way the dashboard tests do.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")
pytest.importorskip("rdkit")

from delfin.common import constructor_inputs
from delfin.common.constructor_inputs import input_for
from delfin.dashboard import constructor_preview, tab_submit


PT_AMMINE = "[NH3+][Pt-2](Cl)(Cl)[NH3+]"
MANTA_NOTE = "MANTA reads the charge-separated form"


def test_rxembed_preview_comes_from_input_for(monkeypatch):
    """rxembed's preview is input_for's answer -- the dative form, the form,
    the polyhedra -- with the rewrite stubbed so no SMILES engine runs."""
    stub = {
        "smiles": "[NH3+]->[Pt-2](Cl)(Cl)<-[NH3+]",
        "form": "dative",
        "geometries": ["SP", "T-bipyramid"],
        "note": "every polyhedron of rxembed's register for the site count",
    }
    seen = {}

    def fake_input_for(tool, smiles, geometries=None):
        seen["tool"] = tool
        seen["smiles"] = smiles
        return stub

    monkeypatch.setattr(constructor_inputs, "input_for", fake_input_for)
    line = constructor_preview.preview_line("rxembed", PT_AMMINE)
    assert seen["tool"] == "rxembed"
    assert seen["smiles"] == PT_AMMINE
    # the line says what the tool receives, the form, and the polyhedra
    assert "rxembed: [NH3+]->[Pt-2](Cl)(Cl)<-[NH3+]" in line
    assert "(dative)" in line
    assert "polyhedra: SP, T-bipyramid" in line


def test_manta_preview_comes_from_input_for(monkeypatch):
    """MANTA's preview is input_for's answer -- the SMILES as written, the
    form, the note -- with the real rule stubbed out."""
    stub = {
        "smiles": PT_AMMINE,
        "form": "as drawn",
        "geometries": None,
        "note": MANTA_NOTE,
    }
    seen = {}

    def fake_input_for(tool, smiles, geometries=None):
        seen["tool"] = tool
        seen["smiles"] = smiles
        return stub

    monkeypatch.setattr(constructor_inputs, "input_for", fake_input_for)
    line = constructor_preview.preview_line("manta", PT_AMMINE)
    assert seen["tool"] == "manta"
    assert "manta: %s" % PT_AMMINE in line
    assert "(as drawn)" in line
    assert MANTA_NOTE in line


def test_the_real_input_for_serves_the_preview(monkeypatch):
    """The dashboard calls the module's own input_for: rewrite rxembed's
    SMILES, leave MANTA's alone -- read straight off the label widget."""
    monkeypatch.setattr(constructor_preview, "preview_line",
                        lambda tool, smiles: input_for(tool, smiles)["note"])
    label = constructor_preview.preview_label()
    constructor_preview.update_preview(label, "rxembed", PT_AMMINE)
    assert "dative" in label.value
    constructor_preview.update_preview(label, "molassembler", PT_AMMINE)
    assert "charge-separated" in label.value


def test_a_broken_rule_shows_the_note_never_raises(monkeypatch):
    """An exception in the rule reaches the line as text, never the kernel."""
    def broken(tool, smiles, geometries=None):
        raise ValueError("rxembed is not installed here")

    monkeypatch.setattr(constructor_inputs, "input_for", broken)
    line = constructor_preview.preview_line("rxembed", PT_AMMINE)
    assert "no preview" in line
    assert "rxembed is not installed here" in line


def test_the_tab_preview_serves_rxembed_from_input_for(tmp_path, monkeypatch):
    """In the built Submit tab, choosing RXEMBED fills the preview line the
    way ``input_for`` writes it -- the heavy conversion pipeline stubbed."""
    from delfin.dashboard.context import DashboardContext
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _script: None
    stub = {"smiles": "[NH3+]->[Pt-2](Cl)(Cl)<-[NH3+]", "form": "dative",
            "geometries": ["SP"], "note": "stubbed"}

    def fake_input_for(tool, smiles, geometries=None):
        return stub

    monkeypatch.setattr(constructor_inputs, "input_for", fake_input_for)
    _widget, refs = tab_submit.create_tab(ctx)
    refs["coords_widget"].value = PT_AMMINE
    refs["only_goat_smiles_converter"].value = "RXEMBED"
    shown = refs["constructor_preview_label"].value
    # the line is HTML-escaped (the dashboard's own rule): the dative arrows
    # arrive as ``-&gt;`` / ``&lt;-``, and the text is still readable.
    assert "rxembed" in shown.lower()
    assert "[NH3+]-&gt;[Pt-2](Cl)(Cl)&lt;-[NH3+]" in shown
    assert "(dative)" in shown
    assert "polyhedra: SP" in shown


def _a_submit_tab(tmp_path, monkeypatch):
    from delfin.dashboard.context import DashboardContext
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _script: None
    _widget, refs = tab_submit.create_tab(ctx)
    return refs


def test_the_real_rule_shows_the_polyhedra_per_tool():
    """No stubs: the line names what each tool builds, not only its input."""
    rx = constructor_preview.preview_line("rxembed", PT_AMMINE)
    assert "(dative)" in rx and "polyhedra: every polyhedron of rxembed's register" in rx
    assert "(4 sites)" in rx
    masm = constructor_preview.preview_line("molassembler", "N->[Pt](<-N)(Cl)Cl")
    assert "(charge-separated)" in masm and "every shape combination" in masm
    assert "4_square_planar" in constructor_preview.preview_line("metallogen", PT_AMMINE)
    assert "GFN2-xTB" in constructor_preview.preview_line("mecobi", PT_AMMINE)
    manta = constructor_preview.preview_line("manta", PT_AMMINE)
    assert "manta: %s" % PT_AMMINE in manta and "(as drawn)" in manta


def test_the_tab_line_follows_the_smiles_and_stays_empty_for_xyz(tmp_path, monkeypatch):
    refs = _a_submit_tab(tmp_path, monkeypatch)
    label = refs["constructor_preview_label"]
    refs["only_goat_smiles_converter"].value = "RXEMBED"
    assert label.value == ""                       # nothing in the box yet
    refs["coords_widget"].value = PT_AMMINE
    assert "(dative)" in label.value and "4 sites" in label.value
    refs["coords_widget"].value = "Cl[Zn-2](Cl)(Cl)Cl"
    assert "Zn" in label.value and "[Pt" not in label.value
    refs["coords_widget"].value = "2\n\nH 0 0 0\nH 0 0 0.74"
    assert label.value == ""                       # an XYZ block is not converted
    refs["coords_widget"].value = PT_AMMINE
    refs["only_goat_smiles_converter"].value = "MANTA"
    # MANTA builds from what was typed: the line has nothing to say, so it is empty.
    assert label.value == ""

