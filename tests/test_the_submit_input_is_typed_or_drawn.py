"""One input in the Submit tab, typed or drawn, and a short line under it.

SMILES | Draw (| Batch) beside "Input" replaces the DRAW / TO SMILES
buttons there: Draw puts Ketcher where the box was, with the box's SMILES in
it; Text reads the drawing back into the box. A drawing that is still the
molecule that was typed leaves the typed SMILES alone (dative arrows do not
survive the editor letter for letter). The converter line under the box says
in a few words what the tool gets; the full sentence is its tooltip.
"""

from __future__ import annotations

import pytest

from delfin.dashboard import constructor_preview, ketcher

PT_AMMINE = "[NH3+][Pt-2](Cl)(Cl)[NH3+]"


@pytest.fixture()
def submit_tab(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    scripts = []
    ctx.run_js = scripts.append
    monkeypatch.setattr(ketcher, "is_installed", lambda: True)
    monkeypatch.setattr(ketcher, "app_url", lambda: "/files/ketcher/index.html")
    monkeypatch.setattr(ketcher, "installed_version", lambda: "3.18.0")
    _tab, refs = tab_submit.create_tab(ctx)
    return refs, scripts


def test_the_toggle_stands_beside_the_input_and_the_old_buttons_are_out_of_sight(submit_tab):
    refs, _scripts = submit_tab
    mode = refs["submit_input_mode"]
    assert [value for _label, value in mode.options] == ["text", "draw", "batch"]
    assert mode.value == "text"
    assert refs["submit_draw_open_btn"].layout.display == "none"
    assert refs["submit_draw_get_btn"].layout.display == "none"


def test_draw_takes_the_box_place_with_its_smiles_and_text_brings_it_back(submit_tab, monkeypatch):
    refs, _scripts = submit_tab
    loaded = []
    monkeypatch.setattr(ketcher, "load_js",
                        lambda host, text, ask=True: loaded.append((text, ask)) or "")
    refs["coords_widget"].value = "CCO"
    refs["submit_input_mode"].value = "draw"
    assert refs["coords_widget"].layout.display == "none"
    assert refs["submit_draw_open_btn"].value is True
    assert loaded == [("CCO", False)]   # the switch never asks about unsaved changes
    assert refs["submit_draw_get_btn"].layout.display == "none"
    assert refs["submit_draw_update_btn"].layout.display == ""      # Update, behind the switch
    refs["submit_input_mode"].value = "text"
    assert refs["coords_widget"].layout.display == ""
    assert refs["submit_draw_open_btn"].value is False


def test_an_unchanged_drawing_leaves_the_typed_smiles(submit_tab, monkeypatch):
    refs, _scripts = submit_tab
    monkeypatch.setattr(ketcher, "load_js", lambda host, text, ask=True: "")
    typed = "[OH2]->[Cd+2]"
    refs["coords_widget"].value = typed
    refs["submit_input_mode"].value = "draw"
    monkeypatch.setattr(ketcher, "smiles_from_drawing",
                        lambda _molfile: {"ok": True, "smiles": "[OH2]->[Cd+2]", "ket": ""})
    refs["submit_input_mode"].value = "text"
    refs["submit_draw_sync"].value = "1\nmolfile"
    assert refs["coords_widget"].value == typed


def test_a_changed_drawing_replaces_the_box(submit_tab, monkeypatch):
    refs, _scripts = submit_tab
    monkeypatch.setattr(ketcher, "load_js", lambda host, text, ask=True: "")
    refs["coords_widget"].value = "CCO"
    refs["submit_input_mode"].value = "draw"
    monkeypatch.setattr(ketcher, "smiles_from_drawing",
                        lambda _molfile: {"ok": True, "smiles": "CCCO", "ket": ""})
    refs["submit_input_mode"].value = "text"
    refs["submit_draw_sync"].value = "2\nmolfile"
    assert refs["coords_widget"].value == "CCCO"


def test_the_converter_line_is_short_and_keeps_the_details_as_its_tooltip(monkeypatch):
    pytest.importorskip("rdkit")
    # Off a login node (there the line says "default polyhedron (login node)").
    _pretend_host(monkeypatch, login=False)
    short =constructor_preview.short_line("rxembed", PT_AMMINE)
    assert short.startswith("rxembed · dative form ✓")
    assert "4 sites" in short and "all polyhedra" in short
    assert PT_AMMINE not in short and "->" not in short


#: Every builder the Submit tab offers a line for, and complexes of three site counts.
BUILDERS = ("manta", "architector", "molsimplify", "mace", "rxembed", "molassembler",
            "metallogen", "mecobi")
FE_AQUA = "[OH2+][Fe-4]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]"
CU_CHLORIDO = "Cl[Cu-3](Cl)(Cl)(Cl)Cl"


def test_a_long_polyhedra_text_is_cut_at_a_word_with_an_ellipsis():
    cut = constructor_preview._at_a_word(
        "every geometry MeCoBi offers for CN 6, its default first; relaxed with its own GFN2-xTB")
    assert cut == "every geometry MeCoBi offers for CN 6…"
    assert constructor_preview._at_a_word("octahedron") == "octahedron"
    long_word = "x" * 60
    assert constructor_preview._at_a_word(long_word) == long_word       # never a word cut


@pytest.mark.parametrize("smiles", [PT_AMMINE, CU_CHLORIDO, FE_AQUA])
def test_no_builder_line_ends_inside_a_word(smiles):
    pytest.importorskip("rdkit")
    import re

    from delfin.common.constructor_inputs import input_for

    for tool in BUILDERS:
        short = constructor_preview.short_line(tool, smiles)
        if not short:
            continue
        last = short.split(" · ")[-1]
        full = " ".join(re.sub(r"\s*\(\d+ sites\)", "",
                               str(input_for(tool, smiles).get("polyhedra") or "")).split())
        stem = last[:-1] if last.endswith("…") else last
        if stem and full.startswith(stem) and len(full) > len(stem):
            assert last.endswith("…"), (tool, short)
            assert not (stem[-1].isalnum() and full[len(stem)].isalnum()), (tool, short)


def test_the_label_shows_the_short_line_and_the_full_one_on_hover():
    pytest.importorskip("rdkit")
    import ipywidgets as widgets

    label = widgets.HTML()
    constructor_preview.update_preview(label, "rxembed", PT_AMMINE)
    visible = label.value.split(">", 1)[1]
    assert "rxembed · dative form ✓" in visible and "-&gt;" not in visible
    assert 'title="rxembed: ' in label.value and "(dative)" in label.value


def test_the_switch_reads_smiles_and_a_plain_converter_says_nothing():
    pytest.importorskip("rdkit")
    from delfin.dashboard import structure_editor  # noqa: F401
    import ipywidgets as widgets

    label = widgets.HTML()
    constructor_preview.update_preview(label, "quick", "c1ccccc1")
    assert label.value == ""
    assert constructor_preview.short_line("quick", "c1ccccc1") == ""


def test_the_switch_is_labelled_smiles(submit_tab):
    refs, _scripts = submit_tab
    assert [label for label, _value in refs["submit_input_mode"].options] == [
        "SMILES", "Draw", "Batch"]


def test_load_js_asks_only_when_told_to():
    assert "w.confirm(" in ketcher.load_js(".x", "CCO")
    quiet = ketcher.load_js(".x", "CCO", ask=False)
    assert quiet.index("go(true); return;") < quiet.index("w.confirm(")



def test_ketchers_update_stands_behind_the_switch(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda _s: None
    tab, refs = tab_submit.create_tab(ctx)
    rows = []

    def walk(node):
        kids = list(getattr(node, "children", ()) or ())
        if any(k is refs["submit_input_mode"] for k in kids):
            rows.append(kids)
        for k in kids:
            walk(k)

    walk(tab)
    assert len(rows) == 1
    row = rows[0]
    assert row.index(refs["submit_draw_update_btn"]) == row.index(refs["submit_input_mode"]) + 1


def _pretend_host(monkeypatch, *, login):
    """A faked login node or workstation, the way the build itself asks (hpc_guard)."""
    from delfin import hpc_guard

    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: login)


def test_on_a_login_node_the_line_says_default_polyhedron(monkeypatch):
    pytest.importorskip("rdkit")
    _pretend_host(monkeypatch, login=True)
    assert "default polyhedron (login node)" in constructor_preview.short_line("rxembed", PT_AMMINE)
    _pretend_host(monkeypatch, login=False)
    assert "all polyhedra" in constructor_preview.short_line("rxembed", PT_AMMINE)


def test_the_line_and_its_tooltip_say_what_this_host_builds(monkeypatch):
    """Line and tooltip come from what the build passes here
    (structure_editor.login_node_shapes), so they never contradict each other."""
    pytest.importorskip("rdkit")
    _pretend_host(monkeypatch, login=True)
    rx_short = constructor_preview.short_line("rxembed", PT_AMMINE)
    rx_full = constructor_preview.preview_line("rxembed", PT_AMMINE)
    assert rx_short.endswith("4 sites · default polyhedron (login node)")
    assert "polyhedra: rxembed's default polyhedron for the site count it reads (4 sites)" in rx_full
    assert "on this login node: the default polyhedron only" in rx_full
    assert "every polyhedron" not in rx_full
    masm_short = constructor_preview.short_line("molassembler", PT_AMMINE)
    masm_full = constructor_preview.preview_line("molassembler", PT_AMMINE)
    assert masm_short.endswith("4 sites · all shapes · 1 conformer per isomer (login node)")
    assert "polyhedra: every shape combination" in masm_full
    assert "on this login node: 1 conformer per isomer" in masm_full

    _pretend_host(monkeypatch, login=False)
    rx_short = constructor_preview.short_line("rxembed", PT_AMMINE)
    rx_full = constructor_preview.preview_line("rxembed", PT_AMMINE)
    assert rx_short.endswith("4 sites · all polyhedra") and "login node" not in rx_short
    assert "polyhedra: every polyhedron of rxembed's register" in rx_full
    assert "login node" not in rx_full
    masm_short = constructor_preview.short_line("molassembler", PT_AMMINE)
    masm_full = constructor_preview.preview_line("molassembler", PT_AMMINE)
    assert masm_short.endswith("4 sites · all shapes") and "login node" not in masm_short
    assert "polyhedra: every shape combination" in masm_full and "login node" not in masm_full


def test_the_page_carries_the_logo_as_its_icon():
    from pathlib import Path

    import delfin

    page = (Path(delfin.__file__).parent / "voila_assets" / "jupyter_data" / "nbconvert"
            / "templates" / "delfin" / "index.html.j2").read_text(encoding="utf-8")
    assert "{%- block body_header -%}" in page
    assert '<link rel="icon" href="data:;base64,=">' in page            # the blank one, replaced
    assert 'data-delfin-favicon="1" href="data:image/png;base64,iVBOR' in page


def test_a_build_in_draw_mode_reads_the_drawing_first(submit_tab, monkeypatch):
    """Convert / MANTA / rxembed in Draw mode: no switch back to SMILES needed."""
    refs, scripts = submit_tab
    state = refs["editor_state"]
    monkeypatch.setattr(ketcher, "load_js", lambda host, text, ask=True: "")
    refs["coords_widget"].value = "CCO"
    refs["submit_input_mode"].value = "draw"
    before = state["smiles_task_id"]
    scripts.clear()
    refs["convert_smiles_quick_button"].click()
    assert state["smiles_task_id"] == before                 # waits for the drawing
    assert any("getMolfile" in s for s in scripts)           # ... which is asked for
    monkeypatch.setattr(ketcher, "smiles_from_drawing",
                        lambda _molfile: {"ok": True, "smiles": "CCCO", "ket": ""})
    refs["submit_draw_sync"].value = "7\nmolfile"
    assert refs["coords_widget"].value == "CCCO"
    # The drawing written into the box retires whatever ran on the old input
    # (+1), then the build that waited for it starts (+1).
    assert state["smiles_task_id"] == before + 2
    assert refs["submit_input_mode"].value == "draw"         # still drawing


def test_back_to_draw_shows_the_drawing_as_drawn(submit_tab, monkeypatch):
    refs, _scripts = submit_tab
    loads = []
    monkeypatch.setattr(ketcher, "load_js",
                        lambda host, text, ask=True: loads.append(text) or "")
    monkeypatch.setattr(ketcher, "frame_html", lambda url, height=None: "<iframe></iframe>")
    refs["coords_widget"].value = "CCO"
    refs["submit_input_mode"].value = "draw"
    monkeypatch.setattr(ketcher, "smiles_from_drawing",
                        lambda _molfile: {"ok": True, "smiles": "CCCO", "ket": "{ket}"})
    refs["submit_input_mode"].value = "text"
    refs["submit_draw_sync"].value = "8\nmolfile"
    assert refs["coords_widget"].value == "CCCO"
    refs["submit_input_mode"].value = "draw"
    assert loads == ["CCO"]          # the canvas is shown as drawn, not laid out anew
    refs["submit_input_mode"].value = "text"
    refs["coords_widget"].value = "c1ccccc1"
    refs["submit_input_mode"].value = "draw"
    assert loads == ["CCO", "c1ccccc1"]                      # something new typed: loaded
