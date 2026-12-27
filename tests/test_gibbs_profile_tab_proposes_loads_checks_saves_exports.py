"""The Gibbs Profile dashboard tab: Open a folder -> profile -> Export, and
the closed 'Edit route' section behind it.

Before this file the profile could only be reached from the command line
or a notebook; the dashboard had no tab for it. The tab is a thin layer:
each button calls the CLI's own function, so what is protected here is the
wiring a person relies on -- Open proposes a route only where there is none
and never replaces an edited route.yaml, the figure and the table appear
with the profile, an export never describes edits the route file does not
hold, a path outside the working boundary is refused before anything is
read, and the table says "no number" rather than a zero.

The outputs are written into ``tmp_path`` by the package's synthetic ORCA 6
writer: invented four-atom geometries and energies, no real calculation.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.dashboard import tab_gibbs_profile as tab
from delfin.dashboard.folder_browser import Boundary
from delfin.gibbs_profile.orca_text import orca_output
from delfin.gibbs_profile.route import load_route

QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")
ATOMS = (("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63),
         ("H", -0.63, -0.63, 0.63), ("H", -0.63, 0.63, -0.63))
#: Invented G (Eh) per file; all different, so nothing reads as a duplicate.
G = {"S1_educt": -40.500, "S1_TS": -40.485, "S1_product": -40.502}


def _write(folder: Path, stem: str, g: float, shift: float) -> None:
    saddle = stem.endswith("_TS")
    prefix = "final_OptTS_" if saddle else "final_Opt_"
    atoms = tuple((e, x + shift, y, z) for e, x, y, z in ATOMS)
    text = orca_output(
        name=f"{prefix}{stem}.inp",
        command=("! wB97X-D4 def2-SVP OptTS Freq" if saddle
                 else "! wB97X-D4 def2-SVP Opt Freq"),
        atoms=atoms,
        frequencies=(0.0,) * 6 + ((-412.0,) if saddle else (1500.0,)),
        imaginary_index=6 if saddle else None,
        imag_mode=((0.0, 0.0, 0.1) * len(atoms)) if saddle else (),
        thermochemistry=[dict(temperature_k=298.15, e_el=g - 0.01, zpe=0.018,
                              enthalpy=g + 0.004, entropy_term=0.004,
                              gibbs=g, entropy_line=QRRHO)])
    (folder / f"{prefix}{stem}.out").write_text(text, encoding="utf-8")


class _Ctx:
    def __init__(self, calc_dir):
        self.calc_dir = calc_dir
        self.scripts = []

    def run_js(self, script, **_):
        self.scripts.append(script)


@pytest.fixture()
def folder(tmp_path):
    root = tmp_path / "step"
    root.mkdir()
    for i, (stem, g) in enumerate(G.items()):
        _write(root, stem, g, 0.001 * (i + 1))
    return root


@pytest.fixture()
def panel(folder, tmp_path):
    p = tab.GibbsProfilePanel(_Ctx(tmp_path),
                              boundary=lambda: Boundary(home=tmp_path))
    p.folder.value = str(folder)          # Enter in the box opens it
    return p


def _status(panel) -> str:
    return panel.status.value


def test_the_tab_is_registered_and_builds_without_reading_anything(tmp_path):
    from delfin.dashboard import tab_registry

    assert "delfin.dashboard.tab_gibbs_profile" in \
        tab_registry._BUILTIN_DYNAMIC_TABS, "or it is never imported"
    assert tab.TAB_ID in {t.id for t in tab_registry.registered_tabs()}
    widget, refs = tab.create_tab(_Ctx(tmp_path))
    assert widget is not None and "gibbs_profile" in refs


def test_open_proposes_a_route_where_there_is_none_and_draws_it(panel, folder):
    route_path = folder / tab.ROUTE_NAME
    assert route_path.is_file(), _status(panel)
    assert "proposed one" in _status(panel)
    assert panel._png[:8] == b"\x89PNG\r\n\x1a\n"
    assert 'src="data:image/png;base64,' in panel.figure.value
    assert "max-width:%dpx" % tab.FIGURE_MAX_PX in panel.figure.value
    assert panel.figure.value.count('class="gibbs-spot') == 3
    assert panel.figure.layout.display == ""
    assert panel.table.value.count("<tr>") == 1 + 3, "header + three states"
    assert "dG (kcal/mol)" in panel.table.value
    assert "298.15 K" in _status(panel)
    assert panel.export_button.disabled is False
    assert panel.edit.selected_index is None, "editing stays folded away"


def test_open_loads_an_existing_route_and_never_replaces_it(panel, folder):
    route_path = folder / tab.ROUTE_NAME
    route_path.write_text(route_path.read_text() + "# my edit\n")
    panel._act(panel.open)
    assert route_path.read_text().endswith("# my edit\n")
    assert "proposed" not in _status(panel)

    panel._act(panel.propose_again)
    assert "exists" in _status(panel)
    assert route_path.read_text().endswith("# my edit\n")
    panel.overwrite.value = True
    panel._act(panel.propose_again)
    assert not route_path.read_text().endswith("# my edit\n")
    assert panel.overwrite.value is False, "the permission is for one press"


def test_the_structure_viewer_starts_on_the_ts_and_can_play(panel):
    assert panel.state_choice.value == "S1", "the TS with an imaginary mode"
    assert panel.structure_box.layout.display == ""
    assert panel._vid
    assert panel.play.disabled is False


def test_units_from_the_edit_section_redraw_the_table(panel):
    panel.units.value = "kJ/mol"
    panel._act(panel.open)
    assert "dG (kJ/mol)" in panel.table.value


def test_a_state_without_a_number_reads_no_number_not_zero():
    html = tab.table_html({
        "columns": [{"id": "state", "label": "State"},
                    {"id": "dg", "label": "dG (kcal/mol)"}],
        "rows": [{"values": {"state": "TS(a-b)", "dg": None}},
                 {"values": {"state": "SM", "dg": -1.5}}]})
    assert "no number</td>" in html
    assert "\u22121.50</td>" in html


def test_check_reports_a_sound_route_then_an_unused_output(panel, folder):
    panel._act(panel.check)
    assert "is sound" in _status(panel), _status(panel)
    _write(folder, "S2_educt", -40.510, 0.02)
    panel._act(panel.check)
    assert "unused" in _status(panel)
    assert "Opt_S2_educt" in _status(panel)


def test_save_writes_order_reference_and_pathways_then_redraws(panel, folder):
    panel.order.value = "S1-product"
    panel._move(-1)
    panel._move(-1)
    panel.pathways.value = "main: S1-educt, S1, S1-product\nshort: S1-educt, S1-product"
    panel.reference.value = "S1-product"
    panel._act(panel.save)
    route = load_route(folder / tab.ROUTE_NAME)
    assert [s.name for s in route.states] == ["S1-product", "S1-educt", "S1"]
    assert [p.label for p in route.pathways] == ["main", "short"]
    assert route.reference == "S1-product"
    assert route.root == str(folder.resolve())
    assert "Saved to" in _status(panel)


def test_a_pathway_naming_an_unknown_state_is_refused(panel, folder):
    before = (folder / tab.ROUTE_NAME).read_text()
    panel.pathways.value = "main: S1-educt, nowhere"
    panel._act(panel.save)
    assert "no state named nowhere" in _status(panel)
    assert (folder / tab.ROUTE_NAME).read_text() == before


def test_export_refuses_unsaved_edits_and_writes_after_save(panel, folder):
    panel.order.value = "S1"
    panel._move(-1)
    panel._act(panel.export)
    assert "not saved" in _status(panel)
    assert not (folder / tab.EXPORT_DIR).exists()

    panel._act(panel.save)
    for name in ("xlsx", "latex"):
        panel.formats[name].value = False
    panel.formats["svg"].value = True
    panel._act(panel.export)
    out = folder / tab.EXPORT_DIR
    assert sorted(p.suffix for p in out.iterdir()) == [
        ".csv", ".json", ".png", ".svg"], panel.export_note.value
    assert "Exported 4 file(s)" in panel.export_note.value


def test_a_path_outside_the_working_boundary_is_refused(tmp_path):
    p = tab.GibbsProfilePanel(_Ctx(tmp_path),
                              boundary=lambda: Boundary(home=tmp_path))
    p.folder.value = "/"
    assert "home directories" in _status(p)
    assert p.profile is None


def test_a_route_whose_root_leaves_the_working_boundary_is_refused(
        panel, folder, tmp_path):
    route_path = folder / tab.ROUTE_NAME
    text = route_path.read_text(encoding="utf-8")
    assert "\nroot: .\n" in text, text
    route_path.write_text(text.replace("\nroot: .\n", "\nroot: /\n"),
                          encoding="utf-8")
    fresh = tab.GibbsProfilePanel(_Ctx(tmp_path),
                                  boundary=lambda: Boundary(home=tmp_path))
    fresh.folder.value = str(folder)
    assert "home directories" in _status(fresh)
    assert fresh.profile is None
    fresh._act(fresh.check)
    assert "home directories" in _status(fresh)


def test_a_click_on_a_bar_shows_that_state_and_marks_its_bar(panel):
    panel.pick.value = "S1-product\t1"
    assert panel.state_choice.value == "S1-product"
    assert 'class="gibbs-spot chosen" data-state="S1-product"' \
        in panel.figure.value
    assert any("gibbs-tab-pick" in s for s in panel.ctx.scripts), \
        "the click script is sent"
    panel.pick.value = "nowhere\t2"
    assert panel.state_choice.value == "S1-product"
    assert "nowhere has no structure" in panel.figure_hint.value


def test_a_closed_cycle_draws_one_turnover_and_exports_without_a_save(
        panel, folder):
    """close_cycle: the line ends on catalyst + product (decided 27.12.2026).

    route.yaml closes the line by naming the reference again after the
    product. The built profile cuts that repeat (it would be drawn at 0);
    the tab filled its edit box from the *built* route, so the box differed
    from route.yaml at once and Export refused with "not saved" before
    anyone had edited a thing. The edit box shows the route file; figure and
    table show one point per state.
    """
    import dataclasses

    from delfin.gibbs_profile.route import dump_route
    from delfin.gibbs_profile.types import Pathway
    route_path = folder / tab.ROUTE_NAME
    route = load_route(route_path)
    closed = tuple(Pathway(p.label, tuple(p.states) + (route.reference,))
                   for p in route.pathways)
    assert closed and all(p.states[0] == route.reference for p in closed)
    dump_route(dataclasses.replace(route, close_cycle=True, pathways=closed),
               route_path)
    panel._act(panel.open)
    assert panel.profile.route.close_cycle is True, _status(panel)
    assert panel._saved.pathways == closed
    built = panel.profile.route.pathways[0].states
    assert built == closed[0].states[:-1], "the repeat is cut in the profile"
    assert panel.figure.value.count('class="gibbs-spot') == 3
    assert panel.table.value.count("<tr>") == 1 + 3
    assert panel._edited() == panel._saved
    for name in ("xlsx", "latex"):
        panel.formats[name].value = False
    panel._act(panel.export)
    assert "not saved" not in _status(panel), _status(panel)
    assert "Exported" in panel.export_note.value, panel.export_note.value
