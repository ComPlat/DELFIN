"""The Gibbs Profile dashboard tab drives propose / load / check / save /
export on a folder, through the buttons a person presses.

Before this file the profile could only be reached from the command line
or a notebook; the dashboard had no tab for it. The tab is a thin layer:
each button calls the CLI's own function, so what is protected here is the
wiring a person relies on -- a proposal never silently replaces an edited
route.yaml, an export never describes edits the route file does not hold,
a path outside the working boundary is refused before anything is read,
and the table says "no number" rather than a zero.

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
    p = tab.GibbsProfilePanel(_Ctx(folder), threaded=False,
                              boundary=lambda: Boundary(home=tmp_path))
    p.folder.value = str(folder)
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


def test_propose_writes_route_yaml_and_never_replaces_it_unasked(panel, folder):
    panel._run(panel.propose)
    route_path = folder / tab.ROUTE_NAME
    assert route_path.is_file(), _status(panel)
    assert panel.route.value == str(route_path)
    assert [s.name for s in load_route(route_path).states] == [
        "S1-educt", "S1", "S1-product"]

    route_path.write_text(route_path.read_text() + "# my edit\n")
    panel._run(panel.propose)
    assert "exists" in _status(panel)
    assert route_path.read_text().endswith("# my edit\n")

    panel.overwrite.value = True
    panel._run(panel.propose)
    assert not route_path.read_text().endswith("# my edit\n")
    assert panel.overwrite.value is False, "the permission is for one press"


def test_load_shows_the_profile_with_units_and_the_summary(panel):
    panel._run(panel.propose)
    panel._run(panel.load)
    assert panel.view.profile is not None, _status(panel)
    assert panel.view_box.children == (panel.view.widget,)
    assert "dG (kcal/mol)" in panel.table.value
    assert "S1-product" in panel.table.value
    assert "298.15 K" in _status(panel)
    assert panel.save_button.disabled is False

    panel.units.value = "kJ/mol"
    panel._run(panel.load)
    assert "dG (kJ/mol)" in panel.table.value


def test_a_state_without_a_number_reads_no_number_not_zero():
    html = tab.table_html({
        "columns": [{"id": "state", "label": "State"},
                    {"id": "dg", "label": "dG (kcal/mol)"}],
        "rows": [{"values": {"state": "TS(a-b)", "dg": None}},
                 {"values": {"state": "SM", "dg": -1.5}}]})
    assert "<td>no number</td>" in html
    assert "<td>−1.50</td>" in html


def test_check_reports_a_sound_route_then_an_unused_output(panel, folder):
    panel._run(panel.propose)
    panel._run(panel.check)
    assert "is sound" in _status(panel), _status(panel)

    _write(folder, "S2_educt", -40.510, 0.02)
    panel._run(panel.check)
    assert "unused" in _status(panel)
    assert "final_Opt_S2_educt" in _status(panel)


def test_save_writes_the_order_and_the_inserted_ts_of_the_view(panel, folder):
    panel._run(panel.propose)
    panel._run(panel.load)
    view = panel.view
    view._insert_ts_state("TS(S1-educt-S1)", "S1-educt", "S1")
    view._apply_order(["S1-product", "S1-educt", "TS(S1-educt-S1)", "S1"])
    panel._run(panel.save)

    route = load_route(folder / tab.ROUTE_NAME)
    assert [s.name for s in route.states] == [
        "S1-product", "S1-educt", "TS(S1-educt-S1)", "S1"]
    inserted = next(s for s in route.states if s.name == "TS(S1-educt-S1)")
    assert inserted.fragments == () and inserted.label == "not computed"
    assert "TS(S1-educt-S1)" in route.pathways[0].states
    assert route.root == str(folder.resolve())


def test_export_refuses_unsaved_edits_and_writes_after_save(panel, folder):
    panel._run(panel.propose)
    panel._run(panel.load)
    panel.view._apply_order(["S1", "S1-educt", "S1-product"])
    panel._run(panel.export)
    assert tab.UNSAVED.split(".")[0] in _status(panel)
    assert not (folder / tab.EXPORT_DIR).exists()

    panel._run(panel.save)
    panel.formats["xlsx"].value = False
    panel.formats["latex"].value = False
    panel._run(panel.export)
    out = folder / tab.EXPORT_DIR
    assert sorted(p.suffix for p in out.iterdir()) == [".csv", ".json"], \
        _status(panel)
    assert "Exported 2 file(s)" in _status(panel)


def test_a_path_outside_the_working_boundary_is_refused(panel):
    panel.folder.value = "/"
    panel._run(panel.propose)
    assert "home directories" in _status(panel)
    panel.route.value = "/route.yaml"
    panel._run(panel.load)
    assert panel.view.profile is None
