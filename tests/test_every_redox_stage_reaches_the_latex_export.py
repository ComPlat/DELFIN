"""Every redox stage reaches the LaTeX export with SMILES and coordinates.

DELFIN writes ox_step_N / red_step_N next to initial.xyz; the published
figure set needs the structure of each state, not only of S0. These tests
pin the two halves: the parser that reads a stage's coordinates, and the
SMILES derivation that runs on them.

Input: an anonymised stand-in run built by
``tests/fixtures/results_overview/stand_in_run.py``, whose stage ``.inp``
and ``.xyz`` deliberately differ (see that module). It used to be the first
folder under a colleague's cluster home that carried the stage -- so on any
other machine these tests returned early and proved nothing, and the
repository's personal-data invariant refused the path. ``DELFIN_TEST_CALC_DIR``
is still honoured for a developer with real data, but it is no longer a
precondition for running anything.
"""

import os
import sys

import pytest

from delfin.analysis import results_overview as ro

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "fixtures",
                                "results_overview"))
import stand_in_run as fixture  # noqa: E402


@pytest.fixture()
def calc(tmp_path):
    """A stand-in run with an oxidised and a reduced stage.

    Built per test in ``tmp_path`` so nothing is shared and nothing is
    committed as a large blob. ``DELFIN_TEST_CALC_DIR`` overrides it when a
    developer points at real data.
    """
    override = os.environ.get("DELFIN_TEST_CALC_DIR")
    if override and os.path.isdir(override):
        for name in sorted(os.listdir(override)):
            path = os.path.join(override, name)
            if os.path.isdir(path) and os.path.exists(
                    os.path.join(path, "ox_step_1.inp")):
                return path
    root = fixture.build_run(str(tmp_path / "run"))
    # A reduced stage too: the tests below name red_step_1 and red_step_2.
    for stage in ("red_step_1", "red_step_2"):
        fixture.add_stage(root, stage)
    return root


def test_a_stage_input_yields_its_coordinates(calc):
    atoms = ro._parse_orca_inp_xyz(os.path.join(calc, "ox_step_1.inp"))
    assert atoms, "no atoms parsed from ox_step_1.inp"
    assert len(atoms) >= 3
    sym, x, y, z = atoms[0]
    assert sym and isinstance(sym, str)
    assert all(isinstance(v, float) for v in (x, y, z))


def test_every_stage_of_a_calc_is_listed_with_its_geometry(calc):
    states = ro.state_geometries(calc)
    names = [s["stage"] for s in states]
    assert names[0] == "S0", "S0 must come first"
    assert "ox_step_1" in names and "red_step_1" in names
    for state in states:
        assert state["xyz"].strip(), f"{state['stage']} has no coordinates"
        assert state["xyz"].count("\n") >= 1


def test_initial_xyz_and_s0_agree(calc):
    """S0 is initial.xyz: the same atom count must come out."""
    states = {s["stage"]: s for s in ro.state_geometries(calc)}
    assert "S0" in states
    initial = ro.coordinates_page_lines(calc)
    assert initial
    assert len(states["S0"]["xyz"].splitlines()) == len(initial)


def test_a_stage_geometry_derives_a_smiles(calc):
    atoms = ro._parse_orca_inp_xyz(os.path.join(calc, "ox_step_1.inp"))
    smiles = ro._smiles_from_atoms(atoms)
    assert smiles, "no SMILES derived for the oxidised stage"
    # A readable SMILES, not one bracket per atom: the bug this pins.
    assert smiles.count("[") <= 20, smiles


def test_the_latex_export_carries_a_state_block_per_stage(calc, tmp_path):
    from delfin.dashboard import tab_results_overview as tab

    class _Ctx:
        archive_dir = str(tmp_path / "no_archive")
        calc_dir = os.path.dirname(calc)

    _w, refs = tab.create_tab(_Ctx())
    panel = refs["results_overview"]
    panel._on_rescan()
    options = list(panel._calc_select.options)
    wanted = [o for o in options if o[1] == calc]
    assert wanted, f"the stand-in run is not listed: {options[:5]}"
    panel._calc_select._trait_values["value"] = (calc,)
    metrics = list(panel._metric_select.options)
    panel._metric_select._trait_values["value"] = tuple(
        x[1] for x in metrics[:3])
    panel._on_build()
    assert panel._table is not None, "no table built for the stand-in run"
    panel._show_details._trait_values["value"] = True

    # The "Show stages" selector GOVERNS the export: this is the behaviour
    # the package promises. Pin it in both directions -- a selected stage
    # must appear and an unselected one must not -- because an export that
    # ignored the selector would still show the selected stages and look
    # right.
    panel._stage_select._trait_values["value"] = ("initial", "ox_step_1",
                                                 "red_step_1")
    tex = panel._latex_bytes().decode("utf-8")
    for stage in ("ox_step_1", "red_step_1"):
        escaped = stage.replace("_", r"\_")
        assert r"\textbf{State " + escaped in tex, f"{stage} missing"
    assert r"\textbf{State red\_step\_2" not in tex, (
        "an unselected stage reached the export: the selector is not honoured")
    # Every stage it did print carries its coordinates, not just a heading.
    assert tex.count(r"\textbf{Coordinates:}") >= 2
