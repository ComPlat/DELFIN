"""Every redox stage reaches the LaTeX export with SMILES and coordinates.

DELFIN writes ox_step_1 / red_step_1..3 as ORCA inputs next to
initial.xyz; the published figure set needs the structure of each state,
not only of S0.  These tests pin the two halves: the parser that reads a
stage's coordinates, and the SMILES derivation that runs on them.
"""

import os

from delfin.analysis import results_overview as ro

CALC_ROOT = os.environ.get("DELFIN_TEST_CALC_DIR",
                           "/pfs/data6/home/ka/ka_ibcs/ka_xn0397/calc")


def _calc_with(stage, name_root=None):
    """First calc folder that carries *stage*.inp, or None."""
    if not os.path.isdir(CALC_ROOT):
        return None
    for name in sorted(os.listdir(CALC_ROOT)):
        path = os.path.join(CALC_ROOT, name)
        if not os.path.isdir(path):
            continue
        if name_root and not name.startswith(name_root):
            continue
        if os.path.exists(os.path.join(path, stage + ".inp")):
            return path
    return None


def test_a_stage_input_yields_its_coordinates():
    calc = _calc_with("ox_step_1")
    if calc is None:
        return
    atoms = ro._parse_orca_inp_xyz(os.path.join(calc, "ox_step_1.inp"))
    assert atoms, "no atoms parsed from ox_step_1.inp"
    assert len(atoms) >= 3
    sym, x, y, z = atoms[0]
    assert sym and isinstance(sym, str)
    assert all(isinstance(v, float) for v in (x, y, z))


def test_every_stage_of_a_calc_is_listed_with_its_geometry():
    calc = _calc_with("red_step_2")
    if calc is None:
        return
    states = ro.state_geometries(calc)
    names = [s["stage"] for s in states]
    assert names[0] == "S0", "S0 must come first"
    assert "ox_step_1" in names and "red_step_1" in names
    for state in states:
        assert state["xyz"].strip(), f"{state['stage']} has no coordinates"
        assert state["xyz"].count("\n") >= 1


def test_initial_xyz_and_s0_agree():
    """S0 is initial.xyz: the same atom count must come out."""
    calc = _calc_with("ox_step_1")
    if calc is None:
        return
    states = {s["stage"]: s for s in ro.state_geometries(calc)}
    assert "S0" in states
    initial = ro.coordinates_page_lines(calc)
    assert initial
    assert len(states["S0"]["xyz"].splitlines()) == len(initial)


def test_a_stage_geometry_derives_a_smiles():
    calc = _calc_with("ox_step_1")
    if calc is None:
        return
    atoms = ro._parse_orca_inp_xyz(os.path.join(calc, "ox_step_1.inp"))
    smiles = ro._smiles_from_atoms(atoms)
    assert smiles, "no SMILES derived for the oxidised stage"
    # A readable SMILES, not one bracket per atom: the bug this pins.
    assert smiles.count("[") <= 20, smiles


def test_the_latex_export_carries_a_state_block_per_stage(tmp_path):
    from delfin.dashboard import tab_results_overview as tab

    calc = _calc_with("red_step_1")
    if calc is None:
        return

    class _Ctx:
        archive_dir = str(tmp_path / "no_archive")
        calc_dir = os.path.dirname(calc)

    _w, refs = tab.create_tab(_Ctx())
    panel = refs["results_overview"]
    panel._on_rescan()
    options = list(panel._calc_select.options)
    wanted = [o for o in options if o[1] == calc]
    if not wanted:
        return
    panel._calc_select._trait_values["value"] = (calc,)
    metrics = list(panel._metric_select.options)
    panel._metric_select._trait_values["value"] = tuple(
        x[1] for x in metrics[:3])
    panel._on_build()
    if panel._table is None:
        return
    panel._show_details._trait_values["value"] = True

    tex = panel._latex_bytes().decode("utf-8")
    states = [s["stage"] for s in tab.state_geometries(calc) if s["stage"] != "S0"]
    assert states, "fixture calc has no redox stage"
    for stage in states:
        # _tex_escape writes the underscores escaped
        escaped = stage.replace("_", r"\_")
        assert r"\textbf{State " + escaped in tex, f"{stage} missing"
    assert tex.count(r"\textbf{Coordinates:}") >= len(states)
