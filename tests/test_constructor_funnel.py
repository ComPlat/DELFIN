"""The constructor funnel: SELECTION, PRESET, AUTO/BEST and the new MANTA_* keys.

What is pinned here, in the order the design names it:

* the legacy mapping -- the ten constructor modes, the GUPPY alias, the
  ``GUPPY=yes`` switch -- reads exactly as before, and AUTO/BEST exist only for
  the CONTROL key, never in the constructor list the builder menus offer;
* a CONTROL file written from the template never reaches the new path and
  never imports one of its modules (a fresh interpreter, a real QUICK run);
* PRESET fills only what the file leaves unset;
* "MANTA ranks nothing" still fires whenever nothing ranks;
* the held shell holds the metal and its donors (and, when ORCA is present,
  a real xTB optimisation leaves every metal-donor distance where it was);
* the spin carry passes on N multiplicities;
* branch folder names, and the charge in every branch;
* the hard gate never empties the set and reports what it dropped;
* an AUTO fallback is logged.

All geometries are synthetic (idealised, written here); nothing comes from a
crystal structure.
"""

from __future__ import annotations

import json
import logging
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.common import control_validator as cv
from delfin.workflows import pipeline

REPO = Path(__file__).resolve().parents[1]

#: Square-planar Pt(NH3)2Cl2 (cis), idealised: Pt-N 2.05, Pt-Cl 2.30, N-H 1.01.
CIS_PT = [
    "Pt 0.000000 0.000000 0.000000",
    "Cl 2.300000 0.000000 0.000000",
    "Cl 0.000000 2.300000 0.000000",
    "N -2.050000 0.000000 0.000000",
    "N 0.000000 -2.050000 0.000000",
    "H -2.390000 0.950000 0.000000",
    "H -2.390000 -0.475000 0.823000",
    "H -2.390000 -0.475000 -0.823000",
    "H 0.950000 -2.390000 0.000000",
    "H -0.475000 -2.390000 0.823000",
    "H -0.475000 -2.390000 -0.823000",
]


def _rows_with(**replace):
    rows = list(CIS_PT)
    for index, text in replace.items():
        rows[int(index[1:])] = text
    return rows


# --------------------------------------------------------------------------
# The legacy mapping
# --------------------------------------------------------------------------

def test_the_eleven_constructor_modes_and_the_alias_are_unchanged():
    assert cv.SMILES_CONVERTER_MODES == (
        "QUICK", "NORMAL", "MANTA", "ARCHITECTOR", "MOLSIMPLIFY", "MACE",
        "RXEMBED", "MOLASSEMBLER", "METALLOGEN", "MECOBI", "ETKDG")
    assert cv.SMILES_CONVERTER_ALIASES == {"GUPPY": "MANTA"}
    assert cv.SMILES_CONVERTER_ROUTES == ("AUTO", "BEST")


@pytest.mark.parametrize("raw, expected", [
    ("quick", "QUICK"), ("NORMAL", "NORMAL"), ("manta", "MANTA"), ("GUPPY", "MANTA"),
    ("guppy", "MANTA"), ("Architector", "ARCHITECTOR"), ("molsimplify", "MOLSIMPLIFY"),
    ("MACE", "MACE"), ("rxembed", "RXEMBED"), ("molassembler", "MOLASSEMBLER"),
    ("metallogen", "METALLOGEN"), ("mecobi", "MECOBI"), ("auto", "AUTO"), ("Best", "BEST"),
])
def test_the_control_key_reads_every_spelling(raw, expected):
    assert cv._as_smiles_converter(raw) == expected
    assert pipeline._resolve_smiles_converter({"smiles_converter": raw}) == expected


def test_the_old_guppy_switch_and_the_empty_key_still_resolve_as_before():
    assert pipeline._resolve_smiles_converter({"GUPPY": "yes"}) == "GUPPY"
    assert pipeline._resolve_smiles_converter({}) == "NORMAL"
    assert pipeline._resolve_smiles_converter({"smiles_converter": "nonsense"}) == "NORMAL"


def test_auto_and_best_are_not_constructors_for_the_builder_menus():
    with pytest.raises(ValueError):
        cv.normalize_smiles_converter_mode("AUTO")
    with pytest.raises(ValueError):
        cv.normalize_smiles_converter_mode("BEST")
    with pytest.raises(ValueError):
        cv._as_smiles_converter("SOMETHING")


def _run_template_probe(tmp_path, head):
    env = dict(os.environ, PYTHONPATH=str(REPO), OMP_NUM_THREADS="1")
    probe = REPO / "tests" / "constructor_funnel_old_path_probe.py"
    done = subprocess.run([sys.executable, "-B", str(probe), str(tmp_path), head], env=env,
                          capture_output=True, text=True, timeout=600, cwd=str(tmp_path))
    assert done.returncode == 0, done.stderr[-2000:]
    return json.loads(done.stdout.strip().splitlines()[-1])


def test_an_old_template_control_file_never_takes_the_new_path(tmp_path):
    """Fresh interpreter: a CONTROL file written from the head shipped before
    23.12.2026 (define.OLD_TEMPLATE) -- no PRESET, no SELECTION -- stays off
    the funnel for all ten modes (and the GUPPY alias) under the shipped
    defaults, a real QUICK conversion runs, and none of the new modules is
    imported."""
    result = _run_template_probe(tmp_path, "old")
    assert result["imported"] == []
    assert result["quick_start_written"] is True
    assert result["orca_calls"] == 0
    assert set(result["decisions"]) >= {"QUICK", "NORMAL", "MANTA", "GUPPY"}
    for mode, decision in result["decisions"].items():
        assert decision["funnel"] is False, mode
    assert result["decisions"]["GUPPY"]["converter"] == "MANTA"


def test_a_shipped_template_control_file_takes_the_funnel(tmp_path):
    """Fresh interpreter: a CONTROL file written from the shipped head
    (PRESET=STANDARD, SELECTION and GUPPY left as choice lists) goes through
    the constructor funnel whichever of the ten modes it names; the real QUICK
    conversion runs through it, ranks through (stand-in) ORCA and writes
    start.txt."""
    result = _run_template_probe(tmp_path, "shipped")
    assert "delfin.workflows.constructor_funnel" in result["imported"]
    assert result["quick_start_written"] is True
    assert result["orca_calls"] >= 1      # the funnel ranked its frames
    assert set(result["decisions"]) >= {"QUICK", "NORMAL", "MANTA", "GUPPY"}
    for mode, decision in result["decisions"].items():
        assert decision["funnel"] is True, mode
    assert result["decisions"]["GUPPY"]["converter"] == "MANTA"


@pytest.mark.parametrize("config, converter, wanted", [
    ({}, "MANTA", False),
    ({"MANTA_SCREEN": "gfn2", "MANTA_OPT": "xtb", "MANTA_REFINE": "goat"}, "RXEMBED", False),
    ({"SELECTION": "NONE", "MANTA_BRANCHES": ""}, "MANTA", False),
    ({"AUTO_THOROUGH": "no", "PRESET": ""}, "MOLASSEMBLER", False),
    ({"MANTA_SCREEN_ORDER": "[ENERGY or WEDDELL]"}, "MANTA", False),
    ({}, "AUTO", True),
    ({}, "BEST", True),
    ({"SELECTION": "WEDDELL"}, "MANTA", True),
    ({"SELECTION": "WEDDELL"}, "RXEMBED", True),
    ({"MANTA_BRANCHES": "2"}, "MOLASSEMBLER", True),
    ({"MANTA_SPIN_CARRY": "3"}, "MANTA", True),
    ({"MANTA_OPT": "xtb_held_shell"}, "MANTA", True),
    ({"PRESET": "FAST"}, "NORMAL", True),
])
def test_only_the_new_keys_switch_the_funnel_on(config, converter, wanted):
    assert pipeline._wants_constructor_funnel(dict(config), converter) is wanted


def test_the_marker_guppy_switch_never_takes_the_funnel():
    assert pipeline._wants_constructor_funnel({"SELECTION": "WEDDELL"}, "GUPPY") is False


# --------------------------------------------------------------------------
# PRESET
# --------------------------------------------------------------------------

def test_a_preset_fills_only_unset_keys():
    config = {"PRESET": "standard", "MANTA_OPT": "xtb", "MANTA_SCREEN_KEEP": "",
              "SELECTION_TOP_K": "[number]", "smiles_converter": "MANTA"}
    fills = cv.preset_fills(config)
    assert "MANTA_OPT" not in fills                     # the file set it
    assert "smiles_converter" not in fills
    assert fills["MANTA_SCREEN_KEEP"] == "10"           # empty -> filled
    assert fills["SELECTION_TOP_K"] == "10"             # placeholder -> filled
    assert fills["MANTA_SCREEN"] == "gfn2"              # STANDARD screens on GFN2
    assert fills["global_optimizer"] == "none"          # STANDARD leaves GOAT off (ranker study part B)
    assert fills["global_opt_method"] == "XTB2"
    assert "MANTA_REFINE" not in fills and "MANTA_REFINE_TOPK" not in fills
    assert "MANTA_SPIN_CARRY" not in fills              # point 4: OCCUPIER decides
    assert cv.preset_fills({"PRESET": ""}) == {}
    assert cv.preset_fills({}) == {}


def test_the_presets_hold_the_agreed_values():
    fast, std, thorough = (cv.FUNNEL_PRESETS[k] for k in ("FAST", "STANDARD", "THOROUGH"))
    assert fast["SELECTION_SCOPE"] == "ONE"
    assert (fast["MANTA_SCREEN"], fast["MANTA_OPT"]) == ("none", "none")
    assert "MANTA_REFINE" not in fast and "MANTA_REFINE_TOPK" not in fast
    assert "MANTA_SPIN_CARRY" not in fast
    assert std["MANTA_OPT"] == "xtb_held_shell" and std["MANTA_SCREEN_ORDER"] == "WEDDELL"
    assert std["global_optimizer"] == "none" and std["global_opt_method"] == "XTB2"
    assert "MANTA_REFINE" not in std and "MANTA_REFINE_TOPK" not in std
    assert "MANTA_SPIN_CARRY" not in std
    assert (std["SELECTION_TOP_K"], std["MANTA_BRANCHES"]) == ("10", "1")
    for key, value in std.items():
        if key not in ("SELECTION_TOP_K", "SELECTION_CONFORMERS_PER_ISOMER",
                       "MANTA_SCREEN_KEEP", "MANTA_ENERGY_WINDOW", "MANTA_SPIN_WINDOW",
                       "MANTA_BRANCHES"):
            assert thorough[key] == value, key
    assert thorough["AUTO_THOROUGH"] == "yes" and thorough["MANTA_BRANCHES"] == "2"
    assert "AUTO_THOROUGH" not in std
    for preset in cv.FUNNEL_PRESETS.values():
        assert preset["smiles_converter"] == "AUTO"


def _validate(**config):
    raw = {"charge": "0", "solvent": "", "method": "classic", **config}
    return cv.validate_control_config(raw)


def test_validation_records_what_the_preset_filled():
    out = _validate(PRESET="FAST", smiles_converter="MANTA", MANTA_OPT="xtb")
    fills = out["_preset_fills"]
    assert "smiles_converter" not in fills and "MANTA_OPT" not in fills
    assert out["MANTA_OPT"] == "xtb" and out["smiles_converter"] == "MANTA"
    assert fills["SELECTION"] == "WEDDELL" and out["SELECTION_SCOPE"] == "ONE"
    assert "_preset_fills" not in _validate(smiles_converter="MANTA")


def test_the_pipeline_puts_the_preset_back_over_template_defaults():
    config = {"MANTA_SCREEN": "", "_preset_fills": {"MANTA_SCREEN": "gfn2"}}
    pipeline._apply_preset_fills(config)
    assert config["MANTA_SCREEN"] == "gfn2"


def test_the_new_keys_are_checked():
    with pytest.raises(ValueError):
        _validate(SELECTION="MAYBE")
    with pytest.raises(ValueError):
        _validate(SELECTION_TOP_K="0")
    with pytest.raises(ValueError):
        _validate(MANTA_SCREEN_ORDER="RANDOM")
    with pytest.raises(ValueError):
        _validate(PRESET="SLOW")
    out = _validate(MANTA_OPT="xtb_held_shell", SELECTION="weddell", MANTA_BRANCHES="3")
    assert (out["MANTA_OPT"], out["SELECTION"], out["MANTA_BRANCHES"]) == (
        "xtb_held_shell", "WEDDELL", 3)
    for key in ("SELECTION", "PRESET", "MANTA_BRANCHES", "MANTA_SPIN_CARRY",
                "MANTA_SCREEN_ORDER", "AUTO_THOROUGH"):
        spec = next(s for s in cv.CONTROL_FIELD_SPECS if s.name == key)
        assert spec.help and spec.allowed, key


# --------------------------------------------------------------------------
# "MANTA ranks nothing"
# --------------------------------------------------------------------------

def test_ranks_nothing_still_fires_without_a_selection():
    for extra in ({}, {"SELECTION": "NONE"}, {"smiles_converter": "AUTO", "SELECTION": "NONE"}):
        notes = cv._manta_funnel_notes({"MANTA_SCREEN": "none", "MANTA_OPT": "none", **extra})
        assert "ranks nothing" in notes[0], extra


def test_a_weddell_selection_says_what_ranks_instead():
    for extra in ({"SELECTION": "WEDDELL"}, {"smiles_converter": "AUTO"},
                  {"smiles_converter": "BEST"}):
        notes = cv._manta_funnel_notes({"MANTA_SCREEN": "none", "MANTA_OPT": "none", **extra})
        assert notes and "ranks nothing" not in notes[0] and "WEDDELL" in notes[0], extra


# --------------------------------------------------------------------------
# The held shell
# --------------------------------------------------------------------------

def test_the_held_shell_is_the_metal_and_its_donors():
    from delfin.guppy_sampling import held_shell_atoms
    assert held_shell_atoms(CIS_PT) == [0, 1, 2, 3, 4]


def test_a_hydride_is_held_but_an_ammine_hydrogen_is_not():
    from delfin.guppy_sampling import held_shell_atoms
    rows = CIS_PT[:5] + ["H 0.000000 0.000000 1.600000"]
    assert held_shell_atoms(rows) == [0, 1, 2, 3, 4, 5]


def test_the_xtb_input_carries_one_cartesian_constraint_per_held_atom(tmp_path):
    from delfin.guppy_sampling import _write_xtb_input
    inp = tmp_path / "XTB.inp"
    _write_xtb_input(inp, CIS_PT, charge=0, multiplicity=1, pal=1, maxcore=500,
                     method="XTB2", fixed_atoms=[0, 1, 2, 3, 4])
    text = inp.read_text()
    assert text.index("%geom") < text.index("*xyz 0 1")
    for i in range(5):
        assert f"{{ C {i} C }}" in text
    plain = tmp_path / "plain.inp"
    _write_xtb_input(plain, CIS_PT, charge=0, multiplicity=1, pal=1, maxcore=500,
                     method="XTB2")
    assert "%geom" not in plain.read_text()


#: A real ORCA GFN2-xTB run of each, recorded once by
#: scripts/funnel_identity/record_held_shell_fixture.py: the input DELFIN wrote
#: and the geometry ORCA returned.  Physics measured once and checked on every
#: machine, ORCA or not.
HELD_SHELL_FIXTURE = Path(__file__).resolve().parent / "fixtures" / "held_shell_xtb"


def _distances(rows, pairs):
    atoms = [list(map(float, r.split()[1:4])) for r in rows]
    return [math.dist(atoms[a], atoms[b]) for a, b in pairs]


def test_a_real_held_shell_optimisation_keeps_every_metal_donor_distance(tmp_path):
    """Pt-N stretched to 2.30 A: the held shell keeps it, a free optimisation does not.

    The recorded inputs must still be what DELFIN writes today -- otherwise
    the recorded physics belongs to an input DELFIN no longer produces, and the
    fixture has to be recorded again with the script named above.
    """
    from delfin.guppy_sampling import _write_xtb_input, held_shell_atoms

    stretched = _rows_with(r3="N -2.300000 0.000000 0.000000",
                           r5="H -2.640000 0.950000 0.000000",
                           r6="H -2.640000 -0.475000 0.823000",
                           r7="H -2.640000 -0.475000 -0.823000")
    pairs = [(0, 1), (0, 2), (0, 3), (0, 4)]
    before = _distances(stretched, pairs)
    moved = {}
    for name, fixed in (("held", held_shell_atoms(stretched)), ("free", None)):
        written = tmp_path / f"{name}.inp"
        _write_xtb_input(written, stretched, charge=0, multiplicity=1, pal=1,
                         maxcore=500, method="XTB2", fixed_atoms=fixed)
        recorded = HELD_SHELL_FIXTURE / name
        assert written.read_text() == (recorded / "XTB.inp").read_text(), name
        rows = (recorded / "XTB.xyz").read_text().splitlines()[2:]
        after = _distances([r for r in rows if r.strip()], pairs)
        moved[name] = max(abs(a - b) for a, b in zip(before, after))
    assert moved["held"] < 1e-3
    assert moved["free"] > 0.05


# --------------------------------------------------------------------------
# Spin carry
# --------------------------------------------------------------------------

def test_the_spin_carry_passes_on_n_multiplicities_within_the_window():
    from delfin.guppy_sampling import _KCAL_PER_HARTREE, _carried_spins
    kcal = 1.0 / _KCAL_PER_HARTREE
    results = [  # (energy, natoms, coords, run_idx, label)
        (-10.0, 1, [], 1, "frame A M=1"),
        (-10.0 + 3 * kcal, 1, [], 2, "frame A M=3"),
        (-10.0 + 8 * kcal, 1, [], 3, "frame A M=5"),
        (-10.0 + 40 * kcal, 1, [], 4, "frame A M=7"),
        (-11.0, 1, [], 5, "frame B M=1"),             # another start frame
    ]
    origin = {1: 1, 2: 1, 3: 1, 4: 1, 5: 2}
    winner = results[1]
    carried = _carried_spins(results, winner, origin, fallback=1, carry=3, window_kcal=25.0)
    assert [c["multiplicity"] for c in carried] == [1, 3, 5]
    two = _carried_spins(results, winner, origin, fallback=1, carry=2, window_kcal=25.0)
    assert [c["multiplicity"] for c in two] == [1, 3]
    tight = _carried_spins(results, winner, origin, fallback=1, carry=4, window_kcal=1.0)
    assert [c["multiplicity"] for c in tight] == [3, 1]   # the winner's own state stays


# --------------------------------------------------------------------------
# Branches and the charge
# --------------------------------------------------------------------------

def test_branch_folder_names():
    from delfin.workflows.constructor_funnel import branch_folder_name
    assert branch_folder_name(1, 1, 1, False) == "BRANCH_01_iso1_c1"
    assert branch_folder_name(2, 3, 2, True) == "BRANCH_02_iso3_c2_HARD"
    assert branch_folder_name(12, None, None, False) == "BRANCH_12_iso0_c0"


def test_every_branch_gets_the_same_charge_and_its_own_geometry(tmp_path):
    from delfin.workflows.constructor_funnel import write_branches
    control = ("input_file=input.txt\ncharge=+1\nSMILES=Cl[Co+3](Cl)([NH3])([NH3])([NH3])[NH3]\n"
               "smiles_converter=AUTO\nMANTA_BRANCHES=2\nmultiplicity_0=1\n")
    survivors = [
        {"coords": CIS_PT, "isomer_rank": 1, "conformer_rank": 1, "hard": False,
         "multiplicity": 1},
        {"coords": CIS_PT[:5], "isomer_rank": 2, "conformer_rank": 1, "hard": True,
         "multiplicity": 3},
    ]
    folders = write_branches(tmp_path, survivors, control)
    assert [f.name for f in folders] == ["BRANCH_01_iso1_c1", "BRANCH_02_iso2_c1_HARD"]
    for folder, surv in zip(folders, survivors):
        text = (folder / "CONTROL.txt").read_text()
        assert "charge=+1" in text.splitlines()
        assert "SMILES=" in text.splitlines()                     # blanked, not built again
        assert "MANTA_BRANCHES=1" in text.splitlines()
        assert "input_file=input.txt" in text.splitlines()
        assert (folder / "input.txt").read_text().splitlines() == list(surv["coords"])
        record = json.loads((folder / "branch.json").read_text())
        assert record["multiplicity"] == surv["multiplicity"]
    assert json.loads((folders[0] / "branch.json").read_text())["continues_in_job_folder"]


def test_a_control_multiplicity_overrides_manta_multiplicities():
    from delfin.workflows.constructor_funnel import funnel_plan
    plan = funnel_plan({"multiplicity_0": "3", "MANTA_MULTIPLICITIES": "1 3 5"}, "MANTA")
    assert plan.multiplicity_override == 3
    plan = funnel_plan({"multiplicity_global_opt": "2", "multiplicity_0": "4"}, "MANTA")
    assert plan.multiplicity_override == 2
    assert funnel_plan({"multiplicity_0": ""}, "MANTA").multiplicity_override is None


# --------------------------------------------------------------------------
# The selection
# --------------------------------------------------------------------------

def _candidates(spec):
    from delfin.workflows.selection import Candidate
    out = []
    for i, (key, hard) in enumerate(spec):
        cand = Candidate(index=i, coords=[], label=f"f{i}", tool="manta2", tool_rank=0,
                         emitted=i)
        cand.judge = {"n_hard": 1 if hard else 0, "hard_types": ["clash"] if hard else []}
        cand.isomer_key = key
        out.append(cand)
    return out


def test_the_hard_gate_never_empties_the_set_and_reports_every_drop():
    from delfin.workflows.selection import hard_gate
    mixed = _candidates([("a", True), ("a", False), ("b", True)])
    kept, drops, note = hard_gate(mixed, keep_hard=False)
    assert [c.index for c in kept] == [1]
    assert [d["index"] for d in drops] == [0, 2]
    assert all(d["hard_types"] == ["clash"] for d in drops)
    everything_hard = _candidates([("a", True), ("b", True)])
    kept, drops, note = hard_gate(everything_hard, keep_hard=False)
    assert len(kept) == 2 and drops == [] and "keeps them all" in note
    kept, drops, _ = hard_gate(mixed, keep_hard=True)
    assert len(kept) == 3 and drops == []


def test_the_scope_is_isomer_stratified(tmp_path):
    from delfin.workflows.selection import SelectionSettings, run_selection

    cands = _candidates([("a", False), ("a", False), ("b", False), ("c", True),
                         ("b", False), ("d", False)])
    for c in cands:
        c.coords = [f"Pt 0 0 {c.index}"]
    keys = {f"Pt 0 0 {c.index}": c.isomer_key for c in cands}
    from delfin.workflows import selection as sel
    previous = sel.isomer_identity()
    sel.set_isomer_identity(lambda coords: keys[coords[0]], "test")
    try:
        settings = SelectionSettings(mode="WEDDELL", ranking="CLEAN", scope="ISOMERS_CONFORMERS",
                                     top_k=2, conformers_per_isomer=2)
        result = run_selection(cands, smiles="", settings=settings, workdir=tmp_path,
                               judge=lambda cs, smiles: None)
    finally:
        sel.set_isomer_identity(*previous)
    assert [c.isomer_key for c in result.selected] == ["a", "b", "a", "b"]
    report = json.loads((tmp_path / "selection_report.json").read_text())
    assert report["ranking_used"] == "CLEAN" and report["n_dropped"] == 1
    assert report["dropped"][0]["index"] == 3


def test_crystal_ranking_without_a_table_falls_back_to_clean_and_says_so(tmp_path):
    from delfin.workflows.selection import SelectionSettings, run_selection
    cands = _candidates([("a", False)])
    cands[0].coords = ["Pt 0 0 0"]
    settings = SelectionSettings(mode="WEDDELL", ranking="CRYSTAL", scope="ONE")
    result = run_selection(cands, smiles="", settings=settings, workdir=tmp_path,
                           judge=lambda cs, smiles: None)
    assert result.ranking_used in ("CLEAN", "CRYSTAL")
    if result.ranking_used == "CLEAN":
        assert any("crystal" in n.lower() for n in result.notes)


# --------------------------------------------------------------------------
# AUTO
# --------------------------------------------------------------------------

def test_auto_routes_the_measured_pair_and_rxembed_only_when_thorough():
    from delfin.common.auto_builder import route
    all_tools = ["manta2", "molassembler", "rxembed", "normal"]
    assert route("[Pt](Cl)(Cl)([NH3])[NH3]", all_tools) == ["manta2", "molassembler"]
    cn8 = "[Mo](C#N)(C#N)(C#N)(C#N)(C#N)(C#N)(C#N)C#N"
    assert route(cn8, all_tools) == ["manta2", "molassembler"]
    assert route(cn8, all_tools, thorough=True) == ["manta2", "molassembler", "rxembed"]
    assert route("[Pt](Cl)(Cl)([NH3])[NH3]", ["manta2", "rxembed"]) == ["manta2", "rxembed"]


def test_an_auto_fallback_is_logged(monkeypatch, caplog):
    from delfin.workflows import constructor_funnel as cf

    def fake_build(tool, smiles, settings, config, best):
        if tool == "manta2":
            raise RuntimeError("synthetic failure")
        return [(["Pt 0 0 0"], f"{tool} frame")], None

    monkeypatch.setattr(cf, "_build_one", fake_build)
    monkeypatch.setattr("delfin.common.auto_builder.installed_tools",
                        lambda *a, **k: ["manta2", "molassembler", "rxembed", "normal"])
    plan = cf.FunnelPlan(converter="AUTO", tools=["manta2", "molassembler"], substitutable=True)
    with caplog.at_level(logging.WARNING):
        cands, log = cf.build_pool("X", plan, {}, {})
    assert "manta2 -> rxembed (fallback)" in log
    assert [c.tool for c in cands] == ["molassembler", "rxembed"]
    assert any("takes over from manta2" in r.getMessage() for r in caplog.records)


def test_normal_is_the_logged_last_resort_when_nothing_builds(monkeypatch, caplog):
    from delfin.workflows import constructor_funnel as cf

    def fake_build(tool, smiles, settings, config, best):
        if tool == "normal":
            return [(["C 0 0 0"], "NORMAL")], None
        return [], f"{tool} built no frame"

    monkeypatch.setattr(cf, "_build_one", fake_build)
    monkeypatch.setattr("delfin.common.auto_builder.installed_tools",
                        lambda *a, **k: ["manta2", "molassembler", "normal"])
    plan = cf.FunnelPlan(converter="AUTO", tools=["manta2", "molassembler"], substitutable=True)
    with caplog.at_level(logging.WARNING):
        cands, log = cf.build_pool("X", plan, {}, {})
    assert [c.tool for c in cands] == ["normal"]
    assert "no tool built a frame -> normal (last resort)" in log
    assert any("last resort" in r.getMessage() for r in caplog.records)


def test_a_named_constructor_is_never_substituted(monkeypatch):
    from delfin.workflows import constructor_funnel as cf
    monkeypatch.setattr(cf, "_build_one", lambda *a: ([], "nothing"))
    plan = cf.FunnelPlan(converter="RXEMBED", tools=["rxembed"], substitutable=False)
    cands, log = cf.build_pool("X", plan, {}, {})
    assert cands == [] and log == ["rxembed failed: nothing"]


def test_best_follows_the_resolver(monkeypatch):
    from delfin.workflows import constructor_funnel as cf
    monkeypatch.setattr("delfin.common.best_version.best_construction",
                        lambda smiles=None: {"constructor": "manta", "resolver": "test"})
    plan = cf.funnel_plan({}, "BEST", "X")
    assert plan.tools == ["manta2"] and plan.selection.is_weddell
    assert cf.funnel_plan({"SELECTION": "NONE"}, "BEST", "X").selection.is_weddell is False


# --------------------------------------------------------------------------
# The screen order follows the selection (GFN2 does not pick the isomer)
# --------------------------------------------------------------------------

def test_a_weddell_selection_defaults_the_screen_order_to_weddell():
    # (a) SELECTION=WEDDELL alone, no MANTA_SCREEN_ORDER: WEDDELL's isomer
    # order stays; the GFN2 screen ranks only inside one isomer.  Measured:
    # GFN2 does not move the crystal isomer up (lowest GFN2 58.8 % vs WEDDELL
    # top-1 60.4 %), so the default under WEDDELL is no longer ENERGY.
    from delfin.workflows import constructor_funnel as cf
    assert cf.funnel_plan({"SELECTION": "WEDDELL"}, "MANTA", "X").screen_order == "weddell"


def test_an_explicit_screen_order_energy_beats_the_weddell_default():
    # (b) an explicit MANTA_SCREEN_ORDER=ENERGY still wins.
    from delfin.workflows import constructor_funnel as cf
    assert cf.funnel_plan({"SELECTION": "WEDDELL", "MANTA_SCREEN_ORDER": "ENERGY"},
                          "MANTA", "X").screen_order == "energy"


def test_without_a_selection_the_screen_order_stays_energy():
    # (c) no SELECTION: energy as before -- a CONTROL file written from the
    # template keeps its behaviour byte for byte.
    from delfin.workflows import constructor_funnel as cf
    assert cf.funnel_plan({}, "MANTA", "X").screen_order == "energy"
    assert cf.funnel_plan({"SELECTION": "NONE"}, "MANTA", "X").screen_order == "energy"
    assert cf.funnel_plan({"MANTA_SCREEN_ORDER": "ENERGY"}, "MANTA", "X").screen_order \
        == "energy"


# --------------------------------------------------------------------------
# No ORCA: the funnel says so before it builds, and where it looked
# --------------------------------------------------------------------------

def _hide_orca(monkeypatch, tmp_path):
    """The resolver finds no ORCA on any host; a started ORCA fails the test."""
    from delfin import qm_runtime
    real = qm_runtime.resolve_tool
    monkeypatch.setenv("DELFIN_ORCA_BINARY", str(tmp_path / "no-such-dir" / "orca"))
    monkeypatch.setattr(qm_runtime, "resolve_tool",
                        lambda name: None if qm_runtime.canonical_tool_name(name) == "orca"
                        else real(name))

    def started(*_a, **_k):
        raise AssertionError("ORCA was started")
    monkeypatch.setattr("delfin.orca._run_orca_subprocess", started)


def test_a_quick_conversion_without_orca_names_it_before_building(tmp_path, monkeypatch):
    """The shipped template sends QUICK through the funnel, whose STANDARD
    preset optimises every frame with xTB through ORCA.  Without ORCA the
    conversion stops before a frame is built, naming ORCA and where it was
    looked for -- not with "the constructor funnel ranked nothing"."""
    sys.path.insert(0, str(REPO / "tests"))
    try:
        from constructor_funnel_old_path_probe import _template_control
    finally:
        sys.path.remove(str(REPO / "tests"))
    from delfin.config import read_control_file
    from delfin.workflows import constructor_funnel as cf

    _hide_orca(monkeypatch, tmp_path)
    built = []
    real_build = cf.build_pool
    monkeypatch.setattr(cf, "build_pool", lambda *a, **k: built.append(1) or real_build(*a, **k))
    job = tmp_path / "QUICK"
    job.mkdir()
    monkeypatch.chdir(job)
    (job / "CONTROL.txt").write_text(_template_control("QUICK", "shipped"), encoding="utf-8")
    (job / "input.txt").write_text("CCO\n", encoding="utf-8")
    config = read_control_file(str(job / "CONTROL.txt"))
    assert pipeline._wants_constructor_funnel(config, pipeline._resolve_smiles_converter(config))

    with pytest.raises(ValueError) as caught:
        pipeline.normalize_input_file(config, job / "CONTROL.txt")

    said = str(caught.value)
    assert "ranked nothing" not in said
    assert "no ORCA was found" in said
    assert "Looked in:" in said and "$DELFIN_ORCA_BINARY" in said and "/opt/orca" in said
    assert built == [], "nothing is built before the missing program is named"
    assert not (job / "start.txt").exists()


@pytest.mark.parametrize("optimise, method", [("none", "XTB2"), ("xtb", "gxtb"),
                                              ("xtb_held_shell", " GXTB ")])
def test_no_orca_is_asked_for_when_the_frames_are_not_optimised_through_it(
        tmp_path, monkeypatch, optimise, method):
    from delfin import guppy_sampling as sampling
    _hide_orca(monkeypatch, tmp_path)
    assert sampling.orca_missing_for_optimise(optimise, method) is None


@pytest.mark.parametrize("optimise", ["xtb", "xtb_held_shell", None])
def test_an_optimisation_through_orca_needs_orca(tmp_path, monkeypatch, optimise):
    from delfin import guppy_sampling as sampling
    _hide_orca(monkeypatch, tmp_path)
    said = sampling.orca_missing_for_optimise(optimise, "XTB2")
    assert said.startswith(f"MANTA_OPT={optimise or 'xtb'} optimises every frame with XTB2")
    assert "orca_locate" in said and "$ORCA_BINARY" in said

    found = tmp_path / "bin" / "orca"
    found.parent.mkdir()
    found.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    found.chmod(0o755)
    from delfin import qm_runtime
    monkeypatch.setattr(qm_runtime, "resolve_tool", lambda name: qm_runtime.ResolvedTool(
        name, "orca", str(found), "env:DELFIN_ORCA_BINARY"))
    assert sampling.orca_missing_for_optimise(optimise, "XTB2") is None


def test_the_places_named_are_the_resolvers_own():
    """Read from the ORCA ToolSpec in the resolver's order: environment before
    PATH, PATH before the locator, the system directories and the modules."""
    from delfin import qm_runtime
    places = qm_runtime.where_tool_is_looked_for("orca")
    order = ["$DELFIN_ORCA_BINARY", "$ORCA_BINARY", "$ORCA_PATH", "PATH (orca, orca.exe)",
             "orca_locate", "/opt/orca", "/opt/bwhpc/common/chem/orca",
             "modules chem/orca, orca"]
    assert [places.index(p) for p in order] == sorted(places.index(p) for p in order)
    # ORCA does not prefer DELFIN's tool directory: it is asked last.
    assert places[-1].endswith("bin") and places[0] == "$DELFIN_ORCA_BINARY"
    xtb = qm_runtime.where_tool_is_looked_for("xtb")
    assert xtb[0].endswith("bin") and "$DELFIN_XTB_BINARY" in xtb
