"""A parity misfit stops a run only where the count is exact and the run reads the key.

Independent review of the parity check (findings 1, 2, 3, 5 and its re-review):

* F1: one rule for an electron count taken from a SMILES alone, at Submit,
  at the run start, in the science gate and in the agent's job verdict: it
  is exact unless the SMILES names a metal. Next to a metal RDKit's valence
  model is uncertain: in CP(C)(C)[Au]Cl it puts one H on the unbracketed
  phosphorus (139 electrons), the built Au(I) complex has none (138). Such a
  misfit is a warning; water "O" as a doublet is still refused.
* F2: the run-start count from a one-token SMILES (no start.txt) adds the
  hydrogens ([CH3] = 9); a one-atom coordinate line stays coordinates.
* F3: an error only for a key the run reads; the warning names who may
  still read it (OCCUPIER without OCCUPIER.txt, the CO2 module, IMAG).
  multiplicity_global_opt is read by every method.
* F5: the high-spin spelling NA+NB+1 and |NA-NB|+1 run the same.

The names this module tests are imported inside the tests, so on a tree
without them each test fails on its own subject, not on the module import.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin.config import validate_control_text

AU_PHOSPHINE_SMILES = "CP(C)(C)[Au]Cl"

# Ethanol, C2H6O: 26 electrons at charge 0.
ETHANOL_COORDS_PARITY = "\n".join([
    "C -0.748 -0.015 0.024", "C 0.558 0.420 -0.596", "O 0.716 1.807 -0.360",
    "H -1.593 0.502 -0.442", "H -0.856 -1.093 -0.122", "H -0.770 0.208 1.096",
    "H 1.398 -0.123 -0.152", "H 0.589 0.237 -1.674", "H 1.645 2.044 -0.519"])

_BASE = """\
NAME=demo
input_file=input.txt
charge=0
implicit_solvation_model=CPCM
solvent=water
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


def _parity_ethanol_control(method: str, **keys) -> str:
    return _BASE + f"method={method}\n" + "".join(f"{k}={v}\n" for k, v in keys.items())


def _au_phosphine_control(**keys) -> str:
    return (_BASE.replace("input_file=input.txt\n", "")
            + "method=manually\nsmiles_converter=QUICK\n"
            + "".join(f"{k}={v}\n" for k, v in keys.items()))


def _parity_errors_named(errors, key):
    return [e for e in errors if e.startswith(f"{key}=")]


def _any_multiplicity_error(errors):
    return [e for e in errors if "multiplicity" in e]


# --- F1: a SMILES count is exact unless the SMILES names a metal ---------------

@pytest.mark.parametrize("mult", [1, 2])
def test_the_au_phosphine_smiles_is_never_refused_at_submit(mult):
    errors = validate_control_text(_au_phosphine_control(multiplicity_0=mult),
                                   converts_smiles=True, geometry_text=AU_PHOSPHINE_SMILES)
    assert _any_multiplicity_error(errors) == [], errors


def test_the_au_phosphine_hint_names_rdkits_count():
    """RDKit's 139 electrons make the correct singlet look odd: a warning, not a stop."""
    from delfin.common.spin_parity import SMILES_COUNT_NOTE
    from delfin.config import get_multiplicity_hints

    hints = get_multiplicity_hints(_au_phosphine_control(multiplicity_0=1),
                                   AU_PHOSPHINE_SMILES)
    assert len(hints) == 1, hints
    assert hints[0].startswith("multiplicity_0=1 is impossible: charge +0 leaves 139 electrons")
    assert hints[0].endswith(SMILES_COUNT_NOTE)
    assert get_multiplicity_hints(_au_phosphine_control(multiplicity_0=2),
                                  AU_PHOSPHINE_SMILES) == []


def test_the_au_phosphine_smiles_key_passes_every_check():
    """The CONTROL's own SMILES key: the parity check and the science gate agree."""
    from delfin.config import get_multiplicity_hints

    text = _au_phosphine_control(SMILES=AU_PHOSPHINE_SMILES, multiplicity_0=1)
    assert _any_multiplicity_error(validate_control_text(text)) == []
    assert len(get_multiplicity_hints(text)) == 1


@pytest.mark.parametrize("where", ["geometry", "smiles_key"])
def test_water_with_a_doublet_is_still_refused_on_its_smiles(where):
    """No metal: RDKit's hydrogens are the built structure's, so the count is exact."""
    if where == "geometry":
        errors = validate_control_text(_parity_ethanol_control("manually", multiplicity_0=2),
                                       converts_smiles=True, geometry_text="O")
    else:
        text = (_parity_ethanol_control("manually", multiplicity_0=2, SMILES="O",
                                        smiles_converter="QUICK")
                .replace("input_file=input.txt\n", ""))
        errors = validate_control_text(text)
    assert [e for e in _parity_errors_named(errors, "multiplicity_0")
            if "leaves 10 electrons" in e], errors


def test_coordinates_still_stop_a_misfit_at_submit():
    errors = validate_control_text(_parity_ethanol_control("manually", multiplicity_0=2),
                                   converts_smiles=False, geometry_text=ETHANOL_COORDS_PARITY)
    assert len(_parity_errors_named(errors, "multiplicity_0")) == 1, errors


def test_the_submit_report_lists_the_metal_smiles_warning():
    from delfin.dashboard.submit_steps import validation_report

    lines, nothing_blocks = validation_report(
        _au_phosphine_control(multiplicity_0=1), input_is_smiles=True,
        geometry_text=AU_PHOSPHINE_SMILES)
    assert nothing_blocks, lines
    assert "Multiplicity hints (non-blocking):" in lines, lines


@pytest.mark.parametrize("smiles,metals", [
    ("CP(C)(C)[Au]Cl", ["Au"]), ("[Fe+2].[Cl-].[Cl-]", ["Fe"]), ("[Na+].[Cl-]", ["Na"]),
    ("Cl[Sn](Cl)(Cl)[Ir]", ["Sn", "Ir"]), ("c1cc[nH]c1", []), ("C[Se]C", []),
    ("CSc1ccccc1", []), ("[B-](F)(F)(F)F", []), ("[CH3]", [])])
def test_the_metals_a_smiles_names(smiles, metals):
    from delfin.common.spin_parity import smiles_count_is_exact, smiles_metal_atoms

    assert smiles_metal_atoms(smiles) == metals
    assert smiles_count_is_exact(smiles) is (not metals)


# --- F2: the run-start count -----------------------------------------------------

def _run_folder(tmp_path: Path, geometry: str, **keys) -> Path:
    control = tmp_path / "CONTROL.txt"
    control.write_text("charge=0\ninput_file=input.txt\nmethod=manually\n"
                       + "".join(f"{k}={v}\n" for k, v in keys.items()), encoding="utf-8")
    (tmp_path / "input.txt").write_text(geometry + "\n", encoding="utf-8")
    return control


def test_the_methyl_radical_counts_its_hydrogens_at_the_run_start(tmp_path):
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "[CH3]")
    assert not (tmp_path / "start.txt").exists()
    assert calculate_total_electrons_txt(str(control)) == (9, 2)
    assert calculate_total_electrons_txt(str(control), with_source=True) == (9, 2, "smiles")


@pytest.mark.parametrize("mult,refused", [(2, False), (1, True)])
def test_the_methyl_radical_runs_as_a_doublet_and_not_as_a_singlet(tmp_path, mult, refused):
    from delfin.common.spin_parity import run_start_parity_findings
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "[CH3]", multiplicity_0=mult)
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    errors, _warnings = run_start_parity_findings(
        {"charge": 0, "method": "manually", "multiplicity_0": mult}, neutral, source)
    assert bool(errors) is refused, errors


@pytest.mark.parametrize("line,electrons", [
    ("Cl 0.0 0.0 0.0", 17), ("N 0.0 0.0 0.0", 7), ("F 0.0 0.0 0.0", 9), ("C 0.0 0.0 0.0", 6)])
def test_a_one_atom_coordinate_line_is_coordinates_not_a_smiles(tmp_path, line, electrons):
    """RDKit would read "Cl 0.0 0.0 0.0" as HCl named "0.0 0.0 0.0" (18 electrons)."""
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, line)
    neutral, guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert (neutral, source) == (electrons, "coordinates")
    assert guess == (1 if electrons % 2 == 0 else 2)


def test_the_au_phosphine_fallback_count_warns_at_the_run_start(tmp_path):
    from delfin.common.spin_parity import RUN_START_SMILES_NOTE, run_start_parity_findings
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, AU_PHOSPHINE_SMILES, multiplicity_0=1)
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert (neutral, source) == (139, "smiles_with_metal")
    errors, warnings = run_start_parity_findings(
        {"charge": 0, "method": "manually", "multiplicity_0": 1}, neutral, source)
    assert errors == []
    assert len(warnings) == 1 and warnings[0].endswith(RUN_START_SMILES_NOTE), warnings


def test_an_unreadable_smiles_counts_heavy_atoms_and_only_warns(tmp_path):
    from delfin.common.spin_parity import HEAVY_ATOM_COUNT_NOTE, run_start_parity_findings
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "C1CC")  # ring 1 never closes
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert (neutral, source) == (18, "smiles_heavy_atoms")
    errors, warnings = run_start_parity_findings(
        {"charge": 0, "method": "manually", "multiplicity_0": 2}, neutral, source)
    assert errors == [] and warnings[0].endswith(HEAVY_ATOM_COUNT_NOTE), warnings


def test_a_smiles_rdkit_cannot_sanitise_still_gets_its_hydrogens():
    """Four-valent neutral N fails sanitisation; the unsanitised parse adds the 12 H.

    The unsanitised parser no longer accepts strictParsing (RDKit 2025.03):
    setting it raised, and the count fell back to the heavy atoms (31).
    """
    from delfin.utils import _sum_atomic_numbers_from_smiles

    assert _sum_atomic_numbers_from_smiles("N(C)(C)(C)C") == 7 + 4 * 9


@pytest.mark.parametrize("smiles,electrons", [
    ("CCO", 26), ("c1ccccc1", 42), ("[CH3]", 9), ("[NH4+]", 11), ("[H][H]", 2)])
def test_the_smiles_count_matches_the_submit_count(smiles, electrons):
    from delfin.agent.calc_policy import electrons_of, geometry_text_symbols
    from delfin.utils import _sum_atomic_numbers_from_smiles

    assert _sum_atomic_numbers_from_smiles(smiles) == electrons
    assert electrons_of(geometry_text_symbols(smiles)) == electrons


def test_a_manual_job_on_a_metal_smiles_count_runs_as_set():
    """cli.py warned at the run start, so the manual job does not stop on that count."""
    from delfin.workflows.engine.classic import _manual_redox_multiplicity

    config = {"method": "manually", "multiplicity_ox1": 1,
              "_electron_count_source": "smiles_with_metal"}
    assert _manual_redox_multiplicity(config, "multiplicity_ox1", 1, 139, "ox_step_1") == 1
    with pytest.raises(RuntimeError, match="multiplicity_ox1=1 is impossible"):
        _manual_redox_multiplicity({**config, "_electron_count_source": "coordinates"},
                                   "multiplicity_ox1", 1, 140, "ox_step_1")


# --- F3: only the keys the run reads stop it -----------------------------------

def test_the_keys_each_method_reads_for_certain():
    from delfin.common.spin_parity import redox_keys_the_run_reads as read

    start = {"multiplicity_global_opt"}
    assert read({"method": "OCCUPIER", "oxidation_steps": "1,2"}) == start
    assert read({"method": "classic", "oxidation_steps": "1"}) == start
    assert read({"method": "classic", "ESD_modul": "yes", "calc_prop_of_interest": "yes",
                 "properties_of_interest": "IP,EA"}) == start | {"multiplicity_0"}
    assert read({"method": "OCCUPIER", "oxidation_steps": "1", "calc_prop_of_interest": "yes",
                 "reorganisation_energy": "lambda_p"}) == start | {"multiplicity_0"}
    assert read({"method": "OCCUPIER", "oxidation_steps": "2", "calc_prop_of_interest": "yes",
                 "reorganisation_energy": "lambda_p"}) == start
    assert read({"method": "manually", "oxidation_steps": "1, 3",
                 "reduction_steps": ["2"]}) == start | {
        "multiplicity_0", "BrokenSym_0", "multiplicity_ox1", "BrokenSym_ox1",
        "multiplicity_ox3", "BrokenSym_ox3", "multiplicity_red2", "BrokenSym_red2"}
    assert read({"method": "manually", "oxidation_steps": ""}) == start | {
        "multiplicity_0", "BrokenSym_0"}


def test_the_manual_alias_is_read_like_manually():
    from delfin.common.spin_parity import redox_keys_the_run_reads as read

    assert read({"method": "manual", "oxidation_steps": "1"}) == read(
        {"method": "manually", "oxidation_steps": "1"})


def test_a_leftover_redox_key_warns_an_occupier_run_and_names_the_fallback():
    """red3 of ethanol has 29 electrons: multiplicity 1 misfits. The sequence
    decides; only a missing OCCUPIER.txt would make OCCUPIER read the key."""
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": "OCCUPIER", "reduction_steps": "1,2,3",
              "multiplicity_red3": 1, "multiplicity_0": 2}
    errors, warnings = redox_parity_findings(config, 26)
    assert errors == []
    red3 = [w for w in warnings if w.startswith("multiplicity_red3=1")]
    assert red3 and "OCCUPIER takes multiplicity and broken symmetry from its sequence" in red3[0]
    assert "when OCCUPIER.txt of this state is missing" in red3[0]
    off = redox_parity_findings({**config, "reduction_steps": "1"}, 26)[1]
    assert [w for w in off if w.startswith("multiplicity_red3=1")
            and "so this run does not use multiplicity_red3" in w], off


def test_occupier_reads_multiplicity_0_for_the_reorganisation_energy():
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": "OCCUPIER", "oxidation_steps": "1",
              "calc_prop_of_interest": "yes", "reorganisation_energy": "lambda_p",
              "multiplicity_0": 2}
    errors, _ = redox_parity_findings(config, 26)
    assert _parity_errors_named(errors, "multiplicity_0"), errors


def test_classic_reads_multiplicity_0_only_for_the_esd_s0_job():
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": "classic", "oxidation_steps": "1",
              "multiplicity_0": 2, "multiplicity_ox1": 1}
    errors, warnings = redox_parity_findings(config, 26)
    assert errors == [], errors
    assert [w for w in warnings if w.startswith("multiplicity_0=2")
            and "reads multiplicity_0 only for the ESD S0 IP/EA job" in w], warnings
    errors, _ = redox_parity_findings({**config, "ESD_modul": "yes", "calc_prop_of_interest": "yes",
                                       "properties_of_interest": "IP"}, 26)
    assert [e.split("=")[0] for e in errors] == ["multiplicity_0"], errors


@pytest.mark.parametrize("method", ["classic", "manually", "OCCUPIER", "none"])
def test_the_starting_multiplicity_must_fit_for_every_method(method):
    from delfin.common.spin_parity import redox_parity_findings

    errors, _ = redox_parity_findings(
        {"charge": 0, "method": method, "multiplicity_global_opt": 2}, 26)
    assert [e for e in errors if e.startswith("multiplicity_global_opt=2 is impossible")
            and "Use 1 or 3" in e], errors
    assert redox_parity_findings(
        {"charge": 0, "method": method, "multiplicity_global_opt": 3}, 26) == ([], [])


def test_a_broken_symmetry_clash_in_an_unread_key_is_a_warning():
    from delfin.common.spin_parity import redox_broken_sym_findings

    config = {"method": "OCCUPIER", "multiplicity_ox1": 2, "BrokenSym_ox1": "1,1"}
    errors, warnings = redox_broken_sym_findings(config)
    assert errors == []
    clash = [w for w in warnings if w.startswith("BrokenSym_ox1=1,1 and multiplicity_ox1=2")]
    assert clash and "IMAG (IMAG=yes, --imag) reads it with any method" in clash[0]
    errors, _ = redox_broken_sym_findings({**config, "method": "manually",
                                           "oxidation_steps": "1"})
    assert errors, "a read key keeps its error"


def test_imag_makes_the_broken_symmetry_keys_read():
    """IMAG reads BrokenSym_* (cli_imag._read_manual_broken_sym), not multiplicity_*:
    a clash with an unused multiplicity is a warning (user decision 31.12.2026),
    and the pair meets the electron count itself."""
    from delfin.common.spin_parity import (redox_broken_sym_findings, redox_keys_the_run_reads,
                                           redox_parity_findings)

    config = {"method": "OCCUPIER", "IMAG": "yes", "oxidation_steps": "1",
              "multiplicity_ox1": 2, "BrokenSym_ox1": "1,1"}
    assert {"BrokenSym_0", "BrokenSym_ox1"} <= redox_keys_the_run_reads(config)
    assert "multiplicity_ox1" not in redox_keys_the_run_reads(config)
    assert "BrokenSym_ox1" not in redox_keys_the_run_reads({**config, "IMAG_scope": "initial"})
    errors, warnings = redox_broken_sym_findings(config)
    assert errors == [] and [w for w in warnings if "cannot both hold" in w], warnings
    # ox1 of a 26-electron structure has 25: BrokenSym 1,1 (2 unpaired) cannot run.
    errors, _ = redox_parity_findings({**config, "charge": 0}, 26)
    assert [e for e in errors if e.startswith("BrokenSym_ox1=1,1 is impossible")], errors


@pytest.mark.parametrize("method", ["classic", "manually"])
def test_the_co2_module_reads_its_key_for_certain_without_occupier(method):
    """Without the OCCUPIER phase there is no state JSON and no OCCUPIER.txt, so
    co2/chain_setup.py takes the CONTROL keys of co2_species_delta: an error.
    A set co2_multiplicity overrides the multiplicity, not the BrokenSym."""
    from delfin.common.spin_parity import redox_keys_the_run_reads, redox_parity_findings

    config = {"charge": 0, "method": method, "co2_coordination": "on",
              "co2_species_delta": -1, "multiplicity_red1": 1}
    assert {"multiplicity_red1", "BrokenSym_red1"} <= redox_keys_the_run_reads(config)
    errors, _ = redox_parity_findings(config, 26)
    assert _parity_errors_named(errors, "multiplicity_red1"), errors
    overridden = redox_keys_the_run_reads({**config, "co2_multiplicity": 2})
    assert "BrokenSym_red1" in overridden
    assert method == "manually" or "multiplicity_red1" not in overridden
    assert "multiplicity_0" in redox_keys_the_run_reads({**config, "co2_species_delta": 0})


def test_a_classic_co2_run_is_refused_at_submit():
    text = _parity_ethanol_control("classic", co2_coordination="on", co2_species_delta=0,
                                   multiplicity_0=2)
    errors = validate_control_text(text, converts_smiles=False,
                                   geometry_text=ETHANOL_COORDS_PARITY)
    assert _parity_errors_named(errors, "multiplicity_0"), errors


def test_the_co2_module_may_read_its_key_after_an_occupier_run():
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": "OCCUPIER", "co2_coordination": "on",
              "co2_species_delta": -1, "multiplicity_red1": 1}
    errors, warnings = redox_parity_findings(config, 26)
    assert errors == []
    assert [w for w in warnings if "the CO2 module reads it when it finds no OCCUPIER.txt" in w]


def test_manually_reads_brokensym_0_of_its_initial_job():
    """The manual initial job and its lambda neutral single point run with
    BrokenSym_0 (fix/brokensym-newjob-leak-2812), so a pair of the wrong
    parity is refused like the pair of a switched-on step."""
    from delfin.common.spin_parity import redox_parity_findings

    errors, _warnings = redox_parity_findings(
        {"charge": 0, "method": "manually", "BrokenSym_0": "1,0"}, 26)
    assert [e for e in errors if e.startswith("BrokenSym_0=1,0 is impossible")], errors


def test_a_manual_control_with_an_unread_key_validates_on_coordinates():
    from delfin.config import get_multiplicity_hints

    text = _parity_ethanol_control("manually", multiplicity_red3=1, reduction_steps="1",
                                   multiplicity_red1=2)
    errors = validate_control_text(text, converts_smiles=False,
                                   geometry_text=ETHANOL_COORDS_PARITY)
    assert _parity_errors_named(errors, "multiplicity_red3") == [], errors
    hints = get_multiplicity_hints(text, ETHANOL_COORDS_PARITY)
    assert [h for h in hints if h.startswith("multiplicity_red3=1")], hints


# --- the structure build from a SMILES reads multiplicity_0 ---------------------

def test_the_funnel_takes_multiplicity_0_when_the_start_is_empty():
    """The premise: the build's multiplicity is multiplicity_global_opt, else multiplicity_0."""
    from delfin.workflows.constructor_funnel import _funnel_multiplicity_override as override

    assert override({"multiplicity_0": 2}) == 2
    assert override({"multiplicity_0": 2, "multiplicity_global_opt": 3}) == 3
    assert override({}) is None


@pytest.mark.parametrize("method", ["classic", "OCCUPIER", "manually", "none"])
def test_the_build_from_a_smiles_reads_multiplicity_0_for_every_method(method):
    from delfin.common.spin_parity import redox_keys_the_run_reads as read
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": method, "multiplicity_0": 2}
    assert "multiplicity_0" in read(config, converts_smiles=True)
    with_start = read({**config, "multiplicity_global_opt": 1}, converts_smiles=True)
    assert method == "manually" or "multiplicity_0" not in with_start  # manually reads it anyway
    errors, _ = redox_parity_findings(config, 26, converts_smiles=True)
    assert _parity_errors_named(errors, "multiplicity_0"), errors
    if method in ("classic", "OCCUPIER", "none"):
        _errors, warnings = redox_parity_findings(config, 26)
        said = [w for w in warnings if w.startswith("multiplicity_0=2")]
        assert said and "the structure build reads it when the input is a SMILES" in said[0]
    errors = validate_control_text(_parity_ethanol_control(method, multiplicity_0=2),
                                   converts_smiles=True, geometry_text="CCO")
    assert _parity_errors_named(errors, "multiplicity_0"), errors


def _parity_cli_folder(tmp_path: Path, geometry: str, **keys) -> Path:
    run = tmp_path / "run"
    run.mkdir()
    (run / "CONTROL.txt").write_text(
        "method=classic\ninput_file=input.txt\nNAME=water\ncharge=0\n"
        "implicit_solvation_model=CPCM\nsolvent=water\nsmiles_converter=QUICK\n"
        + "".join(f"{k}={v}\n" for k, v in keys.items()), encoding="utf-8")
    (run / "input.txt").write_text(geometry + "\n", encoding="utf-8")
    return run


@pytest.mark.parametrize("mult,stops", [(2, True), (1, False)])
def test_the_run_stops_before_the_build_on_a_misfit_multiplicity_0(tmp_path, monkeypatch,
                                                                   mult, stops):
    """cli.py checks the SMILES count before normalize_input_file builds start.txt."""
    rc, built = _parity_cli_run(_parity_cli_folder(tmp_path, "O", multiplicity_0=mult),
                                monkeypatch)
    if stops:
        assert rc == 1 and built == [], rc
    else:
        assert built == [True], rc


def test_a_stale_start_txt_is_not_counted_before_the_build(tmp_path, monkeypatch):
    """Input C (methane, 10 electrons) over an old start.txt of CH3 (9): the
    build makes methane from the SMILES, so multiplicity_0=1 passes."""
    run = _parity_cli_folder(tmp_path, "C", multiplicity_0=1)
    (run / "start.txt").write_text("C 0.0 0.0 0.0\nH 0.0 0.0 1.08\nH 1.02 0.0 -0.36\n"
                                   "H -0.51 0.88 -0.36\n", encoding="utf-8")
    rc, built = _parity_cli_run(run, monkeypatch)
    assert built == [True], rc


def _recalc_parity_folder(tmp_path: Path, converter: str) -> Path:
    """A folder that ran ethanol (start.txt, initial.out), now edited to the
    radical [CH2]CO (25 electrons) with multiplicity_0=2."""
    run = _parity_cli_folder(tmp_path, "[CH2]CO", multiplicity_0=2)
    control = run / "CONTROL.txt"
    control.write_text(control.read_text(encoding="utf-8").replace(
        "smiles_converter=QUICK", f"smiles_converter={converter}"), encoding="utf-8")
    (run / "start.txt").write_text(ETHANOL_COORDS_PARITY + "\n", encoding="utf-8")
    (run / "initial.out").write_text("ORCA TERMINATED NORMALLY\n", encoding="utf-8")
    return run


def test_a_recalc_that_builds_again_counts_the_new_smiles(tmp_path, monkeypatch):
    """CCO edited to [CH2]CO: the recalc builds the structure again
    (pipeline._structure_kept_by_recalc keeps nothing for QUICK), so the
    pre-build check counts the new SMILES (25, a doublet fits), not the old
    ethanol start.txt (26)."""
    rc, built = _parity_cli_run(_recalc_parity_folder(tmp_path, "QUICK"), monkeypatch,
                                "--recalc")
    assert built == [True], rc


def test_a_recalc_that_keeps_the_structure_counts_start_txt(tmp_path, monkeypatch):
    """Where the recalc keeps start.txt (MANTA built it for this very SMILES,
    guppy_input.txt), the run goes on from start.txt, so that is counted:
    the kept 26-electron structure cannot be a doublet."""
    run = _recalc_parity_folder(tmp_path, "MANTA")
    (run / "guppy_input.txt").write_text("[CH2]CO\n", encoding="utf-8")
    rc, built = _parity_cli_run(run, monkeypatch, "--recalc")
    assert rc == 1 and built == [], rc
    log = (run / "delfin_run.log").read_text(encoding="utf-8", errors="replace")
    assert "multiplicity_0=2 is impossible" in log and "26 electrons" in log, log[-2000:]


def _parity_cli_run(run: Path, monkeypatch, *flags: str):
    """(exit code, [True] if the build was reached) of cli.main on ``run``."""
    import os

    import delfin.cli as cli_mod

    before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    monkeypatch.setenv("DELFIN_GLOBAL_LOG", str(run / "delfin_run.log"))
    monkeypatch.setenv("DELFIN_RECALC", "0")
    built = []

    class _Built(Exception):
        pass

    def _build(*_a, **_k):
        built.append(True)
        raise _Built

    monkeypatch.setattr(cli_mod, "_normalize_input_file", _build)
    try:
        rc = cli_mod.main([str(run), "--control", str(run / "CONTROL.txt"), *flags])
    except _Built:
        rc = None
    finally:
        for key in [k for k in os.environ if k.startswith("DELFIN_") and k not in before]:
            os.environ.pop(key, None)
        for key, value in before.items():
            os.environ[key] = value
    return rc, built


def test_a_smiles_with_a_name_line_counts_its_smiles(tmp_path):
    """The build's detector takes c1ccncc1 with a name line and builds pyridine;
    the count is the SMILES (42), never its lines read as coordinates."""
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "c1ccncc1\npyridine")
    assert calculate_total_electrons_txt(str(control), with_source=True) == (42, 1, "smiles")


@pytest.mark.parametrize("text,wrong", [("N\nammonia", 7), ("CCO\nethanol", 0)])
def test_a_lone_atom_with_a_name_line_is_never_a_confident_count(tmp_path, text, wrong):
    """The build's detector does not take "N" over "ammonia" (nor "CCO" over
    "ethanol") as a SMILES, so the build would not make ammonia either: the
    line count (7, 0) is marked not exact, never taken as certain."""
    from delfin.common.spin_parity import EXACT_COUNT_SOURCES
    from delfin.utils import _smiles_the_build_reads, calculate_total_electrons_txt

    assert _smiles_the_build_reads(text) is None
    control = _run_folder(tmp_path, text)
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert neutral == wrong and source not in EXACT_COUNT_SOURCES, (neutral, source)


def test_the_agent_reads_a_named_smiles_like_the_run_start():
    from delfin.agent.calc_policy import electrons_of, geometry_text_symbols

    assert electrons_of(geometry_text_symbols("CCO ethanol")) == 26
    assert electrons_of(geometry_text_symbols("c1ccncc1\npyridine")) == 42


# --- the agent's folder route reads the folder's structure ----------------------

@pytest.mark.parametrize("keys,key", [
    ({"method": "manually", "oxidation_steps": "1", "multiplicity_ox1": 3}, "multiplicity_ox1"),
    ({"method": "classic", "multiplicity_global_opt": 2}, "multiplicity_global_opt"),
])
def test_the_folder_route_judges_the_input_coordinates(tmp_path, keys, key):
    """check_delfin_folder resolves input.txt before it validates, as Submit does."""
    from delfin.agent.calc_policy import check_delfin_folder

    method = keys.pop("method")
    (tmp_path / "CONTROL.txt").write_text(_parity_ethanol_control(method, **keys),
                                          encoding="utf-8")
    (tmp_path / "input.txt").write_text(ETHANOL_COORDS_PARITY + "\n", encoding="utf-8")
    _cores, _maxcore, problem = check_delfin_folder(tmp_path)
    assert f"{key}=" in problem and "is impossible" in problem, problem


# --- counts that are not exact only warn ---------------------------------------

def test_a_one_line_smiles_with_a_name_counts_its_smiles(tmp_path):
    """RDKit reads "CCO ethanol" as CCO named ethanol; the count was 0 before."""
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "CCO ethanol")
    assert calculate_total_electrons_txt(str(control), with_source=True) == (26, 1, "smiles")


@pytest.mark.parametrize("smiles", ["CN(C)(C)C", "c1cccc1"])
def test_a_smiles_rdkit_only_reads_unsanitised_only_warns(tmp_path, smiles):
    from delfin.common.spin_parity import UNSANITISED_SMILES_NOTE, run_start_parity_findings
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, smiles)
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert source == "smiles_unsanitised"
    for mult in (1, 2):
        errors, warnings = run_start_parity_findings(
            {"charge": 0, "method": "manually", "multiplicity_0": mult}, neutral, source)
        assert errors == [], errors
        if mult % 2 == neutral % 2:  # odd M needs an even count: a misfit
            assert warnings and warnings[0].endswith(UNSANITISED_SMILES_NOTE), warnings


@pytest.mark.parametrize("symbol", ["D", "Xx"])
def test_an_unknown_symbol_makes_the_coordinate_count_inexact(tmp_path, symbol):
    from delfin.common.spin_parity import UNKNOWN_SYMBOL_COUNT_NOTE, run_start_parity_findings
    from delfin.utils import calculate_total_electrons_txt

    control = _run_folder(tmp_path, "O 0.0 0.0 0.0\nH 0.0 0.76 0.59\n"
                          f"{symbol} 0.0 -0.76 0.59")
    neutral, _guess, source = calculate_total_electrons_txt(str(control), with_source=True)
    assert (neutral, source) == (9, "coordinates_with_unknown_symbols")
    errors, warnings = run_start_parity_findings(
        {"charge": 0, "method": "manually", "multiplicity_0": 1}, neutral, source)
    assert errors == [] and warnings[0].endswith(UNKNOWN_SYMBOL_COUNT_NOTE), warnings


# --- the science gate follows the same rules ------------------------------------

def _science_control(smiles: str, method: str, mult: int, charge: int = 0) -> str:
    return (_BASE.replace("input_file=input.txt\n", "").replace("charge=0", f"charge={charge}")
            + f"SMILES={smiles}\nsmiles_converter=QUICK\nmethod={method}\n"
            f"multiplicity_0={mult}\n")


def _science_parity(errors):
    return [e for e in errors if "electron-multiplicity-parity" in e]


def test_the_science_gate_follows_the_same_rule():
    """Water as a doublet: refused by the gate whether or not the run reads
    multiplicity_0 (main's rule, also with a set multiplicity_global_opt);
    the Au phosphine: never refused on RDKit's count."""
    assert _science_parity(validate_control_text(_science_control("O", "manually", 2)))
    assert _science_parity(validate_control_text(_science_control("O", "OCCUPIER", 2)))
    for method in ("OCCUPIER", "classic"):
        with_start = _science_control("O", method, 2) + "multiplicity_global_opt=1\n"
        assert _science_parity(validate_control_text(with_start)), method
    assert _science_parity(validate_control_text(
        _science_control(AU_PHOSPHINE_SMILES, "manually", 1))) == []


def test_the_science_gate_counts_the_charge_once():
    """[NH4+] at charge 1 has 10 electrons: a singlet, not a doublet."""
    assert _science_parity(validate_control_text(_science_control("[NH4+]", "manually", 1, 1))) == []
    assert _science_parity(validate_control_text(_science_control("[NH4+]", "manually", 2, 1)))


# --- the agent's job verdict (tab_agent, check_delfin_folder) --------------------

def _agent_control(mult: int, method: str = "classic") -> str:
    from delfin.define import TEMPLATE

    t = TEMPLATE.replace("charge=[CHARGE]", "charge=0")
    t = t.replace("method=[classic|manually|OCCUPIER]", f"method={method}")
    t = t.replace("[SOLVENT]", "water")
    t = re.sub(r"^smiles_converter=.*$", "smiles_converter=QUICK", t, flags=re.M)
    t = re.sub(r"^multiplicity_0=.*$", f"multiplicity_0={mult}", t, flags=re.M)
    return re.sub(r"^PAL=.*$", "PAL=48", t, flags=re.M)


@pytest.fixture
def parity_cluster(monkeypatch):
    from delfin.agent import calc_policy

    monkeypatch.setattr(calc_policy, "host_kind", lambda env=None: "login_node")
    monkeypatch.setattr(calc_policy, "partition_limits", lambda name: {
        "PartitionName": "cpu", "MaxTime": "3-00:00:00", "MaxCPUsPerNode": "64"})
    monkeypatch.setattr(calc_policy, "queued_jobs", lambda: 0)


@pytest.mark.parametrize("method", ["classic", "manually"])
def test_the_agent_verdict_warns_on_the_au_phosphine_smiles(tmp_path, parity_cluster, method):
    from delfin.agent import calc_policy

    v = calc_policy.judge_delfin_job(_agent_control(1, method), 48, 4500, "12:00:00",
                                     base_dir=tmp_path, name="CONTROL.txt",
                                     geometry_text=AU_PHOSPHINE_SMILES)
    assert "multiplicity" not in v.reason, v.reason
    assert [n for n in v.notes if n.startswith("multiplicity_0=1 is impossible")], v.notes


def test_the_agent_verdict_refuses_water_as_a_doublet(tmp_path, parity_cluster):
    from delfin.agent import calc_policy

    v = calc_policy.judge_delfin_job(_agent_control(2), 48, 4500, "12:00:00",
                                     base_dir=tmp_path, name="CONTROL.txt", geometry_text="O")
    assert not v.admit and "multiplicity 2" in v.reason, v


# --- F5: both BrokenSym spellings run the same ---------------------------------

def test_the_high_spin_spelling_is_named_as_running_the_same():
    from delfin.common.spin_parity import redox_broken_sym_findings

    _errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 5, "BrokenSym_ox1": "3,1"})
    assert len(warnings) == 1, warnings
    note = warnings[0]
    assert note.startswith("multiplicity_ox1=5, BrokenSym_ox1=3,1: multiplicity 5 does not match "
                           "BrokenSym 3,1 under DELFIN's ladder convention m=NA-NB+1 (= 3). "
                           "5 is the high-spin spelling NA+NB+1, which runs the same in ORCA")
    assert ";" not in note


def test_the_broken_symmetry_spelling_needs_no_warning():
    from delfin.common.spin_parity import redox_broken_sym_findings

    assert redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 3, "BrokenSym_ox1": "3,1"}) == ([], [])


def test_a_multiplicity_of_neither_spelling_says_so():
    from delfin.common.spin_parity import redox_broken_sym_findings

    _errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 7, "BrokenSym_ox1": "3,1"})
    assert [w for w in warnings if "(= 3). 7 is not the high-spin spelling NA+NB+1 (= 5) "
            "either, so check which state is meant. Both spellings run the same" in w], warnings


# --- re-review 4 ----------------------------------------------------------------

def test_a_multiplicity_below_one_is_refused_on_any_count():
    """2S+1 is at least 1 whatever the electrons: an error also where the count
    is not exact (a SMILES with a metal); a parity misfit there only warns."""
    from delfin.common.spin_parity import redox_parity_findings

    config = {"charge": 0, "method": "manually", "multiplicity_0": 0}
    errors, warnings = redox_parity_findings(config, 139, count_is_exact=False)
    assert [e for e in errors if e.startswith("multiplicity_0=0 is not a multiplicity")], errors
    assert warnings == [], warnings
    errors, warnings = redox_parity_findings({**config, "multiplicity_0": 1}, 139,
                                             count_is_exact=False)
    assert errors == [] and len(warnings) == 1, (errors, warnings)


@pytest.mark.parametrize("co2_mult,refused", [(1, True), (2, False)])
def test_co2_multiplicity_must_fit_the_co2_state(co2_mult, refused):
    """classic, CO2 at delta -1 on water: red1 has 11 electrons, the CO2
    adduct 33, so co2_multiplicity must be even, whatever multiplicity_red1 says."""
    text = (_parity_ethanol_control("classic", reduction_steps=1, co2_coordination="on",
                                    co2_species_delta=-1, multiplicity_red1=2,
                                    co2_multiplicity=co2_mult))
    errors = validate_control_text(text, converts_smiles=False,
                                   geometry_text="O 0.0 0.0 0.0\nH 0.0 0.76 0.59\nH 0.0 -0.76 0.59")
    found = [e for e in _parity_errors_named(errors, "co2_multiplicity")
             if "charge -1 leaves 11 electrons" in e]
    assert bool(found) == refused, errors


@pytest.mark.parametrize("method", ["classic", "manually", "OCCUPIER"])
def test_the_co2_override_is_read_with_every_method(method):
    """co2/chain_setup.py: a set co2_multiplicity wins over the spin found
    (state JSON, OCCUPIER.txt or the CONTROL); one below 1 is ignored there."""
    from delfin.common.spin_parity import redox_keys_the_run_reads

    config = {"charge": 0, "method": method, "co2_coordination": "on",
              "co2_species_delta": -1, "co2_multiplicity": 2}
    assert "co2_multiplicity" in redox_keys_the_run_reads(config)
    assert "co2_multiplicity" not in redox_keys_the_run_reads({**config, "co2_multiplicity": 0})
    assert "co2_multiplicity" not in redox_keys_the_run_reads(
        {**config, "co2_coordination": "off"})


def test_the_submit_hints_carry_the_broken_symmetry_notes():
    """The BrokenSym warnings (high-spin spelling, site order, a clash in a key
    the run does not read) are shown among the Submit hints; none blocks."""
    from delfin.config import get_multiplicity_hints

    manual = _parity_ethanol_control("manually", oxidation_steps=1, multiplicity_ox1=4,
                                     BrokenSym_ox1="1,2")
    hints = get_multiplicity_hints(manual, ETHANOL_COORDS_PARITY)
    assert [h for h in hints if h.startswith("multiplicity_ox1=4, BrokenSym_ox1=1,2: multiplicity 4 "
                                             "does not match")], hints
    assert [h for h in hints if "site A to carry the larger number" in h], hints
    classic = _parity_ethanol_control("classic", oxidation_steps=1, multiplicity_ox1=2,
                                      BrokenSym_ox1="1,1")
    assert [h for h in get_multiplicity_hints(classic, ETHANOL_COORDS_PARITY)
            if h.startswith("BrokenSym_ox1=1,1 and multiplicity_ox1=2 cannot both hold")
            and "warning only" in h]
    assert not [e for e in validate_control_text(classic, converts_smiles=False,
                                                 geometry_text=ETHANOL_COORDS_PARITY)
                if e.startswith("BrokenSym_ox1")]


def test_the_folder_route_asks_no_smiles_converter_for_an_input_smiles(tmp_path):
    """Main's rule on the agent's folder route: only the CONTROL's own SMILES
    key makes smiles_converter required; input.txt is read for the parity."""
    from delfin.agent.calc_policy import check_delfin_folder

    (tmp_path / "CONTROL.txt").write_text(_parity_ethanol_control("classic"), encoding="utf-8")
    (tmp_path / "input.txt").write_text("CCO\n", encoding="utf-8")
    assert check_delfin_folder(tmp_path)[2] == ""
    (tmp_path / "CONTROL.txt").write_text(_parity_ethanol_control(
        "manually", multiplicity_0=2), encoding="utf-8")
    assert "multiplicity_0=2 is impossible" in check_delfin_folder(tmp_path)[2]


def test_the_submit_route_keeps_mains_smiles_converter_rule(tmp_path):
    """With a Submit geometry, smiles_converter is required for a one-line,
    one-token SMILES (main's rule), not for "CCO ethanol"."""
    from delfin.agent.calc_policy import check_delfin_control

    text = _parity_ethanol_control("classic")
    assert "smiles_converter" in check_delfin_control(text, tmp_path, "CCO")[2]
    assert "smiles_converter" not in check_delfin_control(text, tmp_path, "CCO ethanol")[2]
