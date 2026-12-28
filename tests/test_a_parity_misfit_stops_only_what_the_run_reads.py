"""A parity misfit stops a run only where the count is exact and the run reads the key.

Independent review of the parity check (findings 1, 2, 3, 5):

* F1: at Submit an electron count from a SMILES alone carries RDKit's
  hydrogens, which can differ from the structure the converter builds. In
  CP(C)(C)[Au]Cl RDKit puts one H on the unbracketed phosphorus (139
  electrons); the built Au(I) complex has 138. A misfit counted that way is a
  warning; counted on coordinates it stays an error.
* F2: the run-start count from a SMILES (no start.txt) adds the hydrogens:
  [CH3] has 9 electrons, so multiplicity_0=2 runs and 1 is refused.
* F3: an error only for a key the run reads: method=manually with the step
  switched on, multiplicity_0 with classic. Any other key is a warning.
* F5: the BrokenSym warning says that the high-spin spelling NA+NB+1 and the
  broken-symmetry spelling |NA-NB|+1 run the same.

Red on the branch head before this change: CP(C)(C)[Au]Cl with
multiplicity_0=1 was refused at Submit, [CH3] counted 6 electrons, and a
leftover multiplicity_red3 stopped an OCCUPIER run.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.common.spin_parity import (SMILES_COUNT_NOTE, redox_broken_sym_findings,
                                       redox_keys_the_run_reads, redox_parity_findings)
from delfin.config import get_multiplicity_hints, validate_control_text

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


# --- F1: a SMILES-only count at Submit warns -----------------------------------

@pytest.mark.parametrize("mult", [1, 2])
def test_the_au_phosphine_smiles_is_never_refused_at_submit(mult):
    errors = validate_control_text(_au_phosphine_control(multiplicity_0=mult),
                                   converts_smiles=True, geometry_text=AU_PHOSPHINE_SMILES)
    assert _parity_errors_named(errors, "multiplicity_0") == [], errors


def test_the_correct_au_multiplicity_is_shown_as_a_smiles_count_warning():
    """RDKit's 139 electrons make the correct singlet look odd: a warning, not a stop."""
    hints = get_multiplicity_hints(_au_phosphine_control(multiplicity_0=1),
                                   AU_PHOSPHINE_SMILES)
    assert len(hints) == 1, hints
    assert hints[0].startswith("multiplicity_0=1 is impossible: charge +0 leaves 139 electrons")
    assert hints[0].endswith(SMILES_COUNT_NOTE)
    assert get_multiplicity_hints(_au_phosphine_control(multiplicity_0=2),
                                  AU_PHOSPHINE_SMILES) == []


def test_the_smiles_key_of_the_control_counts_as_a_smiles_too():
    text = _au_phosphine_control(SMILES=AU_PHOSPHINE_SMILES, multiplicity_0=1)
    assert _parity_errors_named(validate_control_text(text), "multiplicity_0") == []
    assert len(get_multiplicity_hints(text)) == 1


def test_coordinates_still_stop_a_misfit_at_submit():
    errors = validate_control_text(_parity_ethanol_control("manually", multiplicity_0=2),
                                   converts_smiles=False, geometry_text=ETHANOL_COORDS_PARITY)
    assert len(_parity_errors_named(errors, "multiplicity_0")) == 1, errors


def test_the_submit_report_lists_the_smiles_warning_and_does_not_block():
    from delfin.dashboard.submit_steps import validation_report

    lines, nothing_blocks = validation_report(
        _au_phosphine_control(multiplicity_0=1), input_is_smiles=True,
        geometry_text=AU_PHOSPHINE_SMILES)
    assert nothing_blocks, lines
    assert "Multiplicity hints (non-blocking):" in lines, lines


# --- F2: the run-start count from a SMILES includes the hydrogens ------------

def _methyl_folder(tmp_path: Path, mult: int) -> Path:
    control = tmp_path / "CONTROL.txt"
    control.write_text(f"charge=0\ninput_file=input.txt\nmethod=manually\n"
                       f"multiplicity_0={mult}\n", encoding="utf-8")
    (tmp_path / "input.txt").write_text("[CH3]\n", encoding="utf-8")
    return control


def test_the_run_start_counts_the_hydrogens_of_a_smiles(tmp_path):
    from delfin.utils import calculate_total_electrons_txt

    control = _methyl_folder(tmp_path, 2)
    assert not (tmp_path / "start.txt").exists()
    assert calculate_total_electrons_txt(str(control)) == (9, 2)


@pytest.mark.parametrize("mult,refused", [(2, False), (1, True)])
def test_the_methyl_radical_runs_as_a_doublet_and_not_as_a_singlet(tmp_path, mult, refused):
    from delfin.utils import calculate_total_electrons_txt

    control = _methyl_folder(tmp_path, mult)
    neutral, _guess = calculate_total_electrons_txt(str(control))
    errors, _warnings = redox_parity_findings(
        {"charge": 0, "method": "manually", "multiplicity_0": mult}, neutral)
    assert bool(errors) is refused, errors


@pytest.mark.parametrize("smiles,electrons", [
    ("CCO", 26), ("c1ccccc1", 42), ("[CH3]", 9), ("[NH4+]", 11), ("[H][H]", 2)])
def test_the_smiles_count_matches_the_submit_count(smiles, electrons):
    from delfin.agent.calc_policy import electrons_of, geometry_text_symbols
    from delfin.utils import _sum_atomic_numbers_from_smiles

    assert _sum_atomic_numbers_from_smiles(smiles) == electrons
    assert electrons_of(geometry_text_symbols(smiles)) == electrons


def test_a_smiles_rdkit_cannot_sanitise_still_gets_its_hydrogens():
    """Four-valent neutral N fails sanitisation; the unsanitised parse adds the 12 H.

    The unsanitised parser no longer accepts strictParsing (RDKit 2025.03):
    setting it raised, and the count fell back to the heavy atoms (31).
    """
    from delfin.utils import _sum_atomic_numbers_from_smiles

    assert _sum_atomic_numbers_from_smiles("N(C)(C)(C)C") == 7 + 4 * 9


# --- F3: only the keys the run reads stop it -----------------------------------

def test_the_keys_each_method_reads():
    assert redox_keys_the_run_reads({"method": "OCCUPIER", "oxidation_steps": "1,2"}) == set()
    assert redox_keys_the_run_reads({"method": "classic", "oxidation_steps": "1"}) == {
        "multiplicity_0"}
    assert redox_keys_the_run_reads(
        {"method": "manually", "oxidation_steps": "1, 3", "reduction_steps": ["2"]}) == {
        "multiplicity_0", "BrokenSym_0", "multiplicity_ox1", "BrokenSym_ox1",
        "multiplicity_ox3", "BrokenSym_ox3", "multiplicity_red2", "BrokenSym_red2"}
    assert redox_keys_the_run_reads({"method": "manually", "oxidation_steps": ""}) == {
        "multiplicity_0", "BrokenSym_0"}


def test_a_leftover_key_does_not_stop_an_occupier_run():
    """red3 of ethanol has 29 electrons: multiplicity 1 misfits, OCCUPIER never reads it."""
    config = {"charge": 0, "method": "OCCUPIER", "reduction_steps": "1,2,3",
              "multiplicity_red3": 1, "multiplicity_0": 2}
    errors, warnings = redox_parity_findings(config, 26)
    assert errors == []
    assert [w for w in warnings if w.startswith("multiplicity_red3=1")
            and "method=occupier does not read it" in w], warnings
    assert [w for w in warnings if w.startswith("multiplicity_0=2")], warnings


def test_a_manual_key_stops_the_run_only_with_its_step_switched_on():
    config = {"charge": 0, "method": "manually", "reduction_steps": "1",
              "multiplicity_red3": 1}
    errors, warnings = redox_parity_findings(config, 26)
    assert errors == [] and "its step is not switched on" in warnings[0], warnings
    errors, _ = redox_parity_findings({**config, "reduction_steps": "1,3"}, 26)
    assert _parity_errors_named(errors, "multiplicity_red3"), errors


def test_classic_is_stopped_by_multiplicity_0_only():
    config = {"charge": 0, "method": "classic", "oxidation_steps": "1",
              "multiplicity_0": 2, "multiplicity_ox1": 1}
    errors, warnings = redox_parity_findings(config, 26)
    assert [e.split("=")[0] for e in errors] == ["multiplicity_0"], errors
    assert [w for w in warnings if w.startswith("multiplicity_ox1=1")
            and "method=classic reads only multiplicity_0" in w], warnings


def test_a_broken_symmetry_clash_in_an_unread_key_is_a_warning():
    config = {"method": "OCCUPIER", "multiplicity_ox1": 2, "BrokenSym_ox1": "1,1"}
    errors, warnings = redox_broken_sym_findings(config)
    assert errors == []
    assert [w for w in warnings if w.startswith("BrokenSym_ox1=1,1 and multiplicity_ox1=2")]
    errors, _ = redox_broken_sym_findings({**config, "method": "manually",
                                           "oxidation_steps": "1"})
    assert errors, "a read key keeps its error"


def test_a_manual_control_with_an_unread_key_validates_on_coordinates():
    text = _parity_ethanol_control("manually", multiplicity_red3=1, reduction_steps="1")
    errors = validate_control_text(text, converts_smiles=False,
                                   geometry_text=ETHANOL_COORDS_PARITY)
    assert _parity_errors_named(errors, "multiplicity_red3") == [], errors
    hints = get_multiplicity_hints(text, ETHANOL_COORDS_PARITY)
    assert [h for h in hints if h.startswith("multiplicity_red3=1")], hints


# --- F5: both BrokenSym spellings run the same ---------------------------------

def test_the_high_spin_spelling_is_named_as_running_the_same():
    _errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 5, "BrokenSym_ox1": "3,1"})
    assert len(warnings) == 1, warnings
    note = warnings[0]
    assert note.startswith("BrokenSym_ox1=3,1 with multiplicity_ox1=5: 5 is the high-spin spelling")
    assert "Both spellings run the same" in note
    assert "NA+NB+1 = 5" in note and "|NA-NB|+1 = 3" in note
    assert ";" not in note


def test_the_broken_symmetry_spelling_needs_no_warning():
    assert redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 3, "BrokenSym_ox1": "3,1"}) == ([], [])


def test_a_multiplicity_of_neither_spelling_says_so():
    _errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": 7, "BrokenSym_ox1": "3,1"})
    assert [w for w in warnings if "7 is neither spelling of BrokenSym 3,1" in w
            and "Both spellings run the same" in w], warnings
