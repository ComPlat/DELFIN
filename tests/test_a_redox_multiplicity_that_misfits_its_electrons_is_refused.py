"""A multiplicity set for a redox state must fit the electron count of that charge.

N electrons with multiplicity M = 2S+1 leave N - (M-1) electrons to pair, so M
is odd exactly when N is even. The redox state of multiplicity_oxK sits at
charge + K, multiplicity_redK at charge - K, with N_q = N_0 - q electrons.
A set value that misfits is refused when the run reads the key and the count
is taken on coordinates, names the allowed neighbours M-1 / M+1
and is never changed; with method=manually an empty value of a switched-on
step is refused too (user decision 28.12.). The BrokenSym_* pair of
a state is checked by the rules the OCCUPIER sequences are checked with.

Red on origin/main: the ox/red multiplicities were only read as integers,
and delfin.common.spin_parity did not exist.
"""

from __future__ import annotations

import contextlib
import logging

import pytest

from delfin.common.control_validator import CONTROL_FIELD_SPECS, validate_control_config
from delfin.config import occupier_sequence_problems, validate_control_text

# Ethanol, C2H6O: 2*6 + 6*1 + 8 = 26 electrons at charge 0, its steps ox1, ox2,
# red1, red2 switched on so method=manually reads their keys.
ETHANOL_CONTROL = """\
NAME=demo
input_file=input.txt
oxidation_steps=1,2
reduction_steps=1,2
charge=0
implicit_solvation_model=CPCM
solvent=water
method=manually
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""

# [Co(NH3)6]3+: 27 + 6*7 + 18*1 = 87 electrons, 84 at charge +3 (Co(III) d6).
COBALT_HEXAMMINE = "\n".join(
    ["Co 0.000 0.000 0.000"]
    + [f"N {x:.3f} {y:.3f} {z:.3f}" for x, y, z in
       ((2.0, 0, 0), (-2.0, 0, 0), (0, 2.0, 0), (0, -2.0, 0), (0, 0, 2.0), (0, 0, -2.0))]
    + [f"H {i * 0.1:.3f} 3.000 0.000" for i in range(18)])

COBALT_CONTROL = """\
NAME=co
input_file=input.txt
charge=3
implicit_solvation_model=CPCM
solvent=water
method=manually
reduction_steps=1
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


ETHANOL_XYZ = "\n".join([
    "C -0.748 -0.015 0.024", "C 0.558 0.420 -0.596", "O 0.716 1.807 -0.360",
    "H -1.593 0.502 -0.442", "H -0.856 -1.093 -0.122", "H -0.770 0.208 1.096",
    "H 1.398 -0.123 -0.152", "H 0.589 0.237 -1.674", "H 1.645 2.044 -0.519"])


#: method=manually needs the multiplicity of every switched-on step (user
#: decision 28.12.): parity-correct values for ox1 (25 e), ox2 (24), red1
#: (27), red2 (28). A test overrides one, or drops it with None.
ETHANOL_SET_SLOTS = {"multiplicity_ox1": 2, "multiplicity_ox2": 1,
                     "multiplicity_red1": 2, "multiplicity_red2": 1}


def _ethanol(**keys) -> str:
    values = {**ETHANOL_SET_SLOTS, **keys}
    return ETHANOL_CONTROL + "".join(f"{k}={v}\n" for k, v in values.items() if v is not None)


def _validate_on_ethanol_coordinates(text: str) -> list:
    """validate_control_text on ``text`` with the ethanol coordinates as the Submit geometry."""
    return validate_control_text(text, converts_smiles=False, geometry_text=ETHANOL_XYZ)


def _mine(errors, key):
    return [e for e in errors if e.startswith(f"{key}=")]


def test_the_control_without_redox_multiplicities_is_clean():
    assert _validate_on_ethanol_coordinates(_ethanol()) == []


@pytest.mark.parametrize("key,value,neighbours", [
    ("multiplicity_ox1", 1, "Use 2 "),         # 25 electrons, M-1 = 0 is no multiplicity
    ("multiplicity_ox1", 3, "Use 2 or 4 "),    # 25 electrons
    ("multiplicity_red1", 1, "Use 2 "),        # 27 electrons
    ("multiplicity_red2", 2, "Use 1 or 3 "),   # 28 electrons
    ("multiplicity_0", 2, "Use 1 or 3 "),      # 26 electrons
])
def test_a_multiplicity_of_the_wrong_parity_is_refused_with_its_neighbours(key, value, neighbours):
    errors = _validate_on_ethanol_coordinates(_ethanol(**{key: value}))
    mine = _mine(errors, key)
    assert len(mine) == 1, errors
    assert "is impossible" in mine[0] and neighbours in mine[0], mine[0]
    assert "never changes" in mine[0]


@pytest.mark.parametrize("key,value", [
    ("multiplicity_ox1", 2), ("multiplicity_ox1", 4), ("multiplicity_ox2", 1),
    ("multiplicity_ox2", 3), ("multiplicity_red1", 2), ("multiplicity_0", 1),
    ("multiplicity_0", 3),
])
def test_a_multiplicity_of_the_right_parity_passes(key, value):
    assert _validate_on_ethanol_coordinates(_ethanol(**{key: value})) == []


def test_an_empty_redox_multiplicity_is_refused_but_an_empty_start_passes():
    """method=manually: the person sets each switched-on step (user decision 28.12.)."""
    assert _validate_on_ethanol_coordinates(_ethanol(multiplicity_0="")) == []
    errors = _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox1="", multiplicity_red1=""))
    assert [e.split(" ")[0] for e in errors] == ["multiplicity_ox1", "multiplicity_red1"], errors
    assert all(" is empty, but method=manually" in e for e in errors)


def test_the_submit_geometry_decides_the_electron_count():
    """Without a SMILES in the CONTROL the Submit tab's structure counts.

    Co(III) hexammine reduced to Co(II): 85 electrons, a doublet or the
    high-spin quartet, never a singlet.
    """
    base = COBALT_CONTROL
    assert validate_control_text(base + "multiplicity_red1=2\n", converts_smiles=False,
                                 geometry_text=COBALT_HEXAMMINE) == []
    assert validate_control_text(base + "multiplicity_red1=4\n", converts_smiles=False,
                                 geometry_text=COBALT_HEXAMMINE) == []
    errors = validate_control_text(base + "multiplicity_red1=1\n", converts_smiles=False,
                                   geometry_text=COBALT_HEXAMMINE)
    assert _mine(errors, "multiplicity_red1") == [
        "multiplicity_red1=1 is impossible: charge +2 leaves 85 electrons (odd), which "
        "cannot have multiplicity 1. Use 2 (DELFIN never changes a multiplicity you set)"]
    # Without the structure the count is unknown here; the run checks at its start.
    assert validate_control_text(base + "multiplicity_red1=1\n", converts_smiles=False) == []


def test_the_run_start_check_counts_with_delfins_own_electrons():
    """cli.py calls this with calculate_total_electrons_txt's neutral count."""
    from delfin.common.spin_parity import redox_parity_errors

    config = {"charge": 3, "method": "manually", "reduction_steps": "1",
              "multiplicity_red1": 1, "multiplicity_ox1": None,
              "multiplicity_0": 1}
    assert redox_parity_errors(config, 87) == [
        "multiplicity_red1=1 is impossible: charge +2 leaves 85 electrons (odd), which "
        "cannot have multiplicity 1. Use 2 (DELFIN never changes a multiplicity you set)"]
    assert redox_parity_errors(config, None) == []
    assert redox_parity_errors({**config, "multiplicity_red1": 4}, 87) == []


def test_the_messages_split_cleanly_where_the_errors_are_joined():
    """validate_control_config joins its errors with '; ' and the text check splits on ';'."""
    from delfin.common.spin_parity import multiplicity_parity_error, redox_broken_sym_findings

    assert ";" not in multiplicity_parity_error("multiplicity_ox1", 3, 1, 25)
    errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1", "reduction_steps": "1",
         "multiplicity_ox1": 2, "BrokenSym_ox1": "1,1",
         "multiplicity_red1": 4, "BrokenSym_red1": "1,2"})
    assert errors and warnings
    assert not any(";" in text for text in errors + warnings)


# --- BrokenSym_* against the multiplicity set with it -------------------------

def test_a_broken_symmetry_pair_of_the_wrong_parity_is_refused():
    """BrokenSym 1,1 has 2 unpaired electrons (even count), multiplicity 2 an odd count."""
    errors = _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox1=2, BrokenSym_ox1="1,1"))
    assert [e for e in errors if e.startswith("BrokenSym_ox1=1,1 and multiplicity_ox1=2")], errors


def test_a_broken_symmetry_pair_that_fits_passes():
    assert _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox1=2, BrokenSym_ox1="2,1")) == []
    assert _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox2=1, BrokenSym_ox2="1,1")) == []


def test_a_broken_symmetry_pair_without_a_multiplicity_meets_the_electron_count():
    """ox1 of ethanol has 25 electrons: BrokenSym 1,1 (2 unpaired) cannot run."""
    errors = _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox1=None, BrokenSym_ox1="1,1"))
    assert [e for e in errors if e.startswith("BrokenSym_ox1=1,1 is impossible")], errors
    errors = _validate_on_ethanol_coordinates(_ethanol(multiplicity_ox1=None, BrokenSym_ox1="2,1"))
    assert [e.split(" ")[0] for e in errors] == ["multiplicity_ox1"], errors


def test_another_multiplicity_or_a_swapped_pair_is_a_warning(caplog):
    with caplog.at_level(logging.WARNING), contextlib.suppress(ValueError):
        validate_control_config({"multiplicity_red1": 4, "BrokenSym_red1": "2,1",
                                 "multiplicity_red2": 3, "BrokenSym_red2": "1,3"})
    said = " ".join(r.getMessage() for r in caplog.records)
    assert "BrokenSym_red1=2,1 with multiplicity_red1=4: 4 is the high-spin spelling" in said
    assert "BrokenSym_red2=1,3: ORCA wants site A to carry the larger number" in said


PAIRS = [(1, 1), (2, 1), (3, 1), (3, 2), (4, 2), (5, 2), (1, 2), (2, 2)]


@pytest.mark.parametrize("na,nb", PAIRS)
@pytest.mark.parametrize("m", [1, 2, 3, 4])
def test_the_manual_pair_is_judged_by_the_rules_of_the_occupier_sequences(na, nb, m):
    """Same pair, same multiplicity: refused for the manual key exactly when the
    OCCUPIER sequence check calls its parity impossible, warned exactly when it
    calls it another multiplicity or a swapped pair."""
    from delfin.common.spin_parity import redox_broken_sym_findings

    parity = "even" if m % 2 == 1 else "odd"
    seq = occupier_sequence_problems(
        {f"{parity}_seq": [{"index": 1, "m": m, "BS": f"{na},{nb}"}]})
    errors, warnings = redox_broken_sym_findings(
        {"method": "manually", "oxidation_steps": "1",
         "multiplicity_ox1": m, "BrokenSym_ox1": f"{na},{nb}"})
    assert bool(errors) == any("unpaired electrons, impossible" in p for p in seq)
    assert any("spelling" in w and "Both spellings run the same" in w for w in warnings) == any(
        "listed as m=" in p for p in seq)
    assert any("site A" in w for w in warnings) == any("site A" in p for p in seq)


def test_the_occupier_sequence_check_says_what_it_said_before():
    problems = occupier_sequence_problems({"even_seq": [
        {"index": 1, "m": 1, "BS": "3,2"}, {"index": 2, "m": 3, "BS": "1,1"},
        {"index": 3, "m": 3, "BS": "1,3"}]})
    assert problems == [
        "sequence, even_seq index 1: BrokenSym 3,2 has 5 unpaired electrons, impossible with an "
        "even number of electrons; ORCA stops this run ('multiplicity ... -> impossible')",
        "sequence, even_seq index 2: BrokenSym 1,1 is a multiplicity-1 state, listed as m=3",
        "sequence, even_seq index 3: BrokenSym 1,3 -- ORCA wants site A to carry the larger number",
    ]


def test_the_shared_rules_are_the_ones_both_checks_call(monkeypatch):
    """occupier_sequence_problems and the manual keys ask one function."""
    from delfin.common import spin_parity

    calls = []
    real = spin_parity.broken_symmetry_misfits

    def spy(*args):
        calls.append(args)
        return real(*args)

    monkeypatch.setattr(spin_parity, "broken_symmetry_misfits", spy)
    occupier_sequence_problems({"even_seq": [{"index": 1, "m": 1, "BS": "1,1"}]})
    spin_parity.redox_broken_sym_findings({"multiplicity_ox1": 1, "BrokenSym_ox1": "1,1"})
    assert len(calls) == 2


# --- help texts -------------------------------------------------------------

def test_the_help_says_occupier_ignores_the_redox_multiplicities():
    helps = {spec.name: spec.help for spec in CONTROL_FIELD_SPECS}
    for key in ("multiplicity_ox1", "multiplicity_ox2", "multiplicity_ox3",
                "multiplicity_red1", "multiplicity_red2", "multiplicity_red3"):
        assert "Ignored with method=OCCUPIER: OCCUPIER picks multiplicity and broken " \
               "symmetry per charge itself from its sequence." in helps[key], key
        assert "Needed only for method=manually, where you set it yourself: an empty slot" in helps[key], key
    assert "initial OCCUPIER run picks" in helps["multiplicity_0"]
