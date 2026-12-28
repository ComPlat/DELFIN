"""CONTROL keys that contradict each other are named; the run is not changed.

Four contradictions a CONTROL file could carry without a word:

* a multiplicity next to a BrokenSym pair it does not match (DELFIN's ladder
  writes m = NA-NB+1 next to BrokenSym NA,NB; ORCA 7.0 manual 5.28 wants
  NA >= NB, site A carrying the larger number of unpaired electrons);
* ESD lists: an ISC that keeps its spin, an IC that changes it, a transition
  naming a state that ``states`` does not compute;
* a number in E_ref together with potential_reference: the number wins;
* a Gibbs free energy from a structure with an imaginary mode that
  allow_imaginary_freq accepted, reported like any other.

Each is a warning (validate, Submit, run start) or a mark in DELFIN.txt.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin.common import control_validator as cv
from delfin.config import get_esd_hints, get_orca_name_hints
from delfin.define import TEMPLATE


def _run_start_warnings(monkeypatch, config):
    said = []
    monkeypatch.setattr(cv.logger, "warning", lambda msg, *args: said.append(msg % args))
    cv._LOGGED_NOTES.clear()
    try:
        cv.validate_control_config(dict(config))
    except ValueError:
        pass  # a minimal config misses required keys; the notes come before
    return said


# --- multiplicity / BrokenSym -------------------------------------------

def test_the_ladder_convention_lives_in_one_place():
    assert cv.brokensym_ladder_multiplicity(3, 1) == 3
    assert cv.brokensym_ladder_multiplicity(1, 1) == 1


@pytest.mark.parametrize("m, bs", [(1, "1,1"), (1, "2,2"), (3, "3,1"), (3, "4,2"),
                                   (2, "2,1"), (2, "3,2"), (4, "4,1"), (4, "5,2")])
def test_every_template_ladder_pair_is_consistent(m, bs):
    assert f'"m": {m}, "BS": "{bs}"' in TEMPLATE
    assert cv.brokensym_pair_problems(m, bs) == []


def test_a_manual_pair_that_contradicts_itself_is_named_at_validate():
    text = "method=manually\nmultiplicity_ox1=2\nBrokenSym_ox1=3,1\n"
    hints = get_orca_name_hints(text)
    assert ("multiplicity_ox1=2, BrokenSym_ox1=3,1: multiplicity 2 does not match "
            "BrokenSym 3,1 under DELFIN's ladder convention m=NA-NB+1 (= 3)") in hints


def test_site_a_must_carry_the_larger_number():
    hints = get_orca_name_hints("multiplicity_0=3\nBrokenSym_0=1,3\n")
    assert any("BrokenSym_0=1,3" in h and "NA >= NB" in h for h in hints)


def test_a_consistent_or_half_empty_pair_is_quiet():
    for text in ("multiplicity_0=3\nBrokenSym_0=3,1\n", "multiplicity_0=\nBrokenSym_0=3,1\n",
                 "multiplicity_0=3\nBrokenSym_0=\n"):
        assert not any("BrokenSym" in h for h in get_orca_name_hints(text))


def test_the_pair_is_named_at_run_start(monkeypatch):
    said = _run_start_warnings(monkeypatch, {"multiplicity_red1": "4", "BrokenSym_red1": "3,1"})
    assert any("multiplicity_red1=4, BrokenSym_red1=3,1" in s for s in said)


# --- ESD lists ------------------------------------------------------------

_ESD = "method=classic\nESD_modul=yes\nstates=S1,T1\n"


def test_an_isc_that_keeps_its_spin_and_an_ic_that_changes_it_are_named():
    hints = get_esd_hints(_ESD + "ISCs=S1>T1,T1>T1\nICs=T1>S0\n")
    assert any(h.startswith("ISCs=T1>T1: keeps its spin") for h in hints)
    assert any(h.startswith("ICs=T1>S0: changes its spin") for h in hints)


def test_a_transition_naming_a_state_that_is_not_computed_is_named():
    hints = get_esd_hints(_ESD + "ISCs=S1>T2\nICs=S1>S0\n")
    assert any(h.startswith("ISCs=S1>T2: T2 not in states") for h in hints)
    # S0 is always computed.
    assert not any(h.startswith("ICs=S1>S0") for h in hints)


def test_the_esd_lists_are_named_at_run_start(monkeypatch):
    said = _run_start_warnings(monkeypatch, {"ESD_modul": "yes", "states": "S1,T1",
                                             "ISCs": "S1>T2", "ICs": ""})
    assert any("ISCs=S1>T2: T2 not in states" in s for s in said)


def test_with_esd_off_the_lists_are_not_checked():
    assert cv.esd_list_notes({"ESD_modul": "no", "states": "S1", "ISCs": "S1>S2"}) == []


# --- E_ref and potential_reference ---------------------------------------

def test_a_number_in_e_ref_next_to_potential_reference_is_named():
    hints = get_orca_name_hints("E_ref=4.345\npotential_reference=SHE\n")
    assert any(h.startswith("E_ref=4.345 and potential_reference=SHE are both set") for h in hints)


@pytest.mark.parametrize("text", ["E_ref=\npotential_reference=SHE\n", "E_ref=4.345\n",
                                  "E_ref=4.345\npotential_reference=\n"])
def test_one_of_the_two_alone_is_quiet(text):
    assert not any("potential_reference" in h for h in get_orca_name_hints(text))


def test_e_ref_and_potential_reference_are_named_at_run_start(monkeypatch):
    said = _run_start_warnings(monkeypatch, {"E_ref": "4.1", "potential_reference": "SCE"})
    assert any("E_ref=4.1 and potential_reference=SCE" in s for s in said)


def test_the_template_raises_none_of_the_new_notes():
    notes = get_orca_name_hints(TEMPLATE)
    assert not any("BrokenSym" in n or "potential_reference" in n for n in notes)


# --- G from a structure with an imaginary mode ---------------------------

_FREQS = """
-----------------------
VIBRATIONAL FREQUENCIES
-----------------------
     5:            0.00 cm**-1
     6:          {f} cm**-1 ***imaginary mode***
     7:           54.10 cm**-1
"""


def _delfin_txt(tmp_path, esd_summary=None, **config):
    from delfin.reporting.delfin_reports import generate_summary_report_DELFIN

    cfg = {"method": "classic", "functional": "PBE0", "PAL": 4, "maxcore": 1000,
           "allow_imaginary_freq": -50, **config}
    generate_summary_report_DELFIN(
        0, 1, "", -0.5, None, None, None, None, None, None, None, [], "", "x",
        "def2-SVP", cfg, 1.0, 4.345, esd_summary=esd_summary, output_dir=tmp_path)
    return (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")


def test_a_g_from_a_structure_with_an_accepted_imaginary_mode_is_marked(tmp_path):
    (tmp_path / "initial.out").write_text(_FREQS.format(f="-35.20"), encoding="utf-8")
    (tmp_path / "ox_step_1.out").write_text(_FREQS.format(f="-120.40"), encoding="utf-8")
    (tmp_path / "red_step_1.out").write_text("no imaginary mode\n", encoding="utf-8")
    text = _delfin_txt(tmp_path)
    assert "G(initial) (imag. mode accepted: -35 cm-1)" in text
    assert "G(ox_step_1) (imag. mode beyond allow_imaginary_freq=-50: -120 cm-1)" in text
    assert "G(red_step_1)" not in text
    # The potential itself is reported unchanged.
    assert re.search(r"^E_ox\s+= -0.500$", text, re.MULTILINE)


def test_an_esd_g_from_a_structure_with_an_imaginary_mode_is_marked(tmp_path):
    from delfin.esd_results import ESDSummary, StateResult

    out = tmp_path / "S1.out"
    out.write_text(_FREQS.format(f="-12.00"), encoding="utf-8")
    summary = ESDSummary()
    summary.states["S1"] = StateResult(fspe=-1.0, zpe=0.1, gibbs=-0.95, source=out)
    summary.states["S0"] = StateResult(fspe=-1.1, zpe=0.1, gibbs=-1.05, source=tmp_path / "S0.out")
    text = _delfin_txt(tmp_path, esd_summary=summary)
    assert "S1 = -0.950000 Eh (imag. mode accepted: -12 cm-1)" in text
    assert "S0 = -1.050000 Eh\n" in text


def test_a_minimum_gets_no_mark(tmp_path):
    (tmp_path / "initial.out").write_text("     7:           54.10 cm**-1\n", encoding="utf-8")
    assert "imag. mode" not in _delfin_txt(tmp_path)


def test_the_mark_is_empty_for_a_missing_file(tmp_path):
    from delfin.imag import imaginary_mode_mark

    assert imaginary_mode_mark(Path(tmp_path) / "nothing.out", {}) == ""
