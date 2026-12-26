"""The open-shell HOMO/LUMO gap is taken over both spin channels.

ORCA prints the alpha and the beta orbital ladder one after the other in one
ORBITAL ENERGIES block.  ``parse_orbitals`` took the LAST occupied entry (the
beta HOMO) and the FIRST virtual one (the alpha LUMO), so for a doublet the
lowest virtual level, often the beta hole, was missed.  The block below is
the final one of a real ORCA 6.1.1 UHF/STO-3G optimisation of H2O+ (doublet):
the gap was reported as 29.81 eV (-27.4510 -> +2.3362); the lowest
unoccupied spin orbital is the beta LUMO at -6.1750 eV, a gap of 21.28 eV.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.reporting.delfin_collector import parse_orbitals

_UHF_BLOCK = """\
----------------
ORBITAL ENERGIES
----------------
                 SPIN UP ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000     -21.033727      -572.3568
   1   1.0000      -1.928341       -52.4728
   2   1.0000      -1.200884       -32.6777
   3   1.0000      -1.115139       -30.3445
   4   1.0000      -1.068369       -29.0718
   5   0.0000       0.085852         2.3362
   6   0.0000       0.199793         5.4366

                 SPIN DOWN ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000     -21.002838      -571.5163
   1   1.0000      -1.758209       -47.8433
   2   1.0000      -1.158611       -31.5274
   3   1.0000      -1.008804       -27.4510
   4   0.0000      -0.226927        -6.1750
   5   0.0000       0.118225         3.2171
   6   0.0000       0.220143         5.9904
*Only the first 10 virtual orbitals were printed.

"""

_RHF_BLOCK = """\
----------------
ORBITAL ENERGIES
----------------

  NO   OCC          E(Eh)            E(eV)
   0   2.0000     -20.250000      -551.0303
   1   2.0000      -1.250000       -34.0145
   2   2.0000      -0.600000       -16.3268
   3   2.0000      -0.450000       -12.2452
   4   2.0000      -0.390000       -10.6125
   5   0.0000       0.580000        15.7826
   6   0.0000       0.700000        19.0480
*Only the first 10 virtual orbitals were printed.

"""


def test_the_open_shell_gap_uses_the_lowest_virtual_of_either_spin(tmp_path: Path):
    out = tmp_path / "doublet.out"
    out.write_text(_UHF_BLOCK, encoding="utf-8")
    result = parse_orbitals(out)
    assert result["spin_polarized"] is True
    assert result["homo_eV"] == pytest.approx(-27.4510)
    assert result["lumo_eV"] == pytest.approx(-6.1750)
    assert result["gap_eV"] == pytest.approx(21.2760)


# A doublet whose highest occupied spin orbital is the ALPHA SOMO (above the
# beta HOMO) and whose lowest virtual is the BETA LUMO (below the alpha LUMO):
# the file-order reading took the beta HOMO and the alpha LUMO, both wrong.
_UHF_ALPHA_SOMO_ON_TOP = """\
----------------
ORBITAL ENERGIES
----------------
                 SPIN UP ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000      -0.500000       -13.6057
   1   1.0000      -0.183746        -5.0000
   2   0.0000       0.036749         1.0000

                 SPIN DOWN ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000      -0.480000       -13.0615
   1   0.0000      -0.073499        -2.0000
   2   0.0000       0.055124         1.5000
*Only the first 10 virtual orbitals were printed.

"""


def test_the_open_shell_homo_is_the_highest_occupied_of_either_spin(tmp_path: Path):
    out = tmp_path / "doublet_alpha_somo.out"
    out.write_text(_UHF_ALPHA_SOMO_ON_TOP, encoding="utf-8")
    result = parse_orbitals(out)
    assert result["homo_eV"] == pytest.approx(-5.0)
    assert result["lumo_eV"] == pytest.approx(-2.0)
    assert result["gap_eV"] == pytest.approx(3.0)


# User decision 2026-12-26: gap_eV stays the gap across both spins; the
# spin-conserving HOMO, LUMO and gap of each channel are reported as well.
def test_the_open_shell_record_carries_the_gap_of_each_spin_channel(tmp_path: Path):
    out = tmp_path / "doublet.out"
    out.write_text(_UHF_BLOCK, encoding="utf-8")
    result = parse_orbitals(out)
    assert result["homo_alpha_eV"] == pytest.approx(-29.0718)
    assert result["lumo_alpha_eV"] == pytest.approx(2.3362)
    assert result["gap_alpha_eV"] == pytest.approx(31.4080)
    assert result["homo_beta_eV"] == pytest.approx(-27.4510)
    assert result["lumo_beta_eV"] == pytest.approx(-6.1750)
    assert result["gap_beta_eV"] == pytest.approx(21.2760)
    assert result["gap_eV"] == pytest.approx(21.2760)


def test_a_cross_channel_gap_is_smaller_than_either_spin_conserving_gap(tmp_path: Path):
    out = tmp_path / "doublet_alpha_somo.out"
    out.write_text(_UHF_ALPHA_SOMO_ON_TOP, encoding="utf-8")
    result = parse_orbitals(out)
    assert result["gap_eV"] == pytest.approx(3.0)        # alpha HOMO -> beta LUMO
    assert result["gap_alpha_eV"] == pytest.approx(6.0)
    assert result["gap_beta_eV"] == pytest.approx(11.0615)


def test_a_closed_shell_record_has_exactly_the_keys_it_had(tmp_path: Path):
    out = tmp_path / "singlet.out"
    out.write_text(_RHF_BLOCK, encoding="utf-8")
    assert list(parse_orbitals(out)) == [
        "homo_eV", "lumo_eV", "gap_eV", "orbital_list", "spin_polarized",
        "occupation_scheme", "homo_index", "somo_index", "mo_window"]


def test_the_overview_reads_the_gap_of_each_spin_channel(tmp_path: Path):
    import json

    from delfin.analysis.results_overview import METRICS, extract

    calc = tmp_path / "calc"
    calc.mkdir()
    (calc / "DELFIN_Data.json").write_text(json.dumps({"ground_state_S0": {"orbitals": {
        "gap_eV": 3.0, "gap_alpha_eV": 6.0, "gap_beta_eV": 11.06}}}), encoding="utf-8")
    assert {"gap_ground_alpha", "gap_ground_beta"} <= {m["id"] for m in METRICS}
    values = extract(str(calc), ["gap_ground", "gap_ground_alpha", "gap_ground_beta"])
    assert (values["gap_ground"], values["gap_ground_alpha"], values["gap_ground_beta"]) == (
        3.0, 6.0, 11.06)


def test_the_docx_summary_states_both_gaps_only_for_an_open_shell(tmp_path: Path):
    from delfin.reporting.delfin_docx_report import _build_summary_text

    def _docx_summary_for(orbitals):
        text = _build_summary_text({"ground_state_S0": {"orbitals": orbitals}}, tmp_path)[0]
        return text

    open_shell = _docx_summary_for({
        "homo_eV": -5.0, "lumo_eV": -2.0, "gap_eV": 3.0,
        "homo_alpha_eV": -5.0, "lumo_alpha_eV": 1.0, "gap_alpha_eV": 6.0,
        "homo_beta_eV": -13.06, "lumo_beta_eV": -2.0, "gap_beta_eV": 11.06})
    assert "yielding a gap of 3.00 eV" in open_shell
    assert "taken across both spin channels" in open_shell
    # a UKS singlet is spin-polarized, not open-shell (review 2026-12-26)
    assert "spin-polarized (UKS) orbitals" in open_shell and "open-shell" not in open_shell
    assert "6.00 eV (alpha" in open_shell and "11.06 eV (beta" in open_shell
    closed_shell = _docx_summary_for({"homo_eV": -10.61, "lumo_eV": 15.78, "gap_eV": 26.39})
    assert "spin channel" not in closed_shell


def test_a_closed_shell_gap_is_unchanged(tmp_path: Path):
    out = tmp_path / "singlet.out"
    out.write_text(_RHF_BLOCK, encoding="utf-8")
    result = parse_orbitals(out)
    assert result["spin_polarized"] is False
    assert result["homo_eV"] == pytest.approx(-10.6125)
    assert result["lumo_eV"] == pytest.approx(15.7826)
    assert result["homo_index"] == 4
