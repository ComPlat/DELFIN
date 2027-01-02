"""OCCUPIER.txt shows the spin physics behind the compared numbers, and selects as before.

Three report-only additions (user decision 29.12.2026, archive measurement
SPIN_PHYSICS_MEASUREMENT.md); none of them changes a winner:

* A broken-symmetry candidate that ORCA projected (APMethod 1/2/3, ORCA 7.0
  manual 5.28.1: E_AP = alpha*E_BS - (alpha-1)*E_HS) also shows the
  unprojected E_BS, with the scheme named. With APMethod 0 the energy is
  E_BS already and one value is printed.
* E mode compares electronic energies, while ORCA's G carries S(el) =
  R ln(2S+1) (manual 4.8). Each state shows -T*S_el as information, and the
  winner is marked when the same rules on E - T*S_el would pick another state.
* G mode: ORCA's thermochemistry has no term for an imaginary mode, so a
  state with one is marked, with a hint when it lies within 1 kcal/mol of
  the winner.

The BS output block below is copied from a real ORCA 6.1.1 run
([CoCl4]2-, BrokenSym 2,1, APMethod 2), so the reader is checked on the
format ORCA prints.
"""
from __future__ import annotations

import re
from pathlib import Path

from delfin.reporting import occupier_reports

_RUIZ_BS21 = """\
|  5> %scf
|  6>   BrokenSym 2,1
|  7>   APMethod 2
|  8> end
|  9> * xyz -2 2
------------------------------------------
BROKEN SYMMETRY MAGNETIC COUPLING ANALYSIS
------------------------------------------

S(High-Spin)      =   1.5
<S**2>(High-Spin) =   3.7523
<S**2>(BrokenSym) =   1.7511
E(High-Spin)      = -3222.307109 Eh
E(BrokenSym)      = -3222.273754 Eh
E(High-Spin)-E(BrokenSym)= -0.9076 eV  -7319.977 cm**-1 (FERROMAGNETIC coupling)


----------------
TOTAL SCF ENERGY
----------------

Total Energy       :      -3222.28042467884416 Eh          -87682.70806 eV
"""


def _run_report(tmp_path, monkeypatch, sequence, energies, devs, outputs=None, **cfg) -> str:
    monkeypatch.chdir(tmp_path)
    for name, text in (outputs or {}).items():
        (tmp_path / name).write_text(text, encoding="utf-8")

    def fake_dev(out_file):
        name = Path(out_file).name
        idx = 1 if name == "output.out" else int(name[len("output"):-len(".out")])
        return devs.get(idx)

    monkeypatch.setattr(occupier_reports, "_orca_s2_deviation", fake_dev)
    config = {
        "OCCUPIER_method": "manually",
        "occupier_selection": "tolerance",
        "occupier_precision": 3,
        "occupier_epsilon": 5e-4,
        **cfg,
    }
    occupier_reports.generate_summary_report_OCCUPIER(
        1.0, energies, True, 0, "", config, "def2-SVP", sequence)
    return (tmp_path / "OCCUPIER.txt").read_text(encoding="utf-8")


def _preferred(text: str) -> int:
    return int(re.search(r"\(Preferred Index: (\d+)\)", text).group(1))


def _block(text: str, idx: int) -> str:
    start = text.index(f"({idx})   ")
    return text[start:text.index("-----", start)]


# --- the projection ---------------------------------------------------------

def test_the_ruiz_shift_is_read_back_from_a_real_orca_block(tmp_path):
    out = tmp_path / "output2.out"
    out.write_text(_RUIZ_BS21, encoding="utf-8")
    scheme, shift = occupier_reports.ap_projection_shift(out)
    # Ruiz, S_HS = 3/2, Sz = 1/2: alpha = (15/4 - 3/4) / (15/4) = 0.8, and
    # E_AP = 0.8 E_BS + 0.2 E_HS reproduces the Total Energy.
    assert scheme == 2
    assert abs(shift - (-3222.280424679 + 3222.273754)) < 1e-6


def test_no_projection_means_one_value(tmp_path):
    out = tmp_path / "output2.out"
    out.write_text(_RUIZ_BS21.replace("APMethod 2", "APMethod 0"), encoding="utf-8")
    assert occupier_reports.ap_projection_shift(out) is None
    out.write_text(_RUIZ_BS21.replace("|  7>   APMethod 2\n", ""), encoding="utf-8")
    assert occupier_reports.ap_projection_shift(out) is None


def test_a_block_that_does_not_reproduce_the_energy_is_not_trusted(tmp_path):
    out = tmp_path / "output2.out"
    out.write_text(_RUIZ_BS21.replace("E(High-Spin)      = -3222.307109",
                                      "E(High-Spin)      = -3222.317109"), encoding="utf-8")
    assert occupier_reports.ap_projection_shift(out) == (2, None)
    # The analysis of an earlier SCF does not describe the last one.
    out.write_text(_RUIZ_BS21 + _RUIZ_BS21[_RUIZ_BS21.index("----------------\nTOTAL"):],
                   encoding="utf-8")
    assert occupier_reports.ap_projection_shift(out) == (2, None)


def test_a_projected_bs_candidate_also_shows_its_unprojected_energy(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 4}, {"index": 2, "m": 2, "BS": "2,1"}]
    energies = [-3222.300000, -3222.287377]
    text = _run_report(tmp_path, monkeypatch, seq, energies, {1: 0.002, 2: 1.0},
                       outputs={"output2.out": _RUIZ_BS21})
    block = _block(text, 2)
    # unprojected = FSPE - (E_AP - E_BS) = -3222.287377 + 0.006671
    assert "Without spin projection" in block
    assert "-3222.280706 (H)" in block
    assert "APMethod 2 = Ruiz: -4.19 kcal/mol" in block
    assert "Without spin projection" not in _block(text, 1)


def test_an_unprojected_bs_candidate_prints_one_value(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 4}, {"index": 2, "m": 2, "BS": "2,1"}]
    text = _run_report(tmp_path, monkeypatch, seq, [-3222.3, -3222.287377], {1: 0.002, 2: 1.0},
                       outputs={"output2.out": _RUIZ_BS21.replace("APMethod 2", "APMethod 0")})
    assert "Without spin projection" not in text


# --- electronic entropy in E mode ---------------------------------------------

# A doublet and a sextet, both equally contaminated (no spin rule applies).
_SEQ_2_6 = [{"index": 1, "m": 2}, {"index": 2, "m": 6}]
_DEVS = {1: 0.2, 2: 0.2}


def test_each_state_shows_minus_t_s_el(tmp_path, monkeypatch):
    text = _run_report(tmp_path, monkeypatch, _SEQ_2_6, [-100.0, -99.998], _DEVS)
    # T*R ln 2 = 0.41 and T*R ln 6 = 1.06 kcal/mol at 298.15 K (manual 4.8: 0.41 for OH).
    assert re.search(r"-T\*S_el\s*: -0\.41 kcal/mol \(2S\+1 = 2 at 298\.15 K", _block(text, 1))
    assert re.search(r"-T\*S_el\s*: -1\.06 kcal/mol \(2S\+1 = 6 at 298\.15 K", _block(text, 2))
    # 2 mEh apart: with the term the sextet is still 0.96 mEh above, so the
    # same rules still pick state 1.
    assert "would differ with electronic entropy" not in text
    assert "(Electronic entropy:" not in text


def test_a_winner_that_the_term_would_change_is_marked_and_kept(tmp_path, monkeypatch):
    # The sextet lies 0.52 mEh (0.33 kcal/mol) above, just outside the band;
    # -T*S_el moves it 1.04 mEh down, 0.52 mEh below the doublet.
    text = _run_report(tmp_path, monkeypatch, _SEQ_2_6, [-100.0, -99.99948], _DEVS)
    assert _preferred(text) == 1
    assert "would differ with electronic entropy: (2)" in _block(text, 1)
    assert "(Electronic entropy: with -T*S_el added, the same rules would pick state (2)" in text
    assert text.splitlines()[-2] == "(Preferred Index: 1)"


def test_a_bs_candidate_counts_its_low_spin_multiplicity(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 3}, {"index": 2, "m": 1, "BS": "1,1"}]
    text = _run_report(tmp_path, monkeypatch, seq, [-100.0, -100.001], {1: 0.01, 2: 1.0})
    assert re.search(r"-T\*S_el\s*: -0\.65 kcal/mol \(2S\+1 = 3", _block(text, 1))
    assert re.search(r"-T\*S_el\s*:  0\.00 kcal/mol \(2S\+1 = 1", _block(text, 2))


# --- imaginary modes in G mode --------------------------------------------------

def _freq_out(*freqs: float) -> str:
    rows = "\n".join(f"   {6 + n}:     {f:8.2f} cm**-1 ***imaginary mode***"
                     for n, f in enumerate(freqs))
    return f"VIBRATIONAL FREQUENCIES\n-----------------------\n{rows}\n   9:   120.00 cm**-1\n\n"


def test_g_mode_marks_a_state_with_an_imaginary_mode_and_hints_when_it_is_close(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 2}, {"index": 2, "m": 4}, {"index": 3, "m": 6}]
    energies = [-100.0, -99.9990, -99.9950]  # 0.63 and 3.1 kcal/mol above
    text = _run_report(tmp_path, monkeypatch, seq, energies, {1: 0.01, 2: 0.01, 3: 0.01},
                       outputs={"output.out": _freq_out(),
                                "output2.out": _freq_out(-35.0),
                                "output3.out": _freq_out(-80.0)},
                       OCCUPIER_compare="G")
    assert _preferred(text) == 1
    assert "imag. mode accepted: -35 cm-1" in _block(text, 2)
    assert "imag. mode accepted: -80 cm-1" in _block(text, 3)
    assert "imag. mode" not in _block(text, 1)
    hints = [ln for ln in text.splitlines() if ln.startswith("(Hint:")]
    assert len(hints) == 1, hints
    assert "state (2) has an imaginary mode (-35 cm-1) and lies 0.63 kcal/mol from the winner" in hints[0]
    # G already carries S(el): no -T*S_el column in G mode.
    assert "-T*S_el" not in text


def test_a_winner_with_an_imaginary_mode_is_hinted_against_its_close_rival(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 2}, {"index": 2, "m": 4}]
    text = _run_report(tmp_path, monkeypatch, seq, [-100.0, -99.9995], {1: 0.01, 2: 0.01},
                       outputs={"output.out": _freq_out(-20.0), "output2.out": _freq_out()},
                       OCCUPIER_compare="G")
    assert "(Hint: the winner (1) has an imaginary mode (-20 cm-1) and state (2) lies 0.31 kcal/mol" in text
