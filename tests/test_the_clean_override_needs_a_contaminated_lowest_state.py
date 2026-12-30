"""OCCUPIER's spin-purity rules act only on real spin contamination.

Two rules of the selection let a spin-cleaner state win over a lower one:

* the clean override pulls states within clean_override_window_h (2 mEh) of a
  single lowest state into the comparison, and the tie-break then ranks them by
  spin quality before energy;
* the spin-contamination override (dormant by default, window 0) replaces the
  pick by a cleaner state within spin_bias_energy_window_h.

Spin quality is the distance of <S2> from the value the determinant should
have: S(S+1) for a pure state (ORCA's printed deviation), and Ms(Ms+1) + N for a
broken-symmetry BS(M,N) determinant, so |deviation - N| (Noodleman 1981;
Yamaguchi). An archive audit (30.12.2026, 2584 OCCUPIER steps) found two misfires:

1. the clean override also fired when the lowest state was already clean, and a
   state up to 1.2 kcal/mol higher won on a <S2> difference of 0.006
   (Fe: quintet over triplet, deviations 0.010 vs 0.016); 18 steps;
2. the spin-contamination override measured BS states by the raw deviation, so
   a genuine open-shell singlet BS(1,1) (<S2> about 1) counted as contaminated
   and was replaced by the triplet 1 kcal/mol higher.

These tests run the LIVE selection on synthetic candidates; the deviations are
handed in through the module's reader. Everything outside the two conditions is
pinned byte for byte against reports written by the base commit 6a571ec0b (regenerated after main gained the spin-coupling report line)
(tests/fixtures/occupier_selection_pins/).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from delfin.reporting import occupier_reports

_PINS = (Path(__file__).parent / "fixtures" / "occupier_selection_pins"
         / "reports_base_6a571ec0b.json")


def _occupier_txt(tmp_path, monkeypatch, sequence, energies, devs, **cfg) -> str:
    monkeypatch.chdir(tmp_path)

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


def _winner_and_rule(text: str) -> tuple[int, str]:
    idx = int(re.search(r"\(Preferred Index: (\d+)\)", text).group(1))
    rule = re.search(r"^\(Decided by: (.*)\)$", text, re.MULTILINE).group(1)
    return idx, rule


# --- 1. a clean lowest state is kept --------------------------------------------
# Shapes of the archive misfires: the lowest state is within clean_quality_good
# (0.05) of its <S2> reference, a marginally cleaner state lies 1.1-1.9 mEh above.
_CLEAN_LOWEST = {
    # Fe: triplet dev 0.016 lowest, quintet dev 0.010 at +1.21 kcal/mol
    "pure triplet, quintet marginally cleaner": (
        [{"index": 1, "m": 3}, {"index": 2, "m": 5}],
        [-100.0, -99.99807], {1: 0.016, 2: 0.010}),
    # Fe: BS(4,1) with <S2> deviation 1.045 (q = 0.045), clean sextet at +1.14
    "BS(4,1) with deviation close to N": (
        [{"index": 1, "m": 4, "BS": "4,1"}, {"index": 2, "m": 6}],
        [-100.0, -99.99818], {1: 1.045, 2: 0.010}),
    # Ni: clean triplet dev 0.017 lowest, closed-shell RKS singlet at +1.09
    "clean triplet, RKS singlet above": (
        [{"index": 1, "m": 3}, {"index": 2, "m": 1}],
        [-100.0, -99.99826], {1: 0.017}),
}


@pytest.mark.parametrize("case", sorted(_CLEAN_LOWEST))
def test_a_clean_lowest_state_is_kept(tmp_path, monkeypatch, case):
    seq, energies, devs = _CLEAN_LOWEST[case]
    text = _occupier_txt(tmp_path, monkeypatch, seq, energies, devs)
    assert _winner_and_rule(text) == (1, "lowest energy")
    assert "clean override" not in text


def test_the_clean_threshold_is_the_one_the_control_sets(tmp_path, monkeypatch):
    # With clean_quality_good below the lowest state's quality, that state counts
    # as contaminated and the override acts as before.
    seq, energies, devs = _CLEAN_LOWEST["pure triplet, quintet marginally cleaner"]
    text = _occupier_txt(tmp_path, monkeypatch, seq, energies, devs,
                         clean_quality_good=0.012)
    idx, rule = _winner_and_rule(text)
    assert idx == 2
    assert rule.startswith("lowest energy -> clean override (+1 spin-cleaner states")


# --- 1. a contaminated lowest state still gets the old behaviour ------------------
_CONTAMINATED_LOWEST = {
    # doublet dev 0.20 lowest, clean quartet at +0.94 kcal/mol
    "contaminated_lowest_clean_quartet_pulled_in": 2,
    # just above clean_quality_good
    "slightly_contaminated_lowest_q006": 2,
    # only the improvement clause pulls the state in (0.90 -> 0.60)
    "contaminated_lowest_improvement_clause_only": 2,
    # BS(1,1) with <S2> 0.565 (q 0.435): the RKS singlet wins
    "contaminated_bs11_lowest_rks_pulled_in": 1,
    # pure triplet collapsed onto the BS(3,1) solution: the BS label wins
    "same_state_pure_lowest_bs31_pulled_in": 2,
    # the old 4 mEh window
    "old_defaults_window_4mEh": 2,
}


def _pins() -> dict:
    return {sc["name"]: sc for sc in json.loads(_PINS.read_text(encoding="utf-8"))}


def _run_pin(tmp_path, monkeypatch, sc) -> str:
    devs = {int(k): v for k, v in sc["dev"].items()}
    return _occupier_txt(tmp_path, monkeypatch, sc["seq"], sc["E"], devs, **sc["cfg"])


@pytest.mark.parametrize("name", sorted(_CONTAMINATED_LOWEST))
def test_a_contaminated_lowest_state_still_gets_the_cleaner_state(tmp_path, monkeypatch, name):
    text = _run_pin(tmp_path, monkeypatch, _pins()[name])
    idx, rule = _winner_and_rule(text)
    assert idx == _CONTAMINATED_LOWEST[name]
    assert rule.startswith("lowest energy -> clean override (+1 spin-cleaner states")


# --- 2. the spin-contamination override measures BS states against N --------------

def test_an_open_shell_singlet_bs11_is_not_treated_as_contaminated(tmp_path, monkeypatch):
    # Ni: BS(1,1) with <S2> 1.06 (ideal for the BS determinant: 1.0) lowest, the
    # triplet (dev 0.17) 0.94 kcal/mol above, spin_bias_energy_window_h set to the
    # old default 2 mEh.
    seq = [{"index": 1, "m": 1, "BS": "1,1"}, {"index": 2, "m": 3}]
    text = _occupier_txt(tmp_path, monkeypatch, seq, [-100.0, -99.9985], {1: 1.06, 2: 0.17},
                         spin_bias_energy_window_h=0.002)
    assert _winner_and_rule(text) == (1, "lowest energy")
    assert "spin-contamination override" not in text


def test_a_collapsed_bs_lowest_state_is_not_treated_as_contaminated(tmp_path, monkeypatch):
    # BS(1,1) that collapsed onto the closed-shell determinant (dev 0.02, spin-pure)
    # lowest, a contaminated triplet (dev 0.30) 1.13 kcal/mol above, spin window 2 mEh
    # and the clean override and clean bias off (their own collapsed-BS blind spot is
    # unchanged by this PR):
    # the spin override must not trade the pure state for the contaminated one.
    seq = [{"index": 1, "m": 1, "BS": "1,1"}, {"index": 2, "m": 3}]
    text = _occupier_txt(tmp_path, monkeypatch, seq, [-100.0, -99.9982], {1: 0.02, 2: 0.30},
                         clean_override_window_h=0.0, clean_bias_window_h=0.0,
                         spin_bias_energy_window_h=0.002)
    assert _winner_and_rule(text)[0] == 1
    assert "spin-contamination override" not in text


def test_a_bs11_exactly_at_the_clean_threshold_counts_as_clean(tmp_path, monkeypatch):
    # BS(1,1) with dev 1.05 has q = |1.05 - 1| = 0.05 up to float noise, the same
    # cleanliness as a pure state with dev 0.05, which counts as clean.
    seq = [{"index": 1, "m": 1, "BS": "1,1"}, {"index": 2, "m": 3}]
    text = _occupier_txt(tmp_path, monkeypatch, seq, [-100.0, -99.9985], {1: 1.05, 2: 0.0},
                         clean_quality_good=0.05)
    assert _winner_and_rule(text) == (1, "lowest energy")


@pytest.mark.parametrize("name, winner", [
    ("spin_override_contaminated_bs_window_set", 2),  # BS(1,1) with <S2> 1.60 (q 0.60)
    ("spin_override_pure_pick_window_set", 2),        # pure doublet dev 0.30
])
def test_real_contamination_is_still_replaced_when_the_window_is_set(tmp_path, monkeypatch,
                                                                     name, winner):
    text = _run_pin(tmp_path, monkeypatch, _pins()[name])
    idx, rule = _winner_and_rule(text)
    assert idx == winner
    assert rule.startswith("lowest energy -> spin-contamination override (within 0.003 Eh)")


# --- everything else: byte-identical to the base commit ---------------------------

@pytest.mark.parametrize("name", sorted(_pins()))
def test_every_other_report_is_byte_identical_to_the_base_commit(tmp_path, monkeypatch, name):
    sc = _pins()[name]
    text = _run_pin(tmp_path, monkeypatch, sc)
    assert text[text.index("Charge:"):] == sc["report_from_charge_line"]
