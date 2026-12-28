"""OCCUPIER.txt says why a configuration won, in numbers a reader can check.

OCCUPIER compares the candidate configurations by energy and treats every
state within the tie band (occupier_epsilon, 0.5 mEh) of the lowest as tied;
spin purity then decides among them, and a clean override can pull in a
spin-cleaner state up to 2 mEh above. With three printed decimals of a Hartree
none of that could be read off the report: two states 0.3 mEh apart printed
the same number, and nothing said which rule had picked the winner.

These tests run the LIVE selection (generate_summary_report_OCCUPIER) on
synthetic candidates. The <S**2> deviations normally come from the ORCA
outputs; here they are handed in through the module's reader.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin.common.control_validator import (
    control_value_notes,
    resolve_occupier_selection,
)
from delfin.copy_helpers import extract_preferred_spin
from delfin.reporting import occupier_reports
from delfin.reporting.delfin_collector import parse_occupier_folder


def _run_report(tmp_path, monkeypatch, sequence, energies, devs, **cfg) -> str:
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


def _decided(text: str) -> str:
    match = re.search(r"^\(Decided by: (.*)\)$", text, re.MULTILINE)
    assert match, "OCCUPIER.txt has no 'Decided by' line"
    return match.group(1)


def _preferred(text: str) -> int:
    return int(re.search(r"\(Preferred Index: (\d+)\)", text).group(1))


def _energy_line(text: str, idx: int) -> str:
    return next(ln for ln in text.splitlines()
                if ln.startswith(f"FINAL SINGLE POINT ENERGY ({idx})"))


# Two states 0.3 mEh apart: the broken-symmetry one is lower, the pure one
# is clean. Both sit in the 0.5 mEh tie band.
_TIE_SEQ = [{"index": 1, "m": 1}, {"index": 2, "m": 1, "BS": "1,1"}]
_TIE_E = [-100.0, -100.0003]
_TIE_DEV = {1: None, 2: 0.9}


def test_energies_carry_six_decimals_and_the_gap_to_the_lowest(tmp_path, monkeypatch):
    text = _run_report(tmp_path, monkeypatch, _TIE_SEQ, _TIE_E, _TIE_DEV)
    line1, line2 = _energy_line(text, 1), _energy_line(text, 2)
    assert "-100.000000 (H)" in line1
    assert "-100.000300 (H)" in line2
    # 0.3 mEh = 0.19 kcal/mol; the lowest state is the zero.
    assert "dE =  0.19 kcal/mol" in line1
    assert "dE =  0.00 kcal/mol" in line2
    # The marker stays the last thing on the line: the override rewrite and
    # the collector look for it there.
    assert line1.endswith("<-- PREFERRED VALUE")


def test_a_single_lowest_state_is_decided_by_its_energy(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 1}, {"index": 2, "m": 3}]
    text = _run_report(tmp_path, monkeypatch, seq, [-100.0, -99.99], {1: None, 2: 0.01})
    assert _preferred(text) == 1
    assert _decided(text) == "lowest energy"


def test_a_tie_band_names_the_band_and_the_purity_rule(tmp_path, monkeypatch):
    text = _run_report(tmp_path, monkeypatch, _TIE_SEQ, _TIE_E, _TIE_DEV)
    assert _preferred(text) == 1
    decided = _decided(text)
    assert decided.startswith("tie band (2 states within 0.0005 Eh of the lowest)")
    assert "pure before BS" in decided
    assert decided.endswith("the winner lies 0.19 kcal/mol above the lowest state")


def test_a_clean_override_is_named(tmp_path, monkeypatch):
    # The lowest doublet is spin-contaminated; a clean quartet lies 1.5 mEh
    # above: outside the tie band, inside the 2 mEh clean-override window.
    seq = [{"index": 1, "m": 2}, {"index": 2, "m": 4}]
    text = _run_report(tmp_path, monkeypatch, seq, [-100.0, -99.9985], {1: 0.20, 2: 0.01},
                       clean_override_window_h=0.002)
    assert _preferred(text) == 2
    decided = _decided(text)
    assert decided.startswith("lowest energy -> clean override (+1 spin-cleaner states")
    assert "smaller <S2> deviation" in decided
    assert "0.94 kcal/mol above the lowest state" in decided


def test_an_unknown_selection_word_still_truncates_and_says_so(tmp_path, monkeypatch):
    warned = []
    monkeypatch.setattr(occupier_reports.logger, "warning",
                        lambda msg, *args: warned.append(msg % args))
    text = _run_report(tmp_path, monkeypatch, _TIE_SEQ, _TIE_E, _TIE_DEV,
                       occupier_selection="tolerence")
    assert "(Selection: truncation" in text
    assert any("tolerence is not a known mode" in w for w in warned)
    assert resolve_occupier_selection("tolerence") == ("truncation", False)
    assert any("tolerence is not a known mode" in n
               for n in control_value_notes({"occupier_selection": "tolerence"}))


@pytest.mark.parametrize("word", ["tolerance", "tolerance|truncation|rounding", "truncation",
                                  "rounding", "Toleranz", ""])
def test_a_known_selection_word_gets_no_note(word):
    assert not any("occupier_selection" in n
                   for n in control_value_notes({"occupier_selection": word}))


def test_the_collector_reads_the_new_report(tmp_path, monkeypatch):
    _run_report(tmp_path, monkeypatch, _TIE_SEQ, _TIE_E, _TIE_DEV)
    data = parse_occupier_folder(tmp_path)
    assert data["preferred_index"] == 1
    assert data["lowest_energy_hartree"] == -100.0
    by_idx = {e["index"]: e for e in data["entries"]}
    assert by_idx[2]["energy_hartree"] == -100.0003
    assert by_idx[2]["dE_kcal_mol"] == 0.0
    assert by_idx[1]["dE_kcal_mol"] == pytest.approx(0.0003 * 627.5094740630558, abs=1e-4)
    assert by_idx[1]["preferred"] and not by_idx[2]["preferred"]
    assert by_idx[2]["BS"] == "1,1"
    assert data["decided_by"].startswith("tie band")


def test_the_spin_and_override_readers_keep_working(tmp_path, monkeypatch):
    from delfin.cli import _OCC_REWRITE_OK, _rewrite_occupier_preferred_index

    text = _run_report(tmp_path, monkeypatch, _TIE_SEQ, _TIE_E, _TIE_DEV)
    # copy_helpers.read_occupier_file reads these two lines from the end.
    tail = text.rstrip("\n").splitlines()[-2:]
    assert tail == ["(Preferred Index: 1)", "(Electron number: is_even)"]
    assert extract_preferred_spin(tmp_path) == (1, None)

    occ = tmp_path / "OCCUPIER.txt"
    assert _rewrite_occupier_preferred_index(occ, 2, "initial", "test") == _OCC_REWRITE_OK
    rewritten = occ.read_text(encoding="utf-8")
    assert _energy_line(rewritten, 2).endswith("dE =  0.00 kcal/mol <-- OVERRIDE")
    assert _energy_line(rewritten, 1).endswith("<-- was PREFERRED (pre-override)")
    assert extract_preferred_spin(tmp_path) == (1, "1,1")


# --- edge cases, formerly run against the dead OccupierSelector copy --------

def test_no_energy_at_all_names_no_winner(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 3}, {"index": 2, "m": 5}]
    text = _run_report(tmp_path, monkeypatch, seq, [None, None], {})
    assert "No configuration produced a comparable energy" in text
    assert "Preferred Index" not in text


def test_an_empty_sequence_names_no_winner(tmp_path, monkeypatch):
    text = _run_report(tmp_path, monkeypatch, [], [], {})
    assert "Preferred Index" not in text


def test_dev_max_filters_out_a_contaminated_candidate(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 3}, {"index": 2, "m": 5, "BS": "2,1"}]
    text = _run_report(tmp_path, monkeypatch, seq, [-10.5, -10.0], {1: 0.01, 2: 2.0},
                       dev_max=1.0)
    assert _preferred(text) == 1


def test_dev_max_is_named_when_it_removes_the_lowest(tmp_path, monkeypatch):
    seq = [{"index": 1, "m": 3}, {"index": 2, "m": 5, "BS": "2,1"}]
    text = _run_report(tmp_path, monkeypatch, seq, [-10.0, -10.5], {1: 0.01, 2: 2.0},
                       dev_max=1.0)
    assert _preferred(text) == 1
    assert "dev_max=1 left 1 of 2 states" in _decided(text)


def test_the_dead_selection_copies_are_gone():
    assert not hasattr(occupier_reports, "generate_summary_report_OCCUPIER_safe")
    root = Path(occupier_reports.__file__).resolve().parent
    assert not (root / "occupier_selection.py").exists()
