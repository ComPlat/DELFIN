"""OCCUPIER spin candidates derived from the d count are states ORCA can run and the metal can form.

The derived list (delfin/occupier_dcount.py) is not wired into OCCUPIER yet;
these tests pin its chemistry: the spin ladder per d count, metal- and
ligand-centred redox candidates, BrokenSym only between a metal and a ligand
radical, and the fallback (None) for anything it cannot decide.  Every
sequence must pass the same ORCA convention check the CONTROL hints use.
"""

from __future__ import annotations

import pytest

from delfin.config import occupier_sequence_problems
from delfin.occupier_dcount import (
    candidate_index,
    dcount_candidates,
    dcount_sequence,
    is_dcount_sequence,
    parse_oxidation_state,
    plausible_oxidation_state,
    spin_ladder,
)


def _problems(seq, electrons_even):
    key = "even_seq" if electrons_even else "odd_seq"
    return occupier_sequence_problems({key: seq})


def _pairs(seq):
    return {(e["m"], e["BS"]) for e in seq}


@pytest.mark.parametrize(
    "d, ladder",
    [(0, [1]), (1, [2]), (2, [1, 3]), (3, [2, 4]), (4, [1, 3, 5]), (5, [2, 4, 6]),
     (6, [1, 3, 5]), (7, [2, 4]), (8, [1, 3]), (9, [2]), (10, [1])],
)
def test_the_spin_ladder_runs_from_low_to_high_spin(d, ladder):
    assert spin_ladder(d) == ladder


@pytest.mark.parametrize("metal", ["Fe", "Ru", "Pt"])
@pytest.mark.parametrize("d", range(11))
@pytest.mark.parametrize("delta", [-3, -2, -1, 0, 1, 2, 3])
def test_every_derived_sequence_passes_the_orca_convention_check(metal, d, delta):
    electrons_even = (d + delta) % 2 == 0
    result = dcount_candidates(d_parent=d, delta=delta, metal=metal, electrons_even=electrons_even)
    if result.sequence is None:
        assert result.reason
        return
    seq = result.sequence
    assert _problems(seq, electrons_even) == []
    assert [e["index"] for e in seq] == [candidate_index(e["m"], e["BS"]) for e in seq]
    by_index = {e["index"]: e for e in seq}
    assert len(_pairs(seq)) == len(seq)
    for e in seq:
        assert e["from"] == 0 or e["from"] in {x["index"] for x in seq[:seq.index(e)]}
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert nb in (1, 2, 3)  # NB = number of ligand radicals (three since 29.12.2026)
            source = by_index[e["from"]]
            assert source["BS"] == "" and source["m"] == na + nb + 1
    assert seq[0]["from"] == 0
    assert len(result.origins) == len(seq)


def test_a_wrong_parity_falls_back_with_a_reason():
    result = dcount_candidates(d_parent=5, delta=0, metal="Fe", electrons_even=True)
    assert result.sequence is None
    assert "parity" in result.reason


def test_chromium_three_alone_is_never_a_sextet():
    seq = dcount_sequence(d_parent=3, delta=0, metal="Cr", electrons_even=False, parent_ligand_radical=False)
    assert _pairs(seq) == {(2, ""), (4, "")}
    # with the parent ligand radical (default) a sextet appears only as Cr(II) d4 + ligand radical
    full = dcount_candidates(d_parent=3, delta=0, metal="Cr", electrons_even=False)
    sextet = [o for e, o in zip(full.sequence, full.origins) if (e["m"], e["BS"]) == (6, "")]
    assert sextet and all(x.startswith("parent-ligand-radical-ferro:d4") for x in sextet[0])
    # one electron away: Cr(II) d4 quintet or Cr(III) with a ligand radical, at most m=5
    for delta in (-1, 1):
        seq = dcount_sequence(d_parent=3, delta=delta, metal="Cr")
        assert max(e["m"] for e in seq) <= 5


def test_iron_three_high_spin_sextet_is_offered():
    seq = dcount_sequence(d_parent=5, delta=0, metal="Fe", electrons_even=False, parent_ligand_radical=False)
    assert (6, "") in _pairs(seq)
    assert not any(e["BS"] for e in seq)


def test_cobalt_three_reduction_includes_the_high_spin_cobalt_two_quartet():
    result = dcount_candidates(d_parent=6, delta=-1, metal="Co", electrons_even=False)
    quartet = [o for e, o in zip(result.sequence, result.origins) if (e["m"], e["BS"]) == (4, "")]
    assert quartet and "metal:d7:m4" in quartet[0]
    assert (2, "") in _pairs(result.sequence)


def test_copper_one_oxidation_gives_the_copper_two_doublet_and_the_ligand_radical():
    result = dcount_candidates(d_parent=10, delta=1, metal="Cu", electrons_even=False)
    assert _pairs(result.sequence) == {(2, "")}
    origins = result.origins[0]
    assert "metal:d9:m2" in origins
    assert "ligand-radical-ferro:d10:m1" in origins


def test_a_catecholate_oxidation_offers_the_iron_semiquinonate_states():
    result = dcount_candidates(d_parent=5, delta=1, metal="Fe", electrons_even=True)
    pairs = _pairs(result.sequence)
    assert {(5, "5,1"), (7, ""), (3, "3,1"), (1, "1,1")} <= pairs
    assert {(1, ""), (3, ""), (5, "")} <= pairs
    two = dcount_candidates(d_parent=5, delta=2, metal="Fe", electrons_even=False)
    quinone = [o for o in two.origins if any(x.startswith("ligand-closed-shell:d5") for x in o)]
    assert quinone


def test_a_closed_shell_metal_cannot_be_oxidised_at_the_metal():
    result = dcount_candidates(d_parent=0, delta=1, metal="Ti", electrons_even=False)
    assert _pairs(result.sequence) == {(2, "")}
    assert any("impossible" in n for n in result.notes)


def test_multinuclear_and_unknown_d_counts_fall_back():
    assert dcount_sequence(d_parent=5, delta=0, metal="Fe", n_metals=2) is None
    assert dcount_sequence(d_parent=None, delta=1, metal="Fe") is None
    assert dcount_sequence(d_parent=2, delta=0, metal="Sn") is None


def test_heavy_metal_high_spin_is_labelled_and_dropped_only_on_request():
    kept = dcount_candidates(d_parent=6, delta=0, metal="Ru", electrons_even=True, parent_ligand_radical=False)
    assert (5, "") in _pairs(kept.sequence)
    assert any("optional-4d5d-high-spin" in x for x in kept.origins[-1])
    pruned = dcount_candidates(d_parent=6, delta=0, metal="Ru", electrons_even=True, prune_heavy_high_spin=True,
                                parent_ligand_radical=False)
    assert (5, "") not in _pairs(pruned.sequence)
    assert pruned.notes


def test_the_heavy_metal_prune_note_does_not_call_a_kept_multiplicity_dropped():
    # With the parent ligand radical (default) Ru(II) d6 keeps m = 5 through
    # Ru(III) d5 / Ru(I) d7 plus a ferro ligand radical; only the d6 metal's own
    # high-spin state goes, and the note must say that, not "m=5 dropped".
    pruned = dcount_candidates(d_parent=6, delta=0, metal="Ru", electrons_even=True, prune_heavy_high_spin=True)
    pairs = _pairs(pruned.sequence)
    assert (5, "") in pairs
    note = [n for n in pruned.notes if "d6" in n]
    assert note and "metal itself (m=5)" in note[0]
    for m, _bs in pairs:
        assert not any(f"m={m} dropped" in n for n in pruned.notes), pruned.notes


@pytest.mark.parametrize("d", range(11))
@pytest.mark.parametrize("delta", [-3, -2, 2, 3])
def test_ligand_radical_pairs_also_pass_the_orca_convention_check(d, delta):
    electrons_even = (d + delta) % 2 == 0
    seq = dcount_sequence(d_parent=d, delta=delta, metal="Ni", electrons_even=electrons_even,
                          ligand_radical_pairs=True)
    if seq is None:
        return
    assert _problems(seq, electrons_even) == []
    for e in seq:
        assert e["from"] == 0 or e["from"] in {x["index"] for x in seq[:seq.index(e)]}
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert {x["index"]: x for x in seq}[e["from"]]["m"] == na + nb + 1


def test_a_doubly_reduced_d10_complex_also_gets_the_ligand_diradical():
    off = _pairs(dcount_sequence(d_parent=10, delta=-2, metal="Zn", electrons_even=True, ligand_radical_pairs=False))
    on = _pairs(dcount_sequence(d_parent=10, delta=-2, metal="Zn", electrons_even=True, ligand_radical_pairs=True))
    assert off == {(1, "")}
    assert on == {(1, ""), (3, ""), (1, "1,1")}


def test_a_candidate_index_names_its_spin_configuration():
    assert candidate_index(5) == 105
    assert candidate_index(5, "5,1") == 1051
    assert candidate_index(3, "4,2") == 1042
    seq = dcount_sequence(d_parent=5, delta=1, metal="Fe", electrons_even=True)
    assert is_dcount_sequence(seq)
    assert {e["index"] for e in seq} >= {101, 103, 105, 107, 1011, 1031, 1051}
    assert not is_dcount_sequence([{"index": 1, "m": 1, "BS": ""}, {"index": 4, "m": 3, "BS": ""}])
    assert not is_dcount_sequence([])


def test_a_new_candidate_does_not_move_the_others():
    without = {(e["m"], e["BS"]): e["index"] for e in dcount_sequence(
        d_parent=6, delta=-2, metal="Fe", electrons_even=True, ligand_radical_pairs=False)}
    with_pairs = {(e["m"], e["BS"]): e["index"] for e in dcount_sequence(
        d_parent=6, delta=-2, metal="Fe", electrons_even=True)}
    assert set(without.items()) <= set(with_pairs.items())


@pytest.mark.parametrize("text, value", [("+3", 3), ("3", 3), ("III", 3), ("0", 0), ("", None), ("viii", 8)])
def test_an_oxidation_state_is_read_as_written(text, value):
    assert parse_oxidation_state(text) == value


@pytest.mark.parametrize("text", ["-1", "+9", "three", "3.5"])
def test_an_oxidation_state_out_of_range_is_refused(text):
    with pytest.raises(ValueError):
        parse_oxidation_state(text)


def test_the_plausibility_window_refuses_iron_seven_and_cobalt_six():
    assert plausible_oxidation_state("Fe", 3) and plausible_oxidation_state("Fe", 2)
    assert not plausible_oxidation_state("Fe", 7) and not plausible_oxidation_state("Fe", 6)
    assert not plausible_oxidation_state("Co", 6) and not plausible_oxidation_state("Co", 5)
    assert plausible_oxidation_state("Os", 8) and not plausible_oxidation_state("Sn", 2)


@pytest.mark.parametrize("d, delta", [(5, -1), (5, 1), (6, -2), (8, 0), (3, 2)])
def test_an_index_names_its_configuration_back(d, delta):
    from delfin.occupier_dcount import configuration_of_index
    for e in dcount_sequence(d_parent=d, delta=delta, metal="Fe", electrons_even=None) or []:
        assert configuration_of_index(e["index"]) == (e["m"], e["BS"])
    assert configuration_of_index(7) is None and configuration_of_index(1015) is None
