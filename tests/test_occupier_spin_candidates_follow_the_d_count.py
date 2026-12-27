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
from delfin.occupier_dcount import dcount_candidates, dcount_sequence, spin_ladder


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
    assert [e["index"] for e in seq] == list(range(1, len(seq) + 1))
    assert len(_pairs(seq)) == len(seq)
    for e in seq:
        assert 0 <= e["from"] < e["index"]
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert nb == 1
            source = seq[e["from"] - 1]
            assert source["BS"] == "" and source["m"] == na + nb + 1
    assert seq[0]["from"] == 0
    assert len(result.origins) == len(seq)


def test_a_wrong_parity_falls_back_with_a_reason():
    result = dcount_candidates(d_parent=5, delta=0, metal="Fe", electrons_even=True)
    assert result.sequence is None
    assert "parity" in result.reason


def test_chromium_three_is_never_a_sextet():
    seq = dcount_sequence(d_parent=3, delta=0, metal="Cr", electrons_even=False)
    assert _pairs(seq) == {(2, ""), (4, "")}
    # one electron away: Cr(II) d4 quintet or Cr(III) with a ligand radical, at most m=5
    for delta in (-1, 1):
        seq = dcount_sequence(d_parent=3, delta=delta, metal="Cr")
        assert max(e["m"] for e in seq) <= 5


def test_iron_three_high_spin_sextet_is_offered():
    seq = dcount_sequence(d_parent=5, delta=0, metal="Fe", electrons_even=False)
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
    kept = dcount_candidates(d_parent=6, delta=0, metal="Ru", electrons_even=True)
    assert (5, "") in _pairs(kept.sequence)
    assert any("optional-4d5d-high-spin" in x for x in kept.origins[-1])
    pruned = dcount_candidates(d_parent=6, delta=0, metal="Ru", electrons_even=True, prune_heavy_high_spin=True)
    assert (5, "") not in _pairs(pruned.sequence)
    assert pruned.notes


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
        assert 0 <= e["from"] < e["index"]
        if e["BS"]:
            na, nb = (int(x) for x in e["BS"].split(","))
            assert seq[e["from"] - 1]["m"] == na + nb + 1


def test_a_doubly_reduced_d10_complex_gets_the_ligand_diradical_only_on_request():
    off = _pairs(dcount_sequence(d_parent=10, delta=-2, metal="Zn", electrons_even=True))
    on = _pairs(dcount_sequence(d_parent=10, delta=-2, metal="Zn", electrons_even=True, ligand_radical_pairs=True))
    assert off == {(1, "")}
    assert on == {(1, ""), (3, ""), (1, "1,1")}
