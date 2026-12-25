"""The niche archive holds one elite per cell, keeps what it beat, and says
when it was beaten -- the data half of the quality-diversity map.

RED ON THE BASE FOR THE REASON IT NAMES: ``delfin/chemdarwin/archive.py``
does not exist on origin/main, so every test here fails at import with
``ModuleNotFoundError: No module named 'delfin.chemdarwin.archive'``. The
control below (``test_control_the_registry_parser_still_builds``) names
nothing from the new module and passes on the base and the branch alike --
it shows that a failure above is the archive's absence, not the environment.

Each behaviour test names the input that would make it fail, so none can
pass vacuously:

* binning: a candidate at a heavy-atom count of 3 lands in cell 3 of a
  unit-width grid, not 2 or 4; off-grid values are refused by ``add``
  rather than silently dropped;
* elitism: a better newcomer displaces the incumbent and the displaced
  stays as a runner-up; a worse one never takes the cell, and a TIE never
  churns the incumbent (the mutant that flips ``<`` to ``<=`` dies here);
* history: the displacement event carries the loser's SMILES and the exact
  margin, in order;
* runners-up are kept, not discarded: the loser of the cell is readable
  from the cell afterwards;
* the same molecule re-observed is neither an event nor a runner-up;
* continuous coordinates sit beside the bin, and ``near_edge`` flags a
  value within 10 % of its bin width from a boundary -- on an axis where
  that is a question, which an integer-valued axis is not;
* a signed axis (logP) is gridded around zero, so a negative value has a
  cell instead of falling off the map;
* the constructor ships a usable grid: binning does not need the caller
  to have set the widths first.
"""

from __future__ import annotations

import pytest


def _archive_imports():
    """Import the archive INSIDE the test, not at module level.

    On origin/main ``delfin.chemdarwin.archive`` does not exist; a module
    level import would make the whole FILE fail to collect (pytest exit 4,
    no finished run, no verdict for the land gate). Raised inside each test
    it becomes a normal per-test failure: a finished run on the base, red
    for the reason the module docstring names, with the control below
    still passing there.
    """
    from delfin.chemdarwin.archive import (BINNED_REJECTION_CLASSES,
                                          NicheMap, descriptor_axes)
    return BINNED_REJECTION_CLASSES, NicheMap, descriptor_axes


from delfin.chemdarwin.types import Candidate  # noqa: E402


def test_control_the_registry_parser_still_builds():
    """Touches nothing from the archive; passes on the base too."""
    import argparse

    from delfin.chemdarwin.registry import OPERATORS

    assert isinstance(OPERATORS, dict)
    import delfin.cli_helpers as h
    assert isinstance(h._build_parser(), argparse.ArgumentParser)


def test_the_modules_all_listing_is_exactly_the_public_surface():
    """``__all__`` is the shipped public surface; dropping a name from it
    (mutant ``drop_constant_element`` at archive.py:61) must fail here.
    Reads ``__all__`` from the module itself: a dropped name (e.g. no
    ``"descriptor_axes"``) makes the sorted comparison fail."""
    import delfin.chemdarwin.archive as _archive_module
    assert sorted(_archive_module.__all__) == sorted(
        ["BINNED_REJECTION_CLASSES", "NicheMap", "descriptor_axes"])


def test_bin_counts_must_match_axes():
    """Mutant ``drop_raise`` at archive.py:140 (the bins/axes mismatch
    ``ValueError``) must fail here: three bin counts for two axes raise."""
    _, NicheMap, _ = _archive_imports()
    with pytest.raises(ValueError, match="bin counts for .* descriptor axes"):
        NicheMap(("heavy_atoms", "logp"), [4, 4, 4])


def test_a_map_without_axes_is_refused():
    """Mutant ``drop_raise`` at archive.py:134 (the empty-axes raise)
    must fail here: ``NicheMap((), ...)`` must raise, not build a map
    with no descriptor axes."""
    _, NicheMap, _ = _archive_imports()
    with pytest.raises(ValueError, match="at least one descriptor axis"):
        NicheMap((), 8)


def test_bin_counts_below_one_are_refused():
    """Mutants at archive.py:142-145 die here: ``drop_raise`` at 143
    removes the bins>=1 refusal (bins of 0 accepted); ``swap_operator``
    at 142 flips ``b < 1`` to ``b <= 1``, so bins=1 would be refused and
    the acceptance assert below fires; ``swap_operator`` at 144 flips
    ``max_runners < 0`` to ``<= 0`` so ``max_runners=0`` would raise,
    and ``drop_raise`` at 145 removes that refusal entirely."""
    _, NicheMap, _ = _archive_imports()
    with pytest.raises(ValueError, match="every bin count must be >= 1"):
        NicheMap(("heavy_atoms",), 0)
    with pytest.raises(ValueError, match="max_runners must be >= 0"):
        NicheMap(("heavy_atoms",), 8, max_runners=-1)
    # The acceptance half: each flipped mutant above would refuse these
    # valid maps, and the construction then fails with ValueError.
    m = NicheMap(("heavy_atoms",), 1, max_runners=0)
    assert m.bins == (1,)
    assert m.max_runners == 0
    assert NicheMap(("heavy_atoms",), 4, max_runners=2).max_runners == 2


def test_bin_widths_must_match_axes_and_be_positive():
    """Mutants at archive.py:180/182/183 die here: ``drop_raise`` at 180
    removes the widths/axes mismatch refusal; ``swap_operator`` at 182
    flips ``w <= 0`` to ``w < 0``, so a width of EXACTLY 0 would be
    accepted and the second assert fires; ``drop_raise`` at 183 removes
    the positive-width refusal entirely."""
    _, NicheMap, _ = _archive_imports()
    m = NicheMap(("heavy_atoms", "logp"), [4, 8])
    with pytest.raises(ValueError, match="bin widths for .* axes"):
        m.set_bin_widths([1.0])
    with pytest.raises(ValueError, match="every bin width must be > 0"):
        m.set_bin_widths([1.0, 0.0])


def test_grid_extent_boundaries_answer_no_cell():
    """Mutants ``swap_operator`` at archive.py:205 die here: flipping
    ``index < 0`` to ``index <= 0`` would name the origin cell
    "no cell", and flipping ``index >= bins[axis]`` to ``>`` would take a
    coordinate exactly at the grid extent into a nonexistent next cell
    instead of answering -1. Each assert names the input that makes the
    flipped branch answer differently."""
    _, NicheMap, _ = _archive_imports()
    m = NicheMap(("heavy_atoms",), 4)
    m.set_bin_widths([1.0])
    assert m.cell_of((0.0,)) == 0        # origin is cell 0, not "no cell"
    assert m.cell_of((-0.5,)) == -1      # below the origin: no cell
    assert m.cell_of((4.0,)) == -1       # exactly the extent: no cell
    assert m.cell_of((3.999,)) == 3      # inside the extent: cell 3


def test_default_widths_answers_the_shipped_table_per_axis():
    """Mutant ``drop_raise`` at archive.py:180 (the ``default_widths``
    body) must fail here: the shipped table answers per axis, and an
    unknown axis gets exactly 1.0, not 0 or a missing-axis KeyError."""
    _, NicheMap, _ = _archive_imports()
    assert NicheMap.default_widths(("heavy_atoms", "logp")) == [
                                 NicheMap._WIDTHS["heavy_atoms"],
                                 NicheMap._WIDTHS["logp"]]
    assert NicheMap.default_widths(("no_such_axis",)) == [1.0]


def _map(bins=8):
    _, NicheMap, _ = _archive_imports()
    m = NicheMap(("heavy_atoms",), bins)
    m.set_bin_widths(NicheMap.default_widths(m.axes))
    return m


def test_descriptor_axes_reads_the_shipped_descriptors():
    _, _, descriptor_axes = _archive_imports()
    assert descriptor_axes("CCO", ("heavy_atoms",)) == (3.0,)
    assert descriptor_axes("c1ccccc1", ("heavy_atoms",)) == (6.0,)
    # A bogus axis and a non-molecule both answer None, never a number.
    assert descriptor_axes("CCO", ("no_such_axis",)) is None
    assert descriptor_axes("not a molecule", ("heavy_atoms",)) is None


def test_a_candidate_lands_in_the_cell_of_its_coordinate():
    m = _map()
    assert m.cell_of((3.0,)) == 3
    assert m.cell_of((3.4,)) == 3      # floor, not ceil or round
    assert m.cell_of((3.999,)) == 3
    assert m.cell_of((6.0,)) == 6
    # Outside the grid's extent there is no cell: -1, and add refuses it.
    assert m.cell_of((99.0,)) == -1
    with pytest.raises(ValueError):
        m.add(Candidate("CCCCCCCCCCCCCC"), (99.0,), 1.0)


def test_the_better_candidate_wins_the_cell_and_the_loser_is_kept():
    m = _map()
    first = m.add(Candidate("CC(=O)O"), (4.0,), 0.43)
    assert first["kind"] == "first"
    second = m.add(Candidate("CCCO"), (4.0,), 0.46)
    assert second["kind"] == "replace"
    assert second["winner"] == "CCCO" and second["loser"] == "CC(=O)O"
    assert second["margin"] == pytest.approx(0.03)
    cells = m.cells()
    assert len(cells) == 1
    assert cells[0]["elite_smiles"] == "CCCO"
    # Runners-up are KEPT: what the elite beat is readable from the cell.
    assert [r["smiles"] for r in cells[0]["runners"]] == ["CC(=O)O"]
    # And the history says what displaced what, in order, with the margin.
    hist = m.replacement_history()
    assert [h["kind"] for h in hist] == ["first", "replace"]
    assert hist[1]["margin"] == pytest.approx(0.03)


def test_a_worse_candidate_never_takes_the_cell_and_a_tie_never_churns():
    m = _map()
    m.add(Candidate("BBB"), (1.0,), 0.5)
    worse = m.add(Candidate("CCC"), (1.0,), 0.4)
    assert worse is None, "a worse candidate displaced the elite"
    tie = m.add(Candidate("AAA"), (1.0,), 0.5)
    assert tie is None, "a tie churned the incumbent"
    cells = m.cells()
    assert cells[0]["elite_smiles"] == "BBB"
    # Both losers live on as runners of the same cell, best first.
    assert [r["smiles"] for r in cells[0]["runners"]] == ["AAA", "CCC"]


def test_a_third_loser_evicts_the_worst_runner_only():
    m = _map()
    m.max_runners = 2
    m.add(Candidate("EEE"), (1.0,), 0.9)     # elite
    m.add(Candidate("DDD"), (1.0,), 0.8)     # runner 1
    m.add(Candidate("CCC"), (1.0,), 0.7)     # runner 2
    m.add(Candidate("BBB"), (1.0,), 0.6)     # evicts nothing: sorted best
    # first, so BBB (worst) is dropped by the cap, not CCC.
    runners = [r["smiles"] for r in m.cells()[0]["runners"]]
    assert runners == ["DDD", "CCC"], (
        f"runner cap evicted the wrong entry: {runners}")


def test_the_same_molecule_re_observed_is_not_an_event():
    m = _map()
    m.add(Candidate("CCO"), (3.0,), 0.4)
    again = m.add(Candidate("CCO"), (3.0,), 0.4)
    assert again is None
    assert len(m.replacement_history()) == 1, (
        "re-observing the elite wrote a second history event")
    assert m.cells()[0]["runners"] == []


def test_the_record_states_occupancy_and_what_emptiness_means():
    m = _map(bins=5)
    m.add(Candidate("CCO"), (3.0,), 0.4)
    rec = m.record()
    assert rec["cells_defined"] == 5
    assert rec["cells_filled"] == 1
    assert rec["occupancy"] == "1 / 5"
    empties = rec["empty_cells"]
    assert [e["cell"] for e in empties] == [0, 1, 2, 4]
    for empty in empties:
        # The acceptance criterion's exact words, in the record itself.
        assert empty["meaning"] == (
            "not found under these rules and this budget")
        assert empty["empty"] is True


def test_binned_rejections_are_counted_per_cell_and_off_class_is_refused():
    binned_classes, _, _ = _archive_imports()
    m = _map(bins=5)
    m.note_binned((4.0,), "duplicate")
    m.note_binned((4.0,), "duplicate")
    m.note_binned((2.0,), "describable_unselected")
    assert m.binned_rejections(4) == {"duplicate": 2}
    assert m.binned_rejections(0) == {}   # zero, never a missing key
    with pytest.raises(ValueError):
        m.note_binned((4.0,), "operator_empty")   # not a binned class
    with pytest.raises(ValueError):
        m.note_binned(None, "duplicate")          # no coordinates, no cell
    assert set(binned_classes) == {"duplicate",
                                   "describable_unselected"}


def _signed_map(bins=8):
    """A map on logP: a shipped axis that is neither an integer nor
    positive, so both the centred grid and the edge flag apply to it.

    With the shipped width of 1.0 and eight bins the extent is -4 .. +4
    and bin k covers [-4 + k, -3 + k).
    """
    _, NicheMap, _ = _archive_imports()
    m = NicheMap(("logp",), bins)
    m.set_bin_widths(NicheMap.default_widths(m.axes))
    return m


def test_the_continuous_coordinate_sits_beside_the_bin_and_shows_the_edge():
    """The cell keeps the elite's float, and the edge flag answers from it.

    Measured on a continuous axis, because that is where the question has
    an answer: the mutant that drops the continuous coordinate from the
    cell fails on ``elite_coords``, and the mutant that returns a constant
    fails on one of the two ``elite_near_edge`` values -- one elite sits
    0.04 past a boundary (4 % of its bin width, inside the 10 % band), the
    other in the middle of its bin.
    """
    m = _signed_map(bins=8)
    m.add(Candidate("c1ccccc1"), (2.04,), 0.44)   # cell 6, just past 2.0
    m.add(Candidate("CCO"), (-1.5,), 0.4)         # cell 2, mid-bin
    inside, on_edge = m.cells()          # sorted by cell key: 2 then 6
    assert inside["elite_coords"] == [-1.5]    # the float, not just bin 2
    assert inside["elite_near_edge"] is False  # 0.5 of a width inside
    assert on_edge["elite_coords"] == [2.04]
    assert on_edge["elite_near_edge"] is True  # 0.04 past the boundary


def test_an_integer_axis_is_never_reported_near_the_edge():
    """Restoring the old behaviour must fail here.

    ``heavy_atoms`` is an int by construction (RDKit answers
    ``GetNumHeavyAtoms``) and its shipped bin width is one unit, so EVERY
    value a run can produce sits exactly on a boundary: the flag was true
    for every molecule ever archived on that axis and false only for the
    fractional count a test invented. A flag that is on for everything
    carries nothing, so the question is not answered for such an axis.

    The second half is the control: the flag is not simply off everywhere
    -- on a continuous axis the same map class still answers yes.
    """
    m = _map(bins=8)
    for count in (3.0, 4.0, 6.0, 7.0):
        assert m.near_edge((count,)) is False, f"heavy atoms {count}"
    assert _signed_map(bins=8).near_edge((2.04,)) is True


def test_a_signed_axis_is_gridded_around_zero_so_negative_values_have_cells():
    """A negative logP has a cell. It did not: the grid started at zero.

    ``Crippen.MolLogP`` is negative for most of what a polar push-pull
    system looks like, and with an origin fixed at zero every such
    candidate answered -1 (no cell) and was refused by ``add`` -- the map
    silently covered half of the axis it declared. The mutant that puts
    the origin back at zero fails on the first assertion.

    The last two lines are the control: an unsigned axis is unchanged, its
    grid still starts at zero, so this is about signed axes and not about
    the binning as a whole.
    """
    m = _signed_map(bins=8)              # extent -4 .. +4
    assert m.cell_of((-3.5,)) == 0
    assert m.cell_of((-0.5,)) == 3
    assert m.cell_of((0.0,)) == 4
    assert m.cell_of((3.5,)) == 7
    assert m.cell_of((-4.5,)) == -1      # beyond the extent: still no cell
    assert m.cell_of((4.0,)) == -1       # exactly the far edge: no cell
    assert _map(bins=8).cell_of((0.0,)) == 0
    assert _map(bins=8).cell_of((6.0,)) == 6


def test_the_grid_bins_straight_from_the_constructor():
    """A map that was never handed explicit widths still bins.

    ``NicheMap(axes, bins)`` left the widths unset, so the first
    ``cell_of`` raised ``TypeError: 'float' object is not subscriptable``
    unless the caller had called ``set_bin_widths`` first. The run does,
    and so did every test in this file (``_map`` calls it), which is why
    nothing said it was required: the constructor shipped a half-built
    object. The mutant that removes the widths from ``__init__`` raises
    that ``TypeError`` here.

    The tail is the control: an explicit call still overrides the default,
    so the fix did not freeze the grid.
    """
    _, NicheMap, _ = _archive_imports()
    m = NicheMap(("heavy_atoms",), 8)            # no set_bin_widths
    assert m.cell_of((6.0,)) == 6
    assert m.near_edge((6.0,)) is False
    m.set_bin_widths([2.0])
    assert m.cell_of((6.0,)) == 3
