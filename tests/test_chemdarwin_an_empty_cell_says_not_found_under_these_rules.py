"""A run whose operators cannot reach a region reports those cells empty,
in the criterion's own words, with the counts that explain it.

RED ON THE BASE FOR THE REASON IT NAMES: the record the base writes has no
``archive`` section, no ``empty_cells``, no ``rejection_counts`` -- and
``RunConfig`` rejects ``mode=`` entirely (TypeError), so every test here
fails there. The control passes on both trees.

The setup is a run where the grid spans more chemistry than the shipped
operators can build: heavy-atom cells 0..7 on a seed set whose crossover
products (biphenyl, 12 atoms; quadriphenyl, 24) fall OUTSIDE the grid. The
record must then say, per empty cell, that the cell is
"not found under these rules and this budget", and it must carry the
proposal/rejection counts that make that statement readable as a fact about
the operator set and the budget -- not as a statement about chemistry:

* run-wide: ``operator_empty`` / ``invalid_product`` (the SMARTS found no
  match, or matched and produced nothing valid), ``duplicate`` (a proposal
  already known), ``off_grid`` (scored, but outside the map -- which is
  exactly what happened to the 12-atom biphenyl here), ``oracle_failed``;
* per cell: the proposals that DID have coordinates and were discarded
  there (``duplicate`` of cell 4's already-occupied niche is counted in
  cell 4), so cell 4 can show it was hammered at while cell 0 shows
  nothing was ever proposed in it.

Nothing in this file reads host state; qed is a pure-RDKit oracle.
"""

from __future__ import annotations

from delfin.chemdarwin.run import Run, RunConfig

SEEDS = ["CCO", "c1ccccc1", "CC(=O)O", "CCCO"]
MEANING = "not found under these rules and this budget"


def test_control_the_ga_record_exists_as_before():
    """Touches no archive name; passes on the base and the branch."""
    record = Run(RunConfig(seed=1, budget=5, oracle="qed",
                           seeds=SEEDS)).execute()
    assert record["best"]["smiles"]


def _small_grid_archive_run(seed=1):
    # 8 cells of one heavy atom: the seeds (3, 4, 6) fit, the crossover
    # products (12, 24) do not -> they are PROPOSED, scored even, and then
    # off-grid. Cells 0, 1, 2, 5, 7 can never fill from this seed set
    # because no molecule the operators build has 0, 1, 2, 5 or 7 heavy
    # atoms.
    return Run(RunConfig(seed=seed, budget=60, oracle="qed", seeds=SEEDS,
                         mode="archive", archive_bins=8)).execute()


def test_unreachable_cells_are_reported_empty_in_the_exact_words():
    record = _small_grid_archive_run()
    empties = record["archive"]["empty_cells"]
    empty_ids = {e["cell"] for e in empties}
    # 3 (CCO), 4 (the propanoids), 6 (benzene) fill; the rest of the 8
    # cannot: nothing reachable has 0, 1, 2, 5 or 7 heavy atoms.
    assert empty_ids == {0, 1, 2, 5, 7}
    for empty in empties:
        # The acceptance criterion's exact sentence, in every empty cell.
        assert empty["meaning"] == MEANING
    assert record["archive"]["empty_cell_meaning"] == MEANING
    assert record["occupancy"] == "3 / 8"


def test_the_off_grid_crossover_is_counted_as_a_proposed_and_rejected_call():
    record = _small_grid_archive_run()
    counts = record["rejection_counts"]
    # Biphenyl (12 heavy atoms) WAS proposed and scored -- and it is not in
    # any cell, because it is outside the grid. That must be in the counts,
    # or the empty cells would read as "never tried".
    assert counts.get("off_grid", 0) >= 1
    assert counts.get("scored", 0) >= 5
    # Proposal side: the record says how many draws and seeds were tried.
    assert record["proposal_counts"]["seeds_attempted"] == 4
    assert record["proposal_counts"]["breeding_draws"] >= 8
    # And the bookkeeping the record itself claims holds: every child drawn
    # either scored, fell off the grid, or its oracle refused it.
    assert record["bookkeeping"]["draws_balanced"] is True
    rc = counts
    assert rc.get("children", 0) == ((rc.get("scored", 0)
                                      - record["bookkeeping"]["seeds_scored"])
                                     + rc.get("off_grid", 0)
                                     + rc.get("oracle_failed", 0)), (
        "kept children do not reconcile with scored/off_grid/refused: "
        "the per-cell counts a reader trusts dropped a proposal")
    # Every class present is a class the module documents, and the record
    # carries that documentation so run.json is self-describing.
    assert set(counts) <= set(record["rejection_class_doc"])
    assert set(record["rejection_class_doc"]) <= set(counts)


def test_a_cell_that_was_hammered_at_shows_its_per_cell_proposal_counts():
    record = _small_grid_archive_run(seed=3)
    cell4 = next(c for c in record["archive"]["cells"] if c["cell"] == 4)
    # Cell 4 (three reachable molecules share it) was proposed at over and
    # over; every known duplicate fell into it and was counted there.
    assert cell4["binned_rejections"].get("duplicate", 0) > 0
    # Cell 0 was never proposed at all: zero evidence, not a missing key.
    cell0 = next(e for e in record["archive"]["empty_cells"]
                 if e["cell"] == 0)
    assert cell0["binned_rejections"] == {}


def test_the_map_records_what_displaced_what_and_by_how_much():
    record = _small_grid_archive_run(seed=2)
    history = record["archive"]["replacement_history"]
    replaces = [h for h in history if h["kind"] == "replace"]
    assert replaces, (
        "no cell ever saw a better candidate: the history would prove "
        "nothing -- cell 4 holds three reachable molecules, so a "
        "displacement must have happened")
    for event in replaces:
        assert event["winner"] != event["loser"]
        assert event["margin"] > 0
        assert event["margin"] == (event["winner_score"]
                                   - event["loser_score"])
    # The loser is not discarded: it is still readable in the cell.
    for event in replaces:
        cell = next(c for c in record["archive"]["cells"]
                    if c["cell"] == event["cell"])
        assert event["loser"] in [r["smiles"] for r in cell["runners"]]
