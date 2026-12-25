"""The map and its descriptors report what they measured.

Findings of an independent review of this branch, each reproduced before
the fix: a conformer that never converged still contributed its energy and
its twist; an unmeasurable junction was dropped before the maximum, so the
reported backbone twist could be the SMALLER of two junctions; the loss
history named the rejected candidate as the winner; a duplicate draw threw
away the evidence of the novel siblings beside it; a measured seed outside
the grid was reported as not scored; an unknown axis name and a negative
seed ran instead of refusing; and the reported pi path was not the
lexicographically smallest one the evidence contract promises.
"""
from __future__ import annotations

import pytest

from delfin.chemdarwin import descriptors as D
from delfin.chemdarwin import run as run_mod
from delfin.chemdarwin.archive import NicheMap
from delfin.chemdarwin.run import Run, RunConfig
from delfin.chemdarwin.types import Candidate, OperatorOutcome

TERPHENYL = "CN(C)c1ccc(-c2ccc(-c3ccc(C#N)cc3)cc2)cc1"


# ---------------------------------------------------------------------------
# the conformer ensemble
# ---------------------------------------------------------------------------

def test_a_conformer_that_never_converged_is_not_a_measurement(monkeypatch):
    """Minimize's status is the difference between a minimum and a stop."""
    pytest.importorskip("rdkit", reason="the ensemble is RDKit's")
    monkeypatch.setattr(D, "_MAX_ITERS", 1)
    result = D.backbone_twist(TERPHENYL, seed=7)
    assert result.value is None, (
        "a force field that ran out of iterations is not a minimum")
    assert "converged" in result.reason
    rows = result.evidence["conformer_twists_deg"]
    assert rows and not any(row["converged"] for row in rows)


def test_control_the_same_molecule_measures_when_the_field_may_converge():
    """Control: with the shipped iteration budget this molecule measures."""
    pytest.importorskip("rdkit", reason="the ensemble is RDKit's")
    result = D.backbone_twist(TERPHENYL, seed=7)
    assert result.value is not None and result.reason == ""
    rows = result.evidence["conformer_twists_deg"]
    assert all(row["converged"] for row in rows)


def test_an_unmeasurable_junction_does_not_shrink_the_reported_twist(
        monkeypatch):
    """The twist is the LARGEST departure, so a dropped junction lies.

    One junction answers 10 degrees and the other cannot be measured. The
    maximum over what remains is 10 degrees, which is a number about one
    junction presented as the backbone's twist -- while the evidence lists
    both junctions. The run must refuse instead.
    """
    pytest.importorskip("rdkit", reason="the geometry is RDKit's")
    seen = {"n": 0}

    def one_defined(conf, i0, i1, i2, i3):
        seen["n"] += 1
        return None if seen["n"] % 2 else 10.0

    monkeypatch.setattr(D, "_dihedral_degrees", one_defined)
    result = D.backbone_twist(TERPHENYL, seed=7)
    assert result.value is None, (
        f"reported {result.value} degrees from one junction while the "
        f"other was unmeasurable")
    assert "defined" in result.reason


def test_an_unconverged_row_does_not_define_the_energy_window():
    """Pure arithmetic: the window is taken over converged rows only."""
    rows = [
        {"conformer": 0, "energy_kcal": -50.0, "converged": False,
         "departure_deg": 5.0},
        {"conformer": 1, "energy_kcal": 0.0, "converged": True,
         "departure_deg": 40.0},
        {"conformer": 2, "energy_kcal": 0.5, "converged": True,
         "departure_deg": 42.0},
    ]
    kept = D._conformers_within_window(rows)
    assert [row["conformer"] for row in kept] == [1, 2], (
        "the unconverged row was kept, or its energy pushed the converged "
        "conformers out of the window")


def test_control_rows_that_say_nothing_about_convergence_are_kept():
    """Control: the rule is proven on fabricated rows, which stay valid."""
    rows = [{"conformer": 0, "energy_kcal": 0.0, "departure_deg": 10.0},
            {"conformer": 1, "energy_kcal": 9.0, "departure_deg": 20.0}]
    kept = D._conformers_within_window(rows, window=1.0)
    assert [row["conformer"] for row in kept] == [0]


# ---------------------------------------------------------------------------
# the path the evidence promises
# ---------------------------------------------------------------------------

def test_the_reported_path_is_the_lexicographically_smallest_one():
    """Two equal-length paths: the contract names the smaller sequence."""
    adj = {0: {1, 3}, 1: {0, 4}, 4: {1, 5}, 3: {0, 2}, 2: {3, 5},
           5: {4, 2}}
    assert D._shortest_path(adj, 0, 5) == [0, 1, 4, 5], (
        "walking back from the destination minimises the indices in "
        "reverse order, which is a different path")


def test_control_a_single_path_is_unchanged_and_a_broken_one_is_empty():
    """Control: the ordinary cases answer as before."""
    line = {0: {1}, 1: {0, 2}, 2: {1}}
    assert D._shortest_path(line, 0, 2) == [0, 1, 2]
    assert D._shortest_path({0: set(), 1: set()}, 0, 1) == []


# ---------------------------------------------------------------------------
# the archive's account of itself
# ---------------------------------------------------------------------------

def test_the_loss_history_names_the_molecule_that_kept_the_cell():
    """A rejected candidate is the loser of its event, not its winner."""
    grid = NicheMap(("heavy_atoms",), 8)
    grid.add(Candidate("CCO"), (3.0,), 0.8)
    assert grid.add(Candidate("CCN"), (3.0,), 0.4) is None
    lost = [event for event in grid.replacement_history()
            if event["kind"] == "lost"]
    assert len(lost) == 1
    assert lost[0]["winner"] == "CCO" and lost[0]["loser"] == "CCN"
    assert lost[0]["margin"] == pytest.approx(0.4), (
        "the margin was negative because winner and loser were swapped")


class _OneKnownOneNovel:
    """An operator that proposes a molecule already seen beside a new one."""

    arity = 1
    name = "test:one_known_one_novel"

    def apply(self, parents, rng):
        return OperatorOutcome(
            candidates=(Candidate("CCO", provenance=("seed",)),
                        Candidate("CCCCCO", provenance=("seed",))),
            raw=2)


class _FirstChoice:
    """An RNG that always takes the first option (the known molecule)."""

    def randrange(self, n):
        return 0

    def random(self):
        return 0.0

    def choice(self, seq):
        return list(seq)[0]

    def sample(self, population, k):
        return list(population)[:k]

    def shuffle(self, seq):
        return None


def test_a_duplicate_pick_keeps_the_evidence_of_its_novel_siblings(
        monkeypatch):
    """The siblings fell in THEIR cells whether or not the pick was new."""
    pytest.importorskip("rdkit", reason="the axes are RDKit descriptors")
    run = Run(RunConfig(seed=1, budget=4, oracle="qed", seeds=["CCO"],
                        mode="archive", archive_bins=32))
    run.population = [(Candidate("CCO", provenance=("seed",)), 0.4)]
    run.operator_names = ["test:one_known_one_novel"]
    monkeypatch.setattr(run_mod, "get_operator",
                        lambda name: _OneKnownOneNovel())
    run.rng = _FirstChoice()
    children, _proposed, _parents, _bred = run._breed()

    assert not children, "the draw was meant to pick the known molecule"
    sibling_cell = run.archive.cell_of((6.0,))
    assert sibling_cell >= 0
    rejections = run.archive.binned_rejections(sibling_cell)
    assert rejections.get("describable_unselected", 0) >= 1, (
        "a duplicate pick returned before counting the novel sibling, so "
        "the sibling's cell held no record of being reached")


def test_a_measured_seed_outside_the_grid_still_counts_as_scored():
    """seeds_scored counts seeds that MEASURED, not seeds that placed."""
    pytest.importorskip("rdkit", reason="the axes are RDKit descriptors")
    record = Run(RunConfig(seed=1, budget=1, oracle="qed", seeds=["CCO"],
                           mode="archive", archive_bins=2)).execute()
    assert record["rejection_counts"].get("off_grid") == 1, (
        "the seed was meant to measure and fall outside the grid")
    assert record["bookkeeping"]["seeds_scored"] == 1


def test_control_a_seed_inside_the_grid_counts_once():
    """Control: the ordinary case is unchanged."""
    pytest.importorskip("rdkit", reason="the axes are RDKit descriptors")
    record = Run(RunConfig(seed=1, budget=1, oracle="qed", seeds=["CCO"],
                           mode="archive", archive_bins=32)).execute()
    assert record["bookkeeping"]["seeds_scored"] == 1
    assert record["rejection_counts"].get("off_grid", 0) == 0


# ---------------------------------------------------------------------------
# what a run refuses before it spends anything
# ---------------------------------------------------------------------------

def test_an_unknown_axis_is_refused_instead_of_mapping_nothing():
    """A typo used to run and report an empty map as a measured result."""
    with pytest.raises(ValueError) as exc:
        RunConfig(seed=1, budget=2, oracle="qed", seeds=["CCO"],
                  mode="archive", archive_axes=["heavy_atom"])
    assert "heavy_atom" in str(exc.value)
    assert "heavy_atoms" in str(exc.value), "the message names the axes"


def test_a_negative_seed_is_refused_because_rdkit_reads_it_as_random():
    """The same-input-same-seed guarantee has a precondition."""
    with pytest.raises(ValueError) as exc:
        RunConfig(seed=-1, budget=2, oracle="qed", seeds=["CCO"])
    assert "negative" in str(exc.value)


def test_control_the_shipped_axes_and_seeds_are_accepted():
    """Control: every supported axis still builds a config."""
    from delfin.chemdarwin.archive import SUPPORTED_AXES
    for axis in SUPPORTED_AXES:
        config = RunConfig(seed=0, budget=2, oracle="qed", seeds=["CCO"],
                           mode="archive", archive_axes=[axis])
        assert config.archive_axes == (axis,)
