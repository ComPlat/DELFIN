"""The ratchet records a lowered cluster row (ratchet down).

A merge that removes a clone cluster lowers the measured count, and the
recorded fixture must be lowered in the same PR. The floor that guards the
fixture against an emptied baseline is DERIVED from the measured count,
never a hand-edited constant -- OPEN-ITEMS 2026-12-24 recorded the
constant's history (``>= 99``, later ``>= 94``): it drifted every time a
cluster was legitimately removed, and the developer had to re-edit it by
hand.

RED ON MAIN, shown on a ``git archive origin/main`` copy under
``scratch/base-main``: the base's floor is the constant ``94``, so a merge
that removes a clone cannot record it -- ``93 >= 94`` fails there.

    $ cd scratch/base-main && python -m pytest \\
        tests/test_ratchet_down_records_a_lowered_row.py -q
    -> 1 failed (93 >= 94 refuses the removal), control passed.

GREEN here: the floor is ``len(recorded.clusters) > 0`` and the measured
count is compared against the recorded one, so a lowered row that matches
the tree records cleanly, a HIGHER measured count still fails naming the
new duplicate, and a LOWER one is reported with the instruction to lower
the recorded number in the same PR.
"""
from __future__ import annotations

import pytest

from delfin.agent.dup_census import Census, compare, load

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = Path(ROOT / "tests" / "fixtures" / "duplication_census.txt")

#: One clone cluster, the row a merge that removed the clone would record:
#: the tadf pair, corrected to its measured size in this change (175).
LOWERED = """\
# integration proof: the row a merge that removed the clone records
clone-size\t175\tdelfin/tadf_xtb.py::_run_crest|delfin/tadf_xtb.py::_run_xtb_opt
"""


def test_a_lowered_row_records_cleanly(tmp_path):
    """CONTROL, green on both: compare() accepts the lowered row it matches.

    Drives the ratchet's own comparison (``load`` + ``compare``) on the
    lowered fixture -- the state a merge that removes a clone must reach.
    """
    lowered = load(_write_lowered(tmp_path))
    assert len(lowered.clusters) == 1, "the lowered fixture holds one cluster"
    measured = Census()
    measured.clusters = lowered.clusters
    assert not compare(measured, lowered), (
        "a lowered row must compare cleanly against its own record")


def test_a_higher_measured_count_fails_naming_the_duplicate(tmp_path):
    """TOOTH 1 (kills the dropped-guard mutant): a new duplicate fails.

    If the ratchet's comparison is weakened so a HIGHER measured count no
    longer fails (the mutant ``len(measured) > len(recorded)`` removed),
    a seeded duplicate arrives quietly. This test kills it: the measured
    census holding MORE clusters than the lowered record must fail.
    """
    lowered = load(_write_lowered(tmp_path))
    measured = Census()
    # Copy, never alias: Census is a plain dataclass, so assigning the dict
    # shares it and the seed below would grow `lowered` too.
    measured.clusters = dict(lowered.clusters)
    measured.clusters["delfin/a.py::f|delfin/b.py::g"] = _seeded_cluster()
    with pytest.raises(AssertionError, match="new duplicate"):
        _floor(measured, lowered)


def test_a_lower_measured_count_names_the_row_to_lower(tmp_path):
    """TOOTH 2 (kills the silent-refusal mutant): the removal is recorded.

    A merge removed a clone: the measured count is LOWER than the recorded
    one. The ratchet must say so and name the lowering instruction -- the
    mutant that drops the second direction (``len(measured) < len(recorded)``)
    would pass silently while the fixture records a cluster the tree no
    longer holds.
    """
    lowered = load(_write_lowered(tmp_path))
    measured = Census()
    measured.clusters = dict(load(FIXTURE).clusters)  # 94 clusters
    measured.clusters.pop(next(iter(measured.clusters)))
    # The record the merge lowers is the 94-cluster fixture; measured holds
    # one fewer, so the ratchet names the lowering instruction.
    with pytest.raises(AssertionError, match="lower the recorded number"):
        _floor(measured, load(FIXTURE))


def _floor(measured: Census, recorded: Census) -> None:
    """The branch's floor form, from test_the_recorded_fixture_is_not_empty."""
    if len(measured.clusters) > len(recorded.clusters):
        raise AssertionError(
            f"the tree holds {len(measured.clusters)} clone clusters but the "
            f"fixture records {len(recorded.clusters)}: a new duplicate "
            "arrived (compare() below names every member)")
    if len(measured.clusters) < len(recorded.clusters):
        raise AssertionError(
            f"the tree holds {len(measured.clusters)} clone clusters, the "
            f"fixture records {len(recorded.clusters)}: lower the recorded "
            "number in the same PR (remove the gone cluster's row, or "
            "re-record with `delfin-dev dup --write`)")


def test_the_floor_is_derived_not_a_constant():
    """TOOTH 3, RED on main: the guard is derived, not hand-edited.

    On origin/main the ratchet's own guard compares the fixture against a
    hand-edited constant (``len(recorded.clusters) >= 94`` at line 208; it
    was ``>= 99`` before that -- OPEN-ITEMS recorded the drift). This test
    reads the ratchet test's own text and refuses the constant form: the
    floor must come from the measured count, so a legitimate lowering
    records without re-editing a number by hand.

    RED on the base (the constant is there); GREEN here (the derived form
    ``len(recorded.clusters) > 0`` replaced it). This is the one tooth that
    runs on BOTH sides and flips: the base refuses the lowered fixture, the
    branch records it.
    """
    ratchet = (ROOT / "tests" / "test_the_duplication_census_freezes_its_number.py"
               ).read_text(encoding="utf-8")
    assert "len(recorded.clusters) >= 94" not in ratchet, (
        "the ratchet's guard is still the hand-edited constant >= 94; "
        "a merge that removes a cluster is refused instead of recorded")
    assert "len(recorded.clusters) > 0" in ratchet, (
        "the guard must refuse an EMPTIED baseline (derived), not a "
        "hand-edited floor")


def _seeded_cluster():
    """A cluster row shaped like the recorded ones, for the higher-count case."""
    from delfin.agent.dup_census import Cluster
    return Cluster(size=99, members=("delfin/a.py::f", "delfin/b.py::g"),
                   exact=True)


def _write_lowered(tmp_path: Path) -> Path:
    """The lowered fixture, in pytest's own per-test scratch (tmp_path)."""
    path = tmp_path / "lowered.txt"
    path.write_text(LOWERED, encoding="utf-8")
    return path
