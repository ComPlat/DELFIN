"""A stage's coordinates are its RESULT, not the geometry it was handed.

Input: an anonymised stand-in run (``tests/fixtures/results_overview/
stand_in_run.py``) whose ``ox_step_1.inp`` carries the START geometry and
whose ``ox_step_1.xyz`` carries the optimised one -- deliberately different
by 0.25 A in the metal position.

Output: ``state_geometries`` reports the ``.xyz`` geometry and labels it
``optimised``; with the ``.xyz`` removed it falls back to the ``.inp`` and
labels that ``start geometry``. Both are asserted, because a reader that
preferred ``.inp`` would still produce a plausible -- and wrong -- number
under the ``optimised`` label.

Why this file exists: the reader took every stage's coordinates from
``<stage>.inp``, which is the geometry the stage optimised FROM, and
labelled it optimised. For a relaxation that moves a bond by 0.2 A the two
structures are different molecules at the same label, so the exported
coordinates and the SMILES derived from them were both wrong.

The reference numbers are literal distances computed here from the fixture's
own atom list, never from a module constant: a constant that changed with
the code would let the test pass while the geometry was wrong.
"""

from __future__ import annotations

import math
import sys

import pytest

from delfin.analysis import results_overview as ro

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent
                       / "fixtures" / "results_overview"))
import stand_in_run as fixture  # noqa: E402


def _zn_n(xyz_block: str) -> float:
    """Zn-N distance from a plain coordinate block, in Angstrom."""
    atoms = []
    for line in xyz_block.splitlines():
        parts = line.split()
        if len(parts) >= 4:
            atoms.append((parts[0], float(parts[1]), float(parts[2]),
                          float(parts[3])))
    zn = next(a for a in atoms if a[0] == "Zn")
    n = next(a for a in atoms if a[0] == "N")
    return math.dist(zn[1:], n[1:])


#: Literal reference distances from the fixture's atom lists. Written out,
#: not read from the module: the point is to catch the module.
START_ZN_N = math.dist((0.0, 0.0, 0.0), (2.05, 0.0, 0.0))      # 2.050 A
OPTIMISED_ZN_N = math.dist((0.0, 0.0, 0.25), (2.05, 0.0, 0.0))  # 2.0652 A


def test_the_fixture_really_differs_so_the_test_can_tell_the_two_apart():
    """The control: the two geometries must differ, or nothing below proves.

    A fixture whose ``.inp`` and ``.xyz`` were identical would make the
    preference unobservable and every assertion below would pass on either
    source.
    """
    assert abs(OPTIMISED_ZN_N - START_ZN_N) > 0.01


def test_a_stage_reports_its_optimised_geometry_and_says_so(tmp_path):
    """The ``.xyz`` wins, is labelled ``optimised``, and is its distance."""
    d = fixture.build_run(str(tmp_path / "run"))
    by_stage = {e["stage"]: e for e in ro.state_geometries(d)}

    assert "ox_step_1" in by_stage, sorted(by_stage)
    entry = by_stage["ox_step_1"]
    assert entry["source"] == "ox_step_1.xyz", entry["source"]
    assert entry["label"] == "optimised", entry["label"]
    assert _zn_n(entry["xyz"]) == pytest.approx(OPTIMISED_ZN_N, abs=1e-6)
    # And it is NOT the start geometry: the failure this test exists for.
    assert _zn_n(entry["xyz"]) != pytest.approx(START_ZN_N, abs=1e-3)


def test_a_stage_without_an_xyz_falls_back_and_calls_itself_a_start_geometry(
        tmp_path):
    """No ``.xyz``: the ``.inp`` is used and the label says what it is."""
    d = fixture.build_run(str(tmp_path / "run"), include_xyz=False)
    entry = next(e for e in ro.state_geometries(d) if e["stage"] == "ox_step_1")
    assert entry["source"] == "ox_step_1.inp", entry["source"]
    assert entry["label"] == "start geometry", entry["label"]
    assert _zn_n(entry["xyz"]) == pytest.approx(START_ZN_N, abs=1e-6)


def test_the_first_state_is_the_initial_geometry_labelled_as_a_start(tmp_path):
    """``S0`` has no stage file; ``initial.xyz`` is its geometry and it IS a start."""
    d = fixture.build_run(str(tmp_path / "run"))
    s0 = next(e for e in ro.state_geometries(d) if e["stage"] == "S0")
    assert s0["source"] == "initial.xyz"
    assert s0["label"] == "start geometry"
    assert _zn_n(s0["xyz"]) == pytest.approx(START_ZN_N, abs=1e-6)


def test_every_potential_the_data_file_holds_reaches_the_table(tmp_path):
    """E_ox_2, E_ox_3 and E_red_3 are read, not only the first of each.

    The fixture's DELFIN_Data.json holds all six; a reader that stopped at
    the first pair would report three dashes and look complete.
    """
    d = fixture.build_run(str(tmp_path / "run"))
    got = ro.extract(d, ["redox_E_ox", "redox_E_ox_2", "redox_E_ox_3",
                         "redox_E_red", "redox_E_red_2", "redox_E_red_3"])
    assert got["redox_E_ox"] == 0.42
    assert got["redox_E_ox_2"] == 0.71
    assert got["redox_E_ox_3"] == 1.05
    assert got["redox_E_red"] == -1.23
    assert got["redox_E_red_2"] == -1.55
    assert got["redox_E_red_3"] == -1.88
