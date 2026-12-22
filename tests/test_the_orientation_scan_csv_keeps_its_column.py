"""The orientation scan's CSV keeps its column and gains the kJ one.

Input: a CSV in the two shapes that exist in the wild -- one written before
this change (``angle_deg,energy_Eh,relative_kcal_per_mol``) and one written
after it (the same three columns plus ``relative_kj_per_mol``) -- and the
real :func:`plot_orientation_result` called on each.

Output: the column list is read from the header (not assumed by index), the
kcal column keeps its name and its value, the kJ column is exactly the kcal
column times 4.184, and the plot runs for BOTH shapes so an existing run's
CSV still plots.

Why this file exists: the relative plot converted the kcal column inline
while ``scan_absolute.png`` stayed in kcal/mol, so two panels of one scan
disagreed by a factor 4.184 on their axis labels. A consumer reading the
third column by index would also break the moment a column was added, so
the reader is pinned to the header.

Numbers are literal (a 1.0 kcal difference is 4.184 kJ) rather than taken
from the module's constant: a constant that moved with the code could not
catch the code moving.
"""

from __future__ import annotations

import math

import pytest

from delfin.common.units import HARTREE_TO_KCAL_MOL, HARTREE_TO_KJ_MOL

pytest.importorskip("matplotlib")


def _columns(csv_path):
    """``_orientation_csv_columns``, imported here so a missing name fails
    THIS test rather than the whole module: on the base tree the function
    does not exist, and the other three tests below must still run there to
    show what the base does wrong.
    """
    from delfin.co2.CO2_Coordinator6 import _orientation_csv_columns
    return _orientation_csv_columns(csv_path)


#: A reference energy and two points above it, in Hartree. The deltas are
#: chosen so the kcal column is a round number: 1.0 kcal = 0.0015936 Eh.
REF_EH = -1234.0
DELTA_KCAL = (0.0, 1.0, 2.5)
E_POINTS = [REF_EH + d / HARTREE_TO_KCAL_MOL for d in DELTA_KCAL]


def _write_csv(path, with_kj: bool) -> None:
    if with_kj:
        header = ("angle_deg,energy_Eh,relative_kcal_per_mol,"
                  "relative_kj_per_mol")
    else:
        header = "angle_deg,energy_Eh,relative_kcal_per_mol"
    lines = [header]
    for i, (ang, e) in enumerate(zip((0, 60, 120), E_POINTS)):
        kcal = (e - REF_EH) * HARTREE_TO_KCAL_MOL
        if with_kj:
            kj = (e - REF_EH) * HARTREE_TO_KJ_MOL
            lines.append(f"{ang},{e},{kcal},{kj}")
        else:
            lines.append(f"{ang},{e},{kcal}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_the_header_is_read_instead_of_a_column_index(tmp_path):
    """Both shapes are named; the kJ column is found where it actually is."""
    old = tmp_path / "old.csv"
    new = tmp_path / "new.csv"
    _write_csv(old, with_kj=False)
    _write_csv(new, with_kj=True)

    assert _columns(old) == [
        "angle_deg", "energy_Eh", "relative_kcal_per_mol"]
    assert _columns(new) == [
        "angle_deg", "energy_Eh", "relative_kcal_per_mol",
        "relative_kj_per_mol"]


def test_the_kj_column_is_the_kcal_column_times_4_184(tmp_path):
    """The two columns are one number in two units; a literal check."""
    path = tmp_path / "new.csv"
    _write_csv(path, with_kj=True)
    rows = [line.split(",") for line in
            path.read_text(encoding="utf-8").splitlines()[1:]]
    for row in rows:
        kcal = float(row[2])
        kj = float(row[3])
        assert kj == pytest.approx(kcal * 4.184, abs=1e-6), row
    # The literal expected values, so a broken conversion cannot pass by
    # comparing the code with itself.
    assert [round(float(r[2]), 6) for r in rows] == [0.0, 1.0, 2.5]
    assert [round(float(r[3]), 4) for r in rows] == [0.0, 4.184, 10.46]


def test_a_plot_runs_for_a_csv_with_and_without_the_kj_column(tmp_path):
    """An older run's CSV still plots: the reader falls back to kcal*4.184."""
    from delfin.co2 import CO2_Coordinator6 as co2

    for with_kj in (False, True):
        csv = tmp_path / f"orient_{with_kj}.csv"
        _write_csv(csv, with_kj=with_kj)
        png = tmp_path / f"orient_{with_kj}.png"
        co2.plot_orientation_result(str(csv), str(png))
        assert png.exists() and png.stat().st_size > 0, with_kj


def test_the_plot_axis_says_kj_per_mol_not_kcal():
    """The unit on the axis is what a reader quotes; it must be the one plotted."""
    import inspect

    from delfin.co2 import CO2_Coordinator6 as co2

    src = inspect.getsource(co2.plot_orientation_result)
    assert "kJ/mol" in src
    assert "kcal/mol]" not in src, "the axis still labels kcal/mol"
    abs_src = inspect.getsource(co2.plot_scan_result)
    assert "kcal/mol]" not in abs_src, (
        "scan_absolute.png still plots kcal/mol while the relative plot is kJ")
    assert "kJ/mol" in abs_src
