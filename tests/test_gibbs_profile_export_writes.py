"""What an exported Gibbs profile says, and that it cannot say it wrongly.

Four properties, each one a number that would look right and be wrong:

1. **The unit is in the header.** ``dG (kcal/mol)`` and ``dG (kJ/mol)`` are
   the same profile under two tables; a header without a unit is a column
   nobody can compare with anything.
2. **An electronic energy is never headed ``dG``.** ``route.energy:
   electronic`` prices total electronic energies, and a ``dE`` in a ``dG``
   column is the one error a reader has no way to catch.
3. **A state name cannot become a formula.** Names arrive from folder names
   on disk, so a state called ``=HYPERLINK("x")`` must reach the reader as
   text in CSV, XLSX and LaTeX alike.
4. **A dG is the hand-computed number.** Worked out here from the invented G
   values by the definition ``dG = (G - G_ref) * 627.5094740630558`` -- the
   factor written out in this file, so the test cannot silently agree with
   the package by importing the package's own constant.

The fixture is the synthetic indolizine case under
``tests/fixtures/gibbs_profile/synthetic/indolizine/``: invented energies,
invented geometries, no cluster path and nothing that skips by machine.
"""

from __future__ import annotations

import csv
import dataclasses
import json
import math
from pathlib import Path

import pytest

from delfin.gibbs_profile import export as gp_export
from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.energies import build_profile
from delfin.gibbs_profile.route import load_route

BASE = (Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
        / "indolizine")

#: CODATA 2018 Hartree -> kcal/mol, written out here on purpose. If the test
#: imported ``types.HARTREE_TO_KCAL`` a wrong factor in the package would
#: move both sides of the comparison and the test would still pass.
HARTREE_KCAL = 627.5094740630558

#: The invented G values of the reference state (SM = cat + sub), in Hartree.
G_SM_EH = -100.600000

#: Hand arithmetic for one state, ``aa/prod``: G = -100.700000 Eh.
#:   dG = (-100.700000 - -100.600000) * 627.5094740630558 = -62.7509474...
DG_AA_KCAL = (-100.700000 - G_SM_EH) * HARTREE_KCAL

#: 1 atm -> 1 M, ``RT ln(V_m / 1 L)`` at 298.15 K, in kcal/mol. Written out
#: from the constants in ``types.standard_state_shift_kcal``'s docstring
#: rather than imported: R = 8.314462618 J/(mol K) / 4184 J/kcal, V_m = RT/p.
R_KCAL = 8.314462618 / 4184.0
SHIFT_KCAL = R_KCAL * 298.15 * math.log(0.082057366080960 * 298.15)

#: A state name that is a formula to a spreadsheet program (CWE-1236).
PAYLOAD = '=HYPERLINK("x")'


# --------------------------------------------------------------------------
# fixtures


def _route(**changes):
    """The fixture's route, with ``changes`` applied (one profile variant)."""
    route = load_route(BASE / "route.yaml")
    return dataclasses.replace(route, **changes) if changes else route


@pytest.fixture(scope="module")
def records():
    return discover(_route().root)


@pytest.fixture(scope="module")
def profile(records):
    """The priced profile of the synthetic case, as the route file asks."""
    return build_profile(_route(), records)


@pytest.fixture()
def injected(profile):
    """The same profile with one state renamed to a formula payload.

    Renamed on the profile rather than on the route: ``export`` reads
    ``Profile.points``, and a route rename would also have to rewrite every
    pathway that names the state (which ``build_profile`` refuses).
    """
    points = tuple(dataclasses.replace(point, state=PAYLOAD)
                   if point.state == "TS-1-aa" else point
                   for point in profile.points)
    return dataclasses.replace(profile, points=points)


# --------------------------------------------------------------------------
# 1: the unit is in every energy header


def test_the_csv_header_names_the_unit_of_every_energy_column(profile, tmp_path):
    """A dG column without its unit is a number nobody can compare."""
    text = gp_export.to_csv(profile, tmp_path / "p.csv").read_text("utf-8")
    header = text.splitlines()[0].split(";")
    assert "dG (kcal/mol)" in header, header
    assert "G (Eh)" in header, header
    assert "T (K)" in header, header


def test_a_kj_profile_says_kj_in_the_header_and_scales_the_number(
        records, tmp_path):
    """Switching the route's unit changes header AND number, once.

    Two independent checks, because a header that says kJ over kcal numbers
    is the failure this catches: the header states the unit, and ``aa``'s
    value is the hand-computed kcal figure times 4.184.
    """
    kj = build_profile(_route(units="kJ/mol"), records)
    header = gp_export.to_csv(kj, tmp_path / "k.csv").read_text(
        "utf-8").splitlines()[0].split(";")
    assert "dG (kJ/mol)" in header, header
    assert "dG (kcal/mol)" not in header, header

    expected = DG_AA_KCAL * 4.184          # KCAL_TO_KJ, exact by definition
    assert kj.point("aa").dg_kcal == pytest.approx(expected, abs=1e-6)
    assert gp_export.table(kj)["columns"][2]["label"] == "dG (kJ/mol)"


def test_the_xlsx_header_names_the_unit_too(profile, tmp_path):
    import openpyxl

    path = gp_export.to_xlsx(profile, tmp_path / "p.xlsx")
    sheet = openpyxl.load_workbook(path)["States"]
    assert sheet.cell(row=1, column=3).value == "dG (kcal/mol)"
    assert sheet.cell(row=1, column=5).value == "T (K)"


# --------------------------------------------------------------------------
# 2: an electronic energy is not a dG


def test_an_electronic_route_is_headed_de_and_never_dg(records, tmp_path):
    """``energy: electronic`` prices total electronic energies, not free ones.

    A ``dE`` under a ``dG`` header is a wrong number that reads as right, so
    all three formats are checked rather than the one the author remembered.
    """
    electronic = build_profile(_route(energy="electronic"), records)
    header = gp_export.to_csv(electronic, tmp_path / "e.csv").read_text(
        "utf-8").splitlines()[0].split(";")
    assert "dE (kcal/mol)" in header, header
    assert "E (Eh)" in header, header
    assert not [cell for cell in header if "dG" in cell or "G (Eh)" in cell], (
        f"an electronic profile was labelled as a free energy: {header}")

    import openpyxl
    path = gp_export.to_xlsx(electronic, tmp_path / "e.xlsx")
    sheet = openpyxl.load_workbook(path)["States"]
    assert sheet.cell(row=1, column=3).value == "dE (kcal/mol)"

    tex = gp_export.to_latex(electronic, tmp_path / "e.tex").read_text("utf-8")
    assert "dE (kcal/mol)" in tex
    assert "dG (kcal/mol)" not in tex


# --------------------------------------------------------------------------
# 3: a state name is text, never a formula


def _csv_cells(path):
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle, delimiter=";"))


def _state_block(path):
    """``{state name: row}`` of the FIRST block of ``to_csv``'s two.

    ``to_csv`` writes the state table and then the provenance block, each
    with its own header and the same state names. A reader that took every
    row would have the provenance row overwrite the state row, which is how
    a test can look at the wrong number and still pass.
    """
    block = {}
    for row in _csv_cells(path):
        if not row:
            if block:
                break            # blank line: the provenance block starts
            continue
        if row[0] == "State":
            continue             # header row of the state block
        block[row[0]] = row
    return block


def test_the_csv_defuses_a_formula_in_a_state_name(injected, tmp_path):
    """The OWASP rule: a formula-like string gets a leading apostrophe.

    Checked on the parsed cell, not a substring of the file: CSV quotes the
    value (it contains ``"``), so searching the raw text would pass on the
    doubled quotes whether or not the neutraliser ran.
    """
    path = gp_export.to_csv(injected, tmp_path / "i.csv")
    names = [row[0] for row in _csv_cells(path) if row]
    assert "'" + PAYLOAD in names, names
    assert PAYLOAD not in names, (
        f"the payload reached a CSV cell unneutralised: {names}")
    # The apostrophe is the neutraliser's, not part of the name it protects.
    assert ("'" + PAYLOAD)[1:] == PAYLOAD


def test_the_xlsx_marks_a_formula_in_a_state_name_a_string_cell(
        injected, tmp_path):
    """XLSX has cell types, so the rule is ``as_text``: the value is kept
    verbatim and the cell is a string cell, which openpyxl never evaluates."""
    import openpyxl

    path = gp_export.to_xlsx(injected, tmp_path / "i.xlsx")
    sheet = openpyxl.load_workbook(path)["States"]
    cells = [sheet.cell(row=row, column=1)
             for row in range(2, sheet.max_row + 1)]
    hit = [cell for cell in cells if cell.value == PAYLOAD]
    assert hit, [cell.value for cell in cells]
    for cell in hit:
        assert cell.data_type == "s", (
            f"openpyxl kept {cell.value!r} as a {cell.data_type!r} cell")


def test_the_latex_keeps_the_state_name_literal(injected, tmp_path):
    """LaTeX has no formula problem, but it has an escaping one: the name
    must arrive with its quotes intact and no macro introduced from it."""
    tex = gp_export.to_latex(injected, tmp_path / "i.tex").read_text("utf-8")
    line = [row for row in tex.splitlines() if "HYPERLINK" in row]
    assert line, "the payload state is missing from the LaTeX"
    assert PAYLOAD in line[0], line[0]


# --------------------------------------------------------------------------
# 4: the dG is the hand-computed number


def test_one_dg_equals_the_number_worked_out_by_hand(profile):
    """``aa``: (-100.700000 - -100.600000) * 627.5094740630558 = -62.7509."""
    assert profile.point("aa").dg_kcal == pytest.approx(DG_AA_KCAL, abs=1e-9)
    values = gp_export.table(profile)["rows"][5]["values"]
    assert values["state"] == "aa"
    assert values["dg"] == pytest.approx(DG_AA_KCAL, abs=1e-9)
    # The reference state is the zero it is measured from.
    assert profile.point("SM").dg_kcal == pytest.approx(0.0, abs=1e-12)


def test_the_written_csv_carries_that_number(profile, tmp_path):
    """The file, not only the table: a writer that rounds to 2 decimals
    would pass a ``table()`` assertion and fail a published figure."""
    path = gp_export.to_csv(profile, tmp_path / "p.csv")
    assert float(_state_block(path)["aa"][2]) == pytest.approx(DG_AA_KCAL,
                                                              abs=1e-4)


# --------------------------------------------------------------------------
# provenance: where each number came from


def test_the_provenance_block_names_the_output_and_the_conditions(profile):
    """Per state: its output relative to the reaction folder, and what the
    number means -- standard state, T, entropy model."""
    rows = {row["state"]: row["values"]
            for row in gp_export.provenance(profile)["rows"]}
    aa = rows["aa"]
    assert aa["output"] == "aa/prod/final/final_prod.out", aa["output"]
    # Relative, so the block travels with the folder it describes.
    assert not aa["output"].startswith("/"), aa["output"]
    assert aa["temperature"] == pytest.approx(298.15)
    assert aa["standard_state"] == "1 atm"
    assert aa["entropy"] == "qRRHO", aa["entropy"]
    # Read from the ORCA 6 input echo (``|  1> ! wB97X-D4 def2-SVP ...``)
    # of the fixture's outputs, not guessed.
    assert aa["method"] == "wB97X-D4", aa["method"]
    assert aa["basis"] == "def2-SVP", aa["basis"]


def test_the_provenance_names_every_fragment_of_a_bimolecular_state(profile):
    """SM is two fragments: both outputs are listed, in the state's order."""
    rows = {row["state"]: row["values"]
            for row in gp_export.provenance(profile)["rows"]}
    sm = rows["SM"]
    assert sm["output"] == ("SM/cat/final/final_cat.out; "
                            "SM/sub/final/final_sub.out"), sm["output"]
    assert gp_export.table(profile)["rows"][0]["values"]["fragments"] == 2


def test_at_1_atm_the_shift_column_says_no_shift_was_applied(profile):
    """A ``0.0`` in that column would read as "1 M, and it came to nothing"."""
    rows = {row["state"]: row["values"]
            for row in gp_export.provenance(profile)["rows"]}
    assert rows["aa"]["shift"] == gp_export.NOT_APPLIED
    assert gp_export.applied_shift(profile, profile.point("aa")) == \
        pytest.approx(0.0, abs=1e-9)


def test_under_1m_the_shift_column_states_the_shift_that_was_applied(records):
    """The reference keeps its zero; a one-fragment state carries one shift.

    The shift is read back out of the stored numbers, so this asserts the
    column describes the profile rather than repeating a formula: the value
    must match ``RT ln(V_m / 1 L)`` worked out here.
    """
    one_molar = build_profile(_route(standard_state="1M"), records)
    assert gp_export.applied_shift(
        one_molar, one_molar.point("SM")) == pytest.approx(0.0, abs=1e-9)
    # Negative, and the sign is the physics: the reference SM has TWO
    # fragments and ``aa`` has ONE, so ``aa`` gains one shift fewer than the
    # reference and moves by ``-RT ln(V_m / 1 L)``.
    assert gp_export.applied_shift(
        one_molar, one_molar.point("aa")) == pytest.approx(-SHIFT_KCAL,
                                                          abs=1e-6)
    rows = {row["state"]: row["values"]
            for row in gp_export.provenance(one_molar)["rows"]}
    assert rows["SM"]["standard_state"] == "1 M"
    assert rows["aa"]["shift"] == pytest.approx(-SHIFT_KCAL, abs=1e-6)


def test_a_state_without_a_number_names_it_rather_than_showing_zero(
        profile, tmp_path):
    """An uncomputed saddle is a hump: no number, and no zero either."""
    humps = [point.state for point in profile.points if point.dg_kcal is None]
    assert humps == [], "the fixture's saddles are all computed"
    # The rule itself, on a state made a hump. Both fields are cleared,
    # exactly as ``build_profile`` leaves an uncomputed saddle: dG and G are
    # None together, never a dG of None beside a G that looks measured.
    points = tuple(dataclasses.replace(point, dg_kcal=None, g_total_eh=None,
                                       fragments=())
                   if point.state == "TS-1-aa" else point
                   for point in profile.points)
    humped = dataclasses.replace(profile, points=points)
    row = _state_block(gp_export.to_csv(humped, tmp_path / "h.csv"))["TS-1-aa"]
    assert row[2] == gp_export.NOT_COMPUTED
    assert row[3] == gp_export.NOT_COMPUTED
    # Not a zero: a 0.0 dG and an empty cell read as "computed, flat".
    assert row[2] != "0.0", row


# --------------------------------------------------------------------------
# the four files, written whole


def test_write_all_writes_every_format_as_a_readable_file(profile, tmp_path):
    written = gp_export.write_all(profile, tmp_path / "out")
    assert set(written) == {"json", "csv", "xlsx", "latex"}
    for name, path in written.items():
        assert path.exists() and path.stat().st_size > 0, name
    payload = json.loads(written["json"].read_text("utf-8"))
    assert payload["schema"] == profile.schema
    # The traceability claim: the JSON carries the hash of every output read.
    assert all(record["sha256"] for record in payload["records"])
    assert len(profile.records) == 14


def test_an_unknown_format_is_refused_rather_than_silently_skipped(
        profile, tmp_path):
    with pytest.raises(Exception) as caught:
        gp_export.write_all(profile, tmp_path / "out", formats=("json", "docx"))
    assert "docx" in str(caught.value)


def test_an_output_without_a_level_of_theory_says_not_stated(profile):
    """No method echo in the output: the cell says so, never a blank.

    A guard of behaviour ``export`` already has (not a proof test): since
    ``discover`` reads the ORCA 6 echo, the fixture states its method, so the
    empty case is built here by clearing method and basis on the records.
    A blank cell would read as "gas phase, some method".
    """
    bare = dataclasses.replace(profile, records=tuple(
        dataclasses.replace(record, method="", basis="")
        for record in profile.records))
    rows = {row["state"]: row["values"]
            for row in gp_export.provenance(bare)["rows"]}
    assert rows["aa"]["method"] == gp_export.NOT_STATED
    assert rows["aa"]["basis"] == gp_export.NOT_STATED
