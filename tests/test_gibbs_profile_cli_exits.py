"""``delfin gibbs-profile``: what it writes, and what its exit code says.

Exit codes: 0 done, 1 ``check`` found problems, 2 refused (unreadable route,
missing folder). Each test runs the real command through ``delfin.cli.main``
(the dispatch the ``delfin`` console script calls) on a copy of the
synthetic indolizine fixture in ``tmp_path``: invented energies, no cluster
path, nothing written into the fixture tree.

The number checked in the CSV is worked out by hand from the fixture's
invented G values (``expected.json``): ``aa`` = (-100.700000 - -100.600000)
Eh * 627.5094740630558 = -62.7509 kcal/mol.
"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest

from delfin.cli import main as delfin_main

FIXTURE = (Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
           / "indolizine")

DG_AA_KCAL = (-100.700000 - -100.600000) * 627.5094740630558


@pytest.fixture()
def case(tmp_path):
    """A writable copy of the fixture: ``route.yaml`` next to ``rxn/``."""
    target = tmp_path / "case"
    shutil.copytree(FIXTURE, target)
    return target


def _gp(*args) -> int:
    return delfin_main(["gibbs-profile", *[str(a) for a in args]])


def _csv_rows(path: Path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.reader(handle, delimiter=";"))


def test_export_writes_every_format_and_exits_zero(case, tmp_path):
    out = tmp_path / "out"
    assert _gp("export", case / "route.yaml", "-o", out) == 0
    assert sorted(p.name for p in out.iterdir()) == [
        "gibbs_profile.csv", "gibbs_profile.json", "gibbs_profile.tex",
        "gibbs_profile.xlsx"]


def test_the_exported_csv_carries_the_unit_and_the_hand_computed_number(
        case, tmp_path):
    out = tmp_path / "out"
    assert _gp("export", case / "route.yaml", "-o", out,
               "--format", "csv") == 0
    rows = _csv_rows(out / "gibbs_profile.csv")
    header = rows[0]
    assert "dG (kcal/mol)" in header, header
    column = header.index("dG (kcal/mol)")
    aa = next(row for row in rows[1:] if row and row[0] == "aa")
    assert float(aa[column].replace(",", ".")) == pytest.approx(
        DG_AA_KCAL, abs=1e-3)


def test_units_kj_changes_the_header_and_the_number(case, tmp_path):
    out = tmp_path / "out"
    assert _gp("export", case / "route.yaml", "-o", out, "--format", "csv",
               "--units", "kJ/mol") == 0
    rows = _csv_rows(out / "gibbs_profile.csv")
    assert "dG (kJ/mol)" in rows[0] and "dG (kcal/mol)" not in rows[0]
    column = rows[0].index("dG (kJ/mol)")
    aa = next(row for row in rows[1:] if row and row[0] == "aa")
    assert float(aa[column].replace(",", ".")) == pytest.approx(
        DG_AA_KCAL * 4.184, abs=1e-2)


def test_an_unknown_format_is_refused_with_exit_two(case, tmp_path, capsys):
    assert _gp("export", case / "route.yaml", "-o", tmp_path / "out",
               "--format", "pdf") == 2
    assert "pdf" in capsys.readouterr().err


def test_check_of_a_sound_route_exits_zero(case):
    assert _gp("check", case / "route.yaml") == 0


def test_check_of_a_route_naming_a_foreign_fragment_exits_one(case, capsys):
    route = case / "route.yaml"
    route.write_text(route.read_text("utf-8").replace(
        "TS-1-aa/t/t", "nowhere/t/t", 1), encoding="utf-8")
    assert _gp("check", route) == 1
    err = capsys.readouterr().err
    assert "nowhere/t/t" in err, err


def test_a_missing_route_file_exits_two_and_names_it(tmp_path, capsys):
    missing = tmp_path / "no_such_route.yaml"
    assert _gp("check", missing) == 2
    assert "no_such_route.yaml" in capsys.readouterr().err


def test_propose_writes_a_route_that_points_at_the_folder_it_read(
        case, tmp_path):
    """The written route must find its outputs from where it is stored.

    The route goes into a different folder than the outputs on purpose: a
    route whose ``root`` is the working directory would load and then read
    the wrong folder (or none).
    """
    from delfin.gibbs_profile.route import load_route

    route_path = tmp_path / "elsewhere" / "route.yaml"
    assert _gp("propose", case / "rxn", "-o", route_path) == 0
    route = load_route(route_path)
    assert Path(route.root) == (case / "rxn").resolve()
    assert route.states


def test_propose_of_a_missing_folder_exits_two(tmp_path, capsys):
    assert _gp("propose", tmp_path / "nothing_here", "-o",
               tmp_path / "r.yaml") == 2
    assert "nothing_here" in capsys.readouterr().err
    assert not (tmp_path / "r.yaml").exists()
