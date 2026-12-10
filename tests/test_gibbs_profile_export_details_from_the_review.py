"""Four export/discovery details a reviewer found on real use.

* The exported JSON carried the absolute discovery root, which would leak a
  cluster path into a supporting-information file; it keeps only the folder
  name (record paths are already relative to the root).
* ``.out.gz`` was listed as an output suffix but never matched, because
  ``Path.suffix`` of ``x.out.gz`` is ``.gz``.
* The CSV wrote G in Eh with 4 decimals (0.06 kcal/mol); it writes 8, and a
  kJ/mol profile also carries a kcal/mol column.
* With three saddles at a branch point and one unpriced, the selectivity of
  the other two was given without a word about the missing channel.

Fixtures are synthetic: invented energies, the package's own synthetic
ORCA-format text, written into ``tmp_path``.
"""
from __future__ import annotations

import csv
import gzip
import json
import shutil
from pathlib import Path

import pytest

from delfin.gibbs_profile.analysis import analyse
from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.energies import build_profile
from delfin.gibbs_profile.export import to_csv, to_json
from delfin.gibbs_profile.types import (
    Kind, Pathway, Route, SpeciesRecord, State)

QRRHO = (Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
         / "entropy_model" / "qrrho" / "qrrho.out")


def _record(key, g, kind=Kind.MINIMUM):
    return SpeciesRecord(key=key, path=f"{key}.out", program="ORCA",
                         calc="opt", g_eh=g, formula="C1 H4", charge=0,
                         multiplicity=1, kind=kind, method="wB97X-D4",
                         temperature_k=298.15,
                         imag_cm=(-300.0,) if kind is Kind.TS else ())


def _profile(root=".", units="kcal/mol"):
    route = Route(title="t", root=root, reference="A",
                  states=(State("A", ("a",), Kind.MINIMUM),
                          State("B", ("b",), Kind.MINIMUM)),
                  pathways=(Pathway("m", ("A", "B")),),
                  standard_state="1atm", units=units)
    return build_profile(route, [_record("a", -40.5),
                                 _record("b", -40.491234567)])


def test_the_json_names_the_root_folder_not_its_absolute_path(tmp_path):
    root = tmp_path / "secret" / "Reaction"
    path = to_json(_profile(root=str(root)), tmp_path / "p.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["route"]["root"] == "Reaction"
    assert str(tmp_path) not in path.read_text(encoding="utf-8")


def test_a_compressed_output_is_discovered(tmp_path):
    root = tmp_path / "rxn"
    root.mkdir()
    with QRRHO.open("rb") as src, gzip.open(root / "qrrho.out.gz", "wb") as dst:
        shutil.copyfileobj(src, dst)
    records = discover(root)
    assert [r.key for r in records] == ["qrrho"]
    assert records[0].g_eh is not None


def test_the_csv_writes_g_in_hartree_to_eight_decimals(tmp_path):
    path = to_csv(_profile(), tmp_path / "p.csv")
    rows = list(csv.reader(path.open(encoding="utf-8"), delimiter=";"))
    header = rows[0]
    total = header.index("G (Eh)")
    assert rows[2][total] == "-40.49123457"


def test_a_kj_profile_also_carries_kcal(tmp_path):
    path = to_csv(_profile(units="kJ/mol"), tmp_path / "p.csv")
    rows = list(csv.reader(path.open(encoding="utf-8"), delimiter=";"))
    header = rows[0]
    assert "dG (kJ/mol)" in header and "dG (kcal/mol)" in header
    kcal = float(rows[2][header.index("dG (kcal/mol)")])
    assert kcal == pytest.approx((-40.491234567 + 40.5) * 627.5094740630558,
                                 abs=1e-4)


def test_selectivity_with_an_unpriced_saddle_is_warned():
    states = (State("I", ("i",), Kind.MINIMUM),
              State("TS1", ("t1",), Kind.TS),
              State("TS2", ("t2",), Kind.TS),
              State("TS3", (), Kind.TS),
              State("P1", ("p1",), Kind.MINIMUM),
              State("P2", ("p2",), Kind.MINIMUM),
              State("P3", ("p3",), Kind.MINIMUM))
    route = Route(title="t", root=".", reference="I", states=states,
                  pathways=(Pathway("1", ("I", "TS1", "P1")),
                            Pathway("2", ("I", "TS2", "P2")),
                            Pathway("3", ("I", "TS3", "P3"))),
                  standard_state="1atm")
    records = [_record("i", -40.5), _record("t1", -40.48, Kind.TS),
               _record("t2", -40.47, Kind.TS), _record("p1", -40.52),
               _record("p2", -40.53), _record("p3", -40.51)]
    profile = analyse(build_profile(route, records))
    assert profile.selectivities, "the two priced saddles still get a ratio"
    assert any("TS3" in w and "selectivity" in w for w in profile.warnings)
