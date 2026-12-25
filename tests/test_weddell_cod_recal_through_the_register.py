"""WEDDELL_COD_RECAL reads its COD statistics through the crystal-tables register.

Every table of ``calibration/_embedded_bands.json`` is the embedded slot
``cod_recal.<table>`` (source COD, default = the shipped COD table), and the
document itself is a WEDDELL calibration-file slot.  A CSD licence holder
replaces a table with an override file (``<root>/embedded/cod_recal.<table>.tsv``
or ``DELFIN_TABLE_COD_RECAL.<TABLE>``), extends it row by row, or replaces the
whole document in ``WEDDELL_CALIBRATION_DIR``; a malformed override stops the
reading (``TableOverrideError``, also from ``check_overrides``).  The override
files here are synthetic and derived from the COD table; no CSD number is used.
"""
from __future__ import annotations

import importlib
import json
import os
import sys
from pathlib import Path

import pytest

from delfin import crystaltables as CT
from delfin.crystaltables import TableOverrideError
from delfin.crystaltables._embedded_slots import EMBEDDED_MODULES, EMBEDDED_SLOTS
from delfin.crystaltables.generators import weddell_embedded as GEN
from delfin.weddell import _config
from delfin.weddell import cod_recal_switch as SW
from delfin.weddell.detectors import _cod_recal as CR
from delfin.weddell.detectors import (conjugated_torsion, find_xh_integrity, full_verdict, too_short_bonds)

SHIPPED = _config.shipped_calibration_dir() + "/" + SW.TABLE
READERS = (conjugated_torsion, find_xh_integrity, too_short_bonds, full_verdict)


def _rr_reload():
    importlib.reload(CR)
    for m in READERS:
        importlib.reload(m)


@pytest.fixture(autouse=True)
def _rr_env(monkeypatch, tmp_path):
    """No CSD, no crystal-tables folder, no DELFIN_TABLE_* variable, the shipped document, switch off."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    for k in list(os.environ):
        if k.startswith("DELFIN_TABLE_"):
            monkeypatch.delenv(k)
    monkeypatch.setenv(CT.ROOT_ENV, "none")
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", _config.shipped_calibration_dir())
    monkeypatch.delenv(SW.SWITCH, raising=False)
    yield
    monkeypatch.undo()
    _rr_reload()


def _rr_doc():
    with open(SHIPPED, encoding="utf-8") as fh:
        return json.load(fh)


def _rr_tsv(tmp_path, name, rows, mode="extend", source="synthetic test table derived from the COD"):
    p = tmp_path / f"cod_recal.{name}.tsv"
    p.write_text(f"# source: {source}\n# mode: {mode}\n" + "".join(f"{k}\t{v}\n" for k, v in rows),
                 encoding="utf-8")
    return p


def _rr_on(monkeypatch, switch, **env):
    for k, v in env.items():
        monkeypatch.setenv(k, str(v))
    monkeypatch.setenv(SW.SWITCH, switch)
    _rr_reload()


# ------------------------------------------------------------------ the slots
def test_every_table_is_a_cod_slot_with_a_generator():
    names = {n for n, _src in EMBEDDED_SLOTS if n.startswith(SW.SLOT_PREFIX)}
    assert names == {SW.SLOT_PREFIX + t for t in SW.TABLE_FAMILY}
    for t in SW.TABLE_FAMILY:
        slot = next(s for s in CT.SLOTS if s.rel == f"embedded/{SW.SLOT_PREFIX}{t}.tsv")
        assert CT.embedded_source(slot.rel) == "COD"
        assert slot.generator and "weddell_embedded" in slot.generator["cod"] and slot.generator["csd"]
    assert "delfin.weddell.detectors._cod_recal" in EMBEDDED_MODULES
    doc_slot = next(s for s in CT.SLOTS if s.name == SW.TABLE)
    assert doc_slot.kind == "weddell_file" and doc_slot.generator["cod"]


def test_the_slot_defaults_are_the_shipped_cod_table():
    doc = _rr_doc()
    for t in SW.TABLE_FAMILY:
        want = CR._as_detector(t, CR._slot_values(t, doc), False)
        assert CR.SLOTS[t] == want, t
        reg = CT._EMBEDDED_DEFAULTS[f"embedded/{SW.SLOT_PREFIX}{t}.tsv"]
        assert CR._as_detector(t, reg, False) == want, t


def test_switch_off_an_installed_override_changes_no_number(tmp_path, monkeypatch):
    before = dict(conjugated_torsion._TYPE_THR)
    p = _rr_tsv(tmp_path, "conj_type_thr", [("enone", 89.9)])
    monkeypatch.setenv("DELFIN_TABLE_COD_RECAL.CONJ_TYPE_THR", str(p))
    _rr_reload()
    assert CR.SLOTS["conj_type_thr"]["enone"] == 89.9          # read and checked ...
    assert conjugated_torsion._TYPE_THR == before               # ... but nothing uses it with the switch off


# ------------------------------------------------------------------ the CCDC swap
def test_an_override_file_replacing_one_slot_is_picked_up(tmp_path, monkeypatch):
    """The licensee path: one table swapped by a file in the folder; the detectors read it, the record says so."""
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    # replace: every row of the COD default, the enone window moved, and a stiff type the file tries to widen
    rows = dict(CR.SLOTS["conj_type_thr"], enone=89.9, amide=89.0)
    (root / "embedded" / "cod_recal.conj_type_thr.tsv").write_text(
        "# source: CSD 2099.1 (synthetic, COD-derived test table)\n# mode: replace\n"
        + "".join(f"{k}\t{v}\n" for k, v in sorted(rows.items())), encoding="utf-8")
    _rr_on(monkeypatch, "torsion", **{CT.ROOT_ENV: root})
    assert CR.SLOTS["conj_type_thr"] == rows
    assert conjugated_torsion._TYPE_THR["enone"] == 89.9        # looser than the built-in 88.8: taken
    builtin = CT._EMBEDDED_DEFAULTS["embedded/conjugated_torsion._TYPE_THR.tsv"]
    assert conjugated_torsion._TYPE_THR["amide"] == builtin["amide"]   # a stiff type keeps its window
    assert CT.check_overrides() == 1
    prov = CT.tables_provenance()
    rel = "embedded/cod_recal.conj_type_thr.tsv"
    assert prov["tables"][rel].startswith("folder:")
    assert prov["summary"]["source"] != "COD" and prov["cod_recal"]["families"] == ["torsion"]


def test_an_extend_file_adds_rows_and_keeps_the_rest(tmp_path, monkeypatch):
    doc_vals = dict(CR.SLOTS["too_short_floors"])
    some = sorted(doc_vals)[0]
    p = _rr_tsv(tmp_path, "too_short_floors", [("-".join(some), 0.5)])
    _rr_on(monkeypatch, "bond", **{"DELFIN_TABLE_COD_RECAL.TOO_SHORT_FLOORS": p})
    assert CR.SLOTS["too_short_floors"] == {**doc_vals, some: 0.5}
    assert too_short_bonds._FLOORS[some] == 0.5                 # lower = looser: taken


def test_a_scalar_slot_reads_one_value_row(tmp_path, monkeypatch):
    p = _rr_tsv(tmp_path, "mco_lo", [("value", 0.91)])
    _rr_on(monkeypatch, "angle", **{"DELFIN_TABLE_COD_RECAL.MCO_LO": p})
    assert full_verdict._MCO_LO == 0.91
    p2 = _rr_tsv(tmp_path, "mco_lo", [("value", 1.2)])           # tighter than 0.98: never taken
    _rr_on(monkeypatch, "angle", **{"DELFIN_TABLE_COD_RECAL.MCO_LO": p2})
    assert full_verdict._MCO_LO == 0.98


def test_rows_go_on_top_of_a_licensee_document(tmp_path, monkeypatch):
    """A whole document in WEDDELL_CALIBRATION_DIR replaces the COD table; an extend file adds its rows on
    top of that document, not of the COD one."""
    doc = _rr_doc()
    doc["source"] = "CSD 2099.1 (synthetic, COD-derived test document)"
    doc["tables"]["conj_jag_tol"]["values"] = {"enone": 87.0, "conj": 89.0}
    cal = tmp_path / "cal"
    cal.mkdir()
    (cal / SW.TABLE).write_text(json.dumps(doc), encoding="utf-8")
    p = _rr_tsv(tmp_path, "conj_jag_tol", [("conj", 89.5)])
    _rr_on(monkeypatch, "torsion", WEDDELL_CALIBRATION_DIR=cal, **{"DELFIN_TABLE_COD_RECAL.CONJ_JAG_TOL": p})
    assert CR.SLOTS["conj_jag_tol"] == {"enone": 87.0, "conj": 89.5}
    # the registered default stays the shipped COD table (export-defaults never writes the licensee's)
    reg = CT._EMBEDDED_DEFAULTS["embedded/cod_recal.conj_jag_tol.tsv"]
    assert reg == CR._slot_values("conj_jag_tol", _rr_doc())


@pytest.mark.parametrize("rows,why", [
    ([("enone", -1.0)], "finite positive"),
    ([("enone", "nan")], "finite positive"),
    ([("enone", "x")], "not a number"),
])
def test_a_malformed_override_stops_the_reading(tmp_path, monkeypatch, rows, why):
    p = _rr_tsv(tmp_path, "conj_type_thr", rows)
    monkeypatch.setenv("DELFIN_TABLE_COD_RECAL.CONJ_TYPE_THR", str(p))
    with pytest.raises(TableOverrideError, match=why):
        importlib.reload(CR)
    # the judge's entry check imports the reader afresh (as a new process does) and stops there too
    monkeypatch.delitem(sys.modules, CR.__name__)
    with pytest.raises(TableOverrideError, match=why):
        CT.check_overrides()


def test_a_pair_in_the_wrong_order_is_refused(tmp_path, monkeypatch):
    p = _rr_tsv(tmp_path, "too_short_floors_min", [("Si-C", 1.5)])
    monkeypatch.setenv("DELFIN_TABLE_COD_RECAL.TOO_SHORT_FLOORS_MIN", str(p))
    with pytest.raises(TableOverrideError, match="C-Si"):
        importlib.reload(CR)


def test_a_scalar_row_must_be_named_value(tmp_path, monkeypatch):
    p = _rr_tsv(tmp_path, "h_arom_oop_tol", [("*", 0.5)])
    monkeypatch.setenv("DELFIN_TABLE_COD_RECAL.H_AROM_OOP_TOL", str(p))
    with pytest.raises(TableOverrideError, match="value"):
        importlib.reload(CR)


# ------------------------------------------------------------------ the generator writes the slots
def test_generator_tsv_files_load_back_as_the_same_values(tmp_path, monkeypatch):
    doc = _rr_doc()
    out = tmp_path / "ct" / "embedded"
    paths = GEN.write_slot_tsvs(doc["tables"], str(out), "COD test (shipped table)", "test")
    assert paths and all(open(p, encoding="utf-8").read().startswith("# source: COD test") for p in paths)
    want = {t: dict(CR.SLOTS[t]) for t in SW.TABLE_FAMILY}
    _rr_on(monkeypatch, "0", **{CT.ROOT_ENV: tmp_path / "ct"})
    assert CT.check_overrides() == len(paths)
    assert {t: dict(CR.SLOTS[t]) for t in SW.TABLE_FAMILY} == want


def test_generator_refuses_tsv_out_of_a_non_cod_corpus_inside_a_work_tree(tmp_path):
    inside = Path(GEN.__file__).resolve().parents[3] / "tests" / "fixtures" / "weddell_cod"
    with pytest.raises(SystemExit, match="refusing"):
        GEN.main(["build", "--corpus", str(inside), "--source", "CSD 2099.1", "--out", str(tmp_path / "t.json"),
                  "--tsv-out", str(inside / "embedded_never"), "--sample-override", "5"])
    assert not (inside / "embedded_never").exists()


def test_the_licensee_build_rebuilds_the_document():
    from delfin.weddell.tools.calibration import rebuild_tables as RB
    assert "embedded_bands" in RB.TABLES and RB.FILES["embedded_bands"] == SW.TABLE
