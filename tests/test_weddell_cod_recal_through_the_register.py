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


FIXTURES = Path(GEN.__file__).resolve().parents[3] / "tests" / "fixtures" / "weddell_cod"


def _rr_csd_build(out, *extra):
    return GEN.main(["build", "--corpus", str(FIXTURES), "--source", "CSD 2099.1 (synthetic label)",
                     "--out", str(out), "--sample-override", "5", *map(str, extra)])


def _rr_git_init(path):
    import subprocess
    subprocess.run(["git", "init", "-q", str(path)], check=True)
    return path


def test_a_csd_build_outside_every_repository_is_written(tmp_path):
    """The licensee path: a CSD label into a folder that no git repository holds (git itself answers
    "not a git repository" there, with the exit code safe_git also uses for a refusal)."""
    (tmp_path / "out").mkdir()
    assert not GEN._in_git_work_tree(str(tmp_path / "out" / "t.json"))
    assert _rr_csd_build(tmp_path / "out" / "t.json", "--tsv-out", tmp_path / "out" / "embedded") == 0
    assert json.loads((tmp_path / "out" / "t.json").read_text())["source"].startswith("CSD 2099.1")


def test_generator_refuses_tsv_out_of_a_non_cod_corpus_inside_a_work_tree(tmp_path):
    """--out is allowed (outside every repository); only --tsv-out lies in a work tree, and that alone refuses."""
    repo = _rr_git_init(tmp_path / "repo")
    with pytest.raises(SystemExit, match="refusing to write .*embedded_never"):
        _rr_csd_build(tmp_path / "t.json", "--tsv-out", repo / "embedded_never")
    assert not (repo / "embedded_never").exists() and not (tmp_path / "t.json").exists()
    with pytest.raises(SystemExit, match="refusing"):           # the repository itself, also for --tsv-out
        _rr_csd_build(tmp_path / "t.json", "--tsv-out", FIXTURES / "embedded_never")
    assert not (FIXTURES / "embedded_never").exists()


def test_generator_refuses_a_symlink_into_a_work_tree(tmp_path):
    repo = _rr_git_init(tmp_path / "repo")
    (tmp_path / "link").symlink_to(repo)
    with pytest.raises(SystemExit, match="refusing"):
        _rr_csd_build(tmp_path / "link" / "t.json")
    assert not (repo / "t.json").exists()


@pytest.mark.parametrize("where", ["argv_for", "run"])
def test_a_safe_git_refusal_counts_as_a_work_tree(tmp_path, monkeypatch, where):
    """safe_git cannot make the repository's configuration safe: the guard assumes a work tree (refuses)."""
    import subprocess
    from delfin.agent import safe_git
    if where == "argv_for":
        def _rr_refused_argv(*a, **k):
            raise safe_git.Refused("synthetic refusal")
        monkeypatch.setattr(safe_git, "argv_for", _rr_refused_argv)
    else:
        monkeypatch.setattr(safe_git, "run", lambda args, cwd, **k: subprocess.CompletedProcess(
            list(args), safe_git.REFUSED, "", "synthetic refusal"))
    assert GEN._in_git_work_tree(str(tmp_path / "t.json"))
    with pytest.raises(SystemExit, match="refusing"):
        _rr_csd_build(tmp_path / "t.json")
    assert not (tmp_path / "t.json").exists()


def test_the_crystal_tables_build_of_a_csd_corpus_completes(tmp_path):
    """delfin crystal-tables build (weddell part, a CSD label, a folder outside the repository) runs every
    WEDDELL generator, the COD-recal document last, and writes GENERATED.tsv and the manifest."""
    from delfin.crystaltables import cli as CTC
    export = tmp_path / "export"
    export.mkdir()
    for p in FIXTURES.glob("*.xyz"):
        (export / p.name).write_bytes(p.read_bytes())
    out = tmp_path / "tables"
    assert CTC.main(["build", "--csd-export", str(export), "--out", str(out), "--only", "weddell",
                     "--source-label", "CSD 2099.1 (synthetic label)", "--workers", "1"]) == 0
    generated = (out / "weddell" / "GENERATED.tsv").read_text(encoding="utf-8")
    assert SW.TABLE in generated and (out / "weddell" / SW.TABLE).is_file()
    assert (out / CT.MANIFEST_NAME).is_file()


def test_the_licensee_build_rebuilds_the_document():
    from delfin.weddell.tools.calibration import rebuild_tables as RB
    assert "embedded_bands" in RB.TABLES and RB.FILES["embedded_bands"] == SW.TABLE


# ------------------------------------------------------------------ the record of a licensee folder
def _rr_licensee_folder(tmp_path, with_document):
    """A complete licensee folder of main's file set (every shipped file table, a CSD MANIFEST); the
    COD-recal document only when asked. File contents are placeholders: the record reads markers, not values."""
    folder = tmp_path / "ct"
    for area in ("manta", "weddell", "ranking"):
        (folder / area).mkdir(parents=True)
    n = 0
    for s in CT.SLOTS:
        if s.kind in ("file", "weddell_file") and s.shipped and not s.name.startswith("+"):
            if s.name == SW.TABLE and not with_document:
                continue
            (folder / s.area / s.name).write_text("placeholder\n", encoding="utf-8")
            # the COD coordinate table is recorded only with WEDDELL2_COD_LIKELIHOOD=1 (off here)
            n += s.name != CT.COD_COORD_SLOT
    (folder / CT.MANIFEST_NAME).write_text(json.dumps({"schema": 1, "csd_version": "2026.1", "mode": "replace"}),
                                           encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if not k.startswith(("DELFIN_TABLE_", "WEDDELL_"))}
    env[CT.ROOT_ENV] = str(folder)
    return env, n


def test_a_licensee_folder_of_mains_files_keeps_its_summary_with_the_switch_off(tmp_path):
    env, n = _rr_licensee_folder(tmp_path, with_document=False)
    env[SW.SWITCH] = "0"
    prov = CT.tables_provenance(env)
    # as on main: the folder's own label, every file table from the folder (weddell/ itself counts too)
    assert prov["summary"] == {"source": "CSD 2026.1", "mode": "replace", "slots_from_folder": n + 1,
                               "modes": {"replace": n}}
    assert prov["tables"]["weddell/" + SW.TABLE] == "shipped" and "cod_recal" not in prov
    env[SW.SWITCH] = "ml,rest,torsion,angle,h"         # on: the shipped COD document is read next to it
    assert CT.tables_provenance(env)["summary"]["source"] == "mixed"


def test_a_licensee_folder_with_the_document_is_csd_with_the_switch_on(tmp_path):
    env, n = _rr_licensee_folder(tmp_path, with_document=True)
    env[SW.SWITCH] = "ml,rest,torsion,angle,h"
    summary = CT.tables_provenance(env)["summary"]
    assert summary["source"] == "CSD 2026.1" and summary["modes"] == {"replace": n}


@pytest.mark.parametrize("where", ["WEDDELL_CALIBRATION_DIR", "folder"])
def test_the_slots_of_a_whole_licensee_document_name_that_document(tmp_path, monkeypatch, where):
    doc = _rr_doc()
    doc["source"] = "CSD 2099.1 (synthetic, COD-derived test document)"
    doc["tables"]["conj_type_thr"]["values"]["enone"] = 89.95
    if where == "folder":
        cal = tmp_path / "ct" / "weddell"
        monkeypatch.setenv(CT.ROOT_ENV, str(tmp_path / "ct"))
        # as delfin's start does for an installed folder (crystaltables.apply_to_environ)
        monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(cal))
    else:
        cal = tmp_path / "cal"
        monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(cal))
    cal.mkdir(parents=True)
    (cal / SW.TABLE).write_text(json.dumps(doc), encoding="utf-8")
    _rr_on(monkeypatch, "torsion")
    assert CR.SLOTS["conj_type_thr"]["enone"] == 89.95
    tabs = CT.tables_provenance()["tables"]
    used = tabs["weddell/" + SW.TABLE]
    assert used.startswith("folder:" if where == "folder" else "env:")
    for t in SW.TABLE_FAMILY:
        assert tabs[f"embedded/{SW.SLOT_PREFIX}{t}.tsv"] == used, t


def test_the_shipped_document_keeps_the_cod_label():
    """WEDDELL_CALIBRATION_DIR set to the shipped folder (this file's fixture) is the COD document."""
    tabs = CT.tables_provenance()["tables"]
    assert all(tabs[f"embedded/{SW.SLOT_PREFIX}{t}.tsv"] == "default:COD" for t in SW.TABLE_FAMILY)


def test_a_replace_file_must_name_every_key_of_the_cod_default(tmp_path, monkeypatch):
    """A CSD table with fewer keys is an extend file; as a replace file it is refused."""
    rows = dict(CR.SLOTS["conj_type_thr"])
    rows.pop(sorted(rows)[0])
    p = _rr_tsv(tmp_path, "conj_type_thr", sorted(rows.items()), mode="replace")
    monkeypatch.setenv("DELFIN_TABLE_COD_RECAL.CONJ_TYPE_THR", str(p))
    with pytest.raises(TableOverrideError):
        importlib.reload(CR)
    p.write_text(p.read_text(encoding="utf-8").replace("# mode: replace", "# mode: extend"), encoding="utf-8")
    importlib.reload(CR)
    assert CR.SLOTS["conj_type_thr"] == {**CR._as_detector("conj_type_thr", CR._slot_values(
        "conj_type_thr", _rr_doc()), False), **rows}
