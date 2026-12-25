"""Every embedded default the register exports reads back as itself.

The documented route for a licence holder: ``delfin crystal-tables
export-defaults DIR``, edit the values, install the folder. Before the
values are edited that folder must change nothing: every routed module
imports with it (no slot refuses its own export) and every slot reads back
exactly the default the code ships.

Two review findings of wave cod-reg-2412 broke this for single slots and
are pinned here for all of them at once:

* ``_md_cutoff_table.IDEAL_MD`` was registered and then grown in place by
  its lanthanide/main-group extension rows, so the export carried keys the
  slot's default did not have and the reload refused the file at import
  (cr4-ml review F2);
* a tuple-valued dict holding a plain number in one row exported a one-field
  row its own reader refused (cr4-angles review R1).

The child processes run with conftest child_env (a private HOME, no
crystal-tables folder of the host), the probe is a file under tmp_path.
"""
import json
import subprocess
import sys
from pathlib import Path

from conftest import child_env

REPO = Path(__file__).resolve().parents[1]

_PROBE = r'''
import json, sys
from delfin.crystaltables import cli, _EMBEDDED, _EMBEDDED_DEFAULTS, table, tables_provenance
cli._import_embedded_modules()
out = {"n": 0, "bad": [], "not_folder": []}
prov = tables_provenance()["tables"]
for name, slot in sorted(_EMBEDDED.items()):
    default = _EMBEDDED_DEFAULTS[slot.rel]
    back = table(name[:-len(".tsv")], default=default)
    out["n"] += 1
    if back != default or type(back) is not type(default):
        out["bad"].append(name)
    if not str(prov.get(slot.rel, "")).startswith("folder:"):
        out["not_folder"].append(name)
print("__RESULT__" + json.dumps(out))
'''


def _env(tmp_path, **extra):
    env = child_env(tmp_path)
    for k in list(env):
        if k.startswith("DELFIN_TABLE_") or k in ("DELFIN_CRYSTAL_TABLES_DIR",
                                                  "WEDDELL_CALIBRATION_DIR"):
            env.pop(k)
    env["PYTHONPATH"] = str(REPO) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env.update(extra)
    return env


def test_the_exported_folder_reads_back_every_default(tmp_path):
    root = tmp_path / "tables"
    exp = subprocess.run(
        [sys.executable, "-m", "delfin.crystaltables.cli", "export-defaults",
         str(root / "embedded")],
        env=_env(tmp_path), cwd=REPO, capture_output=True, text=True, timeout=600)
    assert exp.returncode == 0, exp.stderr[-2000:]
    written = sorted((root / "embedded").glob("*.tsv"))
    assert len(written) > 50, f"only {len(written)} embedded defaults exported"
    probe = tmp_path / "read_back_probe.py"
    probe.write_text(_PROBE, encoding="utf-8")
    r = subprocess.run([sys.executable, str(probe)],
                       env=_env(tmp_path, DELFIN_CRYSTAL_TABLES_DIR=str(root)),
                       cwd=REPO, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-3000:]
    res = json.loads(r.stdout.split("__RESULT__", 1)[1])
    assert res["n"] == len(written), res
    assert not res["bad"], f"slots that do not read back as their default: {res['bad']}"
    assert not res["not_folder"], f"slots not read from the folder: {res['not_folder']}"


def test_a_default_grown_after_registration_exports_as_registered(tmp_path, monkeypatch):
    """The export writes the default as it was when table() registered it,
    not what a module later added to the same object in place."""
    from delfin import crystaltables as CT
    grown = {("Zz", "Q"): 1.5}
    monkeypatch.delenv("DELFIN_CRYSTAL_TABLES_DIR", raising=False)
    before = list(CT.SLOTS)
    try:
        bound = CT.table("test_grown_default", default=grown, source="COD")
        assert bound is grown                       # identity, as always
        grown[("Zz", "R")] = 2.5                    # the module grows its dict
        CT.embedded_defaults_tsv(str(tmp_path))
        text = (tmp_path / "test_grown_default.tsv").read_text(encoding="utf-8")
        assert "Zz-Q\t1.5" in text and "Zz-R" not in text, text
    finally:
        CT.SLOTS[:] = before
        CT._EMBEDDED.pop("test_grown_default.tsv", None)
        CT._EMBEDDED_DEFAULTS.pop("embedded/test_grown_default.tsv", None)
        CT._EMBEDDED_SOURCE.pop("embedded/test_grown_default.tsv", None)


def test_a_mixed_tuple_dict_round_trips_and_keeps_each_rows_shape(tmp_path, monkeypatch):
    """A tuple-valued dict with one plain-number row exports a one-field row
    for it; reading back gives the number for that key and the band for the
    others, and a band row cut short is still refused."""
    from delfin import crystaltables as CT
    mixed = {"N": (11.6, 28.0), "O": 3.0}
    before = list(CT.SLOTS)
    try:
        CT.table("test_mixed_shape", default=mixed, source="COD")
        CT.embedded_defaults_tsv(str(tmp_path / "embedded"))
        monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
        back = CT.table("test_mixed_shape", default=mixed, source="COD")
        assert back == mixed and isinstance(back["O"], float), back
        bad = tmp_path / "bad.tsv"
        bad.write_text("N\t11.6\nO\t3.0\n", encoding="utf-8")
        monkeypatch.setenv("DELFIN_TABLE_TEST_MIXED_SHAPE", str(bad))
        try:
            CT.table("test_mixed_shape", default=mixed, source="COD")
        except ValueError as exc:
            assert "refused" in str(exc)
        else:
            raise AssertionError("a band row with one value was half-read")
    finally:
        CT.SLOTS[:] = before
        CT._EMBEDDED.pop("test_mixed_shape.tsv", None)
        CT._EMBEDDED_DEFAULTS.pop("embedded/test_mixed_shape.tsv", None)
        CT._EMBEDDED_SOURCE.pop("embedded/test_mixed_shape.tsv", None)


def test_the_lone_pair_calibration_writes_a_file_its_slot_reads(tmp_path, monkeypatch):
    """cr4-ml review F1: the calibrate mode wrote one file keyed by constant
    names, which no scalar slot can read. It now writes one override file per
    measured slot, and that file loads through table()."""
    from delfin.crystaltables import table
    from delfin.weddell.detectors import find_lone_pair_coordination as lp
    files = lp._slot_files_from_calibration([300.0, 320.0, 330.0, 341.0], source="test")
    assert list(files) == ["find_lone_pair_coordination._SUM3_THR.tsv"], files
    p = tmp_path / "find_lone_pair_coordination._SUM3_THR.tsv"
    p.write_text(files[p.name], encoding="utf-8")
    monkeypatch.setenv("DELFIN_TABLE_FIND_LONE_PAIR_COORDINATION._SUM3_THR", str(p))
    got = table("find_lone_pair_coordination._SUM3_THR", lp._SUM3_THR)
    assert isinstance(got, float) and got == 341.0, got
    assert lp._slot_files_from_calibration([]) == {}
