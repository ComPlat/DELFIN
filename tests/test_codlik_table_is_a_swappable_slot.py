"""The COD coordinate table: one builder, deterministic bytes, shipped as COD text, swappable.

DELFIN ships the table built from COD (CC0) as gzipped text in delfin/weddell/calibration, s in
whole thousandths (uint16).  A CSD licence holder builds the same table from an own export
(replace) or from both folders (extend) and puts it into the crystal-tables folder (text or npz,
float or uint16), or names it by WEDDELL2_COD_COORD_TABLE.  The tests build small tables from the
two CC0 COD frames of tests/data/cod_coord_golden; the shipped table is only read.
"""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys

import numpy as np
import pytest

import _weddell2_fine_support as sup
from conftest import child_env
import delfin.crystaltables as ct
from delfin.weddell.detectors import cod_coord_likelihood as L

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _cl_corpus(folder, copies=25, seed=3):
    os.makedirs(folder, exist_ok=True)
    rng = np.random.RandomState(seed)
    for name in sup.LOCAL_FRAMES:
        syms, pts = sup.read_frame(name)
        for k in range(copies):
            with open(os.path.join(folder, f"{name[:-4]}_{k:02d}.xyz"), "w", encoding="utf-8") as fh:
                fh.write(sup.xyz_text(syms, pts + rng.normal(0, 0.02, pts.shape)))
    return folder


def _cl_build(tmp_path, *args):
    env = child_env(tmp_path)
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1"})
    out = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cod_coord_build", *map(str, args)],
                         env=env, cwd=ROOT, capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    return out.stdout


def test_the_same_corpus_gives_the_same_bytes_whatever_the_workers(tmp_path):
    src = _cl_corpus(str(tmp_path / "cod"))
    a, b = tmp_path / "a.npz", tmp_path / "b.npz"  # license-guard: allow -- built here from CC0 COD frames
    _cl_build(tmp_path, src, a, "--workers", "1")
    _cl_build(tmp_path, src, b, "--workers", "3")
    assert a.read_bytes() == b.read_bytes()
    meta = L.CodCoordTable(str(a)).meta
    assert meta["spec"] == "cod_coord_v1" and meta["structures_read"] == 2 * 25 and meta["linear_deg"] == 179.0


def test_extend_reads_both_folders_and_exclude_leaves_a_family_out(tmp_path):
    one = _cl_corpus(str(tmp_path / "one"), copies=10, seed=4)
    two = _cl_corpus(str(tmp_path / "two"), copies=10, seed=5)
    both = tmp_path / "both.npz"  # license-guard: allow -- built here from CC0 COD frames
    out = _cl_build(tmp_path, one, two, both)
    assert "read 40," in out
    from delfin.crystaltables.cod_coord_build import heavy_formula
    excl = tmp_path / "exclude.txt"
    excl.write_text(heavy_formula(sup.read_frame(sup.LOCAL_FRAMES[0])[0]) + "\n")
    out = _cl_build(tmp_path, one, tmp_path / "ex.npz", "--exclude", excl)  # license-guard: allow -- built here
    assert "read 10, excluded 10," in out


def test_the_folder_supplies_the_table_and_none_switches_the_folder_off(tmp_path, monkeypatch):
    from delfin.crystaltables import SLOTS, apply_to_environ, resolve_table
    root = tmp_path / "ct"
    (root / "weddell").mkdir(parents=True)
    tab = root / "weddell" / L.TABLE_FILENAME
    _cl_build(tmp_path, _cl_corpus(str(tmp_path / "cod"), copies=5), tab)
    slot = {s.name: s for s in SLOTS}[L.TABLE_FILENAME]
    env = {"DELFIN_CRYSTAL_TABLES_DIR": str(root)}
    assert apply_to_environ(env).get(L.TABLE_ENV_VAR) == str(tab)
    assert resolve_table(slot, {"DELFIN_CRYSTAL_TABLES_DIR": str(root)}) == {"path": str(tab), "source": "folder"}
    monkeypatch.delenv(L.TABLE_ENV_VAR, raising=False)
    monkeypatch.delenv(L.CALIBRATION_DIR_ENV, raising=False)
    monkeypatch.setattr(ct, "DEFAULT_ROOT", str(tmp_path / "absent"))
    monkeypatch.setenv(L.TABLE_DIRS_ENV, str(root))
    assert L._resolve_table_path() == str(tab)
    monkeypatch.setenv(L.TABLE_DIRS_ENV, "none")              # the folder off: the shipped table
    assert L._resolve_table_path() == L.shipped_table_path()
    monkeypatch.setenv(L.TABLE_ENV_VAR, "none")               # the table off
    assert L._resolve_table_path() is None


def test_a_licence_holder_npz_in_the_folder_is_read(tmp_path, monkeypatch):
    root = tmp_path / "ct"
    (root / "weddell").mkdir(parents=True)
    own = root / "weddell" / L.TABLE_FILENAMES[1]
    _cl_build(tmp_path, _cl_corpus(str(tmp_path / "cod"), copies=5), own, "--float")
    for k in (L.TABLE_ENV_VAR, L.CALIBRATION_DIR_ENV):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv(L.TABLE_DIRS_ENV, str(root))
    assert L._resolve_table_path() == str(own)
    assert L.CodCoordTable(str(own)).meta["s_format"] == "float32"


def test_without_an_override_the_slot_and_the_scorer_read_the_shipped_cod_table(tmp_path, monkeypatch):
    """No variable, no folder: the slot resolves to the file in the package, the scorer reads it."""
    from delfin.crystaltables import SLOTS, resolve_table
    slot = {s.name: s for s in SLOTS}[L.TABLE_FILENAME]
    shipped = L.shipped_table_path()
    assert os.path.isfile(shipped) and slot.shipped == shipped
    assert shipped == os.path.join(ROOT, "delfin", "weddell", "calibration", "cod_coord_q.tsv.gz")
    empty = {"HOME": str(tmp_path), "DELFIN_CRYSTAL_TABLES_DIR": str(tmp_path / "absent")}
    assert resolve_table(slot, empty)["path"] == shipped
    for k in (L.TABLE_ENV_VAR, L.CALIBRATION_DIR_ENV):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setattr(ct, "DEFAULT_ROOT", str(tmp_path / "absent"))
    monkeypatch.setenv(L.TABLE_DIRS_ENV, str(tmp_path / "absent"))
    assert L._resolve_table_path() == shipped
    t = L.CodCoordTable(shipped)
    assert t.meta["spec"] == "cod_coord_v1" and t.meta["s_format"] == "uint16" and t.meta["s_per_unit"] == 1000
    assert t.meta["source"].startswith("COD (CC0)") and t.meta["kind"] == "ship"
    with gzip.open(shipped, "rt", encoding="utf-8") as fh:
        head = [next(fh) for _ in range(2)]
    assert head[0].startswith("# source: COD (CC0)") and head[1].startswith("# generator: python -m delfin.crystaltables")
    assert len(t.idx) == t.meta["keys"] and t.s.dtype == np.uint16 and t.s_div == 1000.0  # uint16 in memory


def test_the_record_names_the_table_the_detector_reads(tmp_path, monkeypatch):
    """One resolver: a licence holder's npz in the folder's weddell/, in its root or in
    WEDDELL_CALIBRATION_DIR is recorded as folder/env with its checksum, never as shipped; switch
    off, neither is recorded: nothing reads the table (a file of yours neither), the line is its default."""
    from delfin.crystaltables import SLOTS, resolve_table, tables_provenance
    own = tmp_path / "own.npz"  # license-guard: allow -- built here from CC0 COD frames
    _cl_build(tmp_path, _cl_corpus(str(tmp_path / "cod"), copies=5), own, "--float")
    slot = {s.name: s for s in SLOTS}[L.TABLE_FILENAME]
    rels = ("weddell/" + L.TABLE_FILENAME, "embedded/cod_coord_likelihood.P999.tsv")
    places = {}
    for where in ("weddell", "root", "cal"):
        d = tmp_path / where / ("weddell" if where == "weddell" else "")
        d.mkdir(parents=True, exist_ok=True)
        (d / L.TABLE_FILENAMES[1]).write_bytes(own.read_bytes())
        env = {"HOME": str(tmp_path)}
        if where == "cal":
            env.update(DELFIN_CRYSTAL_TABLES_DIR="none", WEDDELL_CALIBRATION_DIR=str(d))
        else:
            env["DELFIN_CRYSTAL_TABLES_DIR"] = str(tmp_path / where)
        places[where] = (env, str(d / L.TABLE_FILENAMES[1]))
    for where, (env, path) in places.items():
        for k in (L.TABLE_ENV_VAR, L.TABLE_DIRS_ENV, L.CALIBRATION_DIR_ENV):
            monkeypatch.delenv(k, raising=False)
        for k, v in env.items():
            monkeypatch.setenv(k, v)
        assert L._resolve_table_path() == path, where
        reg = resolve_table(slot, env)
        assert reg["path"] == path and reg["source"] == ("env" if where == "cal" else "folder"), where
        on = tables_provenance(dict(env, WEDDELL2_COD_LIKELIHOOD="1"))["tables"]
        assert on[rels[0]].startswith(("folder:", "env:")), (where, on[rels[0]])
        assert rels[1] in on
        off = tables_provenance(env)["tables"]
        assert not any(r in off for r in rels), where    # off: nothing reads the table, the line is default
    clean = {"HOME": str(tmp_path), "DELFIN_CRYSTAL_TABLES_DIR": str(tmp_path / "absent")}
    assert not any(r in tables_provenance(clean)["tables"] for r in rels)   # off, nothing installed: no entry
    on = tables_provenance(dict(clean, WEDDELL2_COD_LIKELIHOOD="1"))["tables"]
    assert on[rels[0]] == "shipped" and on[rels[1]] == "default:COD"


def test_a_malformed_table_warns_once_and_is_not_read_again(tmp_path, monkeypatch, caplog):
    """A table without what the scorer needs: one loud warning, the failed load is remembered, every
    frame unjudged (score None); a table of another spec still raises."""
    src = tmp_path / "f.npz"  # license-guard: allow -- built here from CC0 COD frames
    _cl_build(tmp_path, _cl_corpus(str(tmp_path / "cod"), copies=5), src, "--float")
    z = dict(np.load(str(src), allow_pickle=False))
    meta = json.loads(str(z["meta"]))
    meta["grid"].pop("T")
    z["meta"] = np.array(json.dumps(meta, sort_keys=True))
    bad = tmp_path / "bad.npz"  # license-guard: allow -- a test file built here
    np.savez(str(bad), **z)
    monkeypatch.setenv(L.TABLE_ENV_VAR, str(bad))
    monkeypatch.setattr(L, "_TABLE_CACHE", {})
    monkeypatch.setattr(L, "_WARNED_BAD", set())
    monkeypatch.setattr(L, "_LAST", [None, None])
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    with caplog.at_level("WARNING", logger=L.__name__):
        assert L.get_table() is None and L.get_table() is None
        assert L.verdict_score(syms, pts) is None
        assert L.verdict_score(syms, pts + 0.01) is None
    loud = [r for r in caplog.records if "CANNOT JUDGE" in r.getMessage()]
    assert len(loud) == 1 and "T" in loud[0].getMessage()
    assert L._TABLE_CACHE == {os.path.abspath(str(bad)): None}
    meta["spec"] = "csd_coord_v9"
    z["meta"] = np.array(json.dumps(meta, sort_keys=True))
    other = tmp_path / "other.npz"  # license-guard: allow -- a test file built here
    np.savez(str(other), **z)
    monkeypatch.setenv(L.TABLE_ENV_VAR, str(other))
    with pytest.raises(L.CodTableSpecError):
        L.verdict_score(syms, pts + 0.02)


def test_the_builder_never_reads_the_lockbox(tmp_path):
    """A COD id ending in 0 is left out of every table, with a loud count; other names are read."""
    src = _cl_corpus(str(tmp_path / "cod"), copies=3)
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    for name in ("1000000.xyz", "2023240_x.xyz"):
        (tmp_path / "cod" / name).write_text(sup.xyz_text(syms, pts))
    from delfin.crystaltables.cod_coord_build import is_lockbox_name
    assert is_lockbox_name("2023240_x.xyz") and not is_lockbox_name("2023245.xyz")
    assert not is_lockbox_name("export_frame_10.xyz")      # no leading digits: not a COD id
    env = child_env(tmp_path)
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1"})
    out = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cod_coord_build", src,
                          str(tmp_path / "t.npz"), "--workers", "1"],  # license-guard: allow -- built here
                         env=env, cwd=ROOT, capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "LEFT OUT 2 file(s) whose COD ID ends in 0" in out.stderr
    assert "read 6," in out.stdout


def test_a_frame_the_coordinate_code_cannot_read_stays_unjudged(tmp_path, monkeypatch):
    """Any failure while scoring leaves the frame unjudged (score None, no note); only a table of
    another spec stops the verdict."""
    tab = tmp_path / "t.tsv.gz"
    _cl_build(tmp_path, _cl_corpus(str(tmp_path / "cod"), copies=5), tab)
    monkeypatch.setenv(L.TABLE_ENV_VAR, str(tab))
    monkeypatch.setattr(L, "_LAST", [None, None])

    def broken(*_a, **_k):
        raise RuntimeError("cannot read this frame")
    monkeypatch.setattr(L, "rx_coords", broken)
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    assert L.verdict_score(syms, pts) is None
    assert L.adapt_cod_coord_unusual(syms, pts) == []


def test_text_npz_uint16_and_npz_float_read_as_the_same_table(tmp_path):
    """The three formats of one corpus: same keys, N and bins; s equal to 1/2000 (the uint16 step)."""
    src = _cl_corpus(str(tmp_path / "cod"), copies=8)
    paths = {"text": tmp_path / "t.tsv.gz", "u16": tmp_path / "u.npz",  # license-guard: allow -- built here
             "f32": tmp_path / "f.npz"}  # license-guard: allow -- built here from CC0 COD frames
    _cl_build(tmp_path, src, paths["text"])
    _cl_build(tmp_path, src, paths["u16"])
    _cl_build(tmp_path, src, paths["f32"], "--float")
    tabs = {k: L.CodCoordTable(str(p)) for k, p in paths.items()}
    assert [tabs[k].meta["s_format"] for k in ("text", "u16", "f32")] == ["uint16", "uint16", "float32"]
    ref = tabs["f32"]
    for k in ("text", "u16"):
        t = tabs[k]
        assert sorted(t.idx) == sorted(ref.idx)
        for key, i in t.idx.items():
            j = ref.idx[key]
            assert int(t.n[i]) == int(ref.n[j]) and int(t.nb[i]) == int(ref.nb[j])
            a = t.s_values(int(t.off[i]), int(t.nb[i]))
            b = ref.s_values(int(ref.off[j]), int(ref.nb[j]))
            assert np.max(np.abs(a - b)) <= 0.0005 + 1e-9
    syms, pts = sup.read_frame(sup.LOCAL_FRAMES[0])
    rows = {k: L.cod_score_rows(tabs[k], syms, pts)[0] for k in tabs}
    assert len(rows["text"]) == len(rows["u16"]) == len(rows["f32"])
    assert [r[:3] for r in rows["text"]] == [r[:3] for r in rows["u16"]]


def test_an_old_float_npz_without_a_format_field_still_reads(tmp_path):
    """Override files written before the format field (float s, no s_format) read as float."""
    src = _cl_corpus(str(tmp_path / "cod"), copies=5)
    f = tmp_path / "f.npz"  # license-guard: allow -- built here from CC0 COD frames
    _cl_build(tmp_path, src, f, "--float")
    z = dict(np.load(str(f), allow_pickle=False))
    meta = json.loads(str(z["meta"]))
    meta.pop("s_format")
    z["meta"] = np.array(json.dumps(meta, sort_keys=True))
    old = tmp_path / "old.npz"  # license-guard: allow -- built here from CC0 COD frames
    np.savez(str(old), **z)
    a, b = L.CodCoordTable(str(f)), L.CodCoordTable(str(old))
    assert np.array_equal(np.asarray(a.s), np.asarray(b.s)) and "s_format" not in b.meta


def test_float_into_a_text_table_is_refused_and_an_unknown_format_raises(tmp_path):
    env = child_env(tmp_path)
    env.update({"PYTHONPATH": ROOT, "OMP_NUM_THREADS": "1"})
    out = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cod_coord_build", str(tmp_path),
                          str(tmp_path / "x.tsv.gz"), "--float"], env=env, cwd=ROOT, capture_output=True,
                         text=True, timeout=600)
    assert out.returncode != 0 and "--float" in out.stderr
    with pytest.raises(ValueError):
        L.decode_s(np.zeros(3), {"s_format": "int8"})


def test_a_table_of_another_spec_is_refused(tmp_path, monkeypatch):
    bad = tmp_path / "bad.npz"  # license-guard: allow -- a test file, no data
    np.savez(bad, meta=np.array(json.dumps({"spec": "other"})))
    monkeypatch.setenv(L.TABLE_ENV_VAR, str(bad))
    with pytest.raises(ValueError):
        L.get_table()
