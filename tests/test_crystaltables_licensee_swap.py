"""The licensee swap path of the crystal-tables register, end to end.

A holder of a CSD licence swaps DELFIN's COD tables and its CSD-legacy
embedded constants for their own (docs/crystal_tables.md). An independent
review of wave cod-reg-2412 found that path broken in ways the default run
never shows; each finding is pinned here:

1. the provenance record and the judge's cache key saw only the embedded
   slots the calling process had imported -- the judge parent imports no
   detector, so an installed override changed the verdict but not the key;
2. ``--mode extend`` was a label only: a partial file was refused;
3. a malformed override switched detectors off in silence (the runners
   tolerate a failing detector);
4. generators wrote the old defaults, labelled CSD-legacy, into the corpus;
5. a folder file beat the explicit DELFIN_FFFREE_INTERLIG_PAIR_FACTOR;
6. resolve_table ignored WEDDELL_CALIBRATION_DIR for the weddell files;
7. the summary said COD while CSD-labelled overrides were active;
8. find_coord_angle_rmsd's tsv_out was not wired and its file did not load;
9. the geometry-reference fallback note had no consumer (now a one-time
   warning, pinned in test_geom_reference_backend_optin.py);
plus the nits: a shell-safe alias for dotted variable names, int constants
refusing non-integral values, scalar variable slots not shown as missing.

Children run with conftest child_env (a private HOME); probes are files
under tmp_path.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import child_env

from delfin import crystaltables as CT
from delfin.crystaltables import (TableOverrideError, check_overrides, embedded_source,
                                  installed_overrides, resolve_table, table,
                                  tables_provenance, tables_provenance_summary, tables_status)

REPO = Path(__file__).resolve().parents[1]


def _swap_child_env(tmp_path, **extra):
    env = child_env(tmp_path)
    for k in list(env):
        if k.startswith("DELFIN_TABLE_") or k in ("DELFIN_CRYSTAL_TABLES_DIR",
                                                  "WEDDELL_CALIBRATION_DIR",
                                                  "DELFIN_FFFREE_INTERLIG_PAIR_FACTOR",
                                                  "DELFIN_GEOM_REF"):
            env.pop(k)
    env["PYTHONPATH"] = str(REPO) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env.update(extra)
    return env


def _run_swap_probe(tmp_path, probe, *args, env=None, timeout=600):
    script = tmp_path / "probe_script.py"
    script.write_text(probe)
    return subprocess.run([sys.executable, str(script), *args],
                          env=env or _swap_child_env(tmp_path),
                          capture_output=True, text=True, timeout=timeout, cwd=str(tmp_path))


def _swap_probe_result(r):
    for line in r.stdout.splitlines():
        if line.startswith("__RESULT__"):
            return json.loads(line[len("__RESULT__"):])
    raise AssertionError(f"no result (exit {r.returncode}):\n{r.stdout[-2000:]}\n{r.stderr[-3000:]}")


# --- 1. provenance and cache key do not depend on what the parent imported ----------------

_PARENT = r'''
import json, os, sys
root = sys.argv[1]
from delfin.common import weddell_judge as J
from delfin import cli_manta
env = J._judge_child_env("default")
t1 = J._crystal_tables_used(env)
fp1 = J._judge_fingerprint("full", "C", "default", env, t1)
m1 = cli_manta._crystal_tables_used({})
os.makedirs(os.path.join(root, "embedded"), exist_ok=True)
with open(os.path.join(root, "embedded", "torsion_band._PI_LAW_POOLED.tsv"), "w") as fh:
    fh.write("# source: CSD 2099.1 (test)\nvalue\t10.0 2.0\n")
t2 = J._crystal_tables_used(env)
fp2 = J._judge_fingerprint("full", "C", "default", env, t2)
m2 = cli_manta._crystal_tables_used({})
det = sorted(m for m in sys.modules if m.startswith("delfin.weddell.detectors."))
print("__RESULT__" + json.dumps({"t1": t1, "t2": t2, "fp_same": fp1 == fp2, "m1": m1, "m2": m2,
                                 "detectors_imported": det}))
'''


def test_judge_and_manta_parents_record_an_embedded_override(tmp_path):
    root = tmp_path / "ct"
    root.mkdir()
    r = _run_swap_probe(tmp_path, _PARENT, str(root),
                        env=_swap_child_env(tmp_path, DELFIN_CRYSTAL_TABLES_DIR=str(root)))
    out = _swap_probe_result(r)
    rel = "embedded/torsion_band._PI_LAW_POOLED.tsv"
    # without the override the parent already knows every embedded slot ...
    assert out["t1"]["tables"][rel] == "default:CSD-legacy"
    assert out["t1"]["csd_legacy_defaults"] > 100
    # ... and with it records the file, so the cache key changes
    assert out["t2"]["tables"][rel].startswith("folder:")
    assert out["t2"]["summary"]["slots_from_folder"] >= 1
    assert out["t2"]["csd_legacy_defaults"] == out["t1"]["csd_legacy_defaults"] - 1
    assert not out["fp_same"], "an installed override must change the judge's cache key"
    assert out["m2"]["tables"][rel].startswith("folder:")
    assert out["m2"]["summary"]["slots_from_folder"] >= 1
    # and none of it needed a detector import in the parent
    assert out["detectors_imported"] == []


def test_the_static_slot_list_is_the_registry(tmp_path):
    """_embedded_slots.py equals what importing every listed module registers."""
    r = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cli", "slot-list"],
                       env=_swap_child_env(tmp_path), capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-3000:]
    shipped = (REPO / "delfin" / "crystaltables" / "_embedded_slots.py").read_text(encoding="utf-8")
    assert r.stdout == shipped, (
        "the static embedded slot list is stale: run "
        "python -m delfin.crystaltables.cli slot-list --write")


def test_every_module_calling_table_is_listed():
    from delfin.crystaltables._embedded_slots import EMBEDDED_MODULES
    pat = re.compile(r"from delfin\.crystaltables import [^\n]*\btable\b")
    found = set()
    for p in (REPO / "delfin").rglob("*.py"):
        if "crystaltables" in p.parts:
            continue
        if pat.search(p.read_text(encoding="utf-8", errors="replace")):
            found.add(".".join(p.relative_to(REPO).with_suffix("").parts))
    assert found == set(EMBEDDED_MODULES), (found ^ set(EMBEDDED_MODULES))


def test_provenance_summary_counts_without_imports(tmp_path):
    probe = (r'''
import json, sys
from delfin.crystaltables import tables_provenance_summary
print("__RESULT__" + json.dumps(tables_provenance_summary()))
''')
    out = _swap_probe_result(_run_swap_probe(tmp_path, probe))
    from delfin.crystaltables._embedded_slots import EMBEDDED_SLOTS
    assert out["total"] == len(EMBEDDED_SLOTS)
    assert out["csd_legacy"] == sum(1 for _n, s in EMBEDDED_SLOTS if s == "CSD-legacy")
    assert tables_provenance_summary()["csd_legacy"] >= out["csd_legacy"]


# --- 2. replace and extend ------------------------------------------------------------------

_BAND = {"N": (11.6, 28.0), "C": (12.2, 25.0), "*": (11.8, 28.5)}


def test_extend_keeps_default_rows_and_adds_new_ones(tmp_path, monkeypatch):
    p = tmp_path / "band.tsv"
    p.write_text("# source: CSD test\n# mode: extend\nN\t10.0\t20.0\nSe\t15.0\t40.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_BAND", str(p))
    got = table("test_swap_band", default=_BAND, source="CSD-legacy")
    assert got == {"N": (10.0, 20.0), "C": (12.2, 25.0), "*": (11.8, 28.5), "Se": (15.0, 40.0)}


def test_replace_refuses_a_partial_file(tmp_path, monkeypatch):
    p = tmp_path / "band.tsv"
    p.write_text("N\t10.0\t20.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_BAND2", str(p))
    with pytest.raises(TableOverrideError, match=r"test_swap_band2.*missing keys: C, \*"):
        table("test_swap_band2", default=_BAND, source="CSD-legacy")


def test_the_manifest_mode_applies_to_the_folder(tmp_path, monkeypatch):
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "test_swap_pairs.tsv").write_text("C-N\t1.30\nC-Se\t1.95\n")
    (root / "MANIFEST.json").write_text(json.dumps({"mode": "extend", "files": {}}))
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(root))
    default = {("C", "N"): 1.47, ("C", "O"): 1.43}
    got = table("test_swap_pairs", default=default, source="CSD-legacy")
    assert got == {("C", "N"): 1.30, ("C", "O"): 1.43, ("C", "Se"): 1.95}
    # the entry of the file wins over the folder mode
    (root / "MANIFEST.json").write_text(json.dumps(
        {"mode": "extend", "files": {"embedded/test_swap_pairs.tsv": {"mode": "replace"}}}))
    with pytest.raises(TableOverrideError, match="missing keys: C-O"):
        table("test_swap_pairs", default=default, source="CSD-legacy")


def test_scalar_and_tuple_read_the_same_in_both_modes(tmp_path, monkeypatch):
    p = tmp_path / "s.tsv"
    p.write_text("# mode: extend\nvalue\t0.5\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_SCALAR", str(p))
    assert table("test_swap_scalar", default=0.7) == 0.5
    q = tmp_path / "t.tsv"
    q.write_text("# mode: extend\nvalue\t1.0 2.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_TUPLE", str(q))
    assert table("test_swap_tuple", default=(3.0, 4.0)) == (1.0, 2.0)


def test_an_unknown_mode_is_refused(tmp_path, monkeypatch):
    p = tmp_path / "s.tsv"
    p.write_text("# mode: merge\nvalue\t0.5\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_BADMODE", str(p))
    with pytest.raises(TableOverrideError, match="unknown mode 'merge'"):
        table("test_swap_badmode", default=0.7)


def test_build_records_the_mode_per_file_and_summary_reports_it(tmp_path, clean_env):
    from delfin.crystaltables import cli
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "torsion_band._PI_LAW.tsv").write_text("# source: CSD test\nC-C\t1.0\t2.0\n")
    (root / "embedded" / "find_angle_realism._PHI_SLOPE.tsv").write_text(
        "# source: CSD test\n# mode: replace\nvalue\t0.9\n")
    man = cli.write_manifest(root, "CSD test", "2099.1", {}, mode="extend")
    files = json.loads(man.read_text())["files"]
    assert files["embedded/torsion_band._PI_LAW.tsv"]["mode"] == "extend"
    assert files["embedded/find_angle_realism._PHI_SLOPE.tsv"]["mode"] == "replace"
    env = dict(clean_env, DELFIN_CRYSTAL_TABLES_DIR=str(root))
    prov = tables_provenance(env)
    assert prov["modes"] == {"embedded/torsion_band._PI_LAW.tsv": "extend",
                             "embedded/find_angle_realism._PHI_SLOPE.tsv": "replace"}
    assert prov["summary"]["mode"] == "mixed"
    assert prov["summary"]["modes"] == {"extend": 1, "replace": 1}
    rc, rep = cli.verify_folder(root)
    assert rep["files"]["embedded/torsion_band._PI_LAW.tsv"]["match"] == "embedded"
    assert not [p for p in rep["problems"] if p.startswith("embedded/")], rep["problems"]


# --- 3. a malformed override fails loud -----------------------------------------------------

_FRAME = "Cu 0 0 0\nN 2.0 0 0\nN -2.0 0 0\nN 0 2.0 0\nN 0 -2.0 0\n"

_MALFORMED = r'''
import json, sys
sys.path.insert(1, sys.argv[1] + "/delfin/weddell/detectors")
out = {}
try:
    from delfin.weddell.detectors import run_all_detectors as R
    R._per_frame_metrics(sys.argv[2], "")
    out["per_frame"] = "no error"
except Exception as exc:
    out["per_frame"] = f"{type(exc).__name__}: {exc}"
try:
    import numpy as np
    from delfin.weddell.detectors import full_verdict as FV
    rows = [l.split() for l in sys.argv[2].strip().splitlines()]
    FV.run_full([r[0] for r in rows], np.array([[float(x) for x in r[1:]] for r in rows]))
    out["full"] = "no error"
except Exception as exc:
    out["full"] = f"{type(exc).__name__}: {exc}"
print("__RESULT__" + json.dumps(out))
'''


def test_a_malformed_override_stops_the_reading(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("value\tnot-a-number\n")
    env = _swap_child_env(tmp_path, **{"DELFIN_TABLE_ANGLE_TOL_DEG": str(bad)})
    out = _swap_probe_result(_run_swap_probe(tmp_path, _MALFORMED, str(REPO), _FRAME, env=env))
    for key in ("per_frame", "full"):
        assert out[key].startswith("TableOverrideError"), out
        assert "angle_tol_deg" in out[key] and str(bad) in out[key], out


def test_an_override_nothing_reads_is_refused(tmp_path):
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "no_such_constant.tsv").write_text("value\t1\n")
    with pytest.raises(TableOverrideError, match="no_such_constant"):
        check_overrides({"DELFIN_CRYSTAL_TABLES_DIR": str(root), "HOME": str(tmp_path)})


def test_no_override_checks_nothing_and_imports_nothing(tmp_path):
    probe = r'''
import json, sys
from delfin.crystaltables import check_overrides
before = set(sys.modules)
n = check_overrides()
print("__RESULT__" + json.dumps({"n": n, "new": sorted(set(sys.modules) - before)}))
'''
    assert _swap_probe_result(_run_swap_probe(tmp_path, probe)) == {"n": 0, "new": []}


def test_installed_overrides_finds_both_spellings(tmp_path):
    env = {"HOME": str(tmp_path), "DELFIN_CRYSTAL_TABLES_DIR": "none",
           "DELFIN_TABLE_FIND_ANGLE_REALISM__P3_CUT": "/x.tsv"}
    assert installed_overrides(env) == [("find_angle_realism._P3_CUT", "/x.tsv")]


# --- 4. generators write measured values only, to the place they are told ----------------

def test_angle_realism_generator_writes_only_measured_rows(tmp_path, monkeypatch):
    from delfin.weddell.detectors import find_angle_realism as FAR
    files = FAR._slot_files_from_calibration(
        {"_P3_CUT": {"N": [float(i % 40) for i in range(1000)], "Bi": [1.0] * 5},
         "_PYR_CUT": {}}, "CSD 2099.1 (test)", "test")
    assert list(files) == ["find_angle_realism._P3_CUT.tsv"]
    text = files["find_angle_realism._P3_CUT.tsv"]
    assert text.startswith("# source: CSD 2099.1 (test)\n") and "CSD-legacy" not in text
    assert "Bi\t" not in text                        # n < 30: not measured
    p = tmp_path / "p3.tsv"
    p.write_text(text)
    monkeypatch.setenv("DELFIN_TABLE_FIND_ANGLE_REALISM._P3_CUT", str(p))
    got = table("find_angle_realism._P3_CUT", default=FAR._P3_CUT, source="CSD-legacy")
    assert got["N"] == (36.0, 39.0)
    assert ({k: v for k, v in got.items() if k != "N"}
            == {k: v for k, v in FAR._P3_CUT.items() if k != "N"})


def _write_aqua_copper(path: Path) -> None:
    # Cu with two aqua donors: M-O-H about 125 deg
    path.write_text("5\nx\nCu 0 0 0\nO 1.95 0 0\nH 2.50 0.79 0\nO -1.95 0 0\nH -2.50 0.79 0\n")


def test_donor_h_generator_writes_measured_fold_to_the_output_folder(tmp_path):
    from delfin.weddell.detectors import find_donor_h_toward_metal as DH
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    for i in range(3):
        _write_aqua_copper(corpus / f"c{i}.xyz")
    out = tmp_path / "out"
    DH.calibrate(corpus, sample=0, tsv_out=out, source="CSD 2099.1 (test)")
    assert sorted(p.name for p in corpus.iterdir()) == ["c0.xyz", "c1.xyz", "c2.xyz"]
    assert sorted(p.name for p in out.iterdir()) == ["find_donor_h_toward_metal.FOLD_DEG.tsv"]
    text = (out / "find_donor_h_toward_metal.FOLD_DEG.tsv").read_text()
    assert text.startswith("# source: CSD 2099.1 (test)\n") and "CSD-legacy" not in text
    val = float(text.strip().splitlines()[-1].split("\t")[1])
    assert 100.0 < val < 140.0


def _write_co_octahedron(path: Path, bend: float) -> None:
    path.write_text("7\nx\nCo 0 0 0\nN 2.0 0 0\nN -2.0 0 0\nN 0 2.0 0\n"
                    f"N 0 -2.0 {bend}\nN 0 0 2.0\nN 0 0 -2.0\n")


def test_coord_angle_generator_file_loads(tmp_path, monkeypatch):
    from delfin.weddell.detectors import find_coord_angle_rmsd as CAR
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    for i in range(4):
        _write_co_octahedron(corpus / f"o{i}.xyz", 0.1 * i)
    out = tmp_path / "out"
    CAR.calibrate(corpus, sample=0, tsv_out=out, source="CSD 2099.1 (test)")
    f = out / "find_coord_angle_rmsd.PER_SHAPE_FLAG.tsv"
    text = f.read_text()
    assert "# mode: extend" in text and "CSD-legacy" not in text
    rows = [ln.split("\t")[0] for ln in text.splitlines() if ln and not ln.startswith("#")]
    assert rows and set(rows) <= set(CAR.PER_SHAPE_FLAG)
    monkeypatch.setenv("DELFIN_TABLE_FIND_COORD_ANGLE_RMSD.PER_SHAPE_FLAG", str(f))
    got = table("find_coord_angle_rmsd.PER_SHAPE_FLAG", CAR.PER_SHAPE_FLAG, source="CSD-legacy")
    assert set(got) == set(CAR.PER_SHAPE_FLAG)


# --- 5. the explicit interligand variable wins -------------------------------------------

_IL = r'''
import json, sys
from delfin.manta import converter_backend as CB
print("__RESULT__" + json.dumps({"f": CB._IL_CLASH_FACTOR}))
'''


def test_explicit_interlig_variable_beats_the_folder(tmp_path):
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "interlig_pair_factor.tsv").write_text("value\t0.5\n")
    env = _swap_child_env(tmp_path, DELFIN_CRYSTAL_TABLES_DIR=str(root),
                          DELFIN_FFFREE_INTERLIG_PAIR_FACTOR="0.66")
    assert _swap_probe_result(_run_swap_probe(tmp_path, _IL, env=env)) == {"f": 0.66}
    env.pop("DELFIN_FFFREE_INTERLIG_PAIR_FACTOR")
    assert _swap_probe_result(_run_swap_probe(tmp_path, _IL, env=env)) == {"f": 0.5}


def test_export_never_writes_the_variable_value(tmp_path):
    out = tmp_path / "exp"
    env = _swap_child_env(tmp_path, DELFIN_FFFREE_INTERLIG_PAIR_FACTOR="0.66")
    r = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cli", "export-defaults", str(out)],
                       env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-3000:]
    assert (out / "interlig_pair_factor.tsv").read_text().splitlines()[-1] == "value\t0.7"


# --- 6./7. weddell files and the summary label -------------------------------------------

def test_resolve_table_reads_weddell_calibration_dir_first(tmp_path, clean_env):
    slot = next(s for s in CT.SLOTS if s.env is None and s.area == "weddell")
    wdir = tmp_path / "wcal"
    wdir.mkdir()
    (wdir / slot.name).write_text("{}" if slot.name.endswith(".json") else "# x\n")
    got = resolve_table(slot, dict(clean_env, WEDDELL_CALIBRATION_DIR=str(wdir)))
    assert got == {"path": str(wdir / slot.name), "source": "env"}
    # a calibration dir without this file: the shipped table, as _config does
    other = tmp_path / "empty"
    other.mkdir()
    assert resolve_table(slot, dict(clean_env, WEDDELL_CALIBRATION_DIR=str(other)))["source"] == "shipped"


def test_summary_names_the_override_corpus(tmp_path, clean_env):
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "torsion_band._PI_LAW_POOLED.tsv").write_text(
        "# source: CSD 2099.1 (test); licensed\nvalue\t10.0 2.0\n")
    s = tables_provenance(dict(clean_env, DELFIN_CRYSTAL_TABLES_DIR=str(root)))["summary"]
    assert s["source"] != "COD" and s["slots_from_folder"] == 1
    assert tables_provenance(clean_env)["summary"]["source"] == "COD"


# --- nits -----------------------------------------------------------------------------

def test_shell_safe_alias_is_accepted(tmp_path, monkeypatch):
    p = tmp_path / "s.tsv"
    p.write_text("value\t0.25\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_DOTTED_X", str(p))
    assert table("test_swap_dotted.x", default=0.7) == 0.25
    slot = CT._EMBEDDED["test_swap_dotted.x.tsv"]
    assert resolve_table(slot)["source"] == "env"


def test_int_constant_refuses_a_fraction(tmp_path, monkeypatch):
    p = tmp_path / "i.tsv"
    p.write_text("value\t2.5\n")
    monkeypatch.setenv("DELFIN_TABLE_TEST_SWAP_COUNT", str(p))
    with pytest.raises(TableOverrideError, match="not an integer"):
        table("test_swap_count", default=3)
    p.write_text("value\t4\n")
    got = table("test_swap_count", default=3)
    assert got == 4 and type(got) is int


def test_status_shows_a_scalar_variable_as_its_value(clean_env):
    env = dict(clean_env, DELFIN_FFREE_INVVAR="1")
    rec = tables_status(env, checksums=False)["tables"]["manta/+DELFIN_FFREE_INVVAR"]
    assert not rec.get("missing") and rec["value"] == "1"


def test_static_labels_are_known_without_import():
    assert embedded_source("embedded/torsion_band._PI_LAW_POOLED.tsv") == "CSD-legacy"


def test_full_verdict_does_not_silence_warnings_process_wide(tmp_path):
    """The battery's numeric warnings are quiet only inside run_full; after the
    import a re-registered crystal table (or anything else) still warns."""
    probe = r'''
import warnings
from delfin.weddell.detectors import full_verdict  # noqa: F401
warnings.warn("still heard", UserWarning)
print("__RESULT__{}")
'''
    r = _run_swap_probe(tmp_path, probe)
    _swap_probe_result(r)
    assert "UserWarning: still heard" in r.stderr


# --- review round 2 ------------------------------------------------------------------

def _write_fake_index(path: Path, head: str, mb: int) -> None:
    """A JSON-shaped file of about ``mb`` MB whose first bytes are ``head``."""
    chunk = "1.2345," * 150_000
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(head)
        for _ in range(mb):
            fh.write(chunk)
        fh.write("0]}\n")


def test_a_fragment_index_variable_is_recorded_by_size_not_read(tmp_path, clean_env, monkeypatch):
    """M1: COD_FRAGMENT_INDEX naming a large COD index leaves a COD machine
    COD, and the record never reads the file whole."""
    import time
    idx = tmp_path / "cod_index.json"
    _write_fake_index(idx, '{"schema": 1, "values": [', 40)
    real_sha, real_marker = CT.table_content_sha256, CT.table_marker

    def no_full_read(fn):
        def guard(path, *a, **k):
            assert Path(path) != idx, f"{fn.__name__} read the whole index"
            return fn(path, *a, **k)
        return guard
    monkeypatch.setattr(CT, "table_content_sha256", no_full_read(real_sha))
    monkeypatch.setattr(CT, "table_marker", no_full_read(real_marker))
    env = dict(clean_env, COD_FRAGMENT_INDEX=str(idx), COD_FRAGMENT_SQLITE=str(idx),
               DELFIN_FRAGMENT_LIB=str(idx))
    t0 = time.monotonic()
    for _ in range(3):
        prov = tables_provenance(env)
    assert time.monotonic() - t0 < 3.0
    assert prov["summary"]["source"] == "COD", prov["summary"]
    assert prov["summary"]["mode"] is None
    rec = prov["tables"]["weddell/+COD_FRAGMENT_INDEX"]
    assert rec == f"env:size={idx.stat().st_size},mtime_ns={idx.stat().st_mtime_ns}"


def test_a_fragment_index_with_a_csd_marker_counts(tmp_path, clean_env):
    idx = tmp_path / "csd_index.json"
    _write_fake_index(idx, '{"source": "CSD 2099.1 (test)", "values": [', 1)
    s = tables_provenance(dict(clean_env, COD_FRAGMENT_INDEX=str(idx)))["summary"]
    assert s["source"] == "mixed", s          # a CSD index next to the shipped COD tables


def test_build_refuses_mode_extend(tmp_path, capsys):
    """M2: no file table is merged, so the build never labels one extend."""
    from delfin.crystaltables import cli
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    out = tmp_path / "out"
    rc = cli.main(["build", "--csd-export", str(corpus), "--out", str(out), "--source-label",
                   "CSD test", "--mode", "extend"])
    assert rc == 2 and not out.exists()
    assert "refused: --mode extend" in capsys.readouterr().out


def test_a_file_table_is_recorded_as_replaced(tmp_path, clean_env):
    from delfin.crystaltables import cli
    slot = next(s for s in CT.SLOTS if s.area == "manta" and s.kind == "file"
                and s.shipped and not s.name.startswith("+"))
    root = tmp_path / "ct"
    (root / "manta").mkdir(parents=True)
    (root / "manta" / slot.name).write_text("# source: CSD 2099.1 (test)\nprobe\n")
    man = json.loads(cli.write_manifest(root, "CSD test", "2099.1", {}, mode="extend").read_text())
    assert man["files"][slot.rel]["mode"] == "replace"
    s = tables_provenance(dict(clean_env, DELFIN_CRYSTAL_TABLES_DIR=str(root)))["summary"]
    assert s["mode"] == "replace" and s["modes"] == {"replace": 1}, s


def test_a_new_pair_in_the_readers_wrong_order_is_refused(tmp_path, monkeypatch):
    """L1: too_short_bonds looks pairs up sorted (_pair); Se-As would never be read."""
    from delfin.weddell.detectors import too_short_bonds as TSB
    p = tmp_path / "floors.tsv"
    p.write_text("# mode: extend\nSe-As\t2.0\n")
    monkeypatch.setenv("DELFIN_TABLE_TOO_SHORT_BONDS._FLOORS", str(p))
    with pytest.raises(TableOverrideError, match="write it as 'As-Se'"):
        table("too_short_bonds._FLOORS", default=TSB._FLOORS, source="CSD-legacy",
              pair_keys="sorted")
    p.write_text("# mode: extend\nAs-Se\t2.0\n")
    got = table("too_short_bonds._FLOORS", default=TSB._FLOORS, source="CSD-legacy",
                pair_keys="sorted")
    assert got[("As", "Se")] == 2.0 and TSB._pair("Se", "As") == ("As", "Se")


def test_the_routed_pair_tables_declare_their_order(tmp_path):
    """The modules pass pair_keys='sorted' themselves: the import refuses Se-As."""
    p = tmp_path / "arom.tsv"
    p.write_text("# mode: extend\nSe-As\t1.9\n")
    probe = r'''
import json
try:
    from delfin.fffree import aromatic_bond_targets  # noqa: F401
    out = "no error"
except Exception as exc:
    out = f"{type(exc).__name__}: {exc}"
print("__RESULT__" + json.dumps(out))
'''
    env = _swap_child_env(tmp_path, DELFIN_TABLE_AROMATIC_BOND_TARGETS=str(p))
    out = _swap_probe_result(_run_swap_probe(tmp_path, probe, env=env))
    assert out.startswith("TableOverrideError") and "'As-Se'" in out, out


def test_the_record_names_the_interlig_variable(tmp_path, clean_env):
    """N4: the variable wins, so the record says env-var, not the folder file."""
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "interlig_pair_factor.tsv").write_text("value\t0.5\n")
    env = dict(clean_env, DELFIN_CRYSTAL_TABLES_DIR=str(root))
    assert tables_provenance(env)["tables"]["embedded/interlig_pair_factor.tsv"].startswith("folder:")
    env["DELFIN_FFFREE_INTERLIG_PAIR_FACTOR"] = "0.66"
    prov = tables_provenance(env)
    assert (prov["tables"]["embedded/interlig_pair_factor.tsv"]
            == "env-var:DELFIN_FFFREE_INTERLIG_PAIR_FACTOR")
    assert prov["summary"]["source"] == "COD"


def test_status_reports_an_orphan_override(tmp_path, monkeypatch, capsys):
    """N5: an orphan file aborts every reading on purpose; status names it."""
    from delfin.crystaltables import cli
    root = tmp_path / "ct"
    (root / "embedded").mkdir(parents=True)
    (root / "embedded" / "renamed_long_ago.tsv").write_text("value\t1\n")
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(root))
    assert cli.main(["status"]) == 1
    assert "renamed_long_ago" in capsys.readouterr().out


def test_a_crystal_corpus_index_counts_without_a_marker(tmp_path, clean_env):
    idx = tmp_path / "own_index.json"
    _write_fake_index(idx, '{"values": [', 1)
    s = tables_provenance(dict(clean_env, CRYSTAL_FRAGMENT_INDEX=str(idx)))["summary"]
    assert s["source"] == "mixed", s
    assert tables_provenance(dict(clean_env, COD_FRAGMENT_INDEX=str(idx)))["summary"]["source"] == "COD"
