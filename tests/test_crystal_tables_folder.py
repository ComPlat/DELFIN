"""The crystal-tables folder (docs/crystal_tables.md).

What it promises, and what each test pins:

* no folder and no variables -> nothing changes: importing delfin sets no
  variable, so MANTA and WEDDELL read exactly what they read before;
* a folder holding exactly the tables the variables point to -> the same run
  as with the variables: the readers resolve the same files, and a MANTA
  build and a WEDDELL reading in a fresh interpreter give byte-identical
  output either way;
* an explicit variable (WEDDELL_CALIBRATION_DIR, DELFIN_FRAME_REALISM_TABLE,
  ...) always wins over the folder; DELFIN_CRYSTAL_TABLES_DIR=none switches
  the folder off;
* status / verify / install / build (dry run) and the provenance record;
* the shipped COD ranking table loads, and its loader falls back per system.

Every table here is a shipped COD table or a synthetic edit of one; no CSD
data is used.
"""
from __future__ import annotations

import json
import os
import shutil
import site
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

from delfin import crystaltables as CT
from delfin.crystaltables import cli as CTC
from delfin.crystaltables import ranking as RK

ROOT = Path(__file__).resolve().parents[1]
MANTA_DATA = ROOT / "delfin" / "manta" / "data"
WEDDELL_CAL = ROOT / "delfin" / "weddell" / "calibration"
EX1 = ROOT / "examples" / "manta_constructions" / "structures" / "ex_0001.xyz"
SMI1 = "C1=CC2=CC=CC3=C2[N+](=C1)[Pd-2]1([Se]3)[Se]C2=C3C(=CC=C2)C=CC=[N+]31"
TABLE_VARS = [s.env for s in CT.SLOTS if s.env] + [CT.WEDDELL_DIR_ENV, CT.ROOT_ENV]


@pytest.fixture
def clean_env(monkeypatch, tmp_path):
    """A COPY of os.environ without any table variable and with HOME in tmp (no
    ~/.delfin/crystal_tables). The functions under test take it as ``environ``, so a test
    never writes os.environ itself (the suite's leak check would flag that)."""
    for v in TABLE_VARS:
        monkeypatch.delenv(v, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    return dict(os.environ)


def _ct_shifted_ml_targets(dest: Path, shift: float = 0.10) -> Path:
    """The shipped COD bond-valence table with every length value moved by ``shift`` (synthetic)."""
    out = []
    for ln in (MANTA_DATA / "ml_targets_cod.tsv").read_text().splitlines():
        p = ln.split("\t")
        if ln.startswith("#") or len(p) < 8 or p[0] not in ("N", "D", "R"):
            out.append(ln)
            continue
        for i in range(7, min(len(p), 12)):
            try:
                p[i] = f"{float(p[i]) + shift:.4f}"
            except ValueError:
                pass
        out.append("\t".join(p))
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("# source: synthetic test table (COD values shifted)\n" + "\n".join(out) + "\n")
    return dest


def _ct_folder(root: Path) -> Path:
    """A crystal-tables folder with COD tables (and the shifted synthetic one) in all three areas."""
    _ct_shifted_ml_targets(root / "manta" / "ml_targets_bv.tsv")
    shutil.copy(MANTA_DATA / "frame_realism_cod.json", root / "manta" / "frame_realism.json")
    (root / "weddell").mkdir(parents=True)
    for f in ("_ml_prior.json", "_cshm_bands.json", "_metal_overlap_floor.json"):
        shutil.copy(WEDDELL_CAL / f, root / "weddell" / f)
    (root / "ranking").mkdir(parents=True)
    shutil.copy(ROOT / "delfin" / "crystaltables" / "data" / "crystal_frequency_cod.tsv",
                root / "ranking" / "crystal_frequency.tsv")
    return root


# --------------------------------------------------------------------------------------------- resolution
def test_without_a_folder_nothing_is_set(clean_env, tmp_path):
    before = dict(clean_env)
    assert CT.root_dir(clean_env) is None
    assert CT.apply_to_environ(clean_env) == {}
    assert clean_env == before
    absent = dict(clean_env, **{CT.ROOT_ENV: str(tmp_path / "absent")})
    assert CT.apply_to_environ(absent) == {}
    assert absent == dict(before, **{CT.ROOT_ENV: str(tmp_path / "absent")})
    st = CT.tables_status(clean_env, checksums=False)
    assert st["root"] is None
    srcs = {rel: rec["source"] for rel, rec in st["tables"].items()}
    assert srcs["manta/frame_realism.json"] == "shipped"
    assert srcs["manta/ml_targets_bv.tsv"] == "shipped"
    assert srcs["manta/mc_len.tsv"] == "none"
    assert srcs["weddell/"] == "shipped"
    assert srcs["ranking/crystal_frequency.tsv"] == "shipped"


def test_the_default_location_is_used_when_it_exists(clean_env, tmp_path):
    root = _ct_folder(Path(clean_env["HOME"]) / ".delfin" / "crystal_tables")
    applied = CT.apply_to_environ(clean_env)
    assert applied["DELFIN_FFFREE_ML_TARGETS_BV_TABLE"] == str(root / "manta" / "ml_targets_bv.tsv")
    assert applied[CT.WEDDELL_DIR_ENV] == str(root / "weddell")
    assert applied["DELFIN_RANKING_TABLE"] == str(root / "ranking" / "crystal_frequency.tsv")
    assert "DELFIN_FFFREE_MC_LEN_TABLE" not in applied           # not in the folder
    assert all(clean_env[k] == v for k, v in applied.items())
    assert CT.tables_status(clean_env, checksums=False)["root_from"] == "default"


def test_an_explicit_variable_wins_and_none_switches_the_folder_off(clean_env, tmp_path):
    root = _ct_folder(tmp_path / "ct")
    own = tmp_path / "own_realism.json"
    shutil.copy(MANTA_DATA / "frame_realism_cod.json", own)
    own_cal = tmp_path / "own_weddell"
    own_cal.mkdir()
    clean_env[CT.ROOT_ENV] = str(root)
    clean_env["DELFIN_FRAME_REALISM_TABLE"] = str(own)
    clean_env[CT.WEDDELL_DIR_ENV] = str(own_cal)
    applied = CT.apply_to_environ(clean_env)
    assert "DELFIN_FRAME_REALISM_TABLE" not in applied and CT.WEDDELL_DIR_ENV not in applied
    assert clean_env["DELFIN_FRAME_REALISM_TABLE"] == str(own)
    assert clean_env[CT.WEDDELL_DIR_ENV] == str(own_cal)
    st = CT.tables_status(clean_env, checksums=False)["tables"]
    assert st["manta/frame_realism.json"]["source"] == "env"
    assert st["manta/ml_targets_bv.tsv"]["source"] == "folder"
    assert st["weddell/"]["source"] == "env"
    off = {k: v for k, v in clean_env.items() if k not in applied}
    off[CT.ROOT_ENV] = "none"
    assert CT.root_dir(off) is None and CT.apply_to_environ(off) == {}
    assert CT.tables_status(off, checksums=False)["root_from"] == "off"


def test_the_readers_resolve_the_folder_files(clean_env, tmp_path, monkeypatch):
    """The MANTA and WEDDELL readers, unchanged, read the folder's files once it is applied."""
    from delfin.manta import _ml_targets_bv, frame_realism
    from delfin.weddell import _config

    root = _ct_folder(tmp_path / "ct")
    assert _ml_targets_bv.table_path() == _ml_targets_bv.SHIPPED_TABLE
    assert frame_realism.table_path() == frame_realism.SHIPPED_TABLE
    assert _config.calibration_file("_ml_prior.json") == str(WEDDELL_CAL / "_ml_prior.json")
    clean_env[CT.ROOT_ENV] = str(root)
    for k, v in CT.apply_to_environ(clean_env).items():   # what `import delfin` does, through monkeypatch
        monkeypatch.setenv(k, v)
    assert _ml_targets_bv.table_path() == str(root / "manta" / "ml_targets_bv.tsv")
    assert frame_realism.table_path() == str(root / "manta" / "frame_realism.json")
    assert _config.calibration_file("_ml_prior.json") == str(root / "weddell" / "_ml_prior.json")
    # a WEDDELL table that is not in the folder still comes from the shipped folder
    assert _config.calibration_file("_torsion_l1.tsv") == str(WEDDELL_CAL / "_torsion_l1.tsv")


# --------------------------------------------------------------------------------------------- end to end
_CHILD_IMPORT = "import json, os, sys; b = dict(os.environ); import delfin; print(json.dumps([b == dict(os.environ)]))"


def _ct_child_env(tmp_path, extra):
    env = child_env(tmp_path)
    # child_env moves HOME, and the build and judge children rebuild their own environment
    # from it; packages installed in the user site (pip --user) must stay importable there,
    # so the child HOME gets a link to that one directory, nothing else of the real home.
    real_site = Path(site.getusersitepackages())
    if site.ENABLE_USER_SITE and real_site.is_dir():
        rel = real_site.relative_to(Path(site.getuserbase()))
        link = Path(env["HOME"]) / ".local" / rel
        if not link.exists():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(real_site, target_is_directory=True)
    for v in TABLE_VARS:
        env.pop(v, None)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT)] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    env.update(extra)
    return env


def test_importing_delfin_without_a_folder_changes_no_variable(tmp_path):
    r = subprocess.run([sys.executable, "-c", _CHILD_IMPORT], env=_ct_child_env(tmp_path, {}),
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    assert json.loads(r.stdout.strip().splitlines()[-1]) == [True]


_BUILD = r"""
import json, sys
from pathlib import Path
from delfin import cli_manta
out = Path(sys.argv[2])
code = cli_manta.main([sys.argv[1], "-o", str(out), "-q"])
man = json.loads((out / "manifest.json").read_text())
frames = [[it["label"], cli_manta._atom_lines((out / it["file"]).read_text())] for it in man["isomers"]]
import os
var = os.environ.get("DELFIN_FFFREE_ML_TARGETS_BV_TABLE")
print("__CT__" + json.dumps({"exit": code, "frames": frames, "tables": man.get("crystal_tables"), "bv_table": var}))
"""


def _ct_build(tmp_path, extra, smiles="[Pt](Cl)(Cl)(N)N"):
    out = tmp_path / f"build_{len(list(tmp_path.glob('build_*')))}"
    r = subprocess.run([sys.executable, "-c", _BUILD, smiles, str(out)], env=_ct_child_env(tmp_path, extra),
                       capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stderr[-2000:]
    line = [ln for ln in r.stdout.splitlines() if ln.startswith("__CT__")][-1]
    res = json.loads(line[len("__CT__"):])
    assert res["exit"] == 0 and res["frames"], res
    return res


def test_a_manta_build_with_the_folder_equals_the_build_with_the_variable(tmp_path):
    """The bond-valence targets on, read from a synthetic table: once through the variable,
    once through the folder (same bytes, another path). The build sees the folder's file
    (the variable the folder sets, and the content checksum in the manifest), and the frames
    are identical."""
    root = _ct_folder(tmp_path / "ct")
    own = _ct_shifted_ml_targets(tmp_path / "elsewhere" / "ml_targets.tsv")
    on = {"DELFIN_FFFREE_ML_TARGETS_BV": "1"}
    via_var = _ct_build(tmp_path, dict(on, DELFIN_FFFREE_ML_TARGETS_BV_TABLE=str(own)))
    via_folder = _ct_build(tmp_path, dict(on, DELFIN_CRYSTAL_TABLES_DIR=str(root)))
    assert via_var["bv_table"] == str(own)
    assert via_folder["bv_table"] == str(root / "manta" / "ml_targets_bv.tsv")
    assert via_folder["frames"] == via_var["frames"]
    t = "manta/ml_targets_bv.tsv"
    assert via_var["tables"]["tables"][t].startswith("env:")
    assert via_folder["tables"]["tables"][t].startswith("folder:")
    assert via_var["tables"]["tables"][t][-16:] == via_folder["tables"]["tables"][t][-16:]
    shipped = CT.table_content_sha256(str(MANTA_DATA / "ml_targets_cod.tsv"))[:16]
    assert via_var["tables"]["tables"][t][-16:] != shipped


def test_a_manta_build_without_a_folder_equals_the_build_with_the_folder_off(tmp_path):
    empty = tmp_path / "empty_root"
    empty.mkdir()
    a = _ct_build(tmp_path, {})
    b = _ct_build(tmp_path, {"DELFIN_CRYSTAL_TABLES_DIR": "none"})
    c = _ct_build(tmp_path, {"DELFIN_CRYSTAL_TABLES_DIR": str(empty)})
    assert a["frames"] == b["frames"] == c["frames"]
    assert a["tables"]["root"] is None and b["tables"]["root"] is None
    # no table from a folder or a variable: shipped COD, none, or an embedded
    # constant's own default (default:<label>)
    assert all(v in ("shipped", "none") or v.startswith("default:")
               for v in a["tables"]["tables"].values())
    assert a["tables"] == b["tables"]


_JUDGE = r"""
import json, sys
from delfin.common.weddell_judge import judge_xyz
rec = judge_xyz(open(sys.argv[1]).read(), sys.argv[2], mode="full", timeout=900)
print("__CT__" + json.dumps(rec, sort_keys=True, default=str))
"""


def _ct_judge(tmp_path, extra):
    r = subprocess.run([sys.executable, "-c", _JUDGE, str(EX1), SMI1], env=_ct_child_env(tmp_path, extra),
                       capture_output=True, text=True, timeout=1200)
    assert r.returncode == 0, r.stderr[-2000:]
    rec = json.loads([ln for ln in r.stdout.splitlines() if ln.startswith("__CT__")][-1][len("__CT__"):])
    assert "error" not in rec, rec
    return rec


def test_a_weddell_reading_with_the_folder_equals_the_reading_with_the_variable(tmp_path):
    root = _ct_folder(tmp_path / "ct")
    own = tmp_path / "own_calibration"
    shutil.copytree(root / "weddell", own)
    via_var = _ct_judge(tmp_path, {CT.WEDDELL_DIR_ENV: str(own)})
    via_folder = _ct_judge(tmp_path, {CT.ROOT_ENV: str(root)})
    plain = _ct_judge(tmp_path, {})
    assert via_var["crystal_tables"]["tables"]["weddell/"] == "env"
    assert via_folder["crystal_tables"]["tables"]["weddell/"] == "folder"
    assert plain["crystal_tables"]["tables"]["weddell/"] == "shipped"
    for rec in (via_var, via_folder, plain):
        rec.pop("crystal_tables")
    assert via_folder == via_var
    assert plain["frames"] and plain["frames"][0]["realism_score"] is not None


# --------------------------------------------------------------------------------------------- commands
def test_status_and_provenance_name_every_source(clean_env, tmp_path):
    root = _ct_folder(tmp_path / "ct")
    clean_env[CT.ROOT_ENV] = str(root)
    st = CT.tables_status(clean_env)
    rec = st["tables"]["ranking/crystal_frequency.tsv"]
    assert rec["source"] == "folder" and rec["marker"].startswith("COD 2026-05-21")
    assert len(rec["content_sha256"]) == 64
    pv = CT.tables_provenance(clean_env)
    assert pv["tables"]["manta/ml_targets_bv.tsv"].startswith("folder:")
    assert pv["tables"]["manta/mc_len.tsv"] == "none"
    assert pv["tables"]["weddell/"] == "folder"
    assert CTC.main(["status", "--json"]) == 0


def test_verify_accepts_published_tables_and_refuses_others(clean_env, tmp_path):
    good = tmp_path / "good"
    (good / "manta").mkdir(parents=True)
    (good / "ranking").mkdir()
    (good / "weddell").mkdir()
    shutil.copy(MANTA_DATA / "frame_realism_cod.json", good / "manta" / "frame_realism.json")
    shutil.copy(MANTA_DATA / "ml_targets_cod.tsv", good / "manta" / "ml_targets_bv.tsv")
    shutil.copy(ROOT / "delfin" / "crystaltables" / "data" / "crystal_frequency_cod.tsv",
                good / "ranking" / "crystal_frequency.tsv")
    shutil.copy(WEDDELL_CAL / "_ml_prior.json", good / "weddell" / "_ml_prior.json")
    rc, rep = CTC.verify_folder(good)
    assert rc == 0, rep["problems"]
    assert {r["match"] for r in rep["files"].values()} == {"cod"}
    # a relabelled copy still verifies (content checksum), a changed number does not
    lab = good / "ranking" / "crystal_frequency.tsv"
    lab.write_text(lab.read_text().replace("# source: COD", "# source: a colleague's copy of COD", 1))
    assert CTC.verify_folder(good)[0] == 0
    bad = tmp_path / "bad"
    _ct_folder(bad)                      # holds the shifted synthetic table
    rc, rep = CTC.verify_folder(bad)
    assert rc == 1 and rep["files"]["manta/ml_targets_bv.tsv"]["match"] == "differs"


def test_the_manifest_detects_a_changed_file_and_install_copies(clean_env, tmp_path):
    good = tmp_path / "good"
    (good / "ranking").mkdir(parents=True)
    shutil.copy(ROOT / "delfin" / "crystaltables" / "data" / "crystal_frequency_cod.tsv",
                good / "ranking" / "crystal_frequency.tsv")
    man = CTC.write_manifest(good, "COD test", None, {})
    m = json.loads(man.read_text())
    assert set(m["files"]) == {"ranking/crystal_frequency.tsv"}
    assert m["files"]["ranking/crystal_frequency.tsv"]["table_version"] == "1"
    assert CTC.verify_folder(good)[0] == 0
    dest = tmp_path / "installed"
    assert CTC.main(["install", str(good), "--to", str(dest)]) == 0
    assert (dest / "ranking" / "crystal_frequency.tsv").is_file()
    with open(good / "ranking" / "crystal_frequency.tsv", "a") as fh:
        fh.write("Cu|1|1:N\tlinear|N|\t1\n")
    rc, rep = CTC.verify_folder(good)
    assert rc == 1 and rep["files"]["ranking/crystal_frequency.tsv"]["manifest"] == "changed"


def test_build_refuses_the_repository_and_prints_its_plan(clean_env, tmp_path, capsys):
    export = tmp_path / "export"
    export.mkdir()
    assert CTC.main(["build", "--csd-export", str(export), "--out", str(ROOT / "x_tables"),
                     "--source-label", "CSD test"]) == 2
    assert not (ROOT / "x_tables").exists()
    capsys.readouterr()
    assert CTC.main(["build", "--csd-export", str(export), "--out", str(tmp_path / "out"),
                     "--source-label", "CSD test", "--pairs", str(tmp_path / "pairs.txt"), "--dry-run"]) == 0
    plan = capsys.readouterr().out
    assert "[weddell]" in plan and "rebuild_tables" in plan
    assert "[ranking]" in plan and "delfin.crystaltables.ranking_build" in plan
    assert "[manta:ml_targets_bv table]" in plan
    assert not (tmp_path / "out").exists()


def test_the_crystal_tables_subcommand_is_wired(clean_env, capsys):
    from delfin.cli import main
    assert main(["crystal-tables", "status"]) == 0
    assert "crystal-tables folder: none" in capsys.readouterr().out


# --------------------------------------------------------------------------------------------- ranking
def test_the_shipped_ranking_table_loads_and_falls_back_per_system(clean_env):
    tab = RK.load_ranking_table(environ=clean_env)
    assert tab.origin == "shipped" and tab.key_version == "1"
    assert tab.source.startswith("COD 2026-05-21") and "CSD" not in tab.source
    assert len(tab) > 10000
    pat, arrs = next((p, a) for p, a in tab.rows.items() if len(a) >= 2)
    top = max(arrs, key=arrs.get)
    assert tab.frequency(pat, top) == arrs[top] and tab.support(pat) == sum(arrs.values())
    frames = [(other, True, 0) for other in arrs if other != top][:1] + [(top, False, 1)]
    order = sorted(frames, key=lambda f: RK.order_key(tab, pat, f[0], f[1], f[2]))
    assert order[0][0] == top                         # frequency first, before cleanliness
    nopat = "Xx|9|1:N"
    assert tab.support(nopat) == 0
    r1 = sorted([("a", False, 0), ("b", True, 1)], key=lambda f: RK.order_key(tab, nopat, f[0], f[1], f[2]))
    assert [f[0] for f in r1] == ["b", "a"]           # no row -> R1: clean first, then emitted order


_KEYS = r"""
import json, sys
from delfin.crystaltables import ranking_build as RB
row = RB.rk_structure_row(sys.argv[1])
print("__CT__" + json.dumps({"row": list(row), "smiles_pattern": RB.rk_smiles_pattern(sys.argv[2])}))
"""


def test_the_ranking_keys_of_a_structure_and_of_its_smiles_agree(tmp_path):
    """ranking_build reads a structure the way the table was built (in a child: it loads the
    judge configuration into its environment); the crystal-read pattern equals the SMILES
    pattern, and the table file round-trips through rk_count / rk_write / the loader."""
    from delfin.crystaltables import ranking_build as RB
    assert RB.rk_pattern_key("Co", 6, [(1, "N")] * 6) == "Co|6|1:N,1:N,1:N,1:N,1:N,1:N"
    assert RB.rk_heavy_formula(["Co", "N", "H", "N"]) == "Co1 N2"
    r = subprocess.run([sys.executable, "-c", _KEYS, str(EX1), SMI1], env=_ct_child_env(tmp_path, {}),
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    res = json.loads([ln for ln in r.stdout.splitlines() if ln.startswith("__CT__")][-1][len("__CT__"):])
    sid, metal, cn, pat, _hap, key, form = res["row"]
    assert metal == "Pd" and int(cn) == 4 and not key.startswith("!")
    assert pat == res["smiles_pattern"]
    rows = [res["row"], res["row"], ["X1", "Pd", 4, pat, 0, key, "C99 Pd1"], ["X2", "", 0, "", 0, "!metals_2", ""]]
    table, stat = RB.rk_count(rows, forms={"C99 Pd1"})
    assert stat["used"] == 1 and stat["duplicate"] == 1 and stat["excluded"] == 1
    out = tmp_path / "t.tsv"
    RB.rk_write(table, str(out), "COD test", "test")
    tab = RK.load_ranking_table(str(out))
    assert tab.frequency(pat, key) == 1 and tab.key_version == RB.KEY_VERSION
