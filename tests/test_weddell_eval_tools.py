# SYNTHETIC test fixture written for DELFIN -- not ORCA output
"""Ported evaluation tools under delfin/weddell/tools/eval.

All inputs are arguments or environment variables -- no private home path is
embedded.  Tests use synthetic JSON / multi-frame xyz fixtures only.
"""
import importlib.util
import json
import os
import subprocess
import sys

import pytest

TOOLS = os.path.join(os.path.dirname(__file__), "..", "delfin", "weddell", "tools", "eval")
PY = sys.executable


def _run(script, *args, env=None):
    e = dict(os.environ)
    e.update(env or {})
    return subprocess.run([PY, script, *args], capture_output=True, text=True, env=e, cwd=TOOLS)


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# --------------------------------------------------------------------- fixtures
def _rows(tmp, name, rows):
    p = os.path.join(tmp, name)
    json.dump(rows, open(p, "w"))
    return p


def _jsonl(tmp, name, rows):
    p = os.path.join(tmp, name)
    with open(p, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    return p


def _xyz(multiframe):
    out = []
    for atoms in multiframe:
        out.append(f"{len(atoms)}\nsynthetic frame\n")
        out.extend(f"{e} 0.0 0.0 0.0" for e, _ in atoms)
        out.append("")
    return "\n".join(out)


# --------------------------------------------------------------------- subset
def test_subset_drops_excluded_jsonl_and_json(tmp_path):
    d = str(tmp_path)
    ex = os.path.join(d, "excl.txt")
    open(ex, "w").write("B\n")
    jl = _jsonl(d, "probe.jsonl", [{"rid": "A", "x": 1}, {"rid": "B", "x": 2}])
    r = _run(os.path.join(TOOLS, "subset.py"), ex, jl, os.path.join(d, "out.jsonl"))
    assert r.returncode == 0
    assert "kept 1" in r.stdout
    kept = [json.loads(l) for l in open(os.path.join(d, "out.jsonl"))]
    assert [k["rid"] for k in kept] == ["A"]

    rows = _rows(d, "rows.json", [{"refcode": "A"}, {"refcode": "B"}, {"refcode": "C"}])
    r = _run(os.path.join(TOOLS, "subset.py"), ex, rows, os.path.join(d, "out.json"))
    assert r.returncode == 0
    kept = json.load(open(os.path.join(d, "out.json")))
    assert [k["refcode"] for k in kept] == ["A", "C"]


# --------------------------------------------------------------------- lost_sys
def test_lost_sys_reports_lost_and_gained(tmp_path, capsys):
    d = str(tmp_path)
    a = _rows(d, "a.json", [
        {"refcode": "S1", "n_frames": 5, "ALARM_no_valid": False, "ccdc_isomer_realized": True},
        {"refcode": "S2", "n_frames": 3, "ALARM_no_valid": True, "ccdc_isomer_realized": False},
    ])
    b = _rows(d, "b.json", [
        {"refcode": "S1", "n_frames": 0, "ALARM_no_valid": True, "ccdc_isomer_realized": False},
        {"refcode": "S2", "n_frames": 4, "ALARM_no_valid": False, "ccdc_isomer_realized": True},
    ])
    m = _load("lost_sys.py")
    m.main(["lost_sys.py", f"ref={a}", f"arm={b}"])
    out = capsys.readouterr().out
    assert "valid lost: S1" in out
    assert "valid gained: S2" in out
    assert "crystal_isomer lost: S1" in out
    assert "crystal_isomer gained: S2" in out


# --------------------------------------------------------------------- eye_sum
def test_eye_sum_common_systems_aggregate(tmp_path, capsys):
    d = str(tmp_path)
    a = _rows(d, "a.json", [
        {"refcode": "S1", "n_frames": 4, "n_hard_frames": 1, "n_broken_frames": 0,
         "ALARM_no_valid": False, "manifold_clean": True, "ccdc_isomer_realized": True,
         "n_isomers_realized_distinct": 3, "n_isomers_missing": 1},
        {"refcode": "S2", "n_frames": 2, "n_hard_frames": 0, "n_broken_frames": 0,
         "ALARM_no_valid": False, "manifold_clean": False, "ccdc_isomer_realized": False,
         "n_isomers_realized_distinct": 1, "n_isomers_missing": 0},
        {"refcode": "S3", "n_frames": 1, "ALARM_no_valid": True},   # not in arm b -> excluded
    ])
    b = _rows(d, "b.json", [
        {"refcode": "S1", "n_frames": 4, "n_hard_frames": 2, "n_broken_frames": 1,
         "ALARM_no_valid": False, "manifold_clean": True, "ccdc_isomer_realized": True,
         "n_isomers_realized_distinct": 3, "n_isomers_missing": 1},
        {"refcode": "S2", "n_frames": 2, "n_hard_frames": 0, "n_broken_frames": 0,
         "ALARM_no_valid": False, "manifold_clean": False, "ccdc_isomer_realized": False,
         "n_isomers_realized_distinct": 1, "n_isomers_missing": 0},
    ])
    m = _load("eye_sum.py")
    m.main(["eye_sum.py", f"a={a}", f"b={b}"])
    out = capsys.readouterr().out
    assert "systems in all arms: 2" in out
    # S1+S2: frames 6, hard 1->2, broken 0->1, valid stays 2, isomers 4, missing 1
    assert "a | 6 | 1 | 0 | 2 (0/0) | 1 | 1 (0/0) | 4 | 1" in out
    assert "b | 6 | 2 | 1 | 2 (0/0) | 1 | 1 (0/0) | 4 | 1" in out
    assert "largest hard rises b: S1 1->2, S2 0->0" in out


# --------------------------------------------------------------------- k2_arms
def test_k2_arms_reaches_k2(tmp_path, capsys):
    d = str(tmp_path)
    # one system, frame k=0 clean with max|d M-L| = 0.04 -> reaches K2 at 0.05, not at 0.03
    jl = _jsonl(d, "p.jsonl", [{"rid": "S1", "metals": ["Fe"], "frames": [
        {"k": 0, "ml_dev": [[0.04]]},
    ]}])
    m = _load("k2_arms.py")
    m.main(["k2_arms.py", f"a={jl}", "--metals", "Fe"])
    out = capsys.readouterr().out
    assert "systems in all arms: 1" in out
    assert "with crystal M-D in all arms: 1" in out
    assert "frame0<=0.05" in out
    rows = [l for l in out.splitlines() if l.startswith("a ")]
    assert rows, out
    # frame0 col: 1.000 (0.04 <= 0.05); <= 0.03: 0.000
    assert "0.000" in rows[0] and "1.000" in rows[0]


# --------------------------------------------------------------------- parity_compare
def test_parity_compare_identical_and_order(tmp_path):
    d = str(tmp_path)
    frames = [[("Fe", 0), ("N", 0)], [("N", 0)]]
    arch = os.path.join(d, "arch")
    os.makedirs(arch)
    open(os.path.join(arch, "S1.xyz"), "w").write(_xyz(frames))
    cli = os.path.join(d, "out", "S1")
    os.makedirs(cli)
    open(os.path.join(cli, "manifest.json"), "w").write(json.dumps({"isomers": [{"file": "i0.xyz"}]}))
    open(os.path.join(cli, "i0.xyz"), "w").write(_xyz(frames))
    ids = os.path.join(d, "ids.txt")
    open(ids, "w").write("S1\nS2\n")     # S2 missing in both -> counted missing
    r = _run(os.path.join(TOOLS, "parity_compare.py"), os.path.join(d, "out"), arch, ids)
    assert r.returncode == 0
    assert "S1 identical 2 2 2" in r.stdout
    assert '"missing": 1' in r.stdout

    # same frames, other order -> same_set_other_order
    open(os.path.join(arch, "S1.xyz"), "w").write(_xyz(frames[::-1]))
    r = _run(os.path.join(TOOLS, "parity_compare.py"), os.path.join(d, "out"), arch, ids)
    assert "S1 same_set_other_order" in r.stdout


# --------------------------------------------------------------------- canon_archive
def test_canon_archive_sorts_frames_stably(tmp_path):
    d = str(tmp_path)
    src = os.path.join(d, "archive_src")
    dst = os.path.join(d, "archive_dst")
    os.makedirs(src)
    # two frames whose atom blocks sort in reverse insertion order
    open(os.path.join(src, "S1.xyz"), "w").write("2\nfb\nFb 0.0 0.0 0.0\nOa 0.0 0.0 0.0\n\n1\nfa\nZa 0.0 0.0 0.0\n\n")
    r = subprocess.run(["bash", os.path.join(TOOLS, "canon_archive.sh"), src, dst],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    out = open(os.path.join(dst, "S1.xyz")).read()
    # every frame's atom block is present, frames re-sorted by md5 of the atom block
    assert "Za 0.0" in out and "Oa 0.0" in out
    assert out.startswith("1\n")          # sorted output begins with the first (smallest-md5) frame
    assert out.index("Za 0.0") < out.index("Oa 0.0")
    # rerun refuses existing dst
    r2 = subprocess.run(["bash", os.path.join(TOOLS, "canon_archive.sh"), src, dst],
                        capture_output=True, text=True)
    assert r2.returncode == 2


# --------------------------------------------------------------------- distinkt selftest
def test_distinkt_selftest():
    r = _run(os.path.join(TOOLS, "distinkt.py"), "--selftest")
    assert r.returncode == 0, r.stderr
    assert "selftest ok" in r.stdout


# --------------------------------------------------------------------- no private paths
def test_no_private_paths_in_tools():
    for fn in sorted(os.listdir(TOOLS)):
        p = os.path.join(TOOLS, fn)
        if not os.path.isfile(p):
            continue
        src = open(p, encoding="utf-8", errors="replace").read()
        for bad in ("Path.home", "/home/", "agent_workspace", "MANTA2", "ANALYSE", "LOCKBOX",
                    "justus_batch", "micromamba"):
            assert bad not in src, (fn, bad)


# --------------------------------------------------------------------- geom_report
def test_geom_report_counts_defective_and_unmapped_frames(tmp_path, monkeypatch, capsys):
    d = str(tmp_path)
    # S1: one clean frame + one frame beyond the sev threshold in 'hyb'; S2: one unmapped frame (no 'sev')
    _jsonl(d, "arm_a_ccdc_.jsonl", [
        {"rid": "SYS001", "st": "ok", "frames": [
            {"k": 0, "lab": "main", "fam": "main", "sev": {}, "score": 0.5, "rmsd": 0.1, "k2": 0.05},
            {"k": 1, "lab": "main", "fam": "main", "sev": {"hyb": 1}, "score": 2.0, "rmsd": 0.3, "k2": 0.09}]},
        {"rid": "SYS002", "st": "ok", "frames": [{"k": 0, "lab": "main", "fam": "main"}]},
        {"rid": "SYS003", "st": "err:x"},                                   # not ok -> not loaded
    ])
    m = _load("geom_report.py")
    D = m.gr_load(os.path.join(d, "arm_a_ccdc_.jsonl"))
    assert sorted(D) == ["SYS001", "SYS002"]
    row = m.gr_arm_table("a", D, sorted(D))
    assert row["frames"] == 3
    assert row["topo_fr"] == pytest.approx(1 / 3)
    assert row["hyb_fr"] == pytest.approx(1 / 3)
    assert row["any_fr"] == pytest.approx(2 / 3)       # the hyb frame and the unmapped frame
    assert row["any_f0"] == pytest.approx(1 / 2)       # frame 0 of SYS002 is unmapped
    monkeypatch.setattr(sys, "argv", ["geom_report.py", "--dir", d, "--arms", "a"])
    m.main()
    assert capsys.readouterr().out.strip()


# --------------------------------------------------------------------- rw_probe (bundled)
_ZN = 2.28 / 3 ** 0.5
_ZNCL4 = [("Zn", (0.0, 0.0, 0.0)), ("Cl", (_ZN, _ZN, _ZN)), ("Cl", (_ZN, -_ZN, -_ZN)),
          ("Cl", (-_ZN, _ZN, -_ZN)), ("Cl", (-_ZN, -_ZN, _ZN))]


def _xyz_coords(frames):
    out = []
    for atoms in frames:
        out.append(f"{len(atoms)}\nsynthetic frame")
        out.extend(f"{e} {x:.4f} {y:.4f} {z:.4f}" for e, (x, y, z) in atoms)
    return "\n".join(out) + "\n"


def test_rw_probe_flags_a_lost_donor_only_in_the_stretched_frame(tmp_path):
    from delfin.weddell.tools.eval import rw_probe as RW
    stretched = list(_ZNCL4)
    stretched[1] = ("Cl", tuple(3.6 / 2.28 * c for c in _ZNCL4[1][1]))   # Zn-Cl 2.28 -> 3.60 A
    p = tmp_path / "SYN1.xyz"
    p.write_text(_xyz_coords([_ZNCL4, stretched]))
    res = RW.rw_system(("SYN1", p, "Cl[Zn-2](Cl)(Cl)Cl", False))
    assert "err" not in res, res
    assert res["metals"] == ["Zn"] and res["cn_smiles"] == [4]
    assert [f["D_lost"] for f in res["frames"]] == [False, True]


def test_rw_probe_crystal_lookup_follows_the_environment(tmp_path, monkeypatch):
    from delfin.weddell.tools.eval import rw_probe as RW
    monkeypatch.delenv("WEDDELL_CRYSTAL_DIR", raising=False)
    monkeypatch.delenv("EYE_CCDC_DIR", raising=False)
    monkeypatch.delenv("WEDDELL_CRYSTAL_SUBDIRS", raising=False)
    assert RW.rw_crystal_path("SYN1") is None                       # no crystal folder -> no crystal
    (tmp_path / "b").mkdir()
    (tmp_path / "a").mkdir()
    (tmp_path / "SYN1.xyz").write_text("x")
    (tmp_path / "b" / "SYN1.xyz").write_text("x")
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path))
    assert RW.rw_crystal_path("SYN1") == tmp_path / "SYN1.xyz"      # flat folder
    monkeypatch.setenv("WEDDELL_CRYSTAL_SUBDIRS", "a,b")
    assert RW.rw_crystal_path("SYN1") == tmp_path / "b" / "SYN1.xyz"  # sub-folders first, in order
    assert RW.rw_crystal_path("SYN2") is None


def test_geom_audit_uses_the_bundled_probe(monkeypatch):
    monkeypatch.delenv("WEDDELL_PROBE_DIR", raising=False)
    monkeypatch.delenv("WEDDELL_EXCLUDE_IDS", raising=False)
    from delfin.weddell.tools.eval import rw_probe as RW
    m = _load("geom_audit.py")
    assert m.RW is RW
    assert m.ga_excluded_roots() == set()                            # nothing held out unless named
