"""WEDDELL_COD_RECAL: the crystal statistics embedded in the detectors, re-measured on the COD.

Off (default): every detector keeps its built-in numbers (same objects) and the verdict is unchanged.
On: the detectors read ``_embedded_bands.json`` (shipped COD table, or a CSD rebuild in
``WEDDELL_CALIBRATION_DIR``); a thin key is absent so the detector's own fallback applies; families and
single tables can be switched on alone.  The generator is deterministic and refuses to write a CSD table
inside the repository.
"""
from __future__ import annotations

import copy
import hashlib
import importlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

from delfin.crystaltables.generators import weddell_embedded as GEN
from delfin.weddell import _config
from delfin.weddell.detectors import _cod_recal as CR
from delfin.weddell.detectors import (conjugated_torsion, find_coord_angle_rmsd, find_donor_h_toward_metal,
                                      find_h_anomaly, find_methyl_angle_quality, find_xh_integrity, full_verdict,
                                      metal_bond_asymmetry, metric_two_coord_angle, ring_piercing,
                                      too_short_bonds, whole_system_anomaly)

REPO = Path(__file__).resolve().parents[1]
FIX = REPO / "tests" / "fixtures" / "weddell_cod"
SHIPPED = Path(_config.shipped_calibration_dir()) / CR.TABLE
DETECTORS = (too_short_bonds, whole_system_anomaly, conjugated_torsion, find_h_anomaly, find_xh_integrity,
             find_donor_h_toward_metal, find_methyl_angle_quality, metal_bond_asymmetry, find_coord_angle_rmsd,
             ring_piercing, metric_two_coord_angle)

# (module, attribute, table, family, kind): kind pairs = "A|B" keys, scalar = key "*", dict = as stored
SWITCHED = (
    (too_short_bonds, "_FLOORS_MIN", "too_short_floors_min", "bond", "pairs"),
    (too_short_bonds, "_FLOORS_OLDMIN", "too_short_floors_oldmin", "bond", "pairs"),
    (too_short_bonds, "_FLOORS", "too_short_floors", "bond", "pairs"),
    (conjugated_torsion, "_TYPE_THR", "conj_type_thr", "torsion", "dict"),
    (conjugated_torsion, "_JAG_TOL", "conj_jag_tol", "torsion", "dict"),
    (full_verdict, "_MCO_LO", "mco_lo", "angle", "scalar"),
    (find_h_anomaly, "AROMATIC_OOP_TOL", "h_arom_oop_tol", "h", "scalar"),
    (find_h_anomaly, "SP3_COLLAPSE_MIN_ANGLE", "h_sp3_collapse_min", "h", "scalar"),
    (find_h_anomaly, "METHYL_HCH_SUM_MIN", "h_methyl_hch_sum_min", "h", "scalar"),
    (find_xh_integrity, "M_H_MIN", "xh_m_h_min", "h", "scalar"),
    (find_donor_h_toward_metal, "FOLD_DEG", "donor_h_fold_deg", "h", "scalar"),
    (find_methyl_angle_quality, "METHYL_ANGLE_TOL", "methyl_angle_tol", "h", "scalar"),
    (metal_bond_asymmetry, "_K_ELEM", "mba_k_elem", "ml", "dict"),
    (find_coord_angle_rmsd, "PER_SHAPE_FLAG", "coord_angle_flag", "ml", "dict"),
    (ring_piercing, "_RGN_FLOOR", "rgn_floor", "rest", "dict"),
    (metric_two_coord_angle, "_LINEAR_FLAG", "two_coord_linear_flag", "rest", "dict"),
)


def _cr_reload_all():
    CR._LOADED.clear()
    for m in DETECTORS:
        importlib.reload(m)
    importlib.reload(full_verdict)


def _cr_dump(v):
    if isinstance(v, dict):
        v = sorted((str(k), x) for k, x in v.items())
    return json.dumps(v, sort_keys=True, default=str)


def _cr_snapshot():
    return {(m.__name__, a): _cr_dump(getattr(m, a)) for m, a, *_ in SWITCHED}


@pytest.fixture(autouse=True)
def _cr_env(monkeypatch):
    """No CSD, the shipped tables, switch off; every module reloaded back to off after each test."""
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", _config.shipped_calibration_dir())
    monkeypatch.delenv(CR.SWITCH, raising=False)
    yield
    os.environ.pop(CR.SWITCH, None)
    _cr_reload_all()


def _cr_table():
    return json.loads(SHIPPED.read_text(encoding="utf-8"))


def _cr_builtin():
    """The built-in (switch-off) objects of every switched constant."""
    os.environ.pop(CR.SWITCH, None)
    _cr_reload_all()
    return {a: copy.deepcopy(getattr(m, a)) for m, a, *_ in SWITCHED}


def _cr_expected(table, kind, builtin=None):
    """What a detector holds with the switch on: the table's values, plus the built-in value of every key the
    table lists under keep; a thin scalar keeps the built-in value."""
    t = _cr_table()["tables"][table]
    v, keep = t["values"], t.get("keep", {})
    if kind == "scalar":
        return float(v["*"]) if "*" in v else builtin
    conv = (lambda k: tuple(k.split("|", 1))) if kind == "pairs" else (lambda k: k)
    out = {conv(k): builtin[conv(k)] for k in keep if builtin is not None and conv(k) in builtin}
    out.update({conv(k): (float(x) if kind == "pairs" else x) for k, x in v.items()})
    return out


def _cr_verdict_digest():
    out = []
    for f in sorted(FIX.glob("*.xyz")):
        syms, P = GEN.read_frame0(str(f))
        r = full_verdict.run_full(syms, np.asarray(P, float), None)
        out.append(hashlib.md5(json.dumps(r, sort_keys=True, default=str).encode()).hexdigest())
    return out


def test_cr_shipped_table_is_cod_and_complete():
    doc = _cr_table()
    assert doc["source"].startswith("COD ")
    assert "CSD" not in doc["source"].upper().replace("CSD LICENCE", "")
    for _, _, table, family, _ in SWITCHED:
        t = doc["tables"][table]
        assert t["family"] == family
        assert t["values"] or t["thin"] or t.get("keep"), table
        assert not set(t["thin"]) & set(t["values"]), table
        assert not set(t.get("keep", {})) & set(t["values"]), table


def test_cr_off_returns_nothing_and_keeps_every_builtin_object():
    assert CR.recal_families() == frozenset()
    before = {(m.__name__, a): getattr(m, a) for m, a, *_ in SWITCHED}
    for _, _, table, family, _ in SWITCHED:
        assert CR.recal_values(table, family) is None
    _cr_reload_all()
    for m, a, *_ in SWITCHED:
        assert getattr(m, a) == before[(m.__name__, a)], a
    # the scalars the switch replaces keep the values of origin/main
    assert whole_system_anomaly._NEOSILYL_MAX == 167.0
    assert full_verdict._MCO_LO == 0.98
    assert find_methyl_angle_quality.METHYL_ANGLE_TOL == 25.0


def test_cr_on_reads_the_table_for_every_switched_constant():
    builtin = _cr_builtin()
    off = _cr_snapshot()
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    changed = 0
    for m, a, table, family, kind in SWITCHED:
        assert getattr(m, a) == _cr_expected(table, kind, builtin[a]), a
        changed += off[(m.__name__, a)] != _cr_dump(getattr(m, a))
    assert changed >= len(SWITCHED) // 2     # hand values kept by the rules, thin scalars stay built-in
    assert whole_system_anomaly._NEOSILYL_MAX == float(_cr_table()["tables"]["neosilyl_mcsi_max"]["values"]["Si"])


def test_cr_kept_key_keeps_the_builtin_number():
    builtin = _cr_builtin()
    doc = _cr_table()
    keep = [tuple(k.split("|", 1)) for k in doc["tables"]["too_short_floors_min"].get("keep", {})]
    assert keep, "the shipped table keeps at least one built-in floor"
    os.environ[CR.SWITCH] = "bond"
    _cr_reload_all()
    for p in keep:
        assert too_short_bonds._FLOORS_MIN[p] == builtin["_FLOORS_MIN"][p]


def test_cr_quota_rules_of_the_generator(monkeypatch):
    monkeypatch.setattr(GEN, "HARD_RULE", "quota")
    vals = sorted(float(i) for i in range(1000))                 # 1000 crystals, worst values 0..999
    assert GEN._quota_threshold(vals[:999], True, 1) is None    # 999 crystals cannot resolve 0.1 %
    hi = GEN._quota_threshold(vals, True, 1)
    lo = GEN._quota_threshold(vals, False, 1)
    assert sum(v > hi for v in vals) <= 1 and sum(v < lo for v in vals) <= 1
    assert GEN._round_out(1.231, 2, True) == 1.24 and GEN._round_out(1.239, 2, False) == 1.23
    free = sorted([89.5] * 1000)                                 # a type that twists up to the bound
    assert GEN._twist_window("biaryl", free, {})[0] == GEN.TWIST_BOUND
    tight = sorted([10.0] * 1000)                                # a stiff type inside its built-in window
    assert GEN._twist_window("amide", tight, {"amide": 48.0})[0] is None
    assert GEN._twist_window("amide", tight, {"amide": 48.0})[1]
    assert GEN._twist_window("amide", sorted([80.0] * 1000), {"amide": 48.0})[0] is None   # stiff: always kept
    big, small = GEN.FLOOR_N_BIG, GEN.FLOOR_N_BIG - 1
    vals2, keep2 = GEN._gate_floor_table({"A|A": 1.0, "A|B": 1.2, "B|B": 1.2, "C|C": 1.0},
                                         {"A|A": small, "A|B": small, "B|B": big, "C|C": small},
                                         {"A|B": 1.1, "B|B": 1.1, "C|C": 1.1})
    assert vals2 == {"B|B": 1.2, "C|C": 1.0}                      # new pair needs n; existing: lower or big n
    assert set(keep2) == {"A|B"}


def test_cr_loosen_only_rule_never_tightens_a_builtin_threshold(monkeypatch):
    monkeypatch.setattr(GEN, "HARD_RULE", "loosen-only")
    vals2, keep2 = GEN._gate_floor_table({"B|B": 1.2, "C|C": 1.0}, {"B|B": GEN.FLOOR_N_BIG, "C|C": 5},
                                         {"B|B": 1.1, "C|C": 1.1})
    assert vals2 == {"C|C": 1.0} and set(keep2) == {"B|B"}       # a higher floor is kept whatever n
    wide = sorted([60.0] * 1000)
    assert GEN._twist_window("enone", wide, {"enone": 88.0})[0] is None       # stricter -> kept
    assert GEN._twist_window("enone", sorted([89.5] * 1000), {"enone": 88.0})[0] == GEN.TWIST_BOUND
    T = {}
    GEN._quota_table(T, "methyl_angle_tol", "r", 0, sorted([5.0] * 1000), True, 1)
    assert T["methyl_angle_tol"]["values"] == {} and "*" in T["methyl_angle_tol"]["keep"]
    GEN._quota_table(T, "methyl_angle_tol", "r", 0, sorted([40.0] * 1000), True, 1)
    assert T["methyl_angle_tol"]["values"] == {"*": 40.0}


def test_cr_generator_refuses_to_run_with_the_switch_on(tmp_path):
    os.environ[CR.SWITCH] = "1"
    with pytest.raises(SystemExit):
        GEN.main(["build", "--corpus", str(FIX), "--source", "COD test", "--out", str(tmp_path / "t.json")])


def test_cr_thin_key_falls_back_to_the_detector_rule():
    doc = _cr_table()
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    thin_pairs = {tuple(k.split("|", 1)) for k in doc["tables"]["too_short_floors"]["thin"]}
    for p in thin_pairs:
        assert p not in too_short_bonds._FLOORS     # unknown pair -> covalent-radii fallback
    tc = doc["tables"]["two_coord_linear_flag"]["thin"]
    for el in tc:
        assert el not in metric_two_coord_angle._BENT_ELEMENTS


def test_cr_one_family_or_one_table_alone():
    builtin = _cr_builtin()
    off = _cr_snapshot()
    os.environ[CR.SWITCH] = "torsion"
    _cr_reload_all()
    assert conjugated_torsion._TYPE_THR == _cr_expected("conj_type_thr", "dict", builtin["_TYPE_THR"])
    assert _cr_dump(find_donor_h_toward_metal.FOLD_DEG) == off[(find_donor_h_toward_metal.__name__, "FOLD_DEG")]
    os.environ[CR.SWITCH] = "conj_jag_tol"
    _cr_reload_all()
    assert conjugated_torsion._JAG_TOL == _cr_expected("conj_jag_tol", "dict")
    assert _cr_dump(conjugated_torsion._TYPE_THR) == off[(conjugated_torsion.__name__, "_TYPE_THR")]


def test_cr_licence_holder_table_in_calibration_dir_wins(tmp_path, monkeypatch):
    doc = _cr_table()
    doc["source"] = "test rebuild"
    doc["tables"]["mco_lo"]["values"] = {"*": 0.91}
    (tmp_path / CR.TABLE).write_text(json.dumps(doc), encoding="utf-8")
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path))
    os.environ[CR.SWITCH] = "angle"
    _cr_reload_all()
    assert full_verdict._MCO_LO == 0.91


def test_cr_verdict_unchanged_after_an_on_off_cycle():
    first = _cr_verdict_digest()
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    os.environ.pop(CR.SWITCH)
    _cr_reload_all()
    assert _cr_verdict_digest() == first


def test_cr_generator_is_deterministic_on_a_tiny_corpus(tmp_path):
    outs = []
    for i, w in enumerate((1, 2, 1)):
        o = tmp_path / f"t{i}.json"
        assert GEN.main(["build", "--corpus", str(FIX), "--source", "COD test fixtures", "--out", str(o),
                         "--workers", str(w), "--sample-override", "100"]) == 0
        outs.append(o.read_bytes())
    assert outs[0] == outs[1] == outs[2]
    doc = json.loads(outs[0])
    assert doc["corpus_structures"] == len(list(FIX.glob("*.xyz")))
    assert set(doc["tables"]) >= {t for _, _, t, _, _ in SWITCHED}


def test_cr_generator_split_is_disjoint_and_skips_the_lockbox(tmp_path):
    assert GEN.main(["split", "--corpus", str(FIX), "--exclude-suffix", "1", "--out-dir", str(tmp_path)]) == 0
    calib = (tmp_path / "calib.ids").read_text().split()
    hold = (tmp_path / "holdout.ids").read_text().split()
    assert not set(calib) & set(hold)
    assert not [r for r in calib + hold if r.endswith("1")]
    assert sorted(calib + hold) == sorted(f.stem for f in FIX.glob("*.xyz") if not f.stem.endswith("1"))


def test_cr_generator_refuses_a_csd_table_inside_the_repository():
    with pytest.raises(SystemExit):
        GEN.main(["build", "--corpus", str(FIX), "--source", "CSD 2026.1", "--out",
                  str(REPO / "delfin" / "weddell" / "calibration" / "x.json")])
