"""WEDDELL_COD_RECAL: the crystal statistics embedded in the detectors, re-measured on the COD.

Off (default): every detector keeps its built-in numbers (the constants of main) and the verdict is unchanged.
On: the detectors read ``_embedded_bands.json`` (shipped COD table, or a CSD rebuild in
``WEDDELL_CALIBRATION_DIR``).  A key the table lacks, lists as thin or keeps keeps the built-in number; a
table that feeds a hard check never moves a threshold tighter; the stiff conjugation types keep their
built-in windows; a missing, malformed, hostile or unknown-format table keeps the built-in numbers (logged, and
named per table in the verdict record).
Families and single tables can be switched on alone; the detectors read the switch at import.  The
verdict record names the switch and the table source.  The generator is deterministic, applies the same
rules, and refuses to write any output of a non-COD corpus (by label and ids) inside a git work tree.
"""
from __future__ import annotations

import copy
import hashlib
import importlib
import json
import os
import subprocess
import sys
import warnings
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
MAIN_CONSTANTS = FIX / "builtin_constants_main.json"
CONJ_FIXTURE = FIX / "4061816.xyz"          # COD (CC0) Pd complex with conjugated axes (aryl carboxyl)
SHIPPED = Path(_config.shipped_calibration_dir()) / CR.TABLE
DETECTORS = (too_short_bonds, whole_system_anomaly, conjugated_torsion, find_h_anomaly, find_xh_integrity,
             find_donor_h_toward_metal, find_methyl_angle_quality, metal_bond_asymmetry, find_coord_angle_rmsd,
             ring_piercing, metric_two_coord_angle)

# (module, attribute, table, family, kind): kind pairs = "A|B" keys, scalar = key "*", dict = as stored
SWITCHED = (
    (too_short_bonds, "_FLOORS_MIN", "too_short_floors_min", "bond", "pairs"),
    (too_short_bonds, "_FLOORS_OLDMIN", "too_short_floors_oldmin", "bond", "pairs"),
    (too_short_bonds, "_FLOORS", "too_short_floors", "bond", "pairs"),
    (whole_system_anomaly, "_NEOSILYL_MAX", "neosilyl_mcsi_max", "bond", "si"),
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
    (metal_bond_asymmetry, "_SIB_RATIO", "mba_sib_ratio", "ml", "scalar"),
    (metal_bond_asymmetry, "_TRANS_RATIO", "mba_trans_ratio", "ml", "scalar"),
    (find_coord_angle_rmsd, "PER_SHAPE_FLAG", "coord_angle_flag", "ml", "dict"),
    (ring_piercing, "_RGN_FLOOR", "rgn_floor", "rest", "dict"),
    (metric_two_coord_angle, "_LINEAR_FLAG", "two_coord_linear_flag", "rest", "dict"),
    (metric_two_coord_angle, "_SHARP_FLAG", "two_coord_sharp_flag", "rest", "dict"),
    (metric_two_coord_angle, "_IDEAL", "two_coord_ideal", "rest", "dict"),
)
# The tables that feed a hard check and which way is LOOSER (max = larger flags less, min = smaller), and the
# stiff conjugation types; written out here so the test does not take them from the module it checks.
T_HARD = {"too_short_floors_min": "min", "too_short_floors_oldmin": "min", "too_short_floors": "min",
          "neosilyl_mcsi_max": "max", "conj_type_thr": "max", "conj_jag_tol": "max", "mco_lo": "min",
          "pyr_ctx_thr": "max", "rgn_floor": "min", "h_arom_oop_tol": "max", "h_sp3_collapse_min": "min",
          "h_methyl_hch_sum_min": "min", "methyl_angle_tol": "max", "xh_m_h_min": "min",
          "donor_h_fold_deg": "min", "mba_sib_ratio": "max", "mba_trans_ratio": "max"}
T_PINNED = {"conj_type_thr": {"amide", "ester"}, "conj_jag_tol": {"amide", "ester", "aryl_nitro"}}
# literal numbers main keeps inline (no named constant there)
MAIN_LITERALS = {"mco_lo": 0.98, "methyl_tol": 25.0, "neosilyl": 167.0}


def _cr_reload_all():
    importlib.reload(CR)                      # the slots and the document are read at its import
    getattr(CR, "_WARNED", set()).clear()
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
    monkeypatch.undo()
    _cr_reload_all()


def _cr_table():
    return json.loads(SHIPPED.read_text(encoding="utf-8"))


def _cr_builtin():
    """The built-in (switch-off) objects of every switched constant, plus the pyramidalization ceilings."""
    os.environ.pop(CR.SWITCH, None)
    _cr_reload_all()
    out = {a: copy.deepcopy(getattr(m, a)) for m, a, *_ in SWITCHED}
    out["_PYR_CTX_THR"] = dict(full_verdict._PYR_CTX_THR)
    out["_PYR_AROM_THR"] = full_verdict._PYR_AROM_THR
    out["_BENT_ELEMENTS"] = tuple(metric_two_coord_angle._BENT_ELEMENTS)
    return out


def _looser(table, x, base):
    d = T_HARD.get(table)
    if d is None or base is None:
        return x
    return max(x, base) if d == "max" else min(x, base)


def _cr_expected(doc, table, kind, builtin, default=None):
    """What a detector holds with its family on: the built-in numbers, every table key replaced (pinned keys
    excepted), a hard table never tighter than the built-in number (new keys: than ``default``)."""
    t = doc["tables"][table]
    v = {k: float(x) for k, x in t["values"].items()}
    if kind in ("scalar", "si"):
        key = "*" if kind == "scalar" else "Si"
        return _looser(table, v[key], builtin) if key in v else builtin
    conv = (lambda k: tuple(k.split("|", 1))) if kind == "pairs" else (lambda k: k)
    out = dict(builtin)
    for k, x in v.items():
        kk = conv(k)
        if kk in T_PINNED.get(table, set()):
            continue
        out[kk] = _looser(table, x, builtin.get(kk, default))
    return out


_DEFAULTS = {"conj_type_thr": lambda: conjugated_torsion._DEFAULT_THR,
             "conj_jag_tol": lambda: conjugated_torsion._JAG_DEFAULT}


def _cr_check_all(doc, builtin):
    for m, a, table, _family, kind in SWITCHED:
        d = _DEFAULTS.get(table, lambda: None)()
        assert getattr(m, a) == _cr_expected(doc, table, kind, builtin[a], d), a


def _cr_use(tmp_path, monkeypatch, content, switch="1"):
    """Point WEDDELL_CALIBRATION_DIR at a folder holding ``content`` as the table; switch on; reload."""
    d = tmp_path / "cal"
    d.mkdir(exist_ok=True)
    (d / CR.TABLE).write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(d))
    os.environ[CR.SWITCH] = switch
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _cr_reload_all()


def _cr_verdict_digest(files=None):
    out = []
    for f in files or sorted(FIX.glob("*.xyz")):
        syms, P = GEN.read_frame0(str(f))
        r = full_verdict.run_full(syms, np.asarray(P, float), None)
        out.append(hashlib.md5(json.dumps(r, sort_keys=True, default=str).encode()).hexdigest())
    return out


def _cr_constants():
    """The effective constants as recal/cr_dump_constants.py dumps them (null = a name main lacks)."""
    def g(m, name):
        v = getattr(m, name, None)
        if isinstance(v, dict):
            return {(f"{k[0]}|{k[1]}" if isinstance(k, tuple) else k): x for k, x in v.items()}
        return list(v) if isinstance(v, tuple) else v
    TS, CT, FV = too_short_bonds, conjugated_torsion, full_verdict
    els = sorted(e for e in TS._COV_R if e not in TS._METALS and e != "H")
    pairs = sorted({TS._pair(x, y) for x in els for y in els})
    HA, TC = find_h_anomaly, metric_two_coord_angle
    return {"type_thr": g(CT, "_TYPE_THR"), "type_thr_default": g(CT, "_DEFAULT_THR"),
            "jag_tol": g(CT, "_JAG_TOL"), "jag_default": g(CT, "_JAG_DEFAULT"),
            "per_shape_flag": g(find_coord_angle_rmsd, "PER_SHAPE_FLAG"),
            "fold_deg": g(find_donor_h_toward_metal, "FOLD_DEG"),
            "h": [g(HA, "AROMATIC_OOP_TOL"), g(HA, "SP3_COLLAPSE_MIN_ANGLE"), g(HA, "METHYL_HCH_SUM_MIN")],
            "methyl_tol": g(find_methyl_angle_quality, "METHYL_ANGLE_TOL"), "m_h_min": g(find_xh_integrity, "M_H_MIN"),
            "mco_lo": g(FV, "_MCO_LO"), "pyr_ctx": g(FV, "_PYR_CTX_THR"), "pyr_arom": g(FV, "_PYR_AROM_THR"),
            "pyr_default": g(FV, "_PYR_DEFAULT"), "k_elem": g(metal_bond_asymmetry, "_K_ELEM"),
            "sib": g(metal_bond_asymmetry, "_SIB_RATIO"), "trans": g(metal_bond_asymmetry, "_TRANS_RATIO"),
            "two_lin": g(TC, "_LINEAR_FLAG"), "two_sharp": g(TC, "_SHARP_FLAG"), "two_ideal": g(TC, "_IDEAL"),
            "bent": g(TC, "_BENT_ELEMENTS"), "rgn": g(ring_piercing, "_RGN_FLOOR"),
            "neosilyl": g(whole_system_anomaly, "_NEOSILYL_MAX"), "floors_min": g(TS, "_FLOORS_MIN"),
            "floors_oldmin": g(TS, "_FLOORS_OLDMIN"), "floors": g(TS, "_FLOORS"),
            "floor_for": {f"{a}|{b}": TS.floor_for(a, b) for a, b in pairs}}


# ------------------------------------------------------------------ off: the constants of main
def test_cr_off_equals_the_constants_of_main():
    main = json.loads(MAIN_CONSTANTS.read_text(encoding="utf-8"))
    off = json.loads(json.dumps(_cr_constants()))
    for k, v in main.items():
        assert off[k] == (MAIN_LITERALS[k] if v is None else v), k
    for _, _, table, family, _ in SWITCHED:
        assert CR.recal_values(table, family) is None


def test_cr_shipped_table_is_cod_and_complete():
    doc = _cr_table()
    assert doc["source"].startswith("COD ")
    assert doc["format"] in CR.FORMATS
    for _, _, table, family, _ in SWITCHED:
        t = doc["tables"][table]
        assert t["family"] == family
        assert not set(t["thin"]) & set(t["values"]), table
        assert not set(t.get("keep", {})) & set(t["values"]), table


# ------------------------------------------------------------------ on: merge rules
def test_cr_on_reads_the_table_for_every_switched_constant():
    builtin = _cr_builtin()
    off = _cr_snapshot()
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    _cr_check_all(_cr_table(), builtin)
    changed = sum(off[(m.__name__, a)] != _cr_dump(getattr(m, a)) for m, a, *_ in SWITCHED)
    assert changed >= 8


def test_cr_shipped_table_moves_no_hard_threshold_tighter():
    main = json.loads(MAIN_CONSTANTS.read_text(encoding="utf-8"))
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    on = json.loads(json.dumps(_cr_constants()))
    ceil = ("type_thr", "jag_tol", "pyr_ctx", "neosilyl", "methyl_tol", "sib", "trans", "pyr_arom")
    floor = ("rgn", "fold_deg", "m_h_min", "mco_lo", "floor_for", "floors_min", "floors_oldmin", "floors")
    for k in ceil + floor:
        a, b = main[k], on[k]
        a = MAIN_LITERALS.get(k) if a is None else a
        pairs = a.items() if isinstance(a, dict) else [("*", a)]
        for kk, x in pairs:
            y = b.get(kk) if isinstance(b, dict) else b
            if x is None:
                continue
            assert y is not None, (k, kk)                     # a built-in key never drops out
            assert (y >= x) if k in ceil else (y <= x), (k, kk, x, y)
    (oop, sp3, hch), (oop2, sp32, hch2) = main["h"], on["h"]
    assert oop2 >= oop and sp32 <= sp3 and hch2 <= hch
    assert on["bent"] == main["bent"]


def _cr_tight_doc():
    """The shipped table with every value of every hard table moved far TIGHTER, a stiff type wider, and
    new keys that a detector has only its default for."""
    doc = _cr_table()
    for name, d in T_HARD.items():
        t = doc["tables"][name]                                     # tighter, still finite and positive
        tight = (lambda x: float(x) * 0.5) if d == "max" else (lambda x: float(x) + 0.5)
        t["values"] = {k: tight(x) for k, x in t["values"].items()} or {"*": 0.001 if d == "max" else 999.0}
    doc["tables"]["pyr_ctx_thr"]["values"].update({"vinyl_C": 29.4, "new_ctx": 10.0})
    doc["tables"]["pyr_ctx_thr"]["values"].pop("generic_sp2_C", None)
    doc["tables"]["conj_jag_tol"]["values"].update({"ester": 75.6, "aryl_nitro": 87.9, "amidinate": 85.5})
    doc["tables"]["conj_type_thr"]["values"].update({"amide": 80.0, "new_type": 10.0})
    doc["tables"]["neosilyl_mcsi_max"]["values"] = {"Si": 150.0}
    return doc


def test_cr_hard_tables_never_move_a_threshold_tighter(tmp_path, monkeypatch):
    builtin = _cr_builtin()
    doc = _cr_tight_doc()
    _cr_use(tmp_path, monkeypatch, doc)
    _cr_check_all(doc, builtin)
    assert full_verdict._PYR_CTX_THR["vinyl_C"] == 34.0                     # 29.4 is tighter
    assert full_verdict._PYR_CTX_THR["generic_sp2_C"] == 33.0               # missing context: built-in
    assert full_verdict._PYR_CTX_THR["new_ctx"] == full_verdict._PYR_DEFAULT  # new context: not below default
    assert full_verdict._PYR_AROM_THR >= builtin["_PYR_AROM_THR"]
    assert ring_piercing._RGN_FLOOR == builtin["_RGN_FLOOR"]
    assert whole_system_anomaly._NEOSILYL_MAX == 167.0
    assert conjugated_torsion._TYPE_THR["new_type"] == conjugated_torsion._DEFAULT_THR
    for p in too_short_bonds._FLOORS:
        assert too_short_bonds._FLOORS[p] <= builtin["_FLOORS"][p] if p in builtin["_FLOORS"] else True


def test_cr_floor_for_never_tighter_than_the_builtin_chain(tmp_path, monkeypatch):
    os.environ.pop(CR.SWITCH, None)
    _cr_reload_all()
    off = _cr_constants()["floor_for"]
    doc = _cr_table()
    doc["tables"]["too_short_floors_min"]["values"].update({"S|S": 2.5, "C|Te": 2.5, "B|F": 1.9})
    doc["tables"]["too_short_floors"]["values"].update({"P|Se": 2.6})
    _cr_use(tmp_path, monkeypatch, doc, "bond")
    on = _cr_constants()["floor_for"]
    for k, x in off.items():
        if x is not None:
            assert on[k] is not None and on[k] <= x, (k, x, on[k])


def test_cr_stiff_types_keep_their_builtin_windows(tmp_path, monkeypatch):
    builtin = _cr_builtin()
    doc = _cr_table()
    doc["tables"]["conj_type_thr"]["values"].update({"amide": 80.0, "ester": 80.0})
    doc["tables"]["conj_jag_tol"]["values"].update({"amide": 80.0, "ester": 80.0, "aryl_nitro": 80.0})
    _cr_use(tmp_path, monkeypatch, doc, "torsion")
    for t in ("amide", "ester"):
        assert conjugated_torsion._TYPE_THR[t] == builtin["_TYPE_THR"][t]
    for t in ("amide", "ester", "aryl_nitro"):
        assert conjugated_torsion._JAG_TOL[t] == builtin["_JAG_TOL"][t]


def test_cr_thin_or_missing_key_keeps_the_builtin_number(tmp_path, monkeypatch):
    builtin = _cr_builtin()
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    for m, a, _t, _f, kind in SWITCHED:
        if kind in ("dict", "pairs"):
            assert set(builtin[a]) <= set(getattr(m, a)), a       # no built-in key drops out
    assert metric_two_coord_angle._BENT_ELEMENTS == builtin["_BENT_ELEMENTS"]
    for p in (("S", "S"), ("C", "Te"), ("P", "Se"), ("B", "F")):
        for a in ("_FLOORS_MIN", "_FLOORS_OLDMIN", "_FLOORS"):
            if p in builtin[a]:
                assert getattr(too_short_bonds, a)[p] <= builtin[a][p]
    doc = _cr_table()
    for name in ("two_coord_ideal", "two_coord_sharp_flag"):
        doc["tables"].pop(name)
    for k in ("S|S", "C|Te"):
        doc["tables"]["too_short_floors_min"]["values"].pop(k, None)
    _cr_use(tmp_path, monkeypatch, doc, "bond,rest")
    assert metric_two_coord_angle._BENT_ELEMENTS == builtin["_BENT_ELEMENTS"]
    assert metric_two_coord_angle._IDEAL == builtin["_IDEAL"]
    assert metric_two_coord_angle._SHARP_FLAG == builtin["_SHARP_FLAG"]
    for p in (("S", "S"), ("C", "Te")):
        if p in builtin["_FLOORS_MIN"]:
            assert too_short_bonds._FLOORS_MIN[p] == builtin["_FLOORS_MIN"][p]


# ------------------------------------------------------------------ broken / foreign tables
def _bad_variants():
    doc = _cr_table()
    out = {"truncated": json.dumps(doc)[:500], "toplist": [1, 2, 3], "tables_list": {"format": 2, "tables": []}}

    def var(name, fn):
        d = copy.deepcopy(doc)
        fn(d)
        out[name] = d
    var("str_scalar", lambda d: d["tables"]["mco_lo"].__setitem__("values", {"*": "0.9x"}))
    var("null_scalar", lambda d: d["tables"]["mco_lo"].__setitem__("values", {"*": None}))
    var("str_torsion", lambda d: d["tables"]["conj_type_thr"]["values"].__setitem__("enone", "wide"))
    var("str_pyr", lambda d: d["tables"]["pyr_ctx_thr"]["values"].__setitem__("aromatic_C", "x"))
    var("keep_list", lambda d: d["tables"]["conj_type_thr"].__setitem__("keep", ["amide"]))
    var("keep_str", lambda d: d["tables"]["conj_type_thr"].__setitem__("keep", "amide"))
    var("bad_pairkey", lambda d: d["tables"]["too_short_floors"]["values"].__setitem__("CC", 1.0))
    var("table_null", lambda d: d["tables"].__setitem__("two_coord_ideal", None))
    var("format1_nokeep", lambda d: (d.__setitem__("format", 1), d["tables"]["conj_type_thr"].pop("keep", None)))
    var("format_missing", lambda d: d.pop("format"))
    var("format3", lambda d: d.__setitem__("format", 3))
    var("format_float", lambda d: d.__setitem__("format", 2.0))
    var("bool_value", lambda d: d["tables"]["rgn_floor"]["values"].__setitem__("chain", True))
    var("k_nonpositive", lambda d: d["tables"]["mba_k_elem"]["values"].__setitem__("C", 0.0))
    var("two_coord_negative", lambda d: d["tables"]["two_coord_ideal"]["values"].__setitem__("O", -5.0))
    return out


BAD_WHOLE = {"truncated", "toplist", "tables_list", "format1_nokeep", "format_missing", "format3", "format_float"}
BAD_TABLE = {"str_scalar": [("_MCO_LO", full_verdict)], "null_scalar": [("_MCO_LO", full_verdict)],
             "str_torsion": [("_TYPE_THR", conjugated_torsion)], "str_pyr": [("_PYR_CTX_THR", full_verdict)],
             "keep_list": [("_TYPE_THR", conjugated_torsion)], "keep_str": [("_TYPE_THR", conjugated_torsion)],
             "bad_pairkey": [("_FLOORS", too_short_bonds)], "table_null": [("_IDEAL", metric_two_coord_angle)],
             "bool_value": [("_RGN_FLOOR", ring_piercing)], "k_nonpositive": [("_K_ELEM", metal_bond_asymmetry)],
             "two_coord_negative": [("_IDEAL", metric_two_coord_angle)]}


@pytest.mark.parametrize("variant", sorted(BAD_WHOLE | set(BAD_TABLE)))
def test_cr_broken_table_keeps_the_builtin_numbers(variant, tmp_path, monkeypatch):
    builtin = _cr_builtin()
    _cr_use(tmp_path, monkeypatch, _bad_variants()[variant])      # the reload must not raise
    if variant in BAD_WHOLE:
        for m, a, *_ in SWITCHED:
            assert getattr(m, a) == builtin[a], (variant, a)
        assert full_verdict._PYR_CTX_THR == builtin["_PYR_CTX_THR"]
    else:
        for a, m in BAD_TABLE[variant]:
            assert getattr(m, a) == builtin[a], (variant, a)
    assert metric_two_coord_angle._BENT_ELEMENTS == builtin["_BENT_ELEMENTS"]
    syms, P = GEN.read_frame0(str(CONJ_FIXTURE))
    assert "n_hard" in full_verdict.run_full(syms, np.asarray(P, float), None)


def test_cr_broken_table_is_logged_under_the_judges_warning_filter(tmp_path, monkeypatch, caplog):
    """full_verdict ignores every Python warning at import; the fallback must still be reported (logger)."""
    d = tmp_path / "cal"
    d.mkdir()
    (d / CR.TABLE).write_text(json.dumps({"format": 1, "tables": {}}), encoding="utf-8")
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(d))
    os.environ[CR.SWITCH] = "angle"
    with warnings.catch_warnings():
        importlib.reload(full_verdict)                                # sets warnings.filterwarnings("ignore")
        importlib.reload(CR)
        getattr(CR, "_WARNED", set()).clear()
        with caplog.at_level("WARNING"):
            importlib.reload(full_verdict)
    assert full_verdict._MCO_LO == 0.98
    assert any("format" in r.getMessage() and CR.SWITCH in r.getMessage() for r in caplog.records)


def test_cr_partial_licensee_table_keeps_every_other_builtin_number(tmp_path, monkeypatch):
    builtin = _cr_builtin()
    doc = _cr_table()
    part = {"source": "partial licensee", "format": doc["format"],
            "tables": {"mco_lo": dict(doc["tables"]["mco_lo"], values={"*": 0.91})}}
    _cr_use(tmp_path, monkeypatch, part)
    assert full_verdict._MCO_LO == 0.91                               # looser than 0.98: taken
    for m, a, table, *_ in SWITCHED:
        if table != "mco_lo":
            assert getattr(m, a) == builtin[a], a


def test_cr_licence_holder_table_in_calibration_dir_wins(tmp_path, monkeypatch):
    doc = _cr_table()
    doc["source"] = "test rebuild"
    doc["tables"]["mco_lo"]["values"] = {"*": 0.91}
    _cr_use(tmp_path, monkeypatch, doc, "angle")
    assert full_verdict._MCO_LO == 0.91


def test_cr_shipped_table_without_calibration_dir(monkeypatch):
    builtin = _cr_builtin()
    monkeypatch.delenv("WEDDELL_CALIBRATION_DIR", raising=False)
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    _cr_check_all(_cr_table(), builtin)


# ------------------------------------------------------------------ switch handling
def test_cr_one_family_or_one_table_alone():
    builtin = _cr_builtin()
    off = _cr_snapshot()
    doc = _cr_table()
    os.environ[CR.SWITCH] = "torsion"
    _cr_reload_all()
    assert conjugated_torsion._TYPE_THR == _cr_expected(doc, "conj_type_thr", "dict", builtin["_TYPE_THR"],
                                                        conjugated_torsion._DEFAULT_THR)
    assert _cr_dump(find_donor_h_toward_metal.FOLD_DEG) == off[(find_donor_h_toward_metal.__name__, "FOLD_DEG")]
    os.environ[CR.SWITCH] = "conj_jag_tol"
    _cr_reload_all()
    assert conjugated_torsion._JAG_TOL == _cr_expected(doc, "conj_jag_tol", "dict", builtin["_JAG_TOL"],
                                                       conjugated_torsion._JAG_DEFAULT)
    assert _cr_dump(conjugated_torsion._TYPE_THR) == off[(conjugated_torsion.__name__, "_TYPE_THR")]


def test_cr_unknown_token_is_logged_and_ignored(caplog):
    os.environ[CR.SWITCH] = "torsions,ml"
    getattr(CR, "_WARNED", set()).clear()
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        with caplog.at_level("WARNING"):
            assert CR.recal_families() == frozenset({"ml"})
    assert any("torsions" in r.getMessage() for r in caplog.records)


def test_cr_detectors_read_the_switch_at_import():
    builtin = _cr_builtin()
    os.environ[CR.SWITCH] = "angle"
    assert "angle" in CR.recal_families()                         # the switch is read at every call ...
    assert full_verdict._MCO_LO == builtin["_MCO_LO"]             # ... the detectors at import
    importlib.reload(full_verdict)
    assert full_verdict._MCO_LO == _cr_expected(_cr_table(), "mco_lo", "scalar", builtin["_MCO_LO"])


def test_cr_verdict_record_names_the_switch_and_the_table_source(tmp_path):
    from delfin.crystaltables import tables_provenance
    env = {k: v for k, v in os.environ.items() if k != CR.SWITCH}
    env.pop("WEDDELL_CALIBRATION_DIR", None)
    assert "cod_recal" not in tables_provenance(dict(env))
    rec = tables_provenance(dict(env, **{CR.SWITCH: "ml,rest"}))["cod_recal"]
    assert rec["switch"] == "ml,rest" and rec["families"] == ["ml", "rest"]
    assert rec["table"] == "shipped" and rec["source"].startswith("COD ")
    doc = _cr_table()
    doc["source"] = "CSD 2026.1 licensee rebuild"
    (tmp_path / CR.TABLE).write_text(json.dumps(doc), encoding="utf-8")
    rec = tables_provenance(dict(env, **{CR.SWITCH: "1", "WEDDELL_CALIBRATION_DIR": str(tmp_path)}))["cod_recal"]
    assert rec["table"].startswith("override:") and rec["source"] == "CSD 2026.1 licensee rebuild"


def _cr_prov(tmp_path, content, switch="1"):
    from delfin.crystaltables import tables_provenance
    d = tmp_path / "prov"
    d.mkdir(exist_ok=True)
    p = d / CR.TABLE
    if p.exists():
        p.chmod(0o644)
    p.write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k != CR.SWITCH}
    out = tables_provenance(dict(env, **{CR.SWITCH: switch, "WEDDELL_CALIBRATION_DIR": str(d)}))
    assert "error" not in out, out
    return out["cod_recal"], p


def test_cr_verdict_record_names_the_tables_that_fell_back(tmp_path):
    bad = _bad_variants()
    rec, _ = _cr_prov(tmp_path, bad["str_torsion"])
    assert rec["source"].startswith("COD ") and set(rec["fallback"]) == {"conj_type_thr"}
    rec, _ = _cr_prov(tmp_path, bad["format3"])
    assert rec["source"] == "invalid" and "format" in rec["fallback"]["*"]
    rec, _ = _cr_prov(tmp_path, _cr_table())
    assert rec["fallback"] == {}


def test_cr_verdict_record_survives_a_hostile_override(tmp_path, monkeypatch):
    builtin = _cr_builtin()
    doc = _cr_table()
    doc["tables"]["conj_jag_tol"]["values"]["enone"] = 12345.5
    huge = json.dumps(doc).replace("12345.5", "1" + "0" * 400)
    for content in ("[" * 100000 + "]" * 100000, '{"format": 2, "tables": ' + "{\"a\": " * 50000 + "1"
                    + "}" * 50001, huge):
        rec, _ = _cr_prov(tmp_path, content)
        assert rec["table"].startswith("override:")
        _cr_use(tmp_path, monkeypatch, content)                       # the detectors load it without raising
        assert conjugated_torsion._JAG_TOL == builtin["_JAG_TOL"]
    if os.geteuid() != 0:
        rec, p = _cr_prov(tmp_path, _cr_table())
        p.chmod(0)
        try:
            from delfin.crystaltables import tables_provenance
            env = {k: v for k, v in os.environ.items() if k != CR.SWITCH}
            out = tables_provenance(dict(env, **{CR.SWITCH: "1", "WEDDELL_CALIBRATION_DIR": str(p.parent)}))
            assert "error" not in out and out["cod_recal"]["source"] == "invalid"
        finally:
            p.chmod(0o644)


def test_cr_floor_for_stays_none_without_a_builtin_chain(tmp_path, monkeypatch):
    doc = _cr_table()
    doc["tables"]["too_short_floors"]["values"]["C|Xx"] = 1.0
    doc["tables"]["too_short_floors"].get("keep", {}).pop("C|Xx", None)
    assert too_short_bonds.floor_for("C", "Xx") is None
    _cr_use(tmp_path, monkeypatch, doc, "bond")
    assert too_short_bonds.floor_for("C", "Xx") is None


def test_cr_verdict_unchanged_after_an_on_off_cycle():
    syms, P = GEN.read_frame0(str(CONJ_FIXTURE))
    ct = conjugated_torsion.analyze_conjugated_torsion([(s, *map(float, p)) for s, p in zip(syms, P)])
    assert ct.get("axes"), "the fixture must carry conjugated axes"
    first = _cr_verdict_digest()
    conj_off = _cr_verdict_digest([CONJ_FIXTURE])
    os.environ[CR.SWITCH] = "1"
    _cr_reload_all()
    assert _cr_verdict_digest([CONJ_FIXTURE]) != conj_off           # on changes this verdict (test has teeth)
    os.environ.pop(CR.SWITCH)
    _cr_reload_all()
    assert _cr_verdict_digest() == first


# ------------------------------------------------------------------ generator rules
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


def test_cr_loosen_only_pass_covers_pyr_jag_rgn_and_neosilyl(monkeypatch):
    monkeypatch.setattr(GEN, "HARD_RULE", "loosen-only")
    B = GEN._detector_builtins()

    def tab(values):
        return {"rule": "r", "sample": 0, "min_n": 1, "values": dict(values), "n": {k: 99 for k in values},
                "thin": {}}
    T = {"pyr_ctx_thr": tab({"vinyl_C": 29.4, "generic_sp2_N": 30.0, "new_ctx": 10.0}),
         "conj_jag_tol": tab({"amidinate": 85.5, "ester": 75.6, "aryl_nitro": 87.9, "enone": 88.0}),
         "rgn_floor": tab({"chain": 0.95, "cage": 0.80}),
         "neosilyl_mcsi_max": tab({"Si": 150.0})}
    GEN._apply_hard_rule(T, B)
    assert T["pyr_ctx_thr"]["values"] == {"generic_sp2_N": 30.0}            # 29.4 tighter, new below default
    assert set(T["pyr_ctx_thr"]["keep"]) == {"vinyl_C", "new_ctx"}
    assert T["conj_jag_tol"]["values"] == {"enone": 88.0}                   # stiff kept, 85.5 tighter
    assert set(T["conj_jag_tol"]["keep"]) == {"amidinate", "ester", "aryl_nitro"}
    assert T["rgn_floor"]["values"] == {"cage": 0.80} and set(T["rgn_floor"]["keep"]) == {"chain"}
    assert T["neosilyl_mcsi_max"]["values"] == {} and set(T["neosilyl_mcsi_max"]["keep"]) == {"Si"}
    monkeypatch.setattr(GEN, "HARD_RULE", "quota")
    T2 = {"rgn_floor": tab({"chain": 0.95})}
    GEN._apply_hard_rule(T2, B)
    assert T2["rgn_floor"]["values"] == {"chain": 0.95}                     # quota: only the pinned keys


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
    assert doc["format"] in CR.FORMATS


def test_cr_generator_split_is_disjoint_skips_the_lockbox_and_names_the_source(tmp_path):
    assert GEN.main(["split", "--corpus", str(FIX), "--source", "COD test fixtures", "--exclude-suffix", "1",
                     "--out-dir", str(tmp_path)]) == 0
    calib = GEN._read_ids(str(tmp_path / "calib.ids"))
    hold = GEN._read_ids(str(tmp_path / "holdout.ids"))
    assert (tmp_path / "calib.ids").read_text().startswith("# source: COD test fixtures")
    assert not set(calib) & set(hold)
    assert not [r for r in calib + hold if r.endswith("1")]
    assert sorted(calib + hold) == sorted(f.stem for f in FIX.glob("*.xyz") if not f.stem.endswith("1"))


def test_cr_generator_writes_the_source_into_every_output(tmp_path):
    o, s = tmp_path / "t.json", tmp_path / "s.json"
    assert GEN.main(["build", "--corpus", str(FIX), "--source", "COD test fixtures", "--out", str(o),
                     "--stats-out", str(s), "--sample-override", "50"]) == 0
    assert json.loads(o.read_text())["source"] == "COD test fixtures"
    assert json.loads(s.read_text())["source"] == "COD test fixtures"


@pytest.mark.parametrize("label", ["CSD 2026.1", "CCDC 2026 export", "Cambridge Structural Database",
                                   "my private corpus"])
def test_cr_generator_refuses_a_non_cod_output_inside_a_git_work_tree(label, tmp_path):
    cal = REPO / "delfin" / "weddell" / "calibration"
    for argv in (["build", "--out", str(cal / "x.json")],
                 ["build", "--out", str(tmp_path / "x.json"), "--stats-out", str(REPO / "x_stats.json")],
                 ["split", "--out-dir", str(cal)]):
        with pytest.raises(SystemExit, match="inside a git work tree"):
            GEN.main(argv[:1] + ["--corpus", str(FIX), "--source", label] + argv[1:])
    link = tmp_path / "link"
    link.symlink_to(cal)
    with pytest.raises(SystemExit, match="inside a git work tree"):
        GEN.main(["build", "--corpus", str(FIX), "--source", label, "--out", str(link / "x.json")])
    assert not (cal / "x.json").exists() and not (REPO / "x_stats.json").exists()


@pytest.mark.parametrize("label", ["COD 2026-05-21", "cod"])
def test_cr_generator_treats_a_cod_label_on_non_cod_ids_as_protected(label, tmp_path):
    corpus = tmp_path / "corpus"
    corpus.mkdir()
    fx = sorted(FIX.glob("*.xyz"))
    for f, name in zip(fx, ["ABCDEF", "GHIJKL01", fx[2].stem]):
        (corpus / f"{name}.xyz").write_bytes(f.read_bytes())
    cal = REPO / "delfin" / "weddell" / "calibration"
    for argv in (["build", "--out", str(cal / "x.json"), "--sample-override", "20"], ["split", "--out-dir", str(cal)]):
        with pytest.raises(SystemExit, match="inside a git work tree"):
            GEN.main(argv[:1] + ["--corpus", str(corpus), "--source", label] + argv[1:])
    assert not (cal / "x.json").exists() and not (cal / "calib.ids").exists()
    repo = tmp_path / "repo"                                       # a COD corpus may write into a work tree
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    assert GEN.main(["split", "--corpus", str(FIX), "--source", label, "--out-dir", str(repo)]) == 0


def test_cr_generator_asks_git_whether_an_output_is_in_a_work_tree(tmp_path, monkeypatch):
    gd, wt = tmp_path / "gd", tmp_path / "wt"
    wt.mkdir()
    subprocess.run(["git", "init", "-q", "--bare", str(gd)], check=True)
    monkeypatch.setenv("GIT_DIR", str(gd))
    monkeypatch.setenv("GIT_WORK_TREE", str(wt))
    assert not any((p / ".git").exists() for p in [wt, *wt.parents])   # no .git on the path
    with pytest.raises(SystemExit, match="inside a git work tree"):
        GEN.main(["split", "--corpus", str(FIX), "--source", "CSD 2026.1", "--out-dir", str(wt)])
    assert not (wt / "calib.ids").exists()


def test_cr_generator_refuses_to_run_with_the_switch_on(tmp_path):
    os.environ[CR.SWITCH] = "1"
    with pytest.raises(SystemExit, match="unset WEDDELL_COD_RECAL"):
        GEN.main(["build", "--corpus", str(FIX), "--source", "COD test", "--out", str(tmp_path / "t.json")])
    os.environ[CR.SWITCH] = "off"
    assert GEN.main(["build", "--corpus", str(FIX), "--source", "COD test", "--out", str(tmp_path / "t.json"),
                     "--sample-override", "20"]) == 0


def test_cr_gitignore_covers_the_generator_output_names():
    for rel in ("calib.ids", "holdout.ids", "delfin/weddell/calibration/x_embedded_stats.json",
                "delfin/weddell/calibration/_embedded_bands.csd.json", "embedded_csd_calib.json"):
        r = subprocess.run(["git", "check-ignore", "-q", rel], cwd=REPO)
        assert r.returncode == 0, rel
