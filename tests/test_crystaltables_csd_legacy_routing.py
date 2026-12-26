"""CSD-legacy routing: every WEDDELL detector statistic gets its own slot.

Red-first for the cod-reg-2412/cr4-angles wave: the detector constants below are
plain literals today, so no slot exists for them yet. Every test runs with
``DELFIN_CRYSTAL_TABLES_DIR`` pointed at ``tmp_path`` (never the real home
folder) and monkeypatch only, so no environment variable survives the test. No
crystal data: the override tables are written from the constants the code
already ships.

One slot per constant (or per dict): ``<detector>.<constant>``. The identity
test runs the interpreter as a child process and reads what the detector
module actually bound — the same probe shape
test_crystaltables_override_families uses.
"""
import subprocess
import sys

from delfin.crystaltables import SLOTS, _EMBEDDED_SOURCE, table, tables_provenance

# slot name -> (detector module, attribute, probe expression, published value)
ROUTED = {
    "find_angle_realism._THETA_BY_PERIOD":
        ("delfin.weddell.detectors.find_angle_realism", "_THETA_BY_PERIOD",
         "_THETA_BY_PERIOD[3]", "103.75"),
    "find_angle_realism._PHI_SLOPE":
        ("delfin.weddell.detectors.find_angle_realism", "_PHI_SLOPE",
         "_PHI_SLOPE", "0.87"),
    "find_angle_realism._P3_CUT":
        ("delfin.weddell.detectors.find_angle_realism", "_P3_CUT",
         "_P3_CUT['N'][1]", "28.0"),
    "find_angle_realism._P3_ETA_CUT":
        ("delfin.weddell.detectors.find_angle_realism", "_P3_ETA_CUT",
         "_P3_ETA_CUT['*'][1]", "76.4"),
    "find_angle_realism._ELEV_CUT":
        ("delfin.weddell.detectors.find_angle_realism", "_ELEV_CUT",
         "_ELEV_CUT['N'][1]", "43.2"),
    "find_angle_realism._PYR_CUT":
        ("delfin.weddell.detectors.find_angle_realism", "_PYR_CUT",
         "_PYR_CUT['P'][1]", "62.5"),
    "full_verdict._M_CO_BAND":
        ("delfin.weddell.detectors.full_verdict", "_M_CO_BAND",
         "_M_CO_BAND[0]", "0.98"),
    "full_verdict._PYR_CTX_THR":
        ("delfin.weddell.detectors.full_verdict", "_PYR_CTX_THR",
         "_PYR_CTX_THR['vinyl_C']", "34.0"),
    "full_verdict._PYR_AROM_THR":
        ("delfin.weddell.detectors.full_verdict", "_PYR_AROM_THR",
         "_PYR_AROM_THR", "31.0"),
    "full_verdict._PYR_DEFAULT":
        ("delfin.weddell.detectors.full_verdict", "_PYR_DEFAULT",
         "_PYR_DEFAULT", "24.0"),
    "find_graph_geometry._ANG_CRYST":
        ("delfin.weddell.detectors.find_graph_geometry", "_ANG_CRYST",
         "_ANG_CRYST", "28.0"),
    "smiles_geometry_check._SP_FLAG":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP_FLAG",
         "_SP_FLAG", "20.0"),
    "smiles_geometry_check._SP2_FLAG":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP2_FLAG",
         "_SP2_FLAG", "25.0"),
    "smiles_geometry_check._SP3_FLAG":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP3_FLAG",
         "_SP3_FLAG", "25.0"),
    "smiles_geometry_check._AROM_RMS_FLAG":
        ("delfin.weddell.detectors.smiles_geometry_check", "_AROM_RMS_FLAG",
         "_AROM_RMS_FLAG", "0.1"),
    "smiles_geometry_check._SP2_PLANAR_WALSH":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP2_PLANAR_WALSH",
         "_SP2_PLANAR_WALSH", "10.0"),
    "smiles_geometry_check._SP2_PYR_WALSH":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP2_PYR_WALSH",
         "_SP2_PYR_WALSH", "22.0"),
    "smiles_geometry_check._SP2_PYR_WALSH_FIXED":
        ("delfin.weddell.detectors.smiles_geometry_check", "_SP2_PYR_WALSH_FIXED",
         "_SP2_PYR_WALSH_FIXED", "12.0"),
    "find_pyramidalization._CONJ_CUT":
        ("delfin.weddell.detectors.find_pyramidalization", "_CONJ_CUT",
         "_CONJ_CUT[('C', 'N')]", "1.43"),
    "find_h_realism._H_MIN_BOND":
        ("delfin.weddell.detectors.find_h_realism", "_H_MIN_BOND",
         "_H_MIN_BOND", "0.7"),
    "find_h_realism._H_MIN_CLEAR_DEF":
        ("delfin.weddell.detectors.find_h_realism", "_H_MIN_CLEAR_DEF",
         "_H_MIN_CLEAR_DEF", "0.42"),
    "find_xh_integrity.M_H_MIN":
        ("delfin.weddell.detectors.find_xh_integrity", "M_H_MIN",
         "M_H_MIN", "1.0"),
    "find_xh_integrity.M_H_MAX":
        ("delfin.weddell.detectors.find_xh_integrity", "M_H_MAX",
         "M_H_MAX", "2.3"),
    "find_donor_h_toward_metal.FOLD_DEG":
        ("delfin.weddell.detectors.find_donor_h_toward_metal", "FOLD_DEG",
         "FOLD_DEG", "30.0"),
    "find_donor_h_toward_metal.SEVERE_DEG":
        ("delfin.weddell.detectors.find_donor_h_toward_metal", "SEVERE_DEG",
         "SEVERE_DEG", "15.0"),
    "find_methyl_angle_quality.angle_tolerance":
        ("delfin.weddell.detectors.find_methyl_angle_quality", "angle_tolerance",
         "angle_tolerance", "25.0"),
}


def test_every_routed_constant_is_registered_csd_legacy():
    """Each detector statistics slot exists, is embedded and labelled CSD-legacy."""
    import importlib
    mods = {mod for mod, *_ in ROUTED.values()}
    for mod in sorted(mods):
        importlib.import_module(mod)  # the detector's table() calls register their slots
    for name in ROUTED:
        slots = [s for s in SLOTS if s.kind == "embedded" and s.name == f"{name}.tsv"]
        assert slots, f"{name} must register an embedded slot at import"
        assert _EMBEDDED_SOURCE.get(f"embedded/{name}.tsv") == "CSD-legacy", name


def test_provenance_counts_csd_legacy_slots(tmp_path, monkeypatch):
    """tables_provenance counts how many CSD-legacy defaults are active."""
    import importlib
    mods = {mod for mod, *_ in ROUTED.values()}
    for mod in sorted(mods):
        importlib.import_module(mod)
    monkeypatch.setenv("DELFIN_CRYSTAL_TABLES_DIR", str(tmp_path))
    prov = tables_provenance()
    csd = [rel for rel in prov["tables"]
          if rel.startswith("embedded/") and "CSD-legacy" in str(prov["tables"][rel])]
    assert len(csd) >= len(ROUTED), prov


def test_scalar_override_and_identity(tmp_path, monkeypatch):
    """A swapped scalar changes what table() returns; identity without one."""
    p = tmp_path / "find_donor_h_toward_metal.FOLD_DEG.tsv"
    p.write_text("value\t28.0\n")
    monkeypatch.setenv("DELFIN_TABLE_FIND_DONOR_H_TOWARD_METAL.FOLD_DEG", str(p))
    got = table("find_donor_h_toward_metal.FOLD_DEG", default=30.0,
                generator={"cod": "delfin.weddell.detectors.find_donor_h_toward_metal",
                           "csd": None},
                source="CSD-legacy")
    assert got == 28.0
    monkeypatch.delenv("DELFIN_TABLE_FIND_DONOR_H_TOWARD_METAL.FOLD_DEG")
    d = table("find_donor_h_toward_metal.FOLD_DEG", default=30.0,
              generator=None, source="CSD-legacy")
    assert d == 30.0


def test_identity_without_override_child_process():
    """No override anywhere: every routed constant carries its published value."""
    for slot, (mod, attr, expr, want) in ROUTED.items():
        probe = f"from {mod} import {attr}; print({expr})"
        r = subprocess.run([sys.executable, "-c", probe],
                           capture_output=True, text=True, timeout=120)
        assert r.returncode == 0, (slot, r.stderr)
        assert r.stdout.strip() == want, slot
