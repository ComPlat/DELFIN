"""CSD-derived detector thresholds route through the crystal-tables register.

Red-first for the cod-reg-2412/cr4-ml wave (M-L and remaining detectors;
the angle family is test_crystaltables_csd_legacy_routing.py): the detector
constants below are still plain module literals. Each test asserts the state AFTER routing
through ``crystaltables.table(name, default=<constant>, source='CSD-legacy')``:

1. identity — without an override ``table()`` returns the default object
   itself, so the module binds the identical object it always bound
   (byte-identical default behaviour, proven per constant).
2. override — one override per file proves the detector module actually
   reads the swapped value (child process, conftest child_env).
3. provenance — ``tables_provenance`` counts the CSD-legacy slots.

monkeypatch only, no home paths, nothing survives the test.
"""
import subprocess
import sys

import pytest

from conftest import child_env

from delfin.crystaltables import (
    _EMBEDDED_SOURCE,
    SLOTS,
    table,
)

# ------------------------------------------------------------------ routing
# (module, constant, slot name) — one slot per constant or dict; the names
# are stable and descriptive: <detector>.<constant>.
ROUTED = [
    ("delfin.weddell.detectors._md_cutoff_table", "IDEAL_MD",
        "_md_cutoff_table.IDEAL_MD"),
    ("delfin.weddell.detectors._md_cutoff_table", "IDEAL_MD_LN_EXT",
        "_md_cutoff_table.IDEAL_MD_LN_EXT"),
    ("delfin.weddell.detectors._md_cutoff_table", "IDEAL_MD_MG_EXT",
        "_md_cutoff_table.IDEAL_MD_MG_EXT"),
    ("delfin.weddell.detectors._md_cutoff_table", "HAPTO_CENTROID",
        "_md_cutoff_table.HAPTO_CENTROID"),
    ("delfin.weddell.detectors.metal_bond_asymmetry", "_K_ELEM",
        "metal_bond_asymmetry._K_ELEM"),
    ("delfin.weddell.detectors.find_ml_bond_length", "_NOT_COORD_FACTOR",
        "find_ml_bond_length._NOT_COORD_FACTOR"),
    ("delfin.weddell.detectors.find_coord_angle_rmsd", "PER_SHAPE_FLAG",
        "find_coord_angle_rmsd.PER_SHAPE_FLAG"),
    ("delfin.weddell.detectors.ring_piercing", "_RGN_FLOOR",
        "ring_piercing._RGN_FLOOR"),
    ("delfin.weddell.detectors.find_env_realism", "CRYSTAL_UNSEEN_RATE",
        "find_env_realism.CRYSTAL_UNSEEN_RATE"),
    ("delfin.weddell.detectors.find_lone_pair_coordination", "_SUM3_THR",
        "find_lone_pair_coordination._SUM3_THR"),
    ("delfin.weddell.detectors.metric_two_coord_angle", "_IDEAL",
        "metric_two_coord_angle._IDEAL"),
    ("delfin.weddell.detectors.metric_ring_conformation", "CHAIR_MAX_DEV",
        "metric_ring_conformation.CHAIR_MAX_DEV"),
    ("delfin.weddell.detectors.find_hapto_integrity", "CENTROID_MAX",
        "find_hapto_integrity.CENTROID_MAX"),
    ("delfin.weddell.detectors.find_severe_atom_overlap", "HEAVY_OVERLAP_THRESHOLD",
        "find_severe_atom_overlap.HEAVY_OVERLAP_THRESHOLD"),
    ("delfin.weddell.detectors.find_topology_loss", "_COORD_MAX_ABS",
        "find_topology_loss._COORD_MAX_ABS"),
    ("delfin.weddell.detectors.find_sp3_carbon_donor_geometry", "_M_D_RATIO_MAX",
        "find_sp3_carbon_donor_geometry._M_D_RATIO_MAX"),
    ("delfin.weddell.detectors.find_noncovalent_ww", "_HB_DA_MAX",
        "find_noncovalent_ww._HB_DA_MAX"),
    ("delfin.manta._mirror_enum", "_MIRROR_DUP_DEFAULT",
        "_mirror_enum.DELFIN_MIRROR_PER_ISOMER_DUP"),
    ("delfin.manta.pre_uff_snap", "_GATE_V2_DONOR_HIGH",
        "pre_uff_snap._GATE_V2_DONOR_HIGH"),
]


def test_identity_without_override_per_constant():
    """No override: each routed constant is the identical object it always was."""
    for module, attr, slot in ROUTED:
        mod = __import__(module, fromlist=[attr])
        default = getattr(mod, attr)
        routed = table(slot, default=default, generator=None, source="CSD-legacy")
        assert routed is default, f"{module}.{attr} not identity"


def test_each_routed_slot_registers_as_csd_legacy():
    """Every call registers an embedded slot whose source label is CSD-legacy."""
    for module, attr, slot in ROUTED:
        mod = __import__(module, fromlist=[attr])
        default = getattr(mod, attr)
        table(slot, default=default, generator=None, source="CSD-legacy")
        assert _EMBEDDED_SOURCE.get(f"embedded/{slot}.tsv") == "CSD-legacy", slot
        names = [s.name for s in SLOTS if s.kind == "embedded"]
        assert f"{slot}.tsv" in names, slot


def test_provenance_counts_csd_legacy_slots():
    """The provenance summary counts how many CSD-legacy defaults are active."""
    from delfin.crystaltables import tables_provenance_summary
    for module, attr, slot in ROUTED:
        mod = __import__(module, fromlist=[attr])
        table(slot, default=getattr(mod, attr), generator=None, source="CSD-legacy")
    summary = tables_provenance_summary()
    assert summary["csd_legacy"] >= len(ROUTED), summary


def test_override_changes_value_detector_binds(tmp_path):
    """One override per file: the detector module binds the swapped value."""
    cases = [
        ("find_env_realism.CRYSTAL_UNSEEN_RATE",
         "from delfin.weddell.detectors.find_env_realism import CRYSTAL_UNSEEN_RATE; "
         "print(CRYSTAL_UNSEEN_RATE)",
         "value\t0.0095\n", "0.0095"),
        ("find_severe_atom_overlap.HEAVY_OVERLAP_THRESHOLD",
         "from delfin.weddell.detectors.find_severe_atom_overlap import "
         "HEAVY_OVERLAP_THRESHOLD; print(HEAVY_OVERLAP_THRESHOLD)",
         "value\t0.95\n", "0.95"),
        ("metric_ring_conformation.CHAIR_MAX_DEV",
         "from delfin.weddell.detectors.metric_ring_conformation import "
         "CHAIR_MAX_DEV; print(CHAIR_MAX_DEV)",
         "value\t30.0\n", "30.0"),
    ]
    for slot, probe, rows, want in cases:
        name = slot.split(".", 1)[1]
        var = f"DELFIN_TABLE_{slot.upper()}"
        p = tmp_path / f"{slot}.tsv"
        p.write_text(rows)
        env = child_env(tmp_path)
        env[var] = str(p)
        mod = probe.split("import ")[1].split(";")[0].split()[-1]
        r = subprocess.run([sys.executable, "-c", probe], env=env,
                           capture_output=True, text=True, timeout=120)
        assert r.returncode == 0, r.stderr
        assert r.stdout.strip() == want, slot
