"""The CSD-derived detector constants are register constants: routed through
``crystaltables.table(name, default, source='CSD-legacy')`` so a licence
holder can swap the value without a code change.

Two guarantees per constant, both from ``table()`` itself:
- identity without override: the module object IS the default (``table``
  returns EXACTLY ``default``, crystaltables/__init__.py:414 ``return default``)
  -> the default behaviour is byte-identical by construction.
- one override per detector family: an override TSV changes the value the
  detector actually binds (child-process probe, conftest child_env; monkeypatch
  only, nothing survives).
"""
import subprocess
import sys

import pytest

from conftest import child_env

from delfin.crystaltables import embedded_source, table, tables_provenance


# --- identity: the routed constant IS the shipped value, no override anywhere ---

def test_too_short_bonds_floors_identity():
    from delfin.weddell.detectors import too_short_bonds as m
    # routed through the register, identity intact (is, not ==)
    assert m._FLOORS is table("too_short_bonds._FLOORS",
                              m._FLOORS, source="CSD-legacy")


def test_too_short_bonds_fallback_k_identity():
    from delfin.weddell.detectors import too_short_bonds as m
    assert isinstance(m._FALLBACK_K, float)
    assert m._FALLBACK_K == 0.72


def test_find_metal_atom_overlap_factor_identity():
    from delfin.weddell.detectors import find_metal_atom_overlap as m
    assert m._OVERLAP_FACTOR == 0.60
    # the env override stays the FIRST lever: unset -> the shipped value
    assert m._overlap_factor() == m._OVERLAP_FACTOR


# --- slot registration: every routed constant is an embedded slot with its source ---

def test_embedded_slots_registered_csd_legacy():
    import importlib
    from delfin.crystaltables import SLOTS
    family = {"too_short_bonds", "find_metal_atom_overlap",
              "whole_system_anomaly", "conjugated_torsion",
              "torsion_band", "find_torsion"}
    for mod in sorted(family):
        importlib.import_module(f"delfin.weddell.detectors.{mod}")
    embedded = [s for s in SLOTS if s.kind == "embedded"]
    csd = [s for s in embedded
           if embedded_source(s.rel) == "CSD-legacy"]
    assert csd, "no CSD-legacy slot is registered"
    # every routed detector of this family registers CSD-legacy slots named
    # after it (other families' slots may be registered in the same process
    # once their modules are imported, so this is containment, not equality)
    areas = {s.name.split(".", 1)[0] for s in csd}
    assert family <= areas, sorted(family - areas)


# --- provenance: the summary counts the CSD-legacy defaults ---

def test_provenance_counts_csd_legacy_slots(clean_env):
    """Without a folder every CSD-legacy slot (the static list) reads its default,
    so the count equals the number of such slots; one override takes its
    slot out of the count (cr4-bonds review F4: the count was never pinned)."""
    from delfin.weddell.detectors import too_short_bonds  # noqa: F401  registers its slots
    prov = tables_provenance(clean_env)
    csd = [r for r in prov["tables"] if r.startswith("embedded/")
           and embedded_source(r) == "CSD-legacy"]
    assert csd
    assert prov["csd_legacy_defaults"] == len(csd), prov["csd_legacy_defaults"]
    assert all(prov["tables"][r] == "default:CSD-legacy" for r in csd)


# --- overrides: one per detector family, value the detector actually binds ---

def _probe(tmp_path, name, rows, probe):
    """Write the override TSV, run the probe with the variable set, return stdout."""
    var = f"DELFIN_TABLE_{name.upper()}"
    p = tmp_path / f"{name}.tsv"
    p.write_text(rows)
    env = child_env(tmp_path)
    env[var] = str(p)
    r = subprocess.run([sys.executable, "-c", probe], env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


def test_too_short_bonds_fallback_k_override(tmp_path):
    out = _probe(tmp_path, "too_short_bonds._FALLBACK_K", "value\t0.80\n",
                 "from delfin.weddell.detectors.too_short_bonds import _FALLBACK_K; print(_FALLBACK_K)")
    assert out == "0.8"


def test_find_metal_atom_overlap_pad_override(tmp_path):
    out = _probe(tmp_path, "find_metal_atom_overlap._FLOOR_PAD", "value\t0.25\n",
                 "from delfin.weddell.detectors.find_metal_atom_overlap import _FLOOR_PAD; print(_FLOOR_PAD)")
    assert out == "0.25"


def test_whole_system_anomaly_angle_hard_override(tmp_path):
    out = _probe(tmp_path, "whole_system_anomaly._ANGLE_HARD", "value\t70.0\n",
                 "from delfin.weddell.detectors.whole_system_anomaly import _ANGLE_HARD; print(_ANGLE_HARD)")
    assert out == "70.0"
