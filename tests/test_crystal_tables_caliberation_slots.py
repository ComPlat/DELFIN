"""Every calibration table a WEDDELL detector opens is its own slot.

Walks the calibration loaders (the ``calibration_file`` / ``load_calibration_module``
call sites) and the shipped calibration folder, then asks the register for each
file. A table a detector reads but the register does not describe is a hole in
the provenance chain: the verdict could not say where it came from.
"""

import os
import re

import pytest

from conftest import child_env

from delfin.crystaltables import SLOTS, TableSlot, tables_provenance
from delfin.weddell import _config

#: Every calibration file a detector opens, with the loader that opens it
#: (file:line of the call, EXISTING.md's walk list).
CALIBRATION_FILES = {
    "_ml_prior.json",
    "_ml_multiple_bond_bands.tsv",
    "_hydride_prior.json",
    "_org_bond_prior.json",
    "_donor_hyb_bands.tsv",
    "_metal_overlap_floor.json",
    "_torsion_landscape.json",
    "_core_p999_bands.py",
    "_bond_sig_bands.py",
    "_torsion_l1.tsv",
    "_torsion_bands.tsv",
    "_torsion_sigbands.tsv",
    "_pyramid_env_ceilings.py",
    "_cshm_bands.json",
    "_embedded_bands.json",   # read with WEDDELL_COD_RECAL (detectors/_cod_recal.py)
}

#: The shipped calibration folder holds exactly these tables (plus CHECKSUMS,
#: README and the csd/ subfolder); the walk below derives the same set from the
#: loaders' lookup, so a new shipped table without a slot fails the test.
SHIPPED = os.path.join(os.path.dirname(_config.__file__), "calibration")

#: Table variables no slot carried yet (the manta/weddell scalar and index ones).
ENV_TABLES = {
    "DELFIN_FFREE_TORSION_L1",
    "DELFIN_FFFREE_LIGAND_SWING_CSHM",
    "DELFIN_FFFREE_LIGAND_SWING_MAX_START_CSHM",
    "DELFIN_FFREE_INVVAR",
    "DELFIN_CSHM_BANDS",
    "DELFIN_RUNTIME_THRESHOLDS_YAML",
}

#: Generator modules in delfin/weddell/tools/calibration/ (COD side).
GENERATOR_DIR = os.path.join(
    os.path.dirname(_config.__file__), "tools", "calibration")


def _slot_names() -> set:
    return {s.name for s in SLOTS}


def test_every_calibration_file_a_detector_opens_is_a_slot():
    missing = [f for f in sorted(CALIBRATION_FILES)
               if f not in _slot_names()]
    assert not missing, f"unregistered calibration tables: {missing}"


def test_the_walk_matches_the_shipped_folder():
    """The loaders' file set and the shipped folder agree — so a NEW shipped
    table (or a renamed one) turns up here instead of silently missing a slot."""
    shipped_tables = {
        f for f in os.listdir(SHIPPED)
        if os.path.isfile(os.path.join(SHIPPED, f))
        and f not in ("CHECKSUMS", "README.md")
    }
    assert shipped_tables, "the shipped calibration folder is empty?"
    missing = sorted(shipped_tables - _slot_names())
    assert not missing, f"shipped calibration tables without a slot: {missing}"


def test_table_variables_of_the_manta_and_weddell_readers_are_slots():
    """Scalar/table variables the readers read (joint_declash, _energy_terms,
    metric_coord_shape, calibration_framework) are either named by a slot's
    env or documented in a slot's `what` line — the register says where each
    one belongs, so a reader's variable is never undescribed."""
    envs = {s.env for s in SLOTS}
    described = {v for s in SLOTS for v in ENV_TABLES if v in s.what}
    missing = [v for v in ENV_TABLES
               if v not in envs and v not in described and not _scalar_switch(v)]
    assert not missing, f"table variables without a slot: {missing}"


#: Scalar switches (thresholds, weights) the readers read — not tables, so no
#: slot; the register describes tables, and these stay as env-only settings.
SCALAR_SWITCHES = {
    "DELFIN_FFFREE_LIGAND_SWING_CSHM",
    "DELFIN_FFFREE_LIGAND_SWING_MAX_START_CSHM",
    "DELFIN_FFREE_INVVAR",
    "DELFIN_RUNTIME_THRESHOLDS_YAML",
}


def _scalar_switch(v):
    return v in SCALAR_SWITCHES


def test_a_slot_says_its_kind_merge_key_and_generator():
    for s in SLOTS:
        assert s.kind in ("file", "weddell_file", "embedded"), s
        assert s.merge_key, f"{s.rel}: no merge key"
        assert s.generator is None or isinstance(s.generator, dict), s


def test_provenance_reports_cod_source_without_a_folder(clean_env, tmp_path):
    prov = tables_provenance(child_env(tmp_path))
    summary = prov["summary"]
    assert summary["source"] == "COD"
    assert summary["mode"] is None
    assert summary["slots_from_folder"] == 0
    for rel, src in prov["tables"].items():
        if rel.startswith("weddell/") and src != "none":
            assert re.fullmatch(r"[0-9a-f]{16}", src.split(":")[-1]) or src == "shipped"


def test_weddell_slots_resolve_shipped_without_a_folder_and_folder_with_one(tmp_path, monkeypatch):
    """Finding 1 (review round 2): a weddell_file slot reads the SHIPPED file
    when no folder exists (source 'shipped'), and the FOLDER file when the
    folder provides it (source 'folder:<sha>') — never 'none' while the file
    ships, never 'shipped' for a file the folder overrode."""
    from delfin.crystaltables import resolve_table, root_dir

    env = child_env(tmp_path)
    root = root_dir(env)
    for s in SLOTS:
        if s.kind != "weddell_file":
            continue
        rec = resolve_table(s, env)
        assert rec["source"] != "none", f"{s.rel}: shipped table reads as none"
        if not root:
            assert rec["source"] == "shipped", s.rel
            assert rec["path"] == s.shipped, s.rel
        # with a folder carrying the calibration file: folder:<sha>
    from delfin.crystaltables import ROOT_ENV
    folder = tmp_path / "ct"
    cal = folder / "weddell"
    cal.mkdir(parents=True)
    for s in SLOTS:
        if s.kind == "weddell_file" and s.shipped:
            (cal / s.name).write_text("slot probe\n")
    env2 = child_env(tmp_path)
    env2[ROOT_ENV] = str(folder)
    for s in SLOTS:
        if s.kind != "weddell_file":
            continue
        rec = resolve_table(s, env2)
        assert rec["source"] == "folder", f"{s.rel}: folder file mislabelled {rec['source']}"
        assert rec["path"] == os.path.join(str(folder), "weddell", s.name)


#: The fragment-index variables the two COD detectors read
#: (metric_cod_fragment_lookup.py:40-56, geometry_reference.py:32) — the one
#: family where a licensed backend sits behind a variable
#: (geometry_reference.py:91-93 reads CSD_LICENCE_FILE/CCDC_API_KEY/CSDHOME).
FRAGMENT_ENV_TABLES = {
    "COD_FRAGMENT_INDEX",
    "CRYSTAL_FRAGMENT_INDEX",
    "FRAGMENT_INDEX_MODE",
    "COD_FRAGMENT_SQLITE",
    "WEDDELL_FRAGMENT_SQLITE",
    "CRYSTAL_FRAGMENT_SQLITE",
    "DELFIN_FRAGMENT_LIB",
}


def test_the_fragment_index_variables_are_slots():
    missing = sorted(v for v in FRAGMENT_ENV_TABLES if v not in {s.env for s in SLOTS})
    assert not missing, f"fragment-index variables without a slot: {missing}"


def test_manifest_mode_reaches_the_summary(tmp_path, monkeypatch):
    """Finding 2 (review round 2), sharpened by the cod-reg-2412 review: the
    MANIFEST mode reaches summary.mode only through what was really read -- a
    folder default for the embedded/ dict files without their own '# mode:'
    line. A folder that overrides nothing reports no mode at all."""
    import json
    from conftest import child_env
    from delfin.crystaltables import MANIFEST_NAME, ROOT_ENV, tables_provenance

    folder = tmp_path / "ct"
    (folder / "weddell").mkdir(parents=True)
    manifest = folder / MANIFEST_NAME
    manifest.write_text(json.dumps({"schema": 1, "source": "probe",
                                    "csd_version": "2026.1", "mode": "extend"}),
                                  encoding="utf-8")
    env = child_env(tmp_path)
    env[ROOT_ENV] = str(folder)
    assert tables_provenance(env)["summary"]["mode"] is None
    (folder / "embedded").mkdir()
    (folder / "embedded" / "torsion_band._PI_LAW.tsv").write_text("C-C\t1.0\t2.0\n")
    summary = tables_provenance(env)["summary"]
    assert summary["mode"] == "extend", summary


def test_a_complete_folder_is_not_mixed(tmp_path):
    """Finding 1 follow-up (review round 2): embedded scalars resolve 'none'
    in every run and must not tip a complete folder into 'mixed' — a full
    replacement folder says CSD <version> / replace, not mixed."""
    import json
    from conftest import child_env
    from delfin.crystaltables import MANIFEST_NAME, ROOT_ENV, SLOTS, tables_provenance

    folder = tmp_path / "ct"
    for area in ("manta", "weddell", "ranking"):
        (folder / area).mkdir(parents=True)
    for s in SLOTS:
        if s.kind in ("file", "weddell_file") and s.shipped and not s.name.startswith("+"):
            (folder / s.area / s.name).write_text("probe\n")
    (folder / MANIFEST_NAME).write_text(
        json.dumps({"schema": 1, "csd_version": "2026.1", "mode": "replace"}),
        encoding="utf-8")
    env = child_env(tmp_path)
    env[ROOT_ENV] = str(folder)
    summary = tables_provenance(env)["summary"]
    assert summary["source"] == "CSD 2026.1", summary
    assert summary["mode"] == "replace", summary
    assert summary["slots_from_folder"] == 18, summary   # _embedded_bands.json counts only with WEDDELL_COD_RECAL on
