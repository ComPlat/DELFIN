"""The shipped calibration tables are COD-derived and the detectors find them.

Three guarantees:
  1. every table in delfin/weddell/calibration carries a ``source: COD`` marker
     and is what ``_config.calibration_file`` resolves to when no local folder
     is configured;
  2. the consuming detectors actually load them (non-empty priors, bands
     available) and report the COD provenance;
  3. a table in ``WEDDELL_CALIBRATION_DIR`` takes precedence, and the shipped
     set still serves every table the local folder lacks.
Plus: the generators are importable, the multiple-bond generator derives its
rows from a prior exactly as documented, and CHECKSUMS matches the shipped
files.
"""
from __future__ import annotations

import importlib
import json
from pathlib import Path

import pytest

from delfin.weddell import _config

REPO = Path(__file__).resolve().parents[1]
CAL = REPO / "delfin" / "weddell" / "calibration"

SHIPPED = [
    "_donor_hyb_bands.tsv",
    "_ml_prior.json",
    "_ml_multiple_bond_bands.tsv",
    "_hydride_prior.json",
    "_org_bond_prior.json",
    "_metal_overlap_floor.json",
    "_torsion_landscape.json",
    "_core_p999_bands.py",
    "_bond_sig_bands.py",
    "_pyramid_env_ceilings.py",
]


@pytest.fixture
def no_local_tables(monkeypatch):
    monkeypatch.delenv("WEDDELL_CALIBRATION_DIR", raising=False)


def _fresh_import(modname):
    """Import the module and re-execute it, so its import-time table loading
    sees the environment of the current test."""
    mod = importlib.import_module(modname)
    return importlib.reload(mod)


@pytest.mark.parametrize("name", SHIPPED)
def test_shipped_table_exists_and_names_the_cod(name, no_local_tables):
    path = _config.calibration_file(name)
    assert path is not None, f"{name} not found by the calibration lookup"
    assert Path(path).resolve() == (CAL / name).resolve()
    src = _config.calibration_source(name) or ""
    assert src.startswith("COD"), f"{name}: source marker is '{src}'"


def test_metal_ligand_prior_is_loaded_from_the_cod_table(no_local_tables):
    ML = _fresh_import("delfin.weddell.detectors.find_ml_bond_length")
    assert len(ML._PRIOR) > 100, "the COD metal-ligand prior did not load"
    with open(CAL / "_ml_prior.json", encoding="utf-8") as fh:
        d = json.load(fh)
    key = next(iter(d["pair"]))
    assert ML._PRIOR[tuple(key.split("|"))] == tuple(d["pair"][key])


def test_organic_hydride_and_torsion_tables_are_loaded(no_local_tables):
    OB = _fresh_import("delfin.weddell.detectors.find_organic_bond_length")
    assert "C|C|ar" in OB._PRIOR and OB._PRIOR["C|C|1"][0] > 1.4
    HY = _fresh_import("delfin.weddell.detectors.find_hydride_donor")
    assert HY._HYD_PRIOR, "the hydride prior did not load"
    TO = _fresh_import("delfin.weddell.detectors.find_torsion")
    assert "sp3_sp3" in TO._LAND and len(TO._LAND["sp3_sp3"]) >= 30


def test_overlap_floor_donor_bands_and_pyramid_ceilings_are_loaded(no_local_tables):
    MO = _fresh_import("delfin.weddell.detectors.find_metal_atom_overlap")
    MO._load_floors()
    assert ("Cu", "N") in MO._PAIR_FLOOR and 0.5 < MO._PAIR_FLOOR[("Cu", "N")] < 1.2
    DH = _fresh_import("delfin.weddell.detectors.find_donor_hybridisation")
    table = DH._read_band_table()
    assert any(k.startswith("N|") for k in table), "donor bands did not load"
    GG = _fresh_import("delfin.weddell.detectors.find_graph_geometry")
    assert len(GG.PYRAMID_ENV_CEILING) > 300
    assert all(v >= 8.0 for v in GG.PYRAMID_ENV_CEILING.values())


def test_bond_signature_bands_are_available(no_local_tables):
    ER = _fresh_import("delfin.weddell.detectors.find_env_realism")
    bands = ER._sig_bands_or_none()
    assert bands is not None and len(bands) > 1000
    n, lo, hi = next(iter(bands.values()))
    assert n >= ER.MIN_N and lo < hi


def test_core_p999_bands_module_loads(no_local_tables):
    mod = _config.load_calibration_module("_core_p999_bands")
    assert mod is not None
    assert ("C", "C") in mod.BOND_P999 and mod.GLOBAL_ANGLE_DEV_P999 > 0


def test_local_folder_takes_precedence_and_the_shipped_set_fills_the_rest(monkeypatch, tmp_path):
    local = tmp_path / "local"
    local.mkdir()
    (local / "_org_bond_prior.json").write_text(
        json.dumps({"source": "my own corpus", "pair": {"C|C|1": [1.999, 1.9, 2.1, 50]}}))
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(local))
    assert Path(_config.calibration_file("_org_bond_prior.json")) == local / "_org_bond_prior.json"
    OB = _fresh_import("delfin.weddell.detectors.find_organic_bond_length")
    assert OB._PRIOR["C|C|1"][0] == 1.999
    # a table the local folder lacks still comes from the shipped set
    assert Path(_config.calibration_file("_ml_prior.json")).parent == CAL
    # restore the shipped state for the other tests
    monkeypatch.delenv("WEDDELL_CALIBRATION_DIR")
    OB = _fresh_import("delfin.weddell.detectors.find_organic_bond_length")
    assert OB._PRIOR["C|C|1"][0] != 1.999


def test_pool_lookup_tolerates_the_cod_prefix(tmp_path):
    pool = tmp_path / "pool.txt"
    pool.write_text("COD1100249|CC(C)O\n1100250;c1ccccc1\n")
    assert _config.smiles_for("1100249", str(pool)) == "CC(C)O"
    assert _config.smiles_for("COD1100250", str(pool)) == "c1ccccc1"
    assert _config.smiles_for("1100251", str(pool)) is None


@pytest.mark.parametrize("mod", [
    "delfin.weddell.tools.calibration.rebuild_tables",
    "delfin.weddell.tools.calibration.calibrate_core_p999",
    "delfin.weddell.tools.calibration.bond_sig_bands",
    "delfin.weddell.tools.calibration.pyramid_env_ceilings",
    "delfin.weddell.tools.calibration.ml_multiple_bond_bands",
    "delfin.weddell.tools.calibration.compare_tables",
])
def test_generators_import(mod):
    importlib.import_module(mod)


def test_multiple_bond_bands_derive_from_the_prior():
    from delfin.weddell.tools.calibration import ml_multiple_bond_bands as ME
    prior = {"pair": {
        "U|O|me": [1.791, 1.687, 2.548, 1100], "U|O|sigma": [2.41, 2.2, 2.6, 500],
        "Zn|N|me": [2.04, 1.919, 2.458, 709], "Zn|N|sigma": [2.063, 1.858, 2.485, 6117],
        "Co|C|me": [2.088, 1.873, 2.115, 10],          # below MIN_N
        "Pt|N|me": [2.044, 1.904, 2.185, 102],         # no sigma counterpart
    }}
    rows = ME.rows_from_prior(prior)
    assert [(r[0], r[1]) for r in rows] == [("U", "O"), ("Zn", "N")]
    assert rows[0][6] == pytest.approx(1.791 / 2.41)


def test_checksums_file_lists_every_shipped_table():
    # the shipped set = the lines without a "csd/" prefix
    from delfin.weddell.tools.calibration import compare_tables as CT
    expected = {k: v for k, v in CT.read_checksums(str(CAL / "CHECKSUMS")).items() if "/" not in k}
    for name in SHIPPED:
        assert name in expected, f"{name} missing from CHECKSUMS"
        assert CT.content_sha256(str(CAL / name)) == expected[name], f"{name}: content checksum drifted"


def test_the_detectors_folder_ships_no_data_table():
    det = REPO / "delfin" / "weddell" / "detectors"
    stray = [p.name for p in det.iterdir() if p.suffix in (".tsv", ".json")]
    assert not stray, stray
    assert not (det / "_pyramid_env_ceilings.py").exists()
