"""Every shipped Weddell module imports on a machine that has neither crystal
data nor the CSD Python API.

The judge is reference-free by default: the crystal-anchored checks and the
locally generated calibration tables are optional extras.  This test blocks
the ``ccdc`` package, points the data locations at empty folders and imports
every module of the package.  A module that needs a third-party library DELFIN
does not declare (MolBar, pymatgen, spyrmsd) is reported as skipped rather
than failed, so the test is meaningful on a minimal install too; everything
else must import cleanly.
"""
from __future__ import annotations

import importlib
import pkgutil
import sys
from pathlib import Path

import pytest

import delfin.weddell

_ROOT = Path(delfin.weddell.__file__).resolve().parent
_OPTIONAL_THIRD_PARTY = {"molbar", "pymatgen", "spyrmsd", "ase", "mendeleev", "openbabel", "dscribe"}


def _all_modules():
    names = []
    for info in pkgutil.walk_packages([str(_ROOT)], prefix="delfin.weddell."):
        names.append(info.name)
    return sorted(names)


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    monkeypatch.delenv("EYE_CCDC_DIR", raising=False)
    monkeypatch.delenv("EYE_SMILES_POOL", raising=False)
    monkeypatch.delenv("WEDDELL_SMILES_POOL", raising=False)


@pytest.mark.parametrize("name", _all_modules())
def test_module_imports_without_crystal_data(name):
    try:
        importlib.import_module(name)
    except ImportError as exc:
        missing = (getattr(exc, "name", "") or "").split(".")[0]
        if missing in _OPTIONAL_THIRD_PARTY:
            pytest.skip(f"{name} needs the optional library {missing}")
        raise


def test_the_package_lists_no_crystal_file():
    forbidden = {".cif", ".mol2", ".res", ".pdb", ".sdf"}
    found = [p for p in _ROOT.rglob("*") if p.suffix.lower() in forbidden]
    assert not found, found
