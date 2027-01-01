"""WEDDELL's licence guard clears one large file by name AND content, nothing else.

delfin/weddell/tools/license_guard.py reports every non-code file above 5 MiB under
delfin/weddell as a blob to verify.  The maintainer cleared exactly one: the COD coordinate table
calibration/cod_coord_q.tsv.gz (COD, CC0, the lockbox ids ending in 0 excluded, built by
delfin.crystaltables.cod_coord_build).  It is cleared only with its pinned sha256, so another file
under its name is reported again, and every other large blob still is.
"""
from __future__ import annotations

import hashlib
import os
import shutil

import pytest

from delfin.weddell.tools import license_guard as lg

REL = "calibration/cod_coord_q.tsv.gz"
SHIPPED = os.path.join(lg.WEDDELL, *REL.split("/"))


def _lg_sha(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def test_exactly_one_large_file_is_cleared_and_its_sha_is_pinned():
    assert set(lg.LARGE_BLOB_ALLOW) == {REL}
    assert lg.LARGE_BLOB_ALLOW[REL] == "1291879ebb13e31121d133b6a743d5f702d3ef9cf03182afe269dacabb92bd65"
    assert _lg_sha(SHIPPED) == lg.LARGE_BLOB_ALLOW[REL]


def test_the_shipped_tree_passes_the_bundled_data_check():
    ok, issues = lg.check_no_bundled_ccdc()
    assert ok, issues


@pytest.fixture
def lg_tree(tmp_path, monkeypatch):
    root = tmp_path / "weddell"
    (root / "calibration").mkdir(parents=True)
    shutil.copyfile(SHIPPED, root / "calibration" / "cod_coord_q.tsv.gz")
    monkeypatch.setattr(lg, "WEDDELL", str(root))
    return root


def test_the_cleared_table_passes_in_a_tree_of_its_own(lg_tree):
    assert lg.check_no_bundled_ccdc() == (True, [])


def test_any_other_large_blob_is_still_reported(lg_tree):
    (lg_tree / "calibration" / "other_table.tsv.gz").write_bytes(b"\0" * (lg.LARGE_BLOB_BYTES + 1))
    ok, issues = lg.check_no_bundled_ccdc()
    assert not ok and issues == ["large non-code blob (verify not CCDC-derived): calibration/other_table.tsv.gz"]


def test_the_same_name_with_other_bytes_is_reported(lg_tree):
    (lg_tree / "calibration" / "cod_coord_q.tsv.gz").write_bytes(b"\1" * (lg.LARGE_BLOB_BYTES + 1))
    ok, issues = lg.check_no_bundled_ccdc()
    assert not ok and issues == ["allowlisted large blob changed (sha256 is not the cleared one): " + REL]


def test_the_cleared_name_elsewhere_is_reported(lg_tree):
    (lg_tree / "detectors").mkdir()
    shutil.copyfile(SHIPPED, lg_tree / "detectors" / "cod_coord_q.tsv.gz")
    ok, issues = lg.check_no_bundled_ccdc()
    assert not ok and issues == ["large non-code blob (verify not CCDC-derived): detectors/cod_coord_q.tsv.gz"]
