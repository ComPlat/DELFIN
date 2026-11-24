"""The CSD corpus behind Weddell's CSD tables is rebuilt by its export script, never shipped as a refcode list.

* export_csd_corpus.py applies the project's filter to every entry of a (here: fake) CSD reader and writes the
  sorted id list corpus.ids whose sha256 --verify compares with calibration/CHECKSUMS;
* calibration/CHECKSUMS carries that sha256, the count and the CSD release, and no refcode list sits in the package;
* the Weddell public audit flags a refcode list (the ids are generated here, none is written into this file).
"""
from __future__ import annotations

import gzip
import hashlib
import sys
import types
from pathlib import Path

import delfin.weddell
from delfin.weddell.tools import weddell_public_audit as audit
from delfin.weddell.tools.calibration import export_csd_corpus as ecc

_ROOT = Path(delfin.weddell.__file__).resolve().parent


class _At:
    def __init__(self, sym, x, y=0.0, z=0.0):
        self.atomic_symbol = sym
        self.coordinates = types.SimpleNamespace(x=x, y=y, z=z)


class _Comp:
    def __init__(self, atoms):
        self.atoms = atoms


class _Entry:
    def __init__(self, ident, comps, disorder=False):
        self.identifier = ident
        self.has_disorder = disorder
        self.molecule = types.SimpleNamespace(components=comps)


def _complex(n_c=6, metal="Fe"):
    atoms = [_At(metal, 0.0)] + [_At("C", 1.5 * (i + 1)) for i in range(n_c)]
    return _Comp(atoms)


def _fake_ccdc(monkeypatch, entries):
    class _Reader:
        def __init__(self, name):
            assert name == "CSD"

        def __enter__(self):
            return iter(entries)

        def __exit__(self, *exc):
            return False

    io_mod = types.ModuleType("ccdc.io")
    io_mod.EntryReader = _Reader
    pkg = types.ModuleType("ccdc")
    pkg.io = io_mod
    monkeypatch.setitem(sys.modules, "ccdc", pkg)
    monkeypatch.setitem(sys.modules, "ccdc.io", io_mod)


def test_the_export_applies_the_filter_and_writes_a_sorted_id_list(tmp_path, monkeypatch):
    entries = [
        _Entry("T00003", [_complex()]),                                  # accepted
        _Entry("T00001", [_complex(), _Comp([_At("Cl", 9.0)])]),         # accepted (largest metal component)
        _Entry("T00002", [_complex()], disorder=True),                   # disorder
        _Entry("T00004", [_Comp([_At("C", 0.0), _At("C", 1.5)])]),       # no metal
        _Entry("T00005", [_Comp([_At("Fe", 0.0)] + [_At("N", 1.5 * (i + 1)) for i in range(6)])]),  # no carbon
        _Entry("T00006", [_complex(n_c=2)]),                             # 3 atoms: too small
        _Entry("T00007", [_Comp([_At("Fe", 0.0), _At("C", 0.5)] + [_At("C", 2.0 + 1.5 * i) for i in range(5)])]),  # clash
    ]
    _fake_ccdc(monkeypatch, entries)
    assert ecc.ecc_main(["--out-dir", str(tmp_path)]) == 0
    text = (tmp_path / "corpus.ids").read_text()
    assert text == "T00001\nT00003\n"
    assert sorted(p.stem for p in tmp_path.glob("*.xyz")) == ["T00001", "T00003"]
    man = (tmp_path / "MANIFEST.json").read_text()
    for key in ('"disorder": 1', '"no_metal": 1', '"no_carbon": 1', '"size": 1', '"clash": 1'):
        assert key in man
    assert hashlib.sha256(text.encode()).hexdigest() in man


def test_checksums_record_the_corpus_and_no_refcode_list_is_shipped():
    sha, count = ecc.ecc_recorded_checksum()
    assert sha and len(sha) == 64 and count == 307370
    assert "CSD 2026.1" in (_ROOT / "calibration" / "CHECKSUMS").read_text()
    assert not (_ROOT / "calibration" / "refcodes").exists()
    assert not list(_ROOT.rglob("*.ids")) and not [p for p in _ROOT.rglob("*.ids.gz") if "cod" not in p.parts]


def test_the_public_audit_flags_a_refcode_list(tmp_path):
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    ids = ["".join(letters[(i + k * 7) % 26] for k in range(6)) for i in range(20)]   # refcode-shaped, generated
    with gzip.open(tmp_path / "list.ids.gz", "wt") as fh:
        fh.write("\n".join(ids) + "\n")
    (tmp_path / "numbers.ids").write_text("\n".join(str(4000000 + i) for i in range(20)) + "\n")
    assert audit._is_refcode_list(str(tmp_path / "list.ids.gz"))
    assert not audit._is_refcode_list(str(tmp_path / "numbers.ids"))
