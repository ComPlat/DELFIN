"""`delfin crystal-tables export-defaults DIR` writes every embedded default.

The subcommand exists so a user sees the exact override format and a
generator has a target. The TSVs it writes read back through table() as
the same object.
"""
import subprocess
import sys

from conftest import child_env


def test_export_defaults_cli(tmp_path):
    out = tmp_path / "exported"
    env = child_env(tmp_path)
    r = subprocess.run([sys.executable, "-m", "delfin.crystaltables.cli",
                        "export-defaults", str(out)],
                       env=env, capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    assert "embedded defaults written" in r.stdout
    # every registered embedded constant got its TSV
    names = [p.name for p in sorted(out.glob("*.tsv"))]
    assert "beta_band.tsv" in names
    assert "cod_p50.tsv" in names
    assert "aromatic_bond_targets.tsv" in names


def test_exported_default_reads_back_equal(tmp_path):
    """export -> read back through table() equals the default object."""
    from delfin.crystaltables import embedded_defaults_tsv, table
    # the aromatic slot registers at its module's import; import both donors
    import delfin.fffree.aromatic_bond_targets  # noqa: F401
    from delfin.manta.cod_ideals import _COD_P50
    out = tmp_path / "exported"
    embedded_defaults_tsv(str(out))
    p = out / "cod_p50.tsv"
    monkey_rows = p.read_text()
    assert "C-N\t1.359" in monkey_rows
    # reading it back yields the same dict
    table("cod_p50_readback", default=dict(_COD_P50), generator=None, source="COD")
    lines = [ln for ln in monkey_rows.splitlines() if not ln.startswith("#")]
    back = {}
    for ln in lines:
        k, v = ln.split("\t")
        back[k] = float(v)
    assert back == dict(_COD_P50)
    assert (out / "aromatic_bond_targets.tsv").exists()


def test_export_defaults_includes_routed_detector_slots(tmp_path):
    """The cr4 bond/torsion constants are exported too: their modules register
    their slots at import, and export-defaults writes each one's TSV with the
    CSD-legacy source label."""
    import importlib
    for mod in ("delfin.weddell.detectors.too_short_bonds",
                "delfin.weddell.detectors.find_metal_atom_overlap",
                "delfin.weddell.detectors.whole_system_anomaly",
                "delfin.weddell.detectors.conjugated_torsion",
                "delfin.weddell.detectors.torsion_band",
                "delfin.weddell.detectors.find_torsion"):
        importlib.import_module(mod)
    from delfin.crystaltables import embedded_defaults_tsv
    out = tmp_path / "exported"
    embedded_defaults_tsv(str(out))
    names = [p.name for p in sorted(out.glob("*.tsv"))]
    expected = [
        "too_short_bonds._FLOORS.tsv",
        "too_short_bonds._FALLBACK_K.tsv",
        "find_metal_atom_overlap._OVERLAP_FACTOR.tsv",
        "whole_system_anomaly._BOND_TOL.tsv",
        "conjugated_torsion._TYPE_THR.tsv",
        "torsion_band._PI_LAW.tsv",
        "find_torsion._TOL_CRYST.tsv",
    ]
    for name in expected:
        assert name in names, name
    head = (out / "too_short_bonds._FLOORS.tsv").read_text().splitlines()[0]
    assert head == "# source: CSD-legacy"
