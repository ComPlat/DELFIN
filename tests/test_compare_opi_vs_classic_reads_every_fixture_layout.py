"""scripts/compare_opi_vs_classic.py must read the fixture tree as it exists.

Sibling of F6 in the same file: the loop copied only ``<name>.*`` and read
``<name>.out``, but the cas1 fixtures are committed as ``<name>_synth.out``
(tests/fixtures/orca611/cas1_*/*_synth.out). Running the script on the tree
died with FileNotFoundError instead of reporting the comparison.

Driven through the script's real entry point (``main``) with a scripted OPI
stand-in (CI does not install the orca extra).
"""
from __future__ import annotations

import importlib.util
import shutil
import sys
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "compare_opi_vs_classic.py"
FIXTURE = ROOT / "tests" / "fixtures" / "orca611" / "synth_h2o"


def _load_script():
    spec = importlib.util.spec_from_file_location("_compare_opi_vs_classic_2", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _install_fake_opi(monkeypatch):
    class Output:
        def __init__(self, basename, working_dir=None, version_check=True):
            self.basename = basename
            self.wd = Path(working_dir)

        def parse(self):
            pass

        def terminated_normally(self):
            return True

        def scf_converged(self):
            return True

        def _txt(self):
            return (self.wd / f"{self.basename}.out").read_text(errors="replace")

        def get_final_energy(self):
            for line in reversed(self._txt().splitlines()):
                if "FINAL SINGLE POINT ENERGY" in line:
                    return float(line.split()[-1])
            return None

        def get_free_energy(self):
            for line in reversed(self._txt().splitlines()):
                if "Final Gibbs free energy" in line:
                    return float(line.split()[-2])
            return None

    core = types.ModuleType("opi.output.core")
    core.Output = Output
    monkeypatch.setitem(sys.modules, "opi", types.ModuleType("opi"))
    monkeypatch.setitem(sys.modules, "opi.output", types.ModuleType("opi.output"))
    monkeypatch.setitem(sys.modules, "opi.output.core", core)


def test_a_fixture_named_name_synth_out_is_compared_not_crashed(tmp_path, monkeypatch, capsys):
    root = tmp_path / "orca611"
    d = root / "cas1_like"
    d.mkdir(parents=True)
    shutil.copy2(FIXTURE / "synth_h2o.out", d / "cas1_like_synth.out")
    (d / "PROVENANCE.md").write_text("synthetic\n")
    module = _load_script()
    module.FIXTURES = root
    _install_fake_opi(monkeypatch)
    rc = module.main()
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "cas1_like" in out and "FileNotFoundError" not in out, out


def test_a_fixture_with_no_energy_line_is_skipped_not_crashed(
        tmp_path, monkeypatch, capsys):
    """The committed cas1_*_synth.out files carry orbital occupations only.

    A directory whose only output has no energy line must be skipped with a
    named note and must never be handed to OPI as a run.
    """
    root = tmp_path / "orca611"
    d = root / "cas1_no_energy"
    d.mkdir(parents=True)
    (d / "cas1_no_energy_synth.out").write_text(
        "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"
        "Number of active orbitals ... 6\n"
        "Number of active electrons ... 6\n",
        encoding="utf-8",
    )
    module = _load_script()
    module.FIXTURES = root
    _install_fake_opi(monkeypatch)
    rc = module.main()
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "cas1_no_energy" in out, out
    assert "skipped" in out.lower(), out
    assert "Mismatches / read errors: 0" in out, out
