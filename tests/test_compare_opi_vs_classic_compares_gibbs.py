"""scripts/compare_opi_vs_classic.py must actually compare the Gibbs read.

F6: the script reads every fixture's classic Gibbs value (`classic_gibbs = ...`)
and never prints, compares or counts it, so the Gibbs half of the OPI-vs-classic
comparison silently never happens: a divergent Gibbs energy still printed
"Mismatches / read errors: 0" and exited 0.

Driven through the script's real entry point (``main``), with OPI replaced by a
scripted stand-in exactly like tests/test_opi_is_a_witness_when_it_is_there.py
(CI does not install the orca extra). The fixture is the committed synthetic
synth_h2o output.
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
    spec = importlib.util.spec_from_file_location("_compare_opi_vs_classic", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _install_fake_opi(monkeypatch, *, gibbs: float | None):
    """Fake OPI Output: SP energy from the .out, Gibbs from the argument."""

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

        def get_final_energy(self):
            text = (self.wd / f"{self.basename}.out").read_text(errors="replace")
            for line in reversed(text.splitlines()):
                if "FINAL SINGLE POINT ENERGY" in line:
                    try:
                        return float(line.split()[-1])
                    except ValueError:
                        return None
            return None

        def get_free_energy(self):
            return gibbs

    core = types.ModuleType("opi.output.core")
    core.Output = Output
    monkeypatch.setitem(sys.modules, "opi", types.ModuleType("opi"))
    monkeypatch.setitem(sys.modules, "opi.output", types.ModuleType("opi.output"))
    monkeypatch.setitem(sys.modules, "opi.output.core", core)


def _fixture_root(tmp_path: Path) -> Path:
    root = tmp_path / "orca611"
    shutil.copytree(FIXTURE, root / "synth_h2o")
    return root


def test_a_divergent_gibbs_energy_is_a_mismatch(tmp_path, monkeypatch, capsys):
    module = _load_script()
    module.FIXTURES = _fixture_root(tmp_path)
    # Classic text reads -76.31773120 Eh; OPI says something 1 mEh away.
    _install_fake_opi(monkeypatch, gibbs=-76.31673120)
    rc = module.main()
    out = capsys.readouterr().out
    assert rc == 1, f"a 1 mEh Gibbs divergence was not counted:\n{out}"
    assert "MISMATCH" in out, out


def test_an_opi_gibbs_that_is_missing_is_a_read_error(tmp_path, monkeypatch, capsys):
    module = _load_script()
    module.FIXTURES = _fixture_root(tmp_path)
    _install_fake_opi(monkeypatch, gibbs=None)
    rc = module.main()
    out = capsys.readouterr().out
    assert rc == 1, f"a missing OPI Gibbs read was silently accepted:\n{out}"


def test_matching_gibbs_energy_passes_control(tmp_path, monkeypatch, capsys):
    module = _load_script()
    module.FIXTURES = _fixture_root(tmp_path)
    _install_fake_opi(monkeypatch, gibbs=-76.3177312027805)
    rc = module.main()
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "Done. Mismatches / read errors: 0" in out, out
