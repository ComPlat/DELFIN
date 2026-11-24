"""``delfin weddell ...`` reaches the judge, and so does the console script.

The command line is the same function whichever way it is entered:
``delfin weddell``, ``delfin-weddell`` (pyproject console script) and
``python -m delfin.weddell``.  A structure written to a temporary folder is judged
without any configuration, and the record comes back as JSON on stdout.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pytest

_WATER = """3
water
O   0.000000   0.000000   0.117300
H   0.000000   0.757200  -0.469200
H   0.000000  -0.757200  -0.469200
"""

_METHANE = """5
methane
C   0.000000   0.000000   0.000000
H   0.629118   0.629118   0.629118
H  -0.629118  -0.629118   0.629118
H  -0.629118   0.629118  -0.629118
H   0.629118  -0.629118  -0.629118
"""


@pytest.fixture(autouse=True)
def _no_crystal_data(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "ccdc", None)
    monkeypatch.setenv("WEDDELL_CALIBRATION_DIR", str(tmp_path / "no_tables"))
    monkeypatch.setenv("WEDDELL_CRYSTAL_DIR", str(tmp_path / "no_crystals"))
    for k in ("EYE_CCDC_DIR", "EYE_SMILES_POOL", "WEDDELL_SMILES_POOL"):
        monkeypatch.delenv(k, raising=False)


def _json_on_stdout(capsys):
    out = capsys.readouterr().out
    start = out.index("{")
    return json.loads(out[start:])


def test_the_subcommand_measures_a_structure(tmp_path, capsys):
    from delfin.cli import main

    xyz = tmp_path / "water.xyz"
    xyz.write_text(_WATER)
    rc = main(["weddell", "measure", str(xyz)])
    assert rc == 0
    rec = _json_on_stdout(capsys)
    assert rec["n_atoms"] == 3
    assert "eye_score" in rec


def test_the_subcommand_runs_the_full_verdict_with_a_smiles(tmp_path, capsys):
    from delfin.cli import main

    xyz = tmp_path / "methane.xyz"
    xyz.write_text(_METHANE)
    rc = main(["weddell", "full", str(xyz), "C"])
    assert rc == 0
    rec = _json_on_stdout(capsys)
    assert rec["n_hard"] == 0
    assert "findings" in rec and "group_theoretic" in rec


def test_an_unknown_command_is_refused_with_help(capsys):
    from delfin.weddell.eye import main

    # argparse refuses an unknown command with exit status 2 and lists the
    # commands it does know on stderr.
    with pytest.raises(SystemExit) as e:
        main(["no-such-command"])
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert "measure" in err and "full" in err


def test_the_console_script_and_module_entry_point_are_declared():
    root = Path(__file__).resolve().parents[1]
    pyproject = (root / "pyproject.toml").read_text()
    assert re.search(r'^delfin-weddell\s*=\s*"delfin\.weddell\.eye:main"', pyproject, re.M)
    assert re.search(r'include\s*=\s*\[.*"delfin\*".*\]', pyproject)
    assert (root / "delfin" / "weddell" / "__main__.py").exists()
