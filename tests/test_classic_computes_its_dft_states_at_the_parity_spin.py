"""method=classic computes its DFT states at the lowest parity spin; a start spin shapes the geometry only.

User decision 28.12.2026: classic computes every DFT state (initial, ox,
red) with M=1 for an even and M=2 for an odd electron count. A set
multiplicity_global_opt acts only on the steps before DFT (structure
build, xTB pre-optimisation, GOAT, CREST, solvator), and the run says so.
On main the initial job ran at multiplicity_global_opt while ox/red ran at
1/2 and the report said 1/2. Without the key nothing changes.

The cobalt complex of the input corpus has 57 electrons; at charge +1 it
has 56, so its parity spin is the singlet and a quintet start spin fits.
"""

from __future__ import annotations

import logging
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import pytest

from orca_input_corpus import COBALT_COMPLEX, _config

from delfin.workflows import pipeline
from delfin.workflows.engine import classic

NEUTRAL_ELECTRONS = 57
CHARGE = 1
CORES = 4


class _ClassicCaptured(Exception):
    pass


class _Stop(Exception):
    """Raised where ORCA would start: the input is written by then."""


def _no_orca(*_args, **_kw):
    raise _Stop


def _classic_phase(root: Path, monkeypatch, start_spin, run_multiplicity):
    """(what the pre-DFT steps got, the kwargs the classic jobs got) of run_classic_phase."""
    monkeypatch.chdir(root)
    (root / "start.txt").write_text(COBALT_COMPLEX, encoding="utf-8")
    keys = {"method": "classic", "charge": CHARGE, "XTB_OPT": "yes", "XTB_GOAT": "yes",
            "CREST": "yes", "XTB_SOLVATOR": "yes", "calc_initial": "yes",
            "oxidation_steps": "", "reduction_steps": "", "calc_prop_of_interest": "no",
            "ESD_modul": "no"}
    if start_spin is not None:
        keys["multiplicity_global_opt"] = start_spin
    config = _config(**keys)
    pre_dft = {}
    monkeypatch.setattr(pipeline, "_keep_built_structure", lambda config, workdir: "")
    monkeypatch.setattr(pipeline, "XTB", lambda m, c, cfg: pre_dft.setdefault("XTB", m))
    monkeypatch.setattr(pipeline, "XTB_GOAT", lambda m, c, cfg: pre_dft.setdefault("GOAT", m))
    monkeypatch.setattr(pipeline, "run_crest_workflow",
                        lambda pal, solv, c, m, inp, config=None: pre_dft.setdefault("CREST", m))
    monkeypatch.setattr(pipeline, "XTB_SOLVATOR",
                        lambda inp, m, c, solv, n, cfg: pre_dft.setdefault("SOLVATOR", m))
    monkeypatch.setattr(pipeline.gpu_stage, "stop_after_global_opt", lambda *a, **k: None)
    monkeypatch.setattr(pipeline, "GlobalOrcaScheduler", mock.MagicMock())
    captured = {}

    def _execute(config, allow_parallel, scheduler, **kwargs):
        captured.update(kwargs)
        raise _ClassicCaptured

    monkeypatch.setattr(pipeline, "execute_classic_workflows", _execute)
    bundle = SimpleNamespace(**{name: str(root / f"{name}.xyz") for name in (
        "xyz_initial", "xyz_red1", "xyz_red2", "xyz_ox1", "xyz_ox2")}, **{
        name: str(root / f"{name}.inp") for name in (
            "output_ox1", "output_ox2", "output_ox3", "output_red1", "output_red2",
            "output_red3")}, output_initial=str(root / "initial.inp"))
    ctx = SimpleNamespace(config=config, multiplicity=run_multiplicity, charge=CHARGE,
                          total_electrons_txt=NEUTRAL_ELECTRONS, PAL=8, solvent="water",
                          number_explicit_solv_molecules=0, control_file_path=root / "CONTROL.txt",
                          input_file=str(root / "start.txt"), file_bundle=bundle,
                          metals=["Co"], metal_basisset="def2-TZVP", main_basisset="def2-SVP")
    with pytest.raises(_ClassicCaptured):
        pipeline.run_classic_phase(ctx)
    return config, pre_dft, captured


def _initial_input(root: Path, monkeypatch, config, kwargs) -> str:
    """initial.inp as the classic initial job writes it, stopped where ORCA would run."""
    monkeypatch.setattr(classic, "run_orca_with_intelligent_recovery", _no_orca)
    manager = mock.Mock()
    manager.derive_core_bounds.return_value = (1, CORES, CORES)
    manager._jobs = {}
    classic._populate_classic_jobs(manager, config, kwargs)
    jobs = {call.args[0].job_id: call.args[0] for call in manager.add_job.call_args_list}
    with pytest.raises(_Stop):
        jobs["classic_initial"].work(CORES)
    return (root / "initial.inp").read_text(encoding="utf-8")


def _xyz_line(text: str) -> str:
    return next(line for line in text.splitlines() if line.lstrip().startswith("* xyz"))


def test_classic_computes_the_parity_spin_with_a_start_spin(tmp_path, monkeypatch, caplog):
    """multiplicity_global_opt=5 on the 56-electron complex: every pre-DFT step
    gets 5 (cli.py hands the start spin over as the run multiplicity), the
    initial job runs as the singlet, and the run says so."""
    with caplog.at_level(logging.WARNING):
        config, pre_dft, kwargs = _classic_phase(tmp_path, monkeypatch, 5, 5)
    assert pre_dft == {"XTB": 5, "GOAT": 5, "CREST": 5, "SOLVATOR": 5}, pre_dft
    assert kwargs["ground_multiplicity"] == 1
    assert [r for r in caplog.records if "computes the DFT steps at M=1/2 (here M=1)" in
            r.getMessage() and "multiplicity_global_opt=5" in r.getMessage()], caplog.text
    assert _xyz_line(_initial_input(tmp_path, monkeypatch, config, kwargs)).split()[2:4] == \
        [str(CHARGE), "1"]


def test_classic_without_a_start_spin_writes_initial_as_before(tmp_path, monkeypatch, caplog):
    """No key: the run multiplicity cli.py derived (the parity guess) goes
    everywhere, as on main, and nothing is said."""
    with caplog.at_level(logging.WARNING):
        config, pre_dft, kwargs = _classic_phase(tmp_path, monkeypatch, None, 1)
    assert pre_dft == {"XTB": 1, "GOAT": 1, "CREST": 1, "SOLVATOR": 1}, pre_dft
    assert kwargs["ground_multiplicity"] == 1
    assert not [r for r in caplog.records if "computes the DFT steps at M=1/2" in r.getMessage()]
    written = _initial_input(tmp_path, monkeypatch, config, kwargs)
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    reference = reference_dir / "initial.inp"
    classic.read_and_modify_file_1(str(tmp_path / "start.txt"), str(reference), CHARGE, 1,
                                   "water", ["Co"], "def2-TZVP", "def2-SVP", config, "")
    classic._update_pal_block(str(reference), CORES)
    assert written == reference.read_text(encoding="utf-8")


def test_a_start_spin_that_is_the_parity_spin_says_nothing(tmp_path, monkeypatch, caplog):
    with caplog.at_level(logging.WARNING):
        _config_, _pre, kwargs = _classic_phase(tmp_path, monkeypatch, 1, 1)
    assert kwargs["ground_multiplicity"] == 1
    assert not [r for r in caplog.records if "computes the DFT steps at M=1/2" in r.getMessage()]
