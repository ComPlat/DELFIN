"""method=manually: an empty redox multiplicity runs with the parity-correct default.

Formaldehyde has 16 electrons: ox_step_1 (charge +1) has 15, ox_step_2 14,
red_step_1 17. An empty multiplicity_ox1 used to become multiplicity 1 for 15
electrons -- the input DELFIN wrote then stopped on the parity check before
ORCA ran. It now runs as a doublet, with an INFO line naming the value. Every
input that ran before (a set value, an empty even-electron state, the
starting multiplicity cli.py fills in when its parity fits) is written byte
for byte as before.

Red on origin/main: the first four tests. The byte-identity tests are green
on main too: they pin what must not move.
"""

from __future__ import annotations

import logging
from pathlib import Path
from unittest import mock

import pytest

from orca_input_corpus import FORMALDEHYDE, _config, _xyz

from delfin.workflows.engine import classic

NEUTRAL_ELECTRONS = 16  # formaldehyde CH2O
CORES = 4
SOURCES = ("initial.xyz", "ox_step_1.xyz", "ox_step_2.xyz", "red_step_1.xyz", "red_step_2.xyz")


class _Stop(Exception):
    """Raised where ORCA would start: the input is written by then."""


def _no_orca(*_args, **_kw):
    raise _Stop


def _kwargs(root: Path) -> dict:
    for name in SOURCES:
        _xyz(root / name, FORMALDEHYDE)
    return {
        "solvent": "water", "metals": [], "metal_basisset": "def2-TZVP",
        "main_basisset": "def2-SVP", "total_electrons_txt": NEUTRAL_ELECTRONS,
        "ground_multiplicity": 1, "ground_broken_sym": "", "include_excited_jobs": False,
        "xyz_file": str(root / "initial.xyz"), "xyz_file2": str(root / "red_step_1.xyz"),
        "xyz_file3": str(root / "red_step_2.xyz"), "xyz_file4": str(root / "ox_step_1.xyz"),
        "xyz_file8": str(root / "ox_step_2.xyz"),
        "output_file5": str(root / "ox_step_1.inp"), "output_file9": str(root / "ox_step_2.inp"),
        "output_file10": str(root / "ox_step_3.inp"), "output_file6": str(root / "red_step_1.inp"),
        "output_file7": str(root / "red_step_2.inp"), "output_file8": str(root / "red_step_3.inp"),
    }


def _manual_jobs(root: Path, monkeypatch, **control) -> dict:
    """The manual jobs for *control*, by id, with ORCA replaced by a stop."""
    monkeypatch.setattr(classic, "run_orca_with_intelligent_recovery", _no_orca)
    monkeypatch.chdir(root)
    config = _config(method="manually", oxidation_steps="1,2", reduction_steps="1",
                     calc_prop_of_interest="no", **control)
    manager = mock.Mock()
    manager.derive_core_bounds.return_value = (1, CORES, CORES)
    classic._populate_manual_jobs(manager, config, _kwargs(root))
    return {call.args[0].job_id: call.args[0] for call in manager.add_job.call_args_list}


def _run_manual(root: Path, monkeypatch, **control) -> dict:
    """The inputs the manual jobs write for *control*, stopped where ORCA would run."""
    for job in _manual_jobs(root, monkeypatch, **control).values():
        with pytest.raises(_Stop):
            job.work(CORES)
    return {name: (root / name).read_bytes()
            for name in ("ox_step_1.inp", "ox_step_2.inp", "red_step_1.inp")}


def _reference(root: Path, name: str, charge: int, multiplicity: int, broken_sym: str = "") -> bytes:
    """The input the manual job wrote before this change: same writer, old multiplicity."""
    config = _config(method="manually", oxidation_steps="1,2", reduction_steps="1",
                     calc_prop_of_interest="no")
    ref_dir = root / "reference"
    ref_dir.mkdir(exist_ok=True)
    source = _xyz(ref_dir / "geom.xyz", FORMALDEHYDE)
    target = ref_dir / name
    classic.read_xyz_and_create_input3(str(source), str(target), charge, multiplicity, "water", [],
                                       "def2-TZVP", "def2-SVP", config, broken_sym)
    classic._update_pal_block(str(target), CORES)
    return target.read_bytes().replace(str(source).encode(), b"SRC")


def _assert_input_as_before(written: bytes, root: Path, reference: bytes) -> None:
    for name in SOURCES:
        written = written.replace(str(root / name).encode(), b"SRC")
    assert written == reference


def _coordinate_line(text: bytes) -> list:
    for line in text.decode().splitlines():
        if line.startswith("*"):
            return line.split()
    raise AssertionError("no coordinate line")


def test_an_empty_odd_electron_state_runs_as_a_doublet(tmp_path, monkeypatch, caplog):
    """Red on main: '* xyz 1 1' (15 electrons as a singlet), stopped before ORCA."""
    with caplog.at_level(logging.INFO):
        written = _run_manual(tmp_path, monkeypatch)
    assert _coordinate_line(written["ox_step_1.inp"])[2:4] == ["1", "2"]
    assert _coordinate_line(written["red_step_1.inp"])[2:4] == ["-1", "2"]
    said = [r.getMessage() for r in caplog.records if "multiplicity_ox1 is empty" in r.getMessage()]
    assert said and "parity-correct default multiplicity 2" in said[0], said
    assert "method=OCCUPIER" in said[0]


def test_an_empty_even_electron_state_stays_a_singlet(tmp_path, monkeypatch, caplog):
    """Red on main only through the info line: the input itself is unchanged."""
    with caplog.at_level(logging.INFO):
        written = _run_manual(tmp_path, monkeypatch)
    assert _coordinate_line(written["ox_step_2.inp"])[2:4] == ["2", "1"]
    assert any("multiplicity_ox2 is empty" in r.getMessage()
               and "default multiplicity 1" in r.getMessage() for r in caplog.records)


def test_a_filled_starting_multiplicity_that_misfits_takes_the_default(tmp_path, monkeypatch, caplog):
    """cli.py fills an empty slot with the starting multiplicity (1 here). For
    15 electrons that cannot run; main wrote '* xyz 1 1'."""
    keys = ["multiplicity_ox1", "multiplicity_ox2", "multiplicity_red1"]
    with caplog.at_level(logging.INFO):
        written = _run_manual(tmp_path, monkeypatch, multiplicity_ox1=1, multiplicity_ox2=1,
                              multiplicity_red1=1, _multiplicity_derived_keys=keys)
    assert _coordinate_line(written["ox_step_1.inp"])[2:4] == ["1", "2"]
    assert _coordinate_line(written["ox_step_2.inp"])[2:4] == ["2", "1"]
    assert any("starting multiplicity 1 does not fit" in r.getMessage() for r in caplog.records)


def test_a_set_multiplicity_that_misfits_stops_before_any_input(tmp_path, monkeypatch):
    """A value the CONTROL sets is never corrected; main wrote it and stopped later."""
    jobs = _manual_jobs(tmp_path, monkeypatch, multiplicity_ox1=1)
    with pytest.raises(RuntimeError, match=r"multiplicity_ox1=1 is impossible.*Use 2 "):
        jobs["manual_ox1"].work(CORES)
    assert not (tmp_path / "ox_step_1.inp").exists()


# --- what ran before is written byte for byte as before -------------------------

def test_set_values_are_written_byte_for_byte_as_before(tmp_path, monkeypatch):
    """Set and parity-correct: ox1 doublet, ox2 singlet with BrokenSym 1,1, red1 quartet."""
    written = _run_manual(tmp_path, monkeypatch, multiplicity_ox1=2, multiplicity_ox2=1,
                          BrokenSym_ox2="1,1", multiplicity_red1=4)
    _assert_input_as_before(written["ox_step_1.inp"], tmp_path,
                            _reference(tmp_path, "ox_step_1.inp", 1, 2))
    _assert_input_as_before(written["ox_step_2.inp"], tmp_path,
                            _reference(tmp_path, "ox_step_2.inp", 2, 1, "%scf BrokenSym 1,1 end"))
    _assert_input_as_before(written["red_step_1.inp"], tmp_path,
                            _reference(tmp_path, "red_step_1.inp", -1, 4))


def test_a_filled_starting_multiplicity_that_fits_is_written_as_before(tmp_path, monkeypatch):
    """A triplet start (multiplicity_global_opt=3): cli.py fills 3 into the empty
    slots, and ox_step_2 (14 electrons) ran as a triplet before and still does."""
    keys = ["multiplicity_ox2"]
    written = _run_manual(tmp_path, monkeypatch, multiplicity_ox1=2, multiplicity_ox2=3,
                          multiplicity_red1=2, _multiplicity_derived_keys=keys)
    _assert_input_as_before(written["ox_step_2.inp"], tmp_path,
                            _reference(tmp_path, "ox_step_2.inp", 2, 3))


def test_an_empty_even_electron_state_is_written_as_before(tmp_path, monkeypatch):
    """Empty used to mean multiplicity 1, which is the default for 14 electrons."""
    written = _run_manual(tmp_path, monkeypatch)
    _assert_input_as_before(written["ox_step_2.inp"], tmp_path,
                            _reference(tmp_path, "ox_step_2.inp", 2, 1))
