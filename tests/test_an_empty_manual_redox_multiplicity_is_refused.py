"""method=manually: an empty redox multiplicity of a switched-on step is refused.

With method=manually the person sets multiplicity and broken symmetry of
every state; filling a slot is classic's job (user decision 28.12.). So a
switched-on oxidation or reduction step whose multiplicity is empty is
refused at validation (Submit, read_control_file at the run start) and, if
it ever gets that far, by the manual job before any input is written --
for every starting multiplicity, also where the parity would fit. The
message names the parent's one-electron neighbours M-1 / M+1 as a
suggestion; any value of the right parity is accepted. method=classic is
unchanged.

Formaldehyde has 16 electrons: ox_step_1 (charge +1) has 15, ox_step_2 14,
red_step_1 17. Set values are written byte for byte as before.
"""

from __future__ import annotations

from pathlib import Path
from unittest import mock

import pytest

from orca_input_corpus import FORMALDEHYDE, _config, _xyz

from delfin.workflows.engine import classic

NEUTRAL_ELECTRONS = 16  # formaldehyde CH2O
CORES = 4
SOURCES = ("initial.xyz", "ox_step_1.xyz", "ox_step_2.xyz", "red_step_1.xyz", "red_step_2.xyz")

_CONTROL = """\
NAME=demo
input_file=input.txt
charge=0
implicit_solvation_model=CPCM
solvent=water
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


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
    """The input the manual job wrote before this change: same writer, same multiplicity."""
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


def _manual_validation_errors(method: str = "manually", **keys) -> list:
    from delfin.config import validate_control_text

    text = _CONTROL + f"method={method}\n" + "".join(f"{k}={v}\n" for k, v in keys.items())
    return [e for e in validate_control_text(text) if " is empty, but method=manually" in e]


# --- refused at validation -----------------------------------------------------

@pytest.mark.parametrize("start", [1, 2, 3, 4, 5, 6])
def test_an_empty_ox1_is_refused_at_validation_for_every_start(start):
    """M0=5 (an odd count) and M0=1 (an even count) alike: the person sets it."""
    errors = _manual_validation_errors(oxidation_steps="1", multiplicity_0=start)
    assert len(errors) == 1 and errors[0].startswith("multiplicity_ox1 is empty"), errors


def test_the_refusal_suggests_the_one_electron_neighbours():
    errors = _manual_validation_errors(oxidation_steps="1", multiplicity_0=5)
    assert "one electron from multiplicity_0=5 gives 4 or 6" in errors[0], errors
    assert "any multiplicity of the right parity is accepted" in errors[0]
    errors = _manual_validation_errors(oxidation_steps="1", multiplicity_0=1)
    assert "one electron from multiplicity_0=1 gives 2" in errors[0], errors
    errors = _manual_validation_errors(oxidation_steps="1,2", multiplicity_0=1,
                                       multiplicity_ox1=4)
    assert [e for e in errors if e.startswith("multiplicity_ox2 is empty")
            and "one electron from multiplicity_ox1=4 gives 3 or 5" in e], errors


@pytest.mark.parametrize("ox1", [2, 4, 6])
def test_a_filled_slot_of_the_right_parity_is_accepted(ox1):
    """Not only M0-1 / M0+1: a relaxed state may change more (Co(III) LS to Co(II) HS)."""
    from delfin.common.spin_parity import redox_parity_findings

    assert _manual_validation_errors(oxidation_steps="1", multiplicity_0=1,
                                     multiplicity_ox1=ox1) == []
    errors, _ = redox_parity_findings({"charge": 0, "method": "manually", "oxidation_steps": "1",
                                       "multiplicity_0": 1, "multiplicity_ox1": ox1}, 16)
    assert errors == []


def test_a_switched_off_step_needs_no_multiplicity():
    assert _manual_validation_errors(oxidation_steps="1", multiplicity_0=1,
                                     multiplicity_ox1=2) == []
    assert _manual_validation_errors(oxidation_steps="", reduction_steps="",
                                     multiplicity_0=1) == []


def test_the_manual_alias_refuses_an_empty_slot_too():
    from delfin.common.spin_parity import manual_empty_slot_errors

    said = manual_empty_slot_errors({"method": "manual", "reduction_steps": "1",
                                     "multiplicity_0": 2})
    assert len(said) == 1 and said[0].startswith("multiplicity_red1 is empty"), said


@pytest.mark.parametrize("method", ["classic", "OCCUPIER"])
def test_classic_still_fills_an_empty_slot(method):
    assert _manual_validation_errors(method, oxidation_steps="1", multiplicity_0=1) == []


def test_the_run_start_refuses_an_empty_manual_slot(tmp_path):
    from delfin.config import read_control_file

    control = tmp_path / "CONTROL.txt"
    control.write_text(_CONTROL + "method=manually\noxidation_steps=1\nmultiplicity_0=5\n",
                       encoding="utf-8")
    with pytest.raises(ValueError, match="multiplicity_ox1 is empty, but method=manually"):
        read_control_file(str(control))


# --- refused by the manual job, never filled ------------------------------------

def test_an_empty_slot_stops_the_manual_job_before_any_input(tmp_path, monkeypatch):
    jobs = _manual_jobs(tmp_path, monkeypatch, multiplicity_ox2=1, multiplicity_red1=2)
    with pytest.raises(RuntimeError, match="multiplicity_ox1 is empty, but method=manually"):
        jobs["manual_ox1"].work(CORES)
    assert not (tmp_path / "ox_step_1.inp").exists()


@pytest.mark.parametrize("filled", [1, 2])
def test_a_slot_cli_filled_stops_the_manual_job(tmp_path, monkeypatch, filled):
    """cli.py fills an empty slot with the starting multiplicity; that is no choice
    of the person, so the job stops on it whether the parity fits (2) or not (1)."""
    jobs = _manual_jobs(tmp_path, monkeypatch, multiplicity_ox1=filled, multiplicity_ox2=1,
                        multiplicity_red1=2, _multiplicity_derived_keys=["multiplicity_ox1"])
    with pytest.raises(RuntimeError, match="multiplicity_ox1 is empty, but method=manually"):
        jobs["manual_ox1"].work(CORES)
    assert not (tmp_path / "ox_step_1.inp").exists()


def test_a_set_multiplicity_that_misfits_stops_before_any_input(tmp_path, monkeypatch):
    """A value the CONTROL sets is never corrected; main wrote it and stopped later."""
    jobs = _manual_jobs(tmp_path, monkeypatch, multiplicity_ox1=1)
    with pytest.raises(RuntimeError, match=r"multiplicity_ox1=1 is impossible.*Use 2 "):
        jobs["manual_ox1"].work(CORES)
    assert not (tmp_path / "ox_step_1.inp").exists()


def test_a_recalc_keeps_the_value_an_old_manual_folder_ran_with(tmp_path, monkeypatch):
    """A recalc re-reads a folder that ran before the rule: a warning, not a stop,
    and the job keeps the starting multiplicity cli.py filled in then. The
    parity still holds: ox1 (15 electrons) cannot run as the filled singlet."""
    from delfin.common.spin_parity import mark_this_run_a_recalc

    mark_this_run_a_recalc(True)  # what cli.main records for delfin --recalc
    keys = ["multiplicity_ox1", "multiplicity_ox2"]
    jobs = _manual_jobs(tmp_path, monkeypatch, multiplicity_ox1=1, multiplicity_ox2=1,
                        multiplicity_red1=2, _multiplicity_derived_keys=keys)
    with pytest.raises(_Stop):
        jobs["manual_ox2"].work(CORES)
    _assert_input_as_before((tmp_path / "ox_step_2.inp").read_bytes(), tmp_path,
                            _reference(tmp_path, "ox_step_2.inp", 2, 1))
    with pytest.raises(RuntimeError, match="multiplicity_ox1=1 is impossible"):
        jobs["manual_ox1"].work(CORES)


# --- every recalc path warns the same way ---------------------------------------
#
# An old manually folder: ox1 and ox2 switched on, ox2 empty (main filled it
# with the starting singlet, which fits ox2's 14 electrons, and it ran).

_OLD_MANUAL_KEYS = "method=manually\noxidation_steps=1,2\nmultiplicity_0=1\nmultiplicity_ox1=2\n"
_EMPTY_OX2 = "multiplicity_ox2 is empty, but method=manually"


def _old_manual_folder(root: Path) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    (root / "CONTROL.txt").write_text(_CONTROL + _OLD_MANUAL_KEYS, encoding="utf-8")
    (root / "input.txt").write_text(FORMALDEHYDE, encoding="utf-8")
    return root


def test_a_recalc_run_reads_an_empty_manual_slot_as_a_warning(tmp_path, caplog):
    """The run (read_control_file): refused in a fresh run, a warning in a
    run cli.main marked a recalc, and the same text on every path."""
    from delfin.common.spin_parity import mark_this_run_a_recalc
    from delfin.config import read_control_file

    control = _old_manual_folder(tmp_path) / "CONTROL.txt"
    with pytest.raises(ValueError, match=_EMPTY_OX2):
        read_control_file(str(control))
    mark_this_run_a_recalc(True)
    with caplog.at_level("WARNING"):
        read_control_file(str(control))
    assert [r for r in caplog.records if _EMPTY_OX2 in r.getMessage()
            and "warning only in a recalc" in r.getMessage()], caplog.text


def _recalc_cli_main(run: Path, monkeypatch, *flags: str):
    """(exit code, [True] if the structure build was reached) of cli.main on ``run``."""
    import os

    import delfin.cli as cli_mod

    before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    monkeypatch.setenv("DELFIN_GLOBAL_LOG", str(run / "delfin_run.log"))
    built = []

    class _Built(Exception):
        pass

    def _build(*_a, **_k):
        built.append(True)
        raise _Built

    monkeypatch.setattr(cli_mod, "_normalize_input_file", _build)
    try:
        rc = cli_mod.main([str(run), "--control", str(run / "CONTROL.txt"), *flags])
    except _Built:
        rc = None
    finally:
        for key in [k for k in os.environ if k.startswith("DELFIN_") and k not in before]:
            os.environ.pop(key, None)
        for key, value in before.items():
            os.environ[key] = value
    return rc, built


def test_delfin_recalc_reaches_the_build_of_an_old_manual_folder(tmp_path, monkeypatch):
    """cli.main records the recalc before it reads the CONTROL: delfin --recalc
    goes on to the structure, a fresh delfin stops on the empty slot."""
    run = _old_manual_folder(tmp_path / "run")
    rc, built = _recalc_cli_main(run, monkeypatch)
    assert built == [] and rc not in (0, None), rc
    rc, built = _recalc_cli_main(run, monkeypatch, "--recalc")
    assert built == [True], rc


def test_the_environment_alone_makes_no_recalc(tmp_path, monkeypatch):
    """DELFIN_RECALC=1 left in a process (a dashboard, an agent) does not
    make its CONTROL checks lenient: only an explicit recalc does."""
    from delfin.config import read_control_file, validate_control_text

    monkeypatch.setenv("DELFIN_RECALC", "1")
    control = _old_manual_folder(tmp_path) / "CONTROL.txt"
    with pytest.raises(ValueError, match=_EMPTY_OX2):
        read_control_file(str(control))
    text = control.read_text(encoding="utf-8")
    assert [e for e in validate_control_text(text) if _EMPTY_OX2 in e]
    assert not [e for e in validate_control_text(text, recalc=True) if _EMPTY_OX2 in e]


def test_the_recalc_tab_submits_an_old_manual_folder_with_a_warning(tmp_path, capsys):
    """The dashboard's Recalc tab validates with recalc=True, shows the
    warning, and submits; the Submit check (no recalc) still refuses."""
    from types import SimpleNamespace

    from delfin.config import get_multiplicity_hints
    from delfin.dashboard import tab_recalc

    calc = tmp_path / "calc"
    folder = _old_manual_folder(calc / "old_manual")
    backend = mock.Mock()
    backend.submit_delfin.return_value = SimpleNamespace(returncode=0, stdout="Submitted 7",
                                                         stderr="")
    tab, refs = tab_recalc.create_tab(SimpleNamespace(calc_dir=calc, backend=backend,
                                                      js_output=mock.MagicMock()))
    refs["refresh_recalc_folders"]()
    dropdown = tab.children[2].children[0]
    control_widget = tab.children[5]
    button = tab.children[7]
    dropdown.value = "old_manual"
    control_widget.value = (folder / "CONTROL.txt").read_text(encoding="utf-8")
    button.click()
    out = capsys.readouterr().out
    assert backend.submit_delfin.called, out
    assert "validation failed" not in out and _EMPTY_OX2 in out, out
    assert [h for h in get_multiplicity_hints(control_widget.value, recalc=True)
            if _EMPTY_OX2 in h]
    assert not [h for h in get_multiplicity_hints(control_widget.value) if _EMPTY_OX2 in h]


def test_the_agent_admits_delfin_recalc_on_an_old_manual_folder(tmp_path, monkeypatch):
    """The agent's verdict on a delfin command in the folder: delfin --recalc
    is admitted (the folder ran), plain delfin is refused as at Submit."""
    from delfin.agent import calc_policy

    # The folder's CONTROL asks for 4 cores x 2000 MB; the machine limits are
    # not what this test judges, so the machine is pinned (the CI runner
    # refused it for 2 cores, then for 7991 MB of memory).
    monkeypatch.setattr(calc_policy, "_available_cpus", lambda: 8)
    monkeypatch.setattr(calc_policy, "_memory_mb", lambda: 64000)
    folder = _old_manual_folder(tmp_path / "old_manual")
    _cores, _mc, problem = calc_policy.check_delfin_folder(folder)
    assert _EMPTY_OX2 in problem, problem
    assert calc_policy.check_delfin_folder(folder, recalc=True)[2] == ""
    run = calc_policy._parse_run("delfin --recalc")
    assert run is not None and calc_policy._check_local(
        run, folder, "workstation", None)[1] == ""
    plain = calc_policy._parse_run("delfin")
    assert _EMPTY_OX2 in calc_policy._check_local(plain, folder, "workstation", None)[1]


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
