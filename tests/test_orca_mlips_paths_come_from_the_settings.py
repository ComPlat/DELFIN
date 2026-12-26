"""The orca-mlips command and the xtb it runs come from DELFIN's settings.

Issue: an MLIP backend for metal complexes (UMA through orca-mlips) needs
"the path to orca-mlips-* (and to xtb for ALPB) from the DELFIN settings,
not from fixed paths". Before this change:

* ``runtime.tool_binaries`` with the key ``orca-mlips-uma`` reached every
  job as ``DELFIN_ORCA_MLIPS_UMA_BINARY``, but ``resolve_progext`` never
  read it: ProgExt named the detected environment's command instead;
* orca-mlips ran ``xtb`` for the solvent correction from the PATH of the
  process ORCA started it from. DELFIN's own xtb (``tool_binaries`` ``xtb``,
  the qm_tools root) was not handed to it.

Input: the settings entry as the environment variable it becomes, and a
stand-in for DELFIN's tool lookup. Output: ProgExt and Ext_Params.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from delfin.mlp_tools import orca_mlips
from delfin.mlp_tools.orca_mlips import (
    build_orca_mlips_input,
    configured_progext,
    ext_params_for,
    resolve_progext,
)
from delfin.runtime_setup import _tool_environment_overrides

WATER = (["O", "H", "H"], [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])


def _executable(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\nexit 0\n")
    path.chmod(0o755)
    return path


def test_the_settings_entry_reaches_the_job_as_its_binary_variable(tmp_path):
    command = _executable(tmp_path / "uma_env" / "bin" / "orca-mlips-uma")
    env, path_entries = _tool_environment_overrides({"orca-mlips-uma": str(command)})
    assert env["DELFIN_ORCA_MLIPS_UMA_BINARY"] == str(command)
    assert str(command.parent) in path_entries


def test_progext_is_the_command_the_settings_name(tmp_path):
    command = _executable(tmp_path / "own" / "orca-mlips-uma")
    environ = {"DELFIN_ORCA_MLIPS_UMA_BINARY": str(command)}
    assert configured_progext("orca-mlips-uma", environ) == str(command)
    assert resolve_progext("uma", environ) == str(command)


@pytest.mark.parametrize("make", ["missing", "not_executable"])
def test_a_setting_that_is_no_command_is_passed_over(tmp_path, make):
    target = tmp_path / "orca-mlips-uma"
    if make == "not_executable":
        target.write_text("not a program\n")
        target.chmod(0o644)
    environ = {"DELFIN_ORCA_MLIPS_UMA_BINARY": str(target)}
    assert configured_progext("orca-mlips-uma", environ) is None
    assert resolve_progext("uma", environ) != str(target)


def test_each_backend_reads_its_own_entry(tmp_path):
    orb = _executable(tmp_path / "orca-mlips-orb")
    environ = {"DELFIN_ORCA_MLIPS_ORB_BINARY": str(orb)}
    assert resolve_progext("orb", environ) == str(orb)
    assert configured_progext("orca-mlips-uma", environ) is None


# ------------------------------------------------------------------ xtb


def test_ext_params_name_the_xtb_with_a_solvent_only():
    with_solvent = ext_params_for("uma", solvent="water", xtb_cmd="/opt/xtb/bin/xtb")
    assert with_solvent.endswith("--solvent water --solvent-model alpb --xtb-cmd /opt/xtb/bin/xtb")
    assert "--xtb-cmd" not in ext_params_for("uma", xtb_cmd="/opt/xtb/bin/xtb")
    assert "--xtb-cmd" not in ext_params_for("uma", solvent="none", xtb_cmd="/opt/xtb/bin/xtb")


def test_xtb_command_is_delfins_xtb(tmp_path, monkeypatch):
    xtb = _executable(tmp_path / "qm_tools" / "bin" / "xtb")
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable",
                        lambda name: str(xtb) if name == "xtb" else None)
    assert orca_mlips.xtb_command() == str(xtb)


def test_an_xtb_path_with_a_blank_is_not_passed(tmp_path, monkeypatch):
    xtb = _executable(tmp_path / "my tools" / "xtb")
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable", lambda name: str(xtb))
    assert orca_mlips.xtb_command() is None, "ORCA splits Ext_Params at blanks"


def test_no_xtb_found_leaves_the_plugin_its_default(monkeypatch):
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable", lambda name: None)
    assert orca_mlips.xtb_command() is None


def _written(tmp_path, **kwargs) -> str:
    inp = build_orca_mlips_input("opt", elements=WATER[0], coordinates=WATER[1],
                                 backend="uma", work_dir=tmp_path, **kwargs)
    return Path(inp).read_text()


def test_the_input_with_a_solvent_hands_delfins_xtb_to_the_plugin(tmp_path, monkeypatch):
    xtb = _executable(tmp_path / "qm_tools" / "bin" / "xtb")
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable", lambda name: str(xtb))
    text = _written(tmp_path / "run", solvent="dichloromethane")
    assert f"--solvent dichloromethane --solvent-model alpb --xtb-cmd {xtb}" in text


def test_the_run_folder_exists_before_the_opi_writer_is_asked(tmp_path, monkeypatch):
    """OPI's Calculator refuses a working_dir that does not exist; the plain
    writer creates it. The stand-in records what OPI would see, then falls
    back as a host without OPI does, so this holds with and without OPI."""
    seen = []

    def opi_writer(*args, **kwargs):
        seen.append(Path(args[9]).is_dir())  # work_dir, as _build_with_opi takes it
        raise ImportError("no opi")

    monkeypatch.setattr(orca_mlips, "_build_with_opi", opi_writer)
    monkeypatch.setattr(orca_mlips, "_opi_blocks", lambda blocks: [])  # imports opi
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable", lambda name: None)
    assert "ExtOpt" in _written(tmp_path / "new" / "run", solvent="water")
    assert seen == [True]


def test_the_input_without_a_solvent_is_unchanged(tmp_path, monkeypatch):
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable",
                        lambda name: pytest.fail("no solvent, no xtb lookup"))
    assert "--xtb-cmd" not in _written(tmp_path)
