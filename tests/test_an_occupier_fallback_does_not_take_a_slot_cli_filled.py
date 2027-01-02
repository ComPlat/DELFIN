"""OCCUPIER's CONTROL fallback takes the parity default for a slot cli.py filled.

When the OCCUPIER.txt of a redox state is missing at job time, the OCCUPIER
job falls back to the CONTROL's multiplicity_oxN / _redN, else to the
parity-aligned default (engine/occupier.py, _control_multiplicity). cli.py
fills every empty slot with the run's starting multiplicity before that
(and lists it in _multiplicity_derived_keys), so at e2bd58ced the parity
default was unreachable in a CLI run: O2 (16 electrons, start M=1) with
oxidation step 1 ran its 15-electron cation fallback at the impossible M=1.
The test drives cli.main itself, so the slot is filled the way a run fills it.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

O2 = "O 0.0 0.0 0.0\nO 0.0 0.0 1.21\n"


class _Stop(Exception):
    """Raised where the input of the OCCUPIER job would be written."""


def _template_control(**overrides: str) -> str:
    from delfin.define import TEMPLATE

    values = {"input_file": "input.txt", "charge": "0", "solvent": "water",
              "method": "OCCUPIER", "smiles_converter": "NORMAL", "global_optimizer": "none",
              "XTB_preOPT": "no", "IMAG": "no", "calc_initial": "yes", "oxidation_steps": "1",
              "reduction_steps": "", "ESD_modul": "no", "ESD_modus": "tddft", **overrides}
    text = TEMPLATE
    for key, value in values.items():
        pattern = rf"(?m)^{re.escape(key)}\s*=.*$"
        if re.search(pattern, text):
            text = re.sub(pattern, f"{key}={value}", text)
        else:
            text += f"\n{key}={value}\n"
    return text


def _config_the_run_hands_to_occupier(workspace: Path, monkeypatch, **overrides) -> dict:
    """The config cli.main hands to the OCCUPIER phase (stopped there)."""
    import delfin.cli as cli

    (workspace / "CONTROL.txt").write_text(_template_control(**overrides), encoding="utf-8")
    (workspace / "input.txt").write_text(O2, encoding="utf-8")
    cli._load_full_cli_dependencies()
    seen = {}

    def _occupier_phase_seen(ctx):
        seen["config"] = dict(ctx.config)
        return False

    monkeypatch.setattr(cli, "run_occuper_phase", _occupier_phase_seen)
    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    try:
        cli.main([str(workspace), "--no-cleanup"])
    except SystemExit:
        pass
    finally:
        for name in [k for k in os.environ if k.startswith("DELFIN_")]:
            if name not in env_before:
                del os.environ[name]
        os.environ.update(env_before)
    assert "config" in seen, "cli.main did not reach the OCCUPIER phase"
    return seen["config"]


def _fallback_multiplicity_of_ox1(workspace: Path, monkeypatch, config: dict) -> int:
    """The multiplicity the ox_step_1 job writes when ox_step_1_OCCUPIER/OCCUPIER.txt is missing."""
    from delfin.workflows.engine import occupier

    monkeypatch.chdir(workspace)
    (workspace / "input_ox_step_1_OCCUPIER.xyz").write_text(f"2\n\n{O2}", encoding="utf-8")
    written = {}

    def _input_seen(geom, inp, charge, multiplicity, *args, **kwargs):
        written["charge"], written["multiplicity"] = charge, multiplicity
        raise _Stop

    monkeypatch.setattr(occupier, "read_xyz_and_create_input3", _input_seen)
    context = occupier.OccupierExecutionContext(
        charge=0, solvent="water", metals=[], main_basisset="def2-SVP", metal_basisset="",
        config=config)
    jobs = {job.job_id: job for job in occupier.build_occupier_jobs(context)}
    with pytest.raises(_Stop):
        jobs["occupier_ox_1"].work(2)
    assert written["charge"] == 1
    return written["multiplicity"]


def test_an_empty_ox_slot_falls_back_to_the_parity_default(tmp_path, monkeypatch):
    """O2, oxidation step 1, multiplicity_ox1 empty: cli.py fills it with the
    start spin 1 and lists it as filled; the fallback writes the 15-electron
    cation as the doublet."""
    config = _config_the_run_hands_to_occupier(tmp_path, monkeypatch)
    assert config.get("multiplicity_ox1") == 1
    assert "multiplicity_ox1" in config.get("_multiplicity_derived_keys", [])
    assert _fallback_multiplicity_of_ox1(tmp_path, monkeypatch, config) == 2
    # The contrast: multiplicity_ox1=4 written in the CONTROL is not a filled
    # slot, and the fallback keeps it (a quartet cation fits 15 electrons).
    kept = tmp_path / "set"
    kept.mkdir()
    config = _config_the_run_hands_to_occupier(kept, monkeypatch, multiplicity_ox1="4")
    assert "multiplicity_ox1" not in config.get("_multiplicity_derived_keys", [])
    assert _fallback_multiplicity_of_ox1(kept, monkeypatch, config) == 4
