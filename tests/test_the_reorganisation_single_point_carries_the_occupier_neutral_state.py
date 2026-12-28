"""The lambda single point after an OCCUPIER spin search is the neutral's state.

lambda_p (lambda_m) is the four-point scheme: the cation (anion) relaxation
from ox_step_1 (red_step_1) plus the neutral relaxation, E(neutral at the
charged geometry) - E(neutral optimised).  The neutral single point is
appended to ox_step_1.inp / red_step_1.inp; its reference E(neutral
optimised) is initial.out, which runs in the state initial_OCCUPIER selected.
The single point must be that same state -- multiplicity and broken symmetry
-- or the "neutral relaxation" is the gap between two electronic states.

It took CONTROL's multiplicity_0 (or the parity default) and no broken
symmetry: a high-spin Fe(II) whose OCCUPIER winner is M=5 got its lambda
single point at M=1.  CONTROL is now the fallback for a run without an
initial_OCCUPIER result only.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.workflows.engine import occupier as engine

XYZ = "2\n\nFe 0.0 0.0 0.0\nN 0.0 0.0 2.0\n"


def _config(**extra):
    config = {
        "charge": 0, "multiplicity_0": "1", "functional": "PBE0", "disp_corr": "D4",
        "ri_jkx": "RIJCOSX", "main_basisset": "def2-SVP", "metal_basisset": "def2-TZVP",
        "PAL": "2", "maxcore": "500", "maxiter": 125, "calc_initial": "no",
        "calc_prop_of_interest": "yes", "reorganisation_energy": "lambda_p,lambda_m",
        "oxidation_steps": "", "reduction_steps": "", "parallel_workflows": "auto",
    }
    config.update(extra)
    return config


def _write_stage_input(tmp_path: Path, monkeypatch, config, stage: str) -> list[str]:
    """Run the OCCUPIER post-job for ox/red step 1; return its input's job blocks."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / f"input_{stage}_step_1_OCCUPIER.xyz").write_text(XYZ)

    def orca(inp, out, **_kwargs):
        Path(out).write_text("****ORCA TERMINATED NORMALLY****\n")
        return True

    monkeypatch.setattr(engine, "run_orca_with_intelligent_recovery", orca)
    context = engine.OccupierExecutionContext(
        charge=0, solvent="", metals=[], main_basisset="def2-SVP",
        metal_basisset="def2-TZVP", config=config)
    jobs = {job.job_id: job for job in engine.build_occupier_jobs(context, planning_only=True)}
    jobs[f"occupier_{stage}_1"].work(2)
    text = (tmp_path / f"{stage}_step_1.inp").read_text(encoding="utf-8")
    return text.split("$new_job")


def _cache(initial=None, ox=None, red=None):
    cache = {}
    for folder, state in (("initial_OCCUPIER", initial), ("ox_step_1_OCCUPIER", ox),
                          ("red_step_1_OCCUPIER", red)):
        if state is not None:
            mult, adds = state
            cache[folder] = {"multiplicity": mult, "broken_sym": adds, "preferred_index": 1}
    return cache


def test_a_high_spin_winner_is_the_lambda_p_single_point(tmp_path, monkeypatch):
    config = _config(oxidation_steps="1")
    config["_occ_results_runtime"] = _cache(initial=(5, ""), ox=(6, ""))
    cation, neutral = _write_stage_input(tmp_path, monkeypatch, config, "ox")
    assert "* xyz 1 6" in cation, "the cation runs in its own OCCUPIER winner"
    assert '%base "E_n_cation"' in neutral
    assert "* xyzfile 0 5 ox_step_1.xyz" in neutral, "the neutral SP is the neutral winner, not multiplicity_0"
    assert "BrokenSym" not in neutral


def test_a_broken_symmetry_winner_is_the_lambda_m_single_point(tmp_path, monkeypatch):
    bs = "%scf BrokenSym 1,1 end"
    config = _config(reduction_steps="1", multiplicity_0="3")
    config["_occ_results_runtime"] = _cache(initial=(1, bs), red=(2, ""))
    anion, neutral = _write_stage_input(tmp_path, monkeypatch, config, "red")
    assert "* xyz -1 2" in anion and "BrokenSym" not in anion
    assert '%base "E_n_anion"' in neutral
    assert "* xyzfile 0 1 red_step_1.xyz" in neutral
    assert bs in neutral, "the neutral SP keeps the broken-symmetry solution the neutral was selected in"


def test_an_uncached_winner_is_read_without_handing_files_over(tmp_path, monkeypatch):
    """A resumed run reads initial_OCCUPIER/OCCUPIER.txt; the lookup copies nothing."""
    folder = tmp_path / "initial_OCCUPIER"
    folder.mkdir()
    (folder / "OCCUPIER.txt").write_text("summary\n")
    calls = []
    real = engine.read_occupier_file

    def reader(folder_name, *args, **kwargs):
        if Path(folder_name).name == "initial_OCCUPIER":
            calls.append(kwargs)
            return 5, "", 3, None
        return real(folder_name, *args, **kwargs)

    monkeypatch.setattr(engine, "read_occupier_file", reader)
    config = _config(oxidation_steps="1")
    config["_occ_results_runtime"] = _cache(ox=(6, ""))
    _cation, neutral = _write_stage_input(tmp_path, monkeypatch, config, "ox")
    assert "* xyzfile 0 5 ox_step_1.xyz" in neutral
    assert calls and all(call.get("skip_file_copy") is True for call in calls)
    assert "initial_OCCUPIER" not in config["_occ_results_runtime"]


@pytest.mark.parametrize("stage, steps", [("ox", "oxidation_steps"), ("red", "reduction_steps")])
def test_without_an_occupier_result_control_is_used(tmp_path, monkeypatch, stage, steps):
    config = _config(**{steps: "1", "multiplicity_0": "3", "BrokenSym_0": "1,1"})
    config["_occ_results_runtime"] = _cache(**{stage: (2, "")})
    _charged, neutral = _write_stage_input(tmp_path, monkeypatch, config, stage)
    assert f"* xyzfile 0 3 {stage}_step_1.xyz" in neutral
    assert "%scf BrokenSym 1,1 end" in neutral
