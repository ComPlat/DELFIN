"""With XTB_SOLVATOR=yes the initial OCCUPIER runs even when no redox step is asked for.

The OCCUPIER scheduler block of the solvator branch sat inside ``if
oxidation_steps or reduction_steps``.  With both empty (the CONTROL template
default) and calc_initial=yes, ``need_occ_workflows`` was set but never acted
on: initial_OCCUPIER was not produced, ``read_occupier_file`` returned None
and XTB_SOLVATOR received multiplicity None (its ORCA input then reads
``*xyz 0 None``).  With a redox step the parsed CONTROL value is a list,
and ``.strip()`` on it ended the run with AttributeError.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.workflows import pipeline
from delfin.workflows.engine import classic, occupier


class _FakeManager:
    instances: list = []

    def __init__(self, config, label=""):
        self.jobs = []
        self.ran = False
        self.failed_jobs = {}
        _FakeManager.instances.append(self)

    def add_job(self, job):
        self.jobs.append(job)

    def run(self):
        self.ran = True

    def shutdown(self):
        pass


def _ctx(tmp_path: Path, **config_over) -> pipeline.PipelineContext:
    config = {
        "XTB_OPT": "no", "XTB_GOAT": "no", "CREST": "no",
        "XTB_SOLVATOR": "yes", "calc_initial": "yes",
        "oxidation_steps": "", "reduction_steps": "",
        "method": "OCCUPIER", "parallel_workflows": "auto",
    }
    config.update(config_over)
    control = tmp_path / "CONTROL.txt"
    control.write_text("", encoding="utf-8")
    return pipeline.PipelineContext(
        config=config, control_file_path=control, input_file="input.txt",
        charge=0, PAL=2, multiplicity=1, solvent="water", metals=["Fe"],
        main_basisset="def2-SVP", metal_basisset="def2-TZVP",
        number_explicit_solv_molecules=2, total_electrons_txt=10,
        start_time=0.0, name="t",
    )


@pytest.fixture
def run(tmp_path: Path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _FakeManager.instances = []
    solvator = {}
    monkeypatch.setattr(occupier, "build_flat_occupier_fob_jobs",
                        lambda config: ["initial_fob_1"])
    monkeypatch.setattr(classic, "_WorkflowManager", _FakeManager)
    monkeypatch.setattr(pipeline, "_keep_built_structure", lambda *a, **k: None)
    monkeypatch.setattr(pipeline.gpu_stage, "stop_after_global_opt", lambda *a, **k: None)
    monkeypatch.setattr(pipeline, "_stamp_occupier_control", lambda *a, **k: None)
    monkeypatch.setattr(pipeline, "resolve_occupier_compare", lambda config: "E")

    def fake_read(folder, *args, **kwargs):
        # what the OCCUPIER run would have left behind
        ran = any(m.ran and not m.failed_jobs for m in _FakeManager.instances)
        return (3, None, None, None) if ran else (None, None, None, None)

    monkeypatch.setattr(pipeline, "read_occupier_file", fake_read)
    monkeypatch.setattr(pipeline, "XTB_SOLVATOR",
                        lambda src, mult, *a, **k: solvator.setdefault("mult", mult))
    return tmp_path, solvator


def test_the_initial_occupier_runs_without_redox_steps(run):
    tmp_path, solvator = run
    assert pipeline.run_occuper_phase(_ctx(tmp_path)) is True
    assert [m.ran for m in _FakeManager.instances] == [True]
    assert solvator["mult"] == 3


def test_a_failed_initial_occupier_before_the_solvator_is_reported(run, monkeypatch):
    # With the block now reached without redox steps, the stage-failure
    # report of the OCCUPIER phase (a stage whose FoBs produced no energy
    # makes the phase return False and writes DELFIN.txt) holds here too.
    tmp_path, _solvator = run

    class _AllFailed(_FakeManager):
        def run(self):
            self.ran = True
            self.failed_jobs = {"initial_fob_1": "RuntimeError: ORCA execution error"}

    monkeypatch.setattr(classic, "_WorkflowManager", _AllFailed)
    assert pipeline.run_occuper_phase(_ctx(tmp_path)) is False
    report = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
    assert "OCCUPIER stage initial_OCCUPIER failed" in report
    assert "mult" not in _solvator


@pytest.mark.parametrize("steps", ["1", [1]])
def test_with_redox_steps_the_run_is_as_before(run, steps):
    """The parsed CONTROL holds oxidation_steps as a list ([1]); ``str.strip``
    on it raised AttributeError before OCCUPIER started (measured in a real
    [Cu(NH3)4]2+ run with oxidation_steps=1 and XTB_SOLVATOR=yes)."""
    tmp_path, solvator = run
    assert pipeline.run_occuper_phase(_ctx(tmp_path, oxidation_steps=steps)) is True
    assert [m.ran for m in _FakeManager.instances] == [True]
    assert solvator["mult"] == 3


@pytest.mark.parametrize("steps", ["1", [1]])
def test_the_solvator_is_never_called_without_a_multiplicity(run, monkeypatch, steps):
    # Coordinator decision 2026-12-26: after a failed initial OCCUPIER the
    # solvator is skipped (main called it with multiplicity None, whose ORCA
    # input reads "*xyz 0 None"); the phase returns False, the CLI exits 1,
    # and DELFIN.txt says why.
    tmp_path, solvator = run

    class _AllFailed(_FakeManager):
        def run(self):
            self.ran = True
            self.failed_jobs = {"initial_fob_1": "RuntimeError: ORCA execution error"}

    monkeypatch.setattr(classic, "_WorkflowManager", _AllFailed)
    assert pipeline.run_occuper_phase(_ctx(tmp_path, oxidation_steps=steps)) is False
    assert "mult" not in solvator
    report = (tmp_path / "DELFIN.txt").read_text(encoding="utf-8")
    assert "XTB_SOLVATOR skipped" in report
