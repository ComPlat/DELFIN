"""Archive-built scheduler stage profiles are found by the predictor.

``build_stage_profiles`` stored a metrics file's raw section names while
``_WorkflowManager._profile_prediction`` asks ``predict_stage_profile`` with
``infer_stage_key(job_id, description)``.  Stages whose predictor key did not
exist (ox_step_2/ox_step_3, frequency, optimization, oxidation, reduction,
occupier) were stored under a name the predictor never returned, so the
archive-learned profile was silently never used.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.workflows.engine.classic import WorkflowJob, _WorkflowManager


def _manager() -> _WorkflowManager:
    manager = _WorkflowManager.__new__(_WorkflowManager)
    manager.config = {}
    manager.label = "profile_key_test"
    return manager


def _job(job_id: str, description: str, workdir: Path) -> WorkflowJob:
    return WorkflowJob(
        job_id=job_id,
        work=lambda cores: None,
        description=description,
        working_dir=workdir,
    )


def _metrics(sections: dict[str, float]) -> str:
    lines = []
    for name, minutes in sections.items():
        lines += [
            f"{name}:",
            "  Jobs:         1 (1 \u2713, 0 \u2717)",
            f"  Avg time:     {minutes:.1f} min \u00b10.0 min",
            f"  Range:        {minutes:.1f} - {minutes:.1f} min",
            "  Avg cores:    4.0",
            f"  Total time:   {minutes:.1f} min",
            "",
        ]
    return "\n".join(lines)


def _built_profiles(tmp_path: Path, sections: dict[str, float]) -> Path:
    from delfin import scheduler_profile_builder as builder

    case = tmp_path / "archive" / "case1"
    case.mkdir(parents=True)
    (case / "input.txt").write_text("2\nwater\nO 0 0 0\nH 0 0 0.96\n")
    (case / "performance_metrics_20250101_000000.txt").write_text(
        _metrics(sections))
    out = tmp_path / "profiles.json"
    assert builder.main([str(tmp_path / "archive"), "--output", str(out)]) == 0
    return out


@pytest.mark.parametrize("section,job_id,description,minutes", [
    ("ox_step_2", "classic_ox2", "oxidation step 2", 10.0),
    ("red_step_3", "classic_red3", "reduction step 3", 20.0),
    ("frequency", "frequency_s0", "S0 frequency calculation", 30.0),
    ("optimization", "opt_job", "geometry optimization", 40.0),
    ("oxidation", "ox_job", "oxidation", 50.0),
    ("reduction", "red_job", "reduction", 60.0),
    ("occupier", "occ_job", "OCCUPIER process", 70.0),
])
def test_a_built_profile_is_found_by_the_predictor_for_each_stage(
        tmp_path, monkeypatch, section, job_id, description, minutes):
    from delfin.scheduler_profiles import infer_stage_key

    out = _built_profiles(tmp_path, {section: minutes})
    monkeypatch.setenv("DELFIN_SCHEDULER_STAGE_PROFILE_FILE", str(out))
    empty = tmp_path / "empty"
    empty.mkdir()
    job = _job(job_id, description, empty)

    hint = _manager()._get_duration_hint(job)

    # The predictor's own key for this job must be the section's key, not
    # a fallback like "other" that would silently make both sides agree.
    assert infer_stage_key(job_id, description) == section, (
        section, infer_stage_key(job_id, description))
    assert hint is not None, f"no profile found for {section} ({description})"
    assert abs(hint - minutes * 60.0) < 1.0, (section, hint)


def test_a_metrics_section_is_mapped_to_the_predictor_key(tmp_path, monkeypatch):
    """A section named ``freq`` is stored under the predictor's key
    ``frequency`` so the predictor finds it."""
    out = _built_profiles(tmp_path, {"freq": 25.0})
    monkeypatch.setenv("DELFIN_SCHEDULER_STAGE_PROFILE_FILE", str(out))
    empty = tmp_path / "empty"
    empty.mkdir()
    job = _job("frequency_s0", "S0 frequency calculation", empty)

    hint = _manager()._get_duration_hint(job)

    assert hint is not None and abs(hint - 25.0 * 60.0) < 1.0, hint


def test_built_profiles_are_stored_under_predictor_keys(tmp_path, monkeypatch):
    """The built file's stage keys are exactly what infer_stage_key returns
    for the product job that produced the metrics section."""
    from delfin.scheduler_profiles import infer_stage_key

    out = _built_profiles(tmp_path, {
        "ox_step_2": 10.0,
        "red_step_3": 20.0,
        "frequency": 30.0,
    })
    import json

    built = {k for k in json.loads(out.read_text()) if not k.startswith("_")}
    assert built == {"ox_step_2", "red_step_3", "frequency"}
    assert built == {
        infer_stage_key("classic_ox2", "oxidation step 2"),
        infer_stage_key("classic_red3", "reduction step 3"),
        infer_stage_key("frequency_s0", "S0 frequency calculation"),
    }

    # Control: initial and single_point were already reachable on main,
    # so a key that used to work must keep working.
    monkeypatch.setenv("DELFIN_SCHEDULER_STAGE_PROFILE_FILE", str(
        _built_profiles(tmp_path / "control", {"initial": 80.0,
                                               "single_point": 90.0})))
    empty = tmp_path / "empty"
    empty.mkdir()
    initial = _job("classic_initial", "initial frequency & geometry optimization",
                   empty)
    sp = _job("single_point_s0", "single point", empty)

    assert abs(_manager()._get_duration_hint(initial) - 80.0 * 60.0) < 1.0
    assert abs(_manager()._get_duration_hint(sp) - 90.0 * 60.0) < 1.0
