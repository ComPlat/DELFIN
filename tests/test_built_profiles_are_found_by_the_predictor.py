"""A built stage profile must be found by the predictor, per stage.

Red on the base for the reason it names: ``build_stage_profiles`` stores
observations under the raw metrics-file section names (the pool's
vocabulary), while the only product caller (``classic.py``'s
``_profile_prediction`` -> ``predict_stage_profile(self._stage_key(job),
...)``) asks with ``infer_stage_key``'s vocabulary, which on the base
never produces 'frequency' / 'ox_step_2' / 'ox_step_3' — so the
archive-learned stage profiles are silently never used and the jobs are
priced from the pooled 'other' rows. Both sides now speak the predictor's
key: the builder maps each section through ``infer_stage_key`` (the one
shared vocabulary), and ``infer_stage_key`` gained the branches for the
sections that previously fell through to 'other'.

The control (an 'other:' section priced as 'other') passes on the base and
after the fix.
"""
from __future__ import annotations

import json

import pytest

from delfin import scheduler_profile_builder as builder
from delfin.scheduler_profiles import infer_stage_key, predict_stage_profile

_XYZ3 = "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n"


def _metrics_text() -> str:
    """One archive case: a frequency stage, an ox_step_2 stage, an 'other'
    pool — the exact sections delfin.workflows.scheduling.pool writes
    (pool.py _classify_job_type + its metrics writer)."""
    return (
        "frequency:\n"
        "  Jobs:         2 (2 \u2713, 0 \u2717)\n"
        "  Avg time:     10.0 min \u00b10.0 min\n"
        "  Avg cores:    4.0\n"
        "ox_step_2:\n"
        "  Jobs:         2 (2 \u2713, 0 \u2717)\n"
        "  Avg time:     5.0 min \u00b10.0 min\n"
        "  Avg cores:    4.0\n"
        "other:\n"
        "  Jobs:         2 (2 \u2713, 0 \u2717)\n"
        "  Avg time:     200.0 min \u00b10.0 min\n"
        "  Avg cores:    8.0\n"
    )


@pytest.fixture()
def built_profiles(tmp_path, monkeypatch):
    """Run the builder's own CLI verb over an archive case; point the
    predictor at what it wrote (the env var the product reads)."""
    case = tmp_path / "archive" / "case1"
    case.mkdir(parents=True)
    (case / "performance_metrics_20250101_000000.txt").write_text(_metrics_text())
    (case / "input.txt").write_text(_XYZ3)
    out = tmp_path / "profiles.json"
    assert builder.main([str(tmp_path / "archive"), "--output", str(out)]) == 0
    monkeypatch.setenv("DELFIN_SCHEDULER_STAGE_PROFILE_FILE", str(out))
    return json.loads(out.read_text())


def test_a_frequency_stage_built_by_the_builder_is_found_by_the_predictor(
        built_profiles):
    """The predictor's question for a frequency job (classic.py's real
    spelling) must hit the frequency rows, not the mixed 'other' pool.
    Base: infer_stage_key says 'other' and the built key is the raw
    section 'frequency' — the question lands on the 12000 s 'other' rows."""
    key = infer_stage_key("frequency_s0", "S0 frequency calculation")
    assert key == "frequency", (
        "the predictor's own vocabulary must produce the stage key the "
        "builder stores frequency rows under")
    got = predict_stage_profile(key, atom_count=3)
    assert got["stage"] == "frequency"
    assert got["duration_s"] == pytest.approx(600.0), (
        "a frequency job must be priced from the frequency rows (10.0 min "
        "= 600 s), not from the pooled 'other' rows")


def test_ox_step_2_rows_are_found_for_classics_step_2_job(built_profiles):
    """classic.py names its job 'classic_ox2' with description
    'oxidation step 2'; the pool writes its timings under 'ox_step_2'.
    Base: the question maps to 'other' (12000 s); after the fix both sides
    speak 'ox_step_2' (5.0 min = 300 s)."""
    key = infer_stage_key("classic_ox2", "oxidation step 2")
    assert key == "ox_step_2", key
    got = predict_stage_profile(key, atom_count=3)
    assert got["duration_s"] == pytest.approx(300.0), got


def test_control_the_other_pool_is_priced_from_its_own_rows(built_profiles):
    """A job no stage branch claims is priced from the 'other' rows on the
    base AND after the fix — the tests above red for the stage keys, this
    one pins that unclaimed timings keep pooling as before."""
    key = infer_stage_key("mystery_job", "some work nobody classified")
    assert key == "other"
    got = predict_stage_profile(key, atom_count=3)
    assert got["duration_s"] == pytest.approx(12000.0), got


def test_every_section_the_pool_writes_is_a_key_the_predictor_finds():
    """The contract, asked of the real writer (pool.py _classify_job_type,
    which needs no instance state): each section these exercised job ids
    produce must round-trip through infer_stage_key to itself, or its
    archive rows are dead. Red on the base: 'frequency', 'ox_step_2' and
    the plain 'oxidation'/'reduction'/'optimization' sections mapped to
    'other' there. (Double-digit steps are a pre-existing substring-branch
    edge, named in the wave report, not exercised here.)"""
    from delfin.workflows.scheduling.pool import DynamicCorePool

    classify = DynamicCorePool._classify_job_type
    job_ids = ["classic_initial", "frequency_s0", "classic_ox1",
               "classic_ox2", "classic_red3", "occupier_2", "sp_job",
               "opt_step", "totally_unknown_job"]
    for job_id in job_ids:
        section = classify(object(), job_id)
        key = infer_stage_key(section, section)
        assert key == section, (
            f"the pool stores timings under {section!r} (job {job_id!r}) "
            f"but the predictor maps that key to {key!r}")


def test_the_new_branches_do_not_hijack_an_existing_key():
    """The pool block is consulted LAST: keys the predictor already
    produced keep their meaning (classic.py's questions above the pool
    vocabulary are unchanged by this fix)."""
    assert infer_stage_key("esd_S0", "ESD S0 optimization") == "esd_S0"
    assert infer_stage_key("classic_initial", "initial S0 optimization") == "initial"
    assert infer_stage_key("job", "Fluorescence S1\u2192S0") == "fluorescence_S1_S0"
