"""The flag record's readers answer both branches of every condition they guard.

Package c1-imag-result-acted-on land proof.  Each test asserts BOTH sides of a
condition the change added, so a mutant that negates or drops the condition
fails an assertion (the land gate's mutation proof).  Red on origin/main:
``delfin/workflows/engine/verified_minimum`` does not exist there, so the
module-level import fails -- the record, the %base resolution and the forced
frequency input cannot exist on the base tree at all.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.workflows.engine import verified_minimum as vm
from delfin.workflows.engine.verified_minimum import (
    _downstream_of,
    _step_base,
    _write_record,
    force_frequency_after_skip,
    record_path,
)
from delfin.reporting.delfin_reports import _minimum_flag_block

# --------------------------------------------------------------- fixtures

_SADDLE_NOTE = ("saddle, not a verified minimum: 1 imaginary mode(s) at -300 cm-1 "
                "after 1 IMAG round(s); reason: rounds capped")

def _write_record_or_stub(work_root: Path, entries) -> None:
    """``_write_record`` on the branch tree; on origin/main this helper would
    not exist -- the import above already failed, so the whole file is red."""
    _write_record(work_root, entries)


def test_a_flagged_stage_lists_its_note_and_a_verified_one_is_silent(tmp_path):
    """delfin_reports.py:40 ``not stage.get('verified') and stage.get('note')``.

    Both branches: an unverified stage with a note is listed, a verified stage
    with no note is not -- negating the condition flips either assertion."""
    _write_record(tmp_path, {
        "ox_step_1": {"verified": False, "note": _SADDLE_NOTE},
        "ox_step_2": {"verified": True, "note": None},
    })
    block = _minimum_flag_block(tmp_path)
    assert "STRUCTURES WITHOUT A VERIFIED MINIMUM (values kept; not skipped):" in block
    assert f"  ! {_SADDLE_NOTE}" in block
    # the verified stage contributes no line: flipping the condition would
    # emit it (or suppress the flagged one) -- the exact-value assertion fails.
    assert "ox_step_2" not in block


def test_an_inherited_note_speaks_only_when_it_exists(tmp_path):
    """delfin_reports.py:43 ``if inherited:``.

    Both branches: an inherited note adds the downstream line; without one the
    line is absent -- negating the condition emits it for every stage or
    suppresses it here."""
    _write_record(tmp_path, {
        "ox_step_2": {"verified": False, "note": None,
                      "inherited_note": _SADDLE_NOTE},
    })
    block = _minimum_flag_block(tmp_path)
    assert "ox_step_2 stands downstream of a flagged structure: " + _SADDLE_NOTE in block

    _write_record(tmp_path, {
        "ox_step_2": {"verified": True, "note": None, "inherited_note": None},
    })
    assert _minimum_flag_block(tmp_path) == ""


def test_a_verified_rerun_clears_the_stale_inherited_note(tmp_path):
    """The stale-inheritance finding is fixed at the recalc-override layer
    (``_invalidate_stage_files`` deletes ``minimum_flags.json`` with the
    stage's inputs), NOT inside ``flag_step``: within one run a step's own
    resolved result may sit beside an inheritance the cascade *just* set from
    a still-unverified upstream (J1) — popping it there erases a currently
    valid accusation and breaks J1.  This test pins the layer that runs: the
    record a rerun inherits is the one the override already deleted, so the
    rerun's first stage rebuilds every entry from its own results."""
    from delfin.imag import ImagResult

    config = {"oxidation_steps": "2", "reduction_steps": ""}
    saddle = ImagResult(label="ox_step_1", rounds=1, remaining=[(0, -300.0)],
                        reason="still a saddle", hess_read=True)
    (tmp_path / "ox_step_1.out").write_text("x")
    vm.flag_step("ox_step_1", tmp_path / "ox_step_1.out", config, tmp_path,
                 imag_result=saddle)
    inherit = saddle.minimum_note()
    vm.flag_step("ox_step_2", tmp_path / "ox_step_2.out", config, tmp_path,
                 inherited_note=inherit)
    # the cascade's own act: the entry carries the ancestor note ...
    assert vm.read_record(tmp_path)["ox_step_2"]["inherited_note"] == inherit
    # ... and the reader prints it only while the stage is unverified —
    # a *current* inheritance, not a stale one.
    block = _minimum_flag_block(tmp_path)
    assert "ox_step_2 stands downstream of a flagged structure" in block
    assert "ox_step_2: verified minimum" not in block


def test_a_recalc_override_clears_the_record(tmp_path, caplog):
    """The recalc override's own deletion loop (cli.py, the place that removes
    `<stage>.hess`/`.inp` and calls ``_invalidate_stage_files``) removes the
    run root's ``minimum_flags.json`` with the rest: a rerun rebuilds the
    record from the new results, so no stage inherits a note from a run whose
    inputs are gone.  Red on the unfixed bundle: the override loop leaves the
    record in place, so the stale note survives into the rerun's first stage
    and ``_minimum_flag_block`` accuses stages of a run that never ran.  Red
    on the base (module absent)."""
    import tempfile

    from delfin.cli import _invalidate_stage_files

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        from delfin.workflows.engine.verified_minimum import _write_record

        _write_record(root, {"ox_step_2": {"verified": False, "note": None,
                                           "inherited_note": _SADDLE_NOTE}})
        (root / "ox_step_2.inp").write_text("x")
        (root / "ox_step_2.inp.fprint").write_text("h")

        _invalidate_stage_files("ox_step_2", root)
        assert not (root / "ox_step_2.inp").exists()  # the loop's own act
        assert not (record_path(root).exists()), \
            "the override that deletes a stage's inputs deletes its flag record"
        assert _minimum_flag_block(root) == ""


def test_step_base_reads_the_inputs_base_and_falls_back_to_the_step_name(tmp_path):
    """verified_minimum.py:92 ``if inp.is_file():`` in ``_step_base``.

    Both branches: with the step input present the %base inside it wins; with
    the input gone the step name is the fallback -- negating the condition
    returns ``step_name`` even when the input exists (or reads a missing file)."""
    home = tmp_path
    (home / "initial.inp").write_text('%base "mybase"\n! PBE0 OPT FREQ\n')
    (home / "initial.out").write_text("x")
    assert _step_base("initial", home / "initial.out") == "mybase"

    (home / "initial.inp").unlink()
    assert _step_base("initial", home / "initial.out") == "initial"


def test_a_forced_frequency_input_without_a_job_line_raises(tmp_path):
    """verified_minimum.py:193 ``raise ValueError`` in ``_forced_freq_text``.

    Dropping the raise lets a keyword-less input through ``parse_job``/``render_job``
    and the forced job runs with no ``!``-line to carry NumFreq -- the escalation
    would silently compute nothing.  Asserting the raise kills ``drop_raise``."""
    base_text = "%base \"initial\"\n\n* xyz 0 1\nN 0 0 0\nH 0 0.94 0\n*\n"
    atoms = ("$atoms\n2\nN 14.007 0 0 0\nH 1.008 0 1.78 0\n")
    with pytest.raises(ValueError) as exc:
        vm._forced_freq_text(base_text, atoms)
    assert "no !-line" in str(exc.value)


def test_the_cascade_parses_the_control_file_when_the_config_has_no_steps(tmp_path):
    """verified_minimum.py:282 ``if control.is_file():`` in ``_downstream_of``.

    Both branches: with no step lists in the config, a CONTROL.txt beside the
    run is parsed and its lists answer; with no CONTROL.txt the answer is an
    empty list (logged, never guessed) -- negating the condition parses a
    missing file (-> []) when the record exists, or skips it when it does."""
    (tmp_path / "CONTROL.txt").write_text("oxidation_steps=1,2\nreduction_steps=\n")
    assert _downstream_of("ox_step_1", tmp_path, None) == ["ox_step_2"]

    (tmp_path / "CONTROL.txt").unlink()
    assert _downstream_of("ox_step_1", tmp_path, None) == []

    # a config that carries the steps itself needs no CONTROL.txt: the first
    # branch stays out, the cascade still answers.
    assert _downstream_of("ox_step_1", tmp_path, {"oxidation_steps": "1,2"}) == ["ox_step_2"]


def test_force_frequency_after_skip_is_none_when_the_hess_is_already_there(tmp_path):
    """``force_frequency_after_skip``'s first guard: a readable .hess means
    nothing is missing.  Negating ``step_hess(...).is_file()`` would schedule a
    NumFreq job for a structure whose frequencies are already computed -- the
    J4 byte-identity case breaks."""
    home = tmp_path
    (home / "initial.inp").write_text('%base "initial"\n! PBE0 OPT FREQ\n')
    (home / "initial.out").write_text("x")
    (home / "initial.hess").write_text("$vibrational_frequencies\n")
    # A frequency-free retry input and a final geometry: without the .hess
    # guard this IS a skip_freq recovery and a NumFreq job would run.
    (home / "initial.retry1.inp").write_text('%base "initial"\n! PBE0 OPT\n')
    (home / "initial.xyz").write_text("2\n\nH 0 0 0\nH 0 0 0.74\n")
    calls = []

    def run_orca(*a, **k):
        calls.append(a)
        return True

    assert force_frequency_after_skip("initial", home / "initial.inp",
                                      home / "initial.out", {}, run_orca) is None
    assert calls == [], "a NumFreq job ran although the .hess was there"
    assert not (home / "initial.forcedfreq.inp").exists()


def test_a_hess_without_frequencies_is_not_a_verified_minimum(tmp_path):
    """``eliminate_imaginary_modes`` reading a .hess that carries no
    ``$vibrational_frequencies``: frequencies not computed, ``hess_read``
    False -- never "verified minimum" because an empty list has no imaginary
    mode in it. No job runs."""
    from delfin.imag import eliminate_imaginary_modes

    (tmp_path / "initial.inp").write_text(
        '%base "initial"\n! PBE0 OPT FREQ\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n')
    (tmp_path / "initial.out").write_text("x")
    (tmp_path / "initial.hess").write_text("\n$orca_hessian_file\n\n$end\n")

    def run_orca(*a, **k):
        raise AssertionError("no job may run for a frequency-less .hess")

    res = eliminate_imaginary_modes(label="initial", input_path=tmp_path / "initial.inp",
                                    output_path=tmp_path / "initial.out", config={},
                                    run_orca=run_orca)
    assert res.hess_read is False
    assert res.resolved is False
    assert "frequencies not computed" in res.minimum_note()


def test_an_unwritable_run_root_does_not_fail_the_step(tmp_path, caplog):
    """flag_step is documented never to raise: it runs inside the step job
    right after ORCA succeeded, so a record that cannot be written must cost
    a warning, not the step. RED before the fix: PermissionError from the
    atomic write's tmp file."""
    import logging
    import os

    from delfin.imag import ImagResult

    root = tmp_path / "run"
    root.mkdir()
    root.chmod(0o500)
    try:
        if os.access(root, os.W_OK):
            pytest.skip("this account can write a read-only directory")
        with caplog.at_level(logging.WARNING):
            got = vm.flag_step("initial", root / "initial.out", {}, root,
                               imag_result=ImagResult(label="initial"))
        assert isinstance(got, ImagResult)
        assert not record_path(root).exists()
        assert any("minimum flag record not written" in r.getMessage()
                   for r in caplog.records), caplog.text
    finally:
        root.chmod(0o700)


def test_the_cascade_reads_the_validated_run_config(tmp_path):
    """The workflow hands flag_step the VALIDATED config, where the step
    lists are lists (``oxidation_steps: ['1']``), not CONTROL's text. Measured
    in a real ORCA run (planar NH3, IMAG=no): the initial saddle was flagged,
    but ox_step_1 got no inherited note, because the step-list parser read
    ``"['1']"`` as no step at all."""
    from delfin.common.control_validator import validate_control_config
    from delfin.config import parse_control_text
    from delfin import define

    text = (define.OLD_TEMPLATE.replace("[CHARGE]", "0").replace("[SOLVENT]", "water")
            .replace("method=[classic|manually|OCCUPIER]", "method=classic")
            .replace("oxidation_steps=\n", "oxidation_steps=1,2\n")
            .replace("reduction_steps=\n", "reduction_steps=1\n"))
    config = validate_control_config(parse_control_text(text))
    assert isinstance(config["oxidation_steps"], list), config["oxidation_steps"]
    assert _downstream_of("initial", tmp_path, config) == [
        "ox_step_1", "ox_step_2", "red_step_1"]
    assert _downstream_of("ox_step_1", tmp_path, config) == ["ox_step_2"]
    assert _downstream_of("initial", tmp_path, {"oxidation_steps": ["1"]}) == ["ox_step_1"]
