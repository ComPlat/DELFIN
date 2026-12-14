"""The report collector reads convergence from the output, not from hope.

`delfin.reporting.delfin_collector.collect_esd_data` used to write
``"converged": True`` into every state's ``optimization`` block merely
because an output file existed.  A truncated run, a run that exhausted
its optimisation cycles, or a run that was killed mid-geometry-step was
reported to the user as a converged, publishable geometry.  That is an
unverified scientific claim printed in DELFIN.docx and DELFIN_Data.json.

These tests pin the three families that carried the hard-coded literal
(ground state S0, the oxidised/reduced step series, and the excited
states), plus the two semantics that must not be lost while fixing them:

* a run whose optimiser said nothing (a plain single point) reports
  ``None`` -- "not applicable" must not become "failed";
* the LAST verdict in the file wins, because a restarted run prints one
  verdict per pass.

The verdicts read are the same strings `delfin.orca_read` reads
(``_GEOMETRY_DONE_PATTERNS`` / ``_GEOMETRY_FAILED_PATTERNS``) plus ORCA 6's
mixed-case gave-up sentence that `delfin.gibbs_profile.discover` added.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.reporting.delfin_collector import collect_esd_data

CONVERGED_TAIL = """
                       ****Optimization Runner****
 THE OPTIMIZATION HAS CONVERGED

FINAL SINGLE POINT ENERGY      -156.962202473223

                          ****ORCA TERMINATED NORMALLY****
"""

DID_NOT_CONVERGE_TAIL = """
                       ****Optimization Runner****
           The optimization did not converge after 200 iterations

FINAL SINGLE POINT ENERGY      -156.961100000000

                          ****ORCA TERMINATED NORMALLY****
"""

CAPS_DID_NOT_CONVERGE_TAIL = """
                           ****Optimization Runner****
                 OPTIMIZATION DID NOT CONVERGE (MAXIMUM NUMBER OF STEPS)

FINAL SINGLE POINT ENERGY      -156.961100000000

                          ****ORCA TERMINATED NORMALLY****
"""

SP_ONLY_TAIL = """
FINAL SINGLE POINT ENERGY      -156.962202473223

                          ****ORCA TERMINATED NORMALLY****
"""

TRUNCATED_TAIL = """
                       ****Optimization Runner****
          HURRAY! HURRAY!  (no, this file is cut off mid cyc

"""

ORCA_6_GAVE_UP_TAIL = """
                       ****Optimization Runner****
 The optimization did not converge in the given number of steps.

FINAL SINGLE POINT ENERGY      -156.961100000000

                          ****ORCA TERMINATED NORMALLY****
"""


def _orca_output(tail: str, *, n_atoms: int = 4) -> str:
    header = [
        "                                 * O R C A *",
        "",
        "Program Version 6.1.1 - for x86_64_linux",
        "",
        f"    {n_atoms}  (number of atoms)",
        "xyz",
    ]
    atoms = ["  C   0.00000000   0.00000000   0.00000000",
             "  O   1.20000000   0.00000000   0.00000000",
             "  H   1.60000000   1.00000000   0.00000000",
             "  H   1.60000000  -1.00000000   0.00000000"][:n_atoms]
    return "\n".join(header + atoms + [tail])


def _write_project(tmp_path: Path, *, s0_tail: str, ox_tail: str | None = None,
                   state_tail: str | None = None,
                   state: str = "S1") -> None:
    """A minimal project tree that reaches all three hard-coded literals."""
    (tmp_path / "CONTROL.txt").write_text(
        "ESD_modus=tddft\nESD_modul=yes\nstates=S1\n"
        "ISCs=T1>S1\nICs=S1>S0\nFLUOR=S1>S0\nPHOSP=T1>S0\n")

    esd = tmp_path / "ESD"
    esd.mkdir(exist_ok=True)
    # S0: the resolver looks for ESD/S0.out first
    (esd / "S0.out").write_text(_orca_output(s0_tail))
    (tmp_path / "S0.inp").write_text(
        "! B3LYP def2-SVP Opt\n* xyz 0 1\n   C 0 0 0\n*\n")

    if ox_tail is not None:
        (tmp_path / "ox_step_1.out").write_text(_orca_output(ox_tail))
        (tmp_path / "ox_step_1.inp").write_text(
            "! B3LYP def2-SVP Opt\n* xyz 1 2\n   C 0 0 0\n*\n")

    if state_tail is not None:
        (esd / f"{state}.out").write_text(_orca_output(state_tail))
        (esd / f"{state}.inp").write_text(
            "! B3LYP def2-SVP Opt\n* xyz 0 1\n   C 0 0 0\n*\n")


# ---------------------------------------------------------------- S0

def test_s0_that_did_not_converge_is_reported_as_not_converged(tmp_path):
    """RED on origin/main: collect_esd_data hard-coded converged=True."""
    _write_project(tmp_path, s0_tail=DID_NOT_CONVERGE_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is False


def test_s0_caps_did_not_converge_is_also_not_converged(tmp_path):
    _write_project(tmp_path, s0_tail=CAPS_DID_NOT_CONVERGE_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is False


def test_s0_orca6_mixed_case_gave_up_is_not_converged(tmp_path):
    _write_project(tmp_path, s0_tail=ORCA_6_GAVE_UP_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is False


def test_s0_that_converged_is_reported_as_converged(tmp_path):
    """Control case: passes on origin/main and on the branch."""
    _write_project(tmp_path, s0_tail=CONVERGED_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is True


def test_s0_with_no_optimiser_verdict_is_unknown_not_failed(tmp_path):
    """A single point never prints an optimiser verdict: None, not False."""
    _write_project(tmp_path, s0_tail=SP_ONLY_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is None


def test_s0_output_cut_off_mid_cycle_is_not_reported_converged(tmp_path):
    """No verdict and no normal termination: never an unchecked True."""
    _write_project(tmp_path, s0_tail=TRUNCATED_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is not True


# ------------------------------------------------------- oxidised / reduced

@pytest.mark.parametrize(
    # "red" is the CONTROL case: its fixture converged, so it passes on
    # origin/main too.  "ox" is the RED proof case.
    "prefix", ["ox", pytest.param("red", id="control-converged")]
)
def test_charged_state_step_that_did_not_converge_is_reported(tmp_path, prefix):
    """RED on origin/main: parse_charged_series hard-coded converged=True."""
    (tmp_path / "CONTROL.txt").write_text("ESD_modus=tddft\n")
    tail = DID_NOT_CONVERGE_TAIL if prefix == "ox" else CONVERGED_TAIL
    (tmp_path / f"{prefix}_step_1.out").write_text(_orca_output(tail))
    (tmp_path / f"{prefix}_step_1.inp").write_text(
        "! B3LYP def2-SVP Opt\n* xyz 0 1\n   C 0 0 0\n*\n")

    data = collect_esd_data(tmp_path)
    steps = data["oxidized_states"] if prefix == "ox" else data["reduced_states"]
    step = steps[f"{prefix}_step_1"]
    expected = prefix == "red"
    assert step["optimization"]["converged"] is expected


# ---------------------------------------------------------- excited states

def test_excited_state_that_did_not_converge_is_reported(tmp_path):
    """RED on origin/main: the excited-state loop hard-coded converged=True."""
    _write_project(tmp_path, s0_tail=CONVERGED_TAIL, state_tail=DID_NOT_CONVERGE_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["excited_states"]["S1"]["optimization"]["converged"] is False


def test_excited_state_single_point_is_unknown(tmp_path):
    _write_project(tmp_path, s0_tail=CONVERGED_TAIL, state_tail=SP_ONLY_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["excited_states"]["S1"]["optimization"]["converged"] is None


# ------------------------------------------------------------- restart rule

def test_the_last_verdict_in_a_restarted_output_wins(tmp_path):
    """A restarted optimisation prints one verdict per pass; the last counts."""
    restarted = CONVERGED_TAIL + "\n# --- restart pass ---\n" + DID_NOT_CONVERGE_TAIL
    _write_project(tmp_path, s0_tail=restarted)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is False

    restarted_back = DID_NOT_CONVERGE_TAIL + "\n# --- restart pass ---\n" + CONVERGED_TAIL
    _write_project(tmp_path, s0_tail=restarted_back)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is True


# --------------------------------------------- the shared helper, directly

def test_the_verdict_helper_matches_orca_reads_vocabulary():
    """The collector must not grow a second, weaker vocabulary.

    ``OPTIMIZATION RUN DONE`` is the one done-pattern that is NOT a verdict:
    a converged job prints the banner *as well* (manual 6.1.1, 4.1.12), so the
    marker alone means no verdict was read.  Every other pattern keeps the
    classification ``delfin.orca_read`` gives it.
    """
    from delfin.orca_read import _GEOMETRY_DONE_PATTERNS, _GEOMETRY_FAILED_PATTERNS
    from delfin.reporting.delfin_collector import (
        _PHASE_ONLY_DONE,
        parse_optimization_converged,
    )

    for pattern_list, expected in ((_GEOMETRY_DONE_PATTERNS, True),
                                   (_GEOMETRY_FAILED_PATTERNS, False)):
        for pattern in pattern_list:
            text = f"header\n{pattern}\nfooter"
            if pattern == _PHASE_ONLY_DONE:
                assert parse_optimization_converged(text) is None, pattern
                continue
            assert parse_optimization_converged(text) is expected, pattern

    assert parse_optimization_converged("nothing here") is None
    assert parse_optimization_converged("") is None


def test_a_job_section_that_begins_with_the_verdict_is_still_a_verdict():
    """The phrase at character 0 is a verdict; only ``-1`` means "absent".

    ``str.rfind`` answers ``0`` when the phrase is the first thing in the
    text and ``-1`` only when it is nowhere.  A job section can begin with
    the banner -- ``_extract_orca_output_job_text`` hands back the whole file
    for a single-job output, so a file whose first line is the banner is
    exactly that case.  Reading "found at 0" as "not found" would report a
    healthy optimisation as unknown, which is the same unchecked claim in the
    other direction: the field would say "no verdict" about a run that gave
    one.
    """
    from delfin.reporting.delfin_collector import parse_optimization_converged

    assert parse_optimization_converged("THE OPTIMIZATION HAS CONVERGED") is True
    assert parse_optimization_converged("OPTIMIZATION DID NOT CONVERGE") is False


# ------------------------------- a finished pass is not a convergence verdict

#: ORCA's optimiser marks the end of a pass with this, and marks a converged
#: job with the banner instead (manual 6.1.1, 4.1.12).  The two are the same
#: event to the optimiser, so position in the file cannot separate them.
_PHASE_DONE_LINE = """
                        ***       OPTIMIZATION RUN DONE        ***
"""


def test_a_gave_up_run_that_also_printed_run_done_is_not_converged(tmp_path):
    """A run that exhausted its cycles still ends `ORCA TERMINATED NORMALLY`.

    ORCA 6.1.1 manual 4.1.12 says a non-converged optimisation ends normally
    and prints the gave-up warning "instead" of the converged banner; the
    phase marker `OPTIMIZATION RUN DONE` is printed whenever a pass ends, so a
    run that gave up can carry it.  Taking the LAST of all markers would then
    report the gave-up run as converged -- the very claim this file exists to
    stop -- so an explicit "did not converge" outranks the phase marker.
    """
    gave_up_then_done = DID_NOT_CONVERGE_TAIL + _PHASE_DONE_LINE
    _write_project(tmp_path, s0_tail=gave_up_then_done)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is False, (
        "the optimiser said it did not converge; a later phase marker "
        "cannot turn that into a converged geometry")


def test_run_done_alone_is_unknown_not_failed(tmp_path):
    """The control for the case above: unknown, and never "failed".

    Without this the fix could be "any phase marker means not converged",
    which would report every healthy optimisation as failed.  A converged job
    also prints the banner (manual 6.1.1, 4.1.12), so the phase marker alone
    means no verdict was read -- "unknown" answers that, "True" would be the
    unchecked assertion this parser exists to remove.
    """
    _write_project(tmp_path, s0_tail=_PHASE_DONE_LINE + SP_ONLY_TAIL)
    data = collect_esd_data(tmp_path)
    assert data["ground_state_S0"]["optimization"]["converged"] is None


# ------------------------------------- the product entry point, end to end

def test_the_delfin_json_entry_point_writes_the_verdict(tmp_path, monkeypatch):
    """The JSON every exporter reads, written by the console script's entry.

    The other tests in this file call ``collect_esd_data``; this one drives
    ``delfin-json`` (``delfin.cli_delfin_collect.main``, the script
    ``pyproject.toml`` installs) so the value is shown to reach
    ``DELFIN_Data.json`` through the entry point a person runs, not only the
    function behind it.
    """
    import json
    import sys

    from delfin import cli_delfin_collect

    _write_project(tmp_path, s0_tail=DID_NOT_CONVERGE_TAIL,
                   state_tail=CONVERGED_TAIL)
    monkeypatch.setattr(sys, "argv", ["delfin-json", str(tmp_path)])
    cli_delfin_collect.main()

    written = tmp_path / "DELFIN_Data.json"
    assert written.is_file(), "the entry point wrote no DELFIN_Data.json"
    data = json.loads(written.read_text(encoding="utf-8"))
    assert data["ground_state_S0"]["optimization"]["converged"] is False
    assert data["excited_states"]["S1"]["optimization"]["converged"] is True
