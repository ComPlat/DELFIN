"""Rule 1 and Rule 8 ask for one level only where the physics needs one.

(a) A step that uses an earlier step's geometry runs at that step's level:
    a freq (ZPE, thermal corrections) at the level of its optimisation, a
    TS check and an IRC at the level of the TS optimisation.
(b) The terms of one energy difference share one level: single points
    with single points, thermal corrections with thermal corrections.

A single point or TD-DFT step at another level than its geometry is the
composite protocol, G = E_SP(high) + G_corr(low) (Bursch, Mewes, Hansen,
Grimme, Angew. Chem. Int. Ed. 2022, DOI 10.1002/anie.202205735), and a
gas-phase geometry with an implicit-solvent single point is a protocol of
the same paper: both are an ``info``, never a warning. The rules warned on
both before.
"""
from __future__ import annotations

from delfin.config import parse_control_text
from delfin.tools._science import scientific_lint
from delfin.tools.science_gate import control_config_to_spec, science_gate

T = {"freq_temp": 298.15, "freq_pressure": 1.0}


def _st(step, label, **kw):
    return {"step": step, "label": label, "kwargs": kw}


def _chain(*steps):
    return {"name": "s", "steps": list(steps)}


def _found(spec, rules=("level-consistency", "solvent-inconsistent")):
    return {(f.rule, f.step, f.level) for f in scientific_lint(spec)
            if f.rule in rules}


COMPOSITE = _chain(
    _st("orca_opt_freq", "opt_freq", method="r2SCAN-3c", **T),
    _st("orca_sp", "sp", method="wB97M-V", basis="def2-QZVPP"))


def test_the_composite_protocol_is_an_info_not_a_warning():
    assert _found(COMPOSITE) == {("level-consistency", "sp", "info")}
    msg = next(f.message for f in scientific_lint(COMPOSITE)
               if f.rule == "level-consistency")
    assert "10.1002/anie.202205735" in msg and "r2scan-3c -> wb97m-v" in msg


def test_the_composite_protocol_with_a_separate_freq_is_an_info():
    spec = _chain(
        _st("orca_opt", "opt", method="r2SCAN-3c"),
        _st("orca_freq", "freq", method="r2SCAN-3c", **T),
        _st("orca_sp", "sp", method="wB97M-V", basis="def2-QZVPP"))
    assert _found(spec) == {("level-consistency", "sp", "info")}


def test_the_gate_keeps_an_info_out_of_the_warnings():
    gate = science_gate(COMPOSITE)
    assert not [f for f in gate["warnings"] if f["rule"] == "level-consistency"]
    assert [f["step"] for f in gate["infos"]] == ["sp"]
    assert gate["info_messages"][0].startswith("science[level-consistency] (info")


def test_a_freq_at_another_level_than_its_opt_is_a_warning():
    spec = _chain(
        _st("orca_opt", "opt", method="B3LYP", basis="def2-SVP"),
        _st("orca_freq", "freq", method="B3LYP", basis="def2-TZVP", **T))
    assert _found(spec) == {("level-consistency", "freq", "warning")}


def test_a_freq_on_another_grid_than_its_opt_is_a_warning():
    spec = _chain(
        _st("orca_opt", "opt", method="PBE0", grid="defgrid2"),
        _st("orca_freq", "freq", method="PBE0", grid="defgrid3", **T))
    assert _found(spec) == {("level-consistency", "freq", "warning")}


def test_a_single_point_on_another_grid_is_an_info():
    spec = _chain(
        _st("orca_opt", "opt", method="PBE0", grid="defgrid2"),
        _st("orca_sp", "sp", method="PBE0", grid="defgrid3"))
    assert _found(spec) == {("level-consistency", "sp", "info")}


def test_two_single_points_at_different_levels_are_a_warning():
    spec = _chain(
        _st("orca_opt_freq", "opt_freq", method="r2SCAN-3c", **T),
        _st("orca_sp", "sp_a", method="wB97M-V", basis="def2-QZVPP"),
        _st("orca_sp", "sp_b", method="wB97M-V", basis="def2-TZVP"))
    assert ("level-consistency", "sp_b", "warning") in _found(spec)
    # the warning replaces the info for the same step: one finding, not two
    assert ("level-consistency", "sp_b", "info") not in _found(spec)
    assert ("level-consistency", "sp_a", "info") in _found(spec)


def test_two_thermal_corrections_at_different_levels_are_a_warning():
    spec = _chain(
        _st("orca_opt_freq", "reactant", method="PBE0", basis="def2-SVP", **T),
        _st("orca_opt_freq", "product", method="PBE0", basis="def2-TZVP", **T))
    assert _found(spec) == {("level-consistency", "product", "warning")}


def test_tddft_with_another_functional_is_an_info():
    spec = _chain(
        _st("orca_opt_freq", "opt_freq", method="PBE0", basis="def2-SVP", **T),
        _st("orca_tddft", "td", method="CAM-B3LYP", basis="def2-SVP"))
    assert _found(spec) == {("level-consistency", "td", "info")}


def test_a_ts_check_and_irc_at_another_level_than_the_ts_opt_warn():
    spec = _chain(
        _st("orca_ts_opt", "ts", method="B3LYP", basis="def2-SVP"),
        _st("orca_ts_freq_check", "check", method="B3LYP", basis="def2-TZVP"),
        _st("orca_ts_irc", "irc", method="PBE0", basis="def2-SVP"))
    found = _found(spec)
    assert ("level-consistency", "check", "warning") in found
    assert ("level-consistency", "irc", "warning") in found


def test_a_gas_opt_with_a_solvent_single_point_is_an_info():
    spec = _chain(
        _st("orca_opt_freq", "opt_freq", method="PBE0", solvent="gas", **T),
        _st("orca_sp", "sp", method="PBE0", solvent="water",
            solvent_model="CPCM"))
    found = _found(spec)
    assert ("solvent-inconsistent", "sp", "info") in found
    assert not [f for f in found if f[2] == "warning"], found
    msg = next(f.message for f in scientific_lint(spec)
               if f.rule == "solvent-inconsistent")
    assert "gas phase -> water" in msg, msg


def test_the_freq_is_compared_with_the_latest_opt():
    """A re-optimisation at another level gives the geometry the freq uses:
    the freq is compared with the latest optimisation, not the first."""
    spec = _chain(
        _st("orca_opt", "pre", method="PBE0", basis="def2-SVP"),
        _st("orca_opt_freq", "opt", method="PBE0", basis="def2-TZVP", **T),
        _st("orca_freq", "freq", method="PBE0", basis="def2-TZVP", **T))
    assert _found(spec) == set()


def test_the_grader_owes_no_reason_for_an_info():
    from delfin.agent import workflow_grader
    info = {"step": "sp", "level": "info", "rule": "level-consistency",
            "message": "single point at another level"}
    entries, reasons = workflow_grader._lint_verdict([info], "", COMPOSITE)
    assert reasons == [] and entries == [info]


def test_a_freq_in_another_solvent_than_its_opt_is_a_warning():
    spec = _chain(
        _st("orca_opt", "opt", method="PBE0", solvent="water"),
        _st("orca_freq", "freq", method="PBE0", solvent="dmf", **T))
    assert ("solvent-inconsistent", "freq", "warning") in _found(spec)


def test_two_single_points_in_different_solvent_models_are_a_warning():
    spec = _chain(
        _st("orca_sp", "a", solvent="water", solvent_model="SMD"),
        _st("orca_sp", "b", solvent="water", solvent_model="CPCM"))
    assert ("solvent-inconsistent", "b", "warning") in _found(spec)


BASE = """\
NAME=demo
SMILES=CCO
charge=0
implicit_solvation_model=CPCM
solvent=water
smiles_converter=QUICK
method=manually
multiplicity_0=1
functional=PBE0
disp_corr=D4
relativity=none
main_basisset=def2-SVP
geom_opt=OPT
freq_type=FREQ
PAL=4
maxcore=2000
"""


def _steps(control):
    return {s["label"]: s for s in
            control_config_to_spec(parse_control_text(control))["steps"]}


def test_an_override_on_an_energy_job_is_an_opt_freq_term():
    """A redox step or OCCUPIER candidate is an Opt+Freq job: its G enters
    the energy difference with the base jobs, so a basis change on it is
    a (b) warning against CONTROL/freq."""
    steps = _steps(BASE + 'keyword:ox_step_1=["def2-TZVP"]\n')
    over = steps["CONTROL/keyword:ox_step_1"]
    assert over["step"] == "orca_opt_freq"
    assert over["kwargs"]["freq_temp"] and over["kwargs"]["freq_pressure"]
    spec = control_config_to_spec(parse_control_text(
        BASE + 'keyword:ox_step_1=["def2-TZVP"]\n'))
    assert ("level-consistency", "CONTROL/keyword:ox_step_1", "warning") \
        in _found(spec)


def test_an_override_on_an_esd_job_is_a_single_point_info():
    steps = _steps(BASE + 'keyword:S1=["def2-TZVP"]\n')
    assert steps["CONTROL/keyword:s1"]["step"] == "orca_sp"
    spec = control_config_to_spec(parse_control_text(
        BASE + 'keyword:S1=["def2-TZVP"]\n'))
    assert _found(spec) == {("level-consistency", "CONTROL/keyword:s1", "info")}
