"""An ESD job's override is modelled as the job the ESD module runs.

The ESD state jobs are not vertical: ``esd_input_generator`` gives S1, T1,
S2, ... the CONTROL's ``geom_opt`` (default OPT) plus FREQ/numFREQ when
``ESD_frequency`` is on (the default); ``calculate_dele_cm1`` builds the
adiabatic DELE = E(S1) - E(S0) at the optimised geometries, and the state
Hessians enter ESD(FLUOR/PHOSP/ISC/IC) beside the S0 one. A state job at
another level than ESD's S0 is therefore a warning; a rate job warns when
its level differs from the states whose Hessians it reads; only a truly
vertical job (a TD-DFT check, no OPT on its line) is an info. The job's
own simple line decides where the run folder holds its input; the name
rule is the fallback.
"""
from __future__ import annotations

import pytest

from delfin.agent import calc_policy as C
from delfin.config import parse_control_text
from delfin.tools._science import scientific_lint
from delfin.tools.science_gate import control_config_to_spec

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
ESD_modul=yes
ESD_modus=TDDFT
"""


@pytest.fixture(autouse=True)
def _person_switch_off(monkeypatch):
    monkeypatch.delenv("DELFIN_CHAIN_STRICT", raising=False)
    import delfin.user_settings as us
    monkeypatch.setattr(us, "load_settings", lambda: {})


def _spec(control, **kw):
    return control_config_to_spec(parse_control_text(control), **kw)


def _steps(control, **kw):
    return {s["label"]: s for s in _spec(control, **kw)["steps"]}


def _found(spec):
    return {(f.rule, f.step, f.level) for f in scientific_lint(spec)
            if f.rule == "level-consistency"}


def _message(spec, step):
    return next(f.message for f in scientific_lint(spec)
                if f.rule == "level-consistency" and f.step == step)


def test_a_state_override_is_an_opt_freq_job_paired_with_esd_s0():
    control = BASE + 'keyword:S1=["def2-TZVP"]\n'
    steps = _steps(control)
    assert steps["CONTROL/keyword:s1"]["step"] == "orca_opt_freq"
    assert steps["CONTROL/ESD S0"]["step"] == "orca_opt_freq"
    spec = _spec(control)
    assert _found(spec) == {("level-consistency", "CONTROL/keyword:s1", "warning")}
    msg = _message(spec, "CONTROL/keyword:s1")
    assert "CONTROL/ESD S0" in msg and "def2-svp -> def2-tzvp" in msg


def test_without_esd_frequency_the_state_job_is_an_opt_and_still_warns():
    control = BASE + "ESD_frequency=no\n" + 'keyword:T1=["def2-TZVP"]\n'
    steps = _steps(control)
    assert steps["CONTROL/keyword:t1"]["step"] == "orca_opt"
    assert steps["CONTROL/ESD S0"]["step"] == "orca_opt"
    assert ("level-consistency", "CONTROL/keyword:t1", "warning") in _found(_spec(control))


def test_two_state_overrides_each_pair_with_esd_s0():
    """Both differ from S0: both warn, the second is not excused by the first."""
    spec = _spec(BASE + 'keyword:S1=["def2-TZVP"]\nkeyword:T1=["def2-TZVP"]\n')
    assert _found(spec) == {("level-consistency", "CONTROL/keyword:s1", "warning"),
                            ("level-consistency", "CONTROL/keyword:t1", "warning")}


def test_a_rate_job_warns_against_the_hessians_it_reads():
    spec = _spec(BASE + 'keyword:S1_T1_ISC_msp1=["def2-TZVP"]\n')
    steps = {s["label"]: s for s in spec["steps"]}
    assert steps["CONTROL/keyword:s1_t1_isc_msp1"]["step"] == "orca_esd_rate"
    assert _found(spec) == {
        ("level-consistency", "CONTROL/keyword:s1_t1_isc_msp1", "warning")}
    assert "reads the Hessian of" in _message(spec, "CONTROL/keyword:s1_t1_isc_msp1")


def test_a_rate_job_at_the_level_of_its_states_is_silent():
    spec = _spec(BASE + 'keyword:S1=["def2-TZVP"]\nkeyword:T1=["def2-TZVP"]\n'
                 + 'keyword:S1_T1_ISC_msp1=["def2-TZVP"]\n')
    assert ("level-consistency", "CONTROL/keyword:s1_t1_isc_msp1", "warning") \
        not in _found(spec)


def test_a_vertical_tddft_check_is_an_info():
    spec = _spec(BASE + 'keyword:S1_TDDFT=["def2-TZVP"]\n')
    steps = {s["label"]: s for s in spec["steps"]}
    assert steps["CONTROL/keyword:s1_tddft"]["step"] == "orca_tddft"
    assert _found(spec) == {("level-consistency", "CONTROL/keyword:s1_tddft", "info")}


def test_the_jobs_own_simple_line_decides_over_the_name():
    """S1's input without OPT is vertical (info); with OPT FREQ it is an
    Opt+Freq job even where ESD_frequency=no would say opt only."""
    vertical = _spec(BASE + 'keyword:S1=["def2-TZVP"]\n',
                     job_lines={"s1": "! PBE0 UKS def2-SVP D4 CPCM(water)"})
    assert _found(vertical) == {("level-consistency", "CONTROL/keyword:s1", "info")}
    opt_freq = _steps(BASE + "ESD_frequency=no\n" + 'keyword:S1=["def2-TZVP"]\n',
                      job_lines={"s1": "! PBE0 UKS def2-SVP OPT FREQ"})
    assert opt_freq["CONTROL/keyword:s1"]["step"] == "orca_opt_freq"
    rate = _steps(BASE + 'keyword:S1=["def2-TZVP"]\n',
                  job_lines={"s1": "! RKS PBE0 def2-SVP ESD(FLUOR)"})
    assert rate["CONTROL/keyword:s1"]["step"] == "orca_esd_rate"


def test_the_submit_verdict_reads_the_line_from_the_run_folder(tmp_path, monkeypatch):
    """Through the product entry: the ESD/S1.inp beside the CONTROL decides."""
    monkeypatch.setattr(C, "host_kind", lambda env=None: "login_node")

    def verdict():
        return C.judge_delfin_job(
            BASE + 'keyword:S1=["def2-TZVP"]\n', 4, 2000, "12:00:00",
            base_dir=tmp_path, name="CONTROL.txt", pal_is_the_request=True,
            kind="login_node",
            limits_of=lambda _n: {"MaxTime": "48:00:00", "MaxCPUsPerNode": 128},
            jobs_now=lambda: 0)

    v = verdict()
    assert v.admit and "science[level-consistency] (warning, step CONTROL/keyword:s1)" \
        in v.summary, v.summary
    (tmp_path / "ESD").mkdir()
    (tmp_path / "ESD" / "S1.inp").write_text("! PBE0 UKS def2-SVP\n", encoding="utf-8")
    v = verdict()
    assert v.admit and "keyword:s1" not in v.summary, v.summary
