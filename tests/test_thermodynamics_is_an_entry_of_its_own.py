"""Thermodynamics is an entry of the Calculation dropdown with a short CONTROL.

The field shows what a person decides (define.THERMODYNAMICS_FIELD); at
submit it is completed from the entry's template (THERMODYNAMICS_TEMPLATE),
which is the DELFIN workflow's own thermodynamics run: the big template with
method=classic and thermodynamics=yes.  Why classic and not method=none: the
phase takes the complex's free energy from initial.out (auto mode, and any
reaction naming {input}), and only a method phase writes it -- a run with
method=none stops at "[SC] Cannot find initial.out"
(stability_constant.run_stability_constant_phase / _find_initial_output).

Pinned here, with ORCA stubbed: a job from the entry writes the same ORCA
inputs as the DELFIN workflow with thermodynamics=yes, method=classic and
otherwise the template's values; the workflow keeps thermodynamics as its
option, off by default.
"""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from unittest import mock

import pytest

from delfin import define
from delfin.config import read_control_file, set_control_value, validate_control_text
from delfin.dashboard import submit_form

GEOMETRY = ("O  0.000000  0.000000  0.117300\n"
            "H  0.000000  0.757200 -0.469200\n"
            "H  0.000000 -0.757200 -0.469200\n")

FIELD_KEYS = {"charge", "multiplicity_global_opt", "smiles_converter", "PRESET",
              "implicit_solvation_model", "solvent",
              "thermodynamics_mode", "thermodynamics_reaction", "n_explicit_solvent",
              "logK_exp", "thdy_smiles_converter", "thdy_preopt",
              "functional", "main_basisset", "disp_corr"}

#: What a person answers in the field for a run that is quick to stub: a
#: closed-shell reaction, built with RDKit, no pre-optimisation.
ANSWERS = (("charge", "0"), ("solvent", "water"), ("thermodynamics_mode", "reaction"),
           ("thermodynamics_reaction", "1*{N}>>>1*{N}"), ("thdy_smiles_converter", "NORMAL"),
           ("thdy_preopt", "none"))


def _control_keys(text: str) -> set:
    return set(re.findall(r"(?m)^([A-Za-z_]\w*)\s*=", text))


def _with_the_answers(text: str, answers=ANSWERS) -> str:
    for key, value in answers:
        text = set_control_value(text, key, value)
    return text


def _workflow_with_thermodynamics() -> str:
    """The DELFIN workflow's field with thermodynamics switched on, classic,
    the builder, PRESET and the build spin line the entry's field writes (the
    new head has no multiplicity_global_opt line, so it comes last)."""
    text = submit_form.control_for_the_field(define.TEMPLATE)
    for key, value in (("method", "classic"), ("thermodynamics", "yes"),
                       ("multiplicity_global_opt", ""),
                       ("smiles_converter", "AUTO"), ("PRESET", "STANDARD")):
        text = set_control_value(text, key, value)
    return text


# ---------------------------------------------------------------------------
# The entry
# ---------------------------------------------------------------------------

def test_thermodynamics_is_an_entry_with_the_workflows_resources():
    assert "thermodynamics" in [kind for _label, kind in submit_form.CALCULATIONS]
    assert submit_form.calculation_templates()["thermodynamics"] == define.THERMODYNAMICS_FIELD
    assert submit_form.job_templates()["thermodynamics"] == define.THERMODYNAMICS_TEMPLATE
    assert submit_form.RESOURCE_DEFAULTS["thermodynamics"] == submit_form.RESOURCE_DEFAULTS["delfin"]


def test_the_field_shows_only_what_a_person_decides():
    field = define.THERMODYNAMICS_FIELD
    assert _control_keys(field) == FIELD_KEYS
    assert [line.split("=")[0] for line in field.splitlines()[:4]] == \
        ["charge", "multiplicity_global_opt", "smiles_converter", "PRESET"]
    assert "method=" not in field.replace("global_opt_method=", "")
    # the values are the big template's, untouched choice lists included
    for key in FIELD_KEYS - {"smiles_converter", "PRESET"}:
        line = re.search(rf"(?m)^{key}=.*$", field).group(0)
        assert re.search(rf"(?m)^{re.escape(line)}$", define.TEMPLATE) or \
            re.search(rf"(?m)^{re.escape(line)}$", define._FIELD_HEAD), line


def test_the_check_line_names_field_keys_only():
    wanted = {key for key, _w, _n in submit_form.SETTINGS_FROM_CONTROL["thermodynamics"]}
    assert wanted <= _control_keys(define.THERMODYNAMICS_FIELD)
    assert {"charge", "solvent", "thermodynamics_mode"} <= wanted


def test_the_job_template_is_the_workflows_thermodynamics_run():
    """The big template with thermodynamics on and the classic chain: the
    initial OPT + FREQ the phase reads, no redox step, nothing else changed."""
    template = define.THERMODYNAMICS_TEMPLATE
    assert re.search(r"(?m)^thermodynamics=yes$", template)
    assert re.search(r"(?m)^method=classic$", template)
    # calc_initial: yes where the head writes it, else the validator default yes
    assert re.search(r"(?m)^calc_initial=yes$", template) or "calc_initial=" not in template
    assert re.search(r"(?m)^oxidation_steps=$", template)
    assert re.search(r"(?m)^reduction_steps=$", template)
    differ = [(a, b) for a, b in zip(define.TEMPLATE.splitlines(), template.splitlines()) if a != b]
    assert [b for _a, b in differ] == ["method=classic", "thermodynamics=yes"]


def test_the_field_completed_is_the_workflow_with_thermodynamics():
    completed = submit_form.completed_for_the_run("thermodynamics", define.THERMODYNAMICS_FIELD)
    assert completed == _workflow_with_thermodynamics()
    assert submit_form.control_as_submitted(
        "thermodynamics", _with_the_answers(define.THERMODYNAMICS_FIELD)) == \
        _with_the_answers(_workflow_with_thermodynamics())


def test_the_workflow_keeps_thermodynamics_as_its_option():
    assert re.search(r"(?m)^thermodynamics=no$", define.TEMPLATE)
    assert re.search(r"(?m)^thermodynamics=no$", define.NEW_TEMPLATE)
    shown = submit_form.control_for_the_field(define.TEMPLATE)
    assert submit_form.control_as_submitted("delfin", shown) == shown


def test_the_validator_asks_only_what_the_field_shows():
    completed = submit_form.control_as_submitted("thermodynamics", define.THERMODYNAMICS_FIELD)
    errors = validate_control_text(completed, converts_smiles=True)
    assert errors
    for error in errors:
        assert any(word in error for word in (
            "CHARGE", "SOLVENT", "thermodynamics_mode", "thdy_smiles_converter",
            "thdy_preopt")), error
    answered = submit_form.control_as_submitted(
        "thermodynamics", _with_the_answers(define.THERMODYNAMICS_FIELD))
    assert validate_control_text(answered, converts_smiles=True) == []


def test_the_run_reads_thermodynamics_through_its_alias(tmp_path):
    """thermodynamics= is read as stability_constant (config._CONTROL_KEY_ALIASES),
    the key cli.py and the phase gate on."""
    (tmp_path / "input.txt").write_text(GEOMETRY, encoding="utf-8")
    control = tmp_path / "CONTROL.txt"
    control.write_text(submit_form.control_as_submitted(
        "thermodynamics", _with_the_answers(define.THERMODYNAMICS_FIELD)), encoding="utf-8")
    config = read_control_file(str(control))
    assert config["stability_constant"] == "yes"
    assert config["stability_constant_mode"] == "reaction"
    assert str(config["method"]) == "classic"


# ---------------------------------------------------------------------------
# The run, ORCA stubbed: the same inputs as the workflow
# ---------------------------------------------------------------------------

_FAKE_OUT = ("FINAL SINGLE POINT ENERGY      -76.400000000\n"
             "Final Gibbs free energy         ...    -76.380000000 Eh\n"
             "G-E(el)                           ...      0.020000000 Eh\n"
             "****ORCA TERMINATED NORMALLY****\n")


def _orca_inputs(tmp_path: Path, name: str, control: str) -> dict:
    """Every ORCA input the run writes, by path under the workspace."""
    pytest.importorskip("rdkit")
    import delfin.cli as cli
    import delfin.orca as orca
    import delfin.workflows.engine.classic as classic

    ws = tmp_path / name
    ws.mkdir()
    (ws / "CONTROL.txt").write_text(submit_form.with_resources(control, 4, 1000),
                                    encoding="utf-8")
    (ws / "input.txt").write_text(GEOMETRY, encoding="utf-8")
    cli._load_full_cli_dependencies()

    def fake_orca(inp, out, *args, **kwargs):
        work = Path(kwargs.get("working_dir") or Path.cwd())
        target = Path(out) if Path(out).is_absolute() else work / out
        target.write_text(_FAKE_OUT)
        target.with_suffix(".xyz").write_text("3\nopt\n" + GEOMETRY)
        return True

    env_before = {k: v for k, v in os.environ.items() if k.startswith("DELFIN_")}
    cwd = os.getcwd()
    try:
        with mock.patch.object(orca, "run_orca", fake_orca), \
                mock.patch.object(orca, "run_orca_with_intelligent_recovery", fake_orca), \
                mock.patch.object(classic, "run_orca_with_intelligent_recovery", fake_orca):
            try:
                cli.main([str(ws), "--no-cleanup"])
            except SystemExit:
                pass
    finally:
        os.chdir(cwd)
        for key in [k for k in os.environ if k.startswith("DELFIN_")]:
            if key not in env_before:
                del os.environ[key]
        os.environ.update(env_before)
    return {str(p.relative_to(ws)): p.read_text() for p in sorted(ws.rglob("*.inp"))}


def test_a_thermodynamics_job_writes_the_workflows_orca_inputs(tmp_path):
    entry = _orca_inputs(tmp_path, "entry", submit_form.control_as_submitted(
        "thermodynamics", _with_the_answers(define.THERMODYNAMICS_FIELD)))
    workflow = _orca_inputs(tmp_path, "workflow",
                            _with_the_answers(_workflow_with_thermodynamics()))
    assert "initial.inp" in entry and "FREQ" in entry["initial.inp"].upper()
    assert any(path.startswith("thermodynamics") for path in entry), sorted(entry)
    assert entry == workflow


def test_a_reaction_that_names_the_input_takes_its_energy_from_initial_out(tmp_path):
    """{input} is the complex the classic chain computed: the phase reads its
    free energy from initial.out (stability_constant._find_initial_output),
    builds and computes only the other species, and reports log K."""
    # {input} needs the SMILES line, which the tab writes from a SMILES input.
    answers = dict(ANSWERS, thermodynamics_reaction="1*{input}+1*{N}>>>1*{input}+1*{N}",
                   SMILES="O")
    entry = _orca_inputs(tmp_path, "entry", submit_form.control_as_submitted(
        "thermodynamics", _with_the_answers(define.THERMODYNAMICS_FIELD, answers.items())))
    ws = tmp_path / "entry"
    assert (ws / "initial.out").exists() and "initial.inp" in entry
    species = sorted(path for path in entry if path.startswith("thermodynamics"))
    assert species == ["thermodynamics/spec_02_N/calc.inp"], species
    report = (ws / "thermodynamics" / "STABILITY.txt").read_text(encoding="utf-8")
    assert "log K" in report or "logK" in report, report
    assert "Cannot find initial.out" not in report


# ---------------------------------------------------------------------------
# The tab
# ---------------------------------------------------------------------------

def _queue_that_takes_it(calls):
    def take(**kwargs):
        calls.append(kwargs)
        return subprocess.CompletedProcess([], 0, "Submitted batch job 4242", "")
    return type("Queue", (), {"submit_delfin": staticmethod(take)})()


def test_the_tab_shows_the_field_and_sends_the_whole_control(tmp_path):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    calls = []
    ctx.backend = _queue_that_takes_it(calls)
    _widget, refs = tab_submit.create_tab(ctx)
    refs["calculation_widget"].value = "thermodynamics"
    assert refs["control_widget"].value == define.THERMODYNAMICS_FIELD
    assert (refs["pal_widget"].value, refs["maxcore_widget"].value) == \
        submit_form.RESOURCE_DEFAULTS["delfin"][:2]
    refs["control_widget"].value = _with_the_answers(define.THERMODYNAMICS_FIELD)
    refs["coords_widget"].value = "3\nwater\n" + GEOMETRY
    refs["job_name_widget"].value = "thermo"
    refs["handle_submit"](object())
    assert len(calls) == 1 and calls[0]["mode"] == "delfin"
    sent = (ctx.calc_dir / "thermo" / "CONTROL.txt").read_text(encoding="utf-8")
    assert re.search(r"(?m)^thermodynamics=yes$", sent)
    assert re.search(r"(?m)^method=classic$", sent)
    assert re.search(r"(?m)^ESD_modul=no$", sent)
