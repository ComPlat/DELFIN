"""The Submit tab's CONTROL field keeps what a person chose, and only that.

The field of each calculation is short (what a person decides) and is
completed from the entry's template at submit (submit_form.
completed_for_the_run). What is pinned here, through the tab where the tab
is the path:

* the field counts as untouched while it is one of the templates up to the
  line the tab writes itself -- the builder line: step 2 writes it
  (submit_plan.couple_builder) and SUBMIT fills an open one
  (submit_plan.builder_into). A switch of the calculation then shows the
  next entry's field with that builder in it, and never moves step 2;
* a short field is completed whatever line the person adds, ``method=``
  too; only a CONTROL of its own, one that names most of what the template
  would fill in, is sent as it stands. The thermodynamics entry always
  computes the stability constant;
* a site's own only_GOAT.txt takes from the field what the person set
  there, not what the field or the completion holds by default;
* the agent's /submit and /control validate judge the CONTROL SUBMIT sends;
* the check line under the field shows the ESD, ORCA override and OCCUPIER
  hints VALIDATE showed, and says so when the check itself fails.
"""

from __future__ import annotations

import re
import subprocess
import types
from pathlib import Path

import pytest

from delfin import define
from delfin.config import read_control_file, set_control_value
from delfin.dashboard import submit_form as sf

SHORT = ("goat", "fukui", "hyperpol_xtb", "tadf_xtb", "thermodynamics")

#: A three-atom structure, not a real project's input.
GEOMETRY = ("O  0.000000  0.000000  0.117300\n"
            "H  0.000000  0.757200 -0.469200\n"
            "H  0.000000 -0.757200 -0.469200\n")
WATER_XYZ = "3\nwater\n" + GEOMETRY

#: What a person answers in a field before it can be sent.
ANSWERS = (("charge", "0"), ("solvent", "water"), ("thermodynamics_mode", "auto"),
           ("thdy_smiles_converter", "NORMAL"), ("thdy_preopt", "xtb"))


def _answered(text: str) -> str:
    for key, value in ANSWERS:
        if re.search(rf"(?m)^{key}=", text):
            text = set_control_value(text, key, value)
    return text


def _untouched_field(calc: str, default_control: str = define.TEMPLATE) -> str:
    """What the field shows for *calc*, untouched."""
    templates = {**sf.calculation_templates(), "delfin": default_control}
    return sf.control_for_the_field(templates[calc])


def _builder_line_of(text: str):
    return sf._value_of(text, "smiles_converter")


def _control_keys_of(text: str) -> set:
    return set(re.findall(r"(?m)^([A-Za-z_]\w*)[ \t]*=", text))


def _merged(tmp_path: Path, text: str) -> dict:
    (tmp_path / "input.txt").write_text(GEOMETRY, encoding="utf-8")
    (tmp_path / "CONTROL.txt").write_text(text, encoding="utf-8")
    return read_control_file(str(tmp_path / "CONTROL.txt"))


def _queue_that_takes_every_job(calls):
    def take(**kwargs):
        calls.append(kwargs)
        return subprocess.CompletedProcess([], 0, "Submitted batch job 4242", "")
    return type("Queue", (), {"submit_delfin": staticmethod(take)})()


@pytest.fixture()
def tab(tmp_path, monkeypatch):
    pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_submit
    from delfin.dashboard.constants import DEFAULT_CONTROL
    from delfin.dashboard.context import DashboardContext

    # The line under the CONTROL is checked at once, not 0.8 s later.
    monkeypatch.setattr(tab_submit.threading, "Timer", lambda _delay, function: types.SimpleNamespace(
        start=function, cancel=lambda: None, daemon=False))
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(calc_dir=tmp_path / "calc", archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.default_control = DEFAULT_CONTROL
    ctx.run_js = lambda _script: None
    ctx.sent_jobs = []
    ctx.backend = _queue_that_takes_every_job(ctx.sent_jobs)
    _widget, refs = tab_submit.create_tab(ctx)
    return refs, ctx


# ---------------------------------------------------------------------------
# 1. A builder chosen in step 2 does not hold the field
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("calc", SHORT)
def test_a_builder_chosen_in_step2_goes_with_the_switch(tab, calc):
    refs, ctx = tab
    refs["build_method"].value = "MANTA"
    assert _builder_line_of(refs["control_widget"].value) == "MANTA"   # step 2 wrote it in
    refs["calculation_widget"].value = calc
    assert refs["control_widget"].value == set_control_value(
        _untouched_field(calc), "smiles_converter", "MANTA")
    assert refs["build_method"].value == "MANTA"
    assert "Kept the CONTROL" not in refs["resource_note"].value


@pytest.mark.parametrize("start, then", [
    ("goat", "delfin"), ("hyperpol_xtb", "delfin"), ("thermodynamics", "delfin"),
    ("goat", "thermodynamics"), ("fukui", "goat"), ("tadf_xtb", "fukui")])
def test_the_switch_between_short_fields_carries_the_builder_too(tab, start, then):
    refs, ctx = tab
    refs["calculation_widget"].value = start
    refs["build_method"].value = "MANTA"
    refs["calculation_widget"].value = then
    assert refs["control_widget"].value == set_control_value(
        _untouched_field(then, ctx.default_control), "smiles_converter", "MANTA")
    assert "Kept the CONTROL" not in refs["resource_note"].value


def test_the_short_field_switched_to_the_workflow_is_its_template(tab, capsys):
    """goat -> step 2 -> delfin: the workflow is sent with its own template,
    not as the GOAT field without a method."""
    refs, ctx = tab
    refs["calculation_widget"].value = "goat"
    refs["build_method"].value = "MANTA"
    refs["calculation_widget"].value = "delfin"
    field = set_control_value(_answered(refs["control_widget"].value), "method", "classic")
    refs["control_widget"].value = field
    refs["coords_widget"].value = WATER_XYZ
    refs["job_name_widget"].value = "w"
    refs["handle_submit"](object())
    assert len(ctx.sent_jobs) == 1, capsys.readouterr().out


def test_the_builder_submit_wrote_in_does_not_hold_the_field(tab):
    """SUBMIT writes step 2's builder into an open line, in sight (Keep
    input on): the field is still the template the tab showed."""
    refs, ctx = tab
    assert _builder_line_of(refs["control_widget"].value).startswith("[")
    refs["keep_input_checkbox"].value = True
    refs["coords_widget"].value = "CCO"
    refs["job_name_widget"].value = "k"
    refs["handle_submit"](object())
    assert _builder_line_of(refs["control_widget"].value) == "AUTO"
    refs["calculation_widget"].value = "goat"
    assert refs["control_widget"].value == _untouched_field("goat")


def test_text_the_person_typed_stays_on_a_switch(tab):
    refs, ctx = tab
    refs["build_method"].value = "MANTA"
    typed = set_control_value(refs["control_widget"].value, "functional", "TPSSh")
    refs["control_widget"].value = typed
    refs["calculation_widget"].value = "goat"
    assert refs["control_widget"].value == typed
    assert "Kept the CONTROL you typed" in refs["resource_note"].value


# ---------------------------------------------------------------------------
# 5. A switch never moves step 2
# ---------------------------------------------------------------------------

def test_a_switch_keeps_a_step2_method_without_a_converter(tab):
    refs, ctx = tab
    refs["build_method"].value = "UFF"                 # writes nothing into the line
    refs["calculation_widget"].value = "goat"
    assert refs["control_widget"].value == _untouched_field("goat")
    assert refs["build_method"].value == "UFF"
    # A line the person changes still moves step 2.
    refs["control_widget"].value = set_control_value(
        refs["control_widget"].value, "smiles_converter", "QUICK")
    assert refs["build_method"].value == "QUICK"


# ---------------------------------------------------------------------------
# 2. A method line does not switch the completion off
# ---------------------------------------------------------------------------

def test_the_thermodynamics_field_with_a_method_line_still_computes_the_constant(tmp_path):
    field = _answered(sf.control_for_the_field(define.THERMODYNAMICS_FIELD)) + "method=OCCUPIER\n"
    sent = sf.control_as_submitted("thermodynamics", field)
    assert _control_keys_of(sf.control_for_the_field(define.THERMODYNAMICS_TEMPLATE)) \
        <= _control_keys_of(sent)
    config = _merged(tmp_path, sent)
    assert str(config["stability_constant"]).lower() == "yes"
    assert str(config["method"]).lower() == "occupier"      # the person's line wins


def test_the_thermodynamics_entry_always_computes_the_constant(tmp_path):
    """Like the GOAT entry's rewrite: a full CONTROL that says no is sent with yes."""
    for key in ("thermodynamics", "stability_constant"):
        full = set_control_value(_answered(sf.control_for_the_field(define.TEMPLATE)), "method",
                                 "classic")
        full = set_control_value(full, key, "no")
        sent = sf.control_as_submitted("thermodynamics", full)
        assert str(_merged(tmp_path, sent)["stability_constant"]).lower() == "yes", key


def test_the_fukui_field_with_a_method_line_is_completed():
    field = _answered(sf.control_for_the_field(define.FUKUI_FIELD)) + "method=classic\n"
    sent = sf.control_as_submitted("fukui", field)
    assert _control_keys_of(sf.control_for_the_field(define.FUKUI_TEMPLATE)) <= _control_keys_of(sent)
    for line in ("ri_jkx=RIJCOSX", "relativity=ZORA", "aux_jk=def2/J", "metal_basisset=def2-TZVP",
                 "method=classic"):
        assert re.search(rf"(?m)^{re.escape(line)}$", sent), line


def test_a_short_field_with_a_key_of_its_own_is_still_completed():
    field = _answered(sf.control_for_the_field(define.GOAT_ONLY_FIELD))
    sent = sf.completed_for_the_run("goat", field + "method=classic\nsome_key_of_mine=1\n")
    assert _control_keys_of(sf.control_for_the_field(define.GOAT_ONLY_TEMPLATE)) \
        <= _control_keys_of(sent)
    assert sent.rstrip().endswith("some_key_of_mine=1")


@pytest.mark.parametrize("calc", SHORT)
def test_a_control_of_its_own_still_passes_unchanged(calc):
    old = getattr(define, "OLD_TEMPLATE", None)
    for text in filter(None, (define.NEW_TEMPLATE, define.TEMPLATE, old,
                              sf.job_templates()[calc])):
        shown = sf.control_for_the_field(text)
        if calc == "thermodynamics":
            shown = set_control_value(shown, "thermodynamics", "yes")
        sent = sf.completed_for_the_run(calc, shown)
        if calc in sf.RUNS_THAT_READ_NO_TEMPLATE_DEFAULTS:   # no line moves, missing keys come in
            assert sent.startswith(shown.rstrip("\n"))
        else:
            assert sent == shown


# ---------------------------------------------------------------------------
# 3. A site's own only_GOAT.txt
# ---------------------------------------------------------------------------

SITE = ("charge=[CHARGE]\nsolvent=[SOLVENT]\nsmiles_converter=QUICK\nxTB_method=XTBFF\n"
        "implicit_solvation_model=SMD\nglobal_optimizer=GOAT\nmethod=classic\n")


def test_a_sites_only_goat_keeps_what_the_field_does_not_set():
    field = _answered(sf.control_for_the_field(define.GOAT_ONLY_FIELD))
    sent = sf.control_as_submitted("goat", field, lambda: SITE)
    for line in ("smiles_converter=QUICK", "xTB_method=XTBFF", "implicit_solvation_model=SMD",
                 "charge=0", "solvent=water"):
        assert re.search(rf"(?m)^{line}$", sent), line


def test_a_sites_only_goat_takes_what_the_person_set():
    field = _answered(sf.control_for_the_field(define.GOAT_ONLY_FIELD))
    for key, value in (("smiles_converter", "MANTA"), ("implicit_solvation_model", "CPCMX"),
                       ("global_opt_method", "XTB1")):
        field = set_control_value(field, key, value)
    sent = sf.control_as_submitted("goat", field + "xTB_method=XTB1\n", lambda: SITE)
    for line in ("smiles_converter=MANTA", "implicit_solvation_model=CPCMX",
                 "global_opt_method=XTB1", "xTB_method=XTB1"):
        assert re.search(rf"(?m)^{line}$", sent), line


# ---------------------------------------------------------------------------
# 4. The agent judges the CONTROL SUBMIT sends
# ---------------------------------------------------------------------------

@pytest.fixture()
def on_a_cluster(monkeypatch):
    from delfin.agent import calc_policy as C
    monkeypatch.setattr(C, "host_kind", lambda env=None: "login_node")
    monkeypatch.setattr(C, "partition_limits", lambda name: {
        "PartitionName": "cpu", "MaxTime": "3-00:00:00", "MaxCPUsPerNode": "64"})
    monkeypatch.setattr(C, "queued_jobs", lambda: 0)


@pytest.mark.parametrize("calc", ("goat", "fukui", "thermodynamics"))
def test_the_agents_submit_judges_the_control_submit_sends(tab, on_a_cluster, calc):
    from delfin.dashboard.tab_agent import _submit_tab_verdict
    refs, ctx = tab
    refs["calculation_widget"].value = calc
    refs["control_widget"].value = _answered(refs["control_widget"].value)
    refs["coords_widget"].value = WATER_XYZ
    verdict = _submit_tab_verdict(refs)
    assert verdict is not None and verdict.admit, verdict and verdict.reason


@pytest.mark.parametrize("calc", ("goat", "thermodynamics"))
def test_the_agents_control_validate_checks_the_control_submit_sends(tab, calc):
    from delfin.dashboard import tab_agent
    refs, ctx = tab
    refs["calculation_widget"].value = calc
    refs["control_widget"].value = _answered(refs["control_widget"].value)
    refs["coords_widget"].value = WATER_XYZ
    report = tab_agent._submit_tab_control_report(refs)
    assert report.startswith("CONTROL.txt looks valid."), report


# ---------------------------------------------------------------------------
# 6. The check line
# ---------------------------------------------------------------------------

def test_the_check_line_shows_the_hints_validate_showed(tab):
    refs, ctx = tab
    field = _answered(refs["control_widget"].value)
    field = set_control_value(set_control_value(field, "method", "OCCUPIER"), "ESD_modul", "yes")
    refs["coords_widget"].value = WATER_XYZ
    refs["control_widget"].value = field
    line = refs["control_check"].value
    assert "ESD is only supported with method=classic" in line, line


def test_the_check_line_says_when_the_check_fails(tab, monkeypatch):
    from delfin.dashboard import tab_submit
    refs, ctx = tab
    refs["coords_widget"].value = WATER_XYZ
    refs["control_widget"].value = set_control_value(
        _answered(refs["control_widget"].value), "method", "classic")
    assert "✓" in refs["control_check"].value

    def broken(*_args, **_kwargs):
        raise RuntimeError("the validator broke")
    monkeypatch.setattr(tab_submit, "validate_control_text", broken)
    refs["control_widget"].value = refs["control_widget"].value + "\nmaxiter=200\n"
    line = refs["control_check"].value
    assert "✓" not in line and "✗" in line and "the validator broke" in line, line


# ---------------------------------------------------------------------------
# Second review: what a CONTROL of its own still gets, and what it never gets
# ---------------------------------------------------------------------------

#: The keys NEW_TEMPLATE's head added (the funnel behind a SMILES build), which
#: an older CONTROL does not carry and read_control_file does not fill in
#: (its missing-key defaults are OLD_TEMPLATE's).
NEW_HEAD_ONLY = (sf._keys_named_in(define.NEW_TEMPLATE)
                 - sf._keys_named_in(define.OLD_TEMPLATE))

#: An older person's own CONTROL, short: 20 keys, no PRESET, SELECTION or GUPPY.
COMPACT_OLD_CONTROL = (
    "charge=0\nmultiplicity_global_opt=1\nsolvent=water\nimplicit_solvation_model=CPCM\n"
    "smiles_converter=MANTA\nmethod=OCCUPIER\nfunctional=B3LYP\nmain_basisset=def2-TZVP\n"
    "disp_corr=D3BJ\nri_jkx=RIJCOSX\nrelativity=ZORA\ngeom_opt=OPT\nfreq_type=FREQ\n"
    "initial_guess=PModel\nmaxiter=200\ncalc_initial=yes\noxidation_steps=1\nreduction_steps=\n"
    "ESD_modul=no\nthermodynamics=no\n")


def test_a_heavily_written_fukui_field_still_gets_what_cli_fukui_reads():
    """cli_fukui reads the CONTROL without template defaults: a Fukui field
    with a dozen lines of its own -- a CONTROL of its own by the rule --
    still gets every key its run reads, and no line of the person's moves."""
    field = _answered(sf.control_for_the_field(define.FUKUI_FIELD))
    typed = field + "\n".join((
        "method=none", "aux_jk=def2/J", "main_basisset_rel=ZORA-def2-TZVP", "metal_basisset=def2-TZVP",
        "metal_basisset_rel=SARC-ZORA-TZVP", "geom_opt=OPT", "freq_type=FREQ", "initial_guess=PModel",
        "temperature=298.15", "maxiter=200", "multiplicity_0=1", "print_MOs=no",
        "qmmm_option=QM/PBEH-3c")) + "\n"
    assert sf.is_a_control_of_its_own("fukui", typed)
    sent = sf.control_as_submitted("fukui", typed)
    assert sent.startswith(typed.rstrip("\n")), "a line of the person's moved"
    for line in ("ri_jkx=RIJCOSX", "relativity=ZORA", "aux_jk_rel=SARC/J"):
        assert re.search(rf"(?m)^{re.escape(line)}$", sent), line


def test_every_control_of_its_own_in_fukui_gets_the_keys_cli_fukui_reads():
    template = _control_keys_of(sf.control_for_the_field(define.FUKUI_TEMPLATE)) - NEW_HEAD_ONLY
    for text in filter(None, (define.NEW_TEMPLATE, define.OLD_TEMPLATE, define.HYPERPOL_XTB_TEMPLATE)):
        shown = sf.control_for_the_field(text)
        sent = sf.completed_for_the_run("fukui", shown)
        assert sent.startswith(shown.rstrip("\n"))
        assert template <= _control_keys_of(sent), template - _control_keys_of(sent)


@pytest.mark.parametrize("calc", SHORT)
def test_an_older_control_does_not_get_the_new_heads_funnel(calc):
    sent = sf.control_as_submitted(calc, COMPACT_OLD_CONTROL)
    assert not (_control_keys_of(sent) & NEW_HEAD_ONLY), sorted(_control_keys_of(sent) & NEW_HEAD_ONLY)
    assert "smiles_converter=MANTA" in sent
    assert calc == "goat" or "method=OCCUPIER" in sent       # GOAT rewrites the method


@pytest.mark.parametrize("calc", ("hyperpol_xtb", "tadf_xtb"))
def test_the_xtb_entries_always_run_their_screen(calc, tmp_path):
    """As the thermodynamics entry: a CONTROL of its own that says no still
    runs the entry's screen, not a plain workflow."""
    switch = {"hyperpol_xtb": "hyperpol_xTB", "tadf_xtb": "tadf_xTB"}[calc]
    full = set_control_value(_answered(sf.control_for_the_field(define.TEMPLATE)), "method", "classic")
    full = set_control_value(full, switch, "no")
    assert sf.is_a_control_of_its_own(calc, full)
    sent = sf.control_as_submitted(calc, full)
    assert str(_merged(tmp_path, sent)[switch]).lower() == "yes"


def test_thermodynamics_refuses_method_none_where_it_needs_initial_out(tab):
    refs, ctx = tab
    refs["calculation_widget"].value = "thermodynamics"
    field = _answered(refs["control_widget"].value) + "method=none\n"
    assert sf.entry_problems("thermodynamics", sf.control_as_submitted("thermodynamics", field))
    refs["coords_widget"].value = WATER_XYZ
    refs["control_widget"].value = field
    assert "✗" in refs["control_check"].value and "method=none" in refs["control_check"].value
    refs["job_name_widget"].value = "t"
    refs["handle_submit"](object())
    assert ctx.sent_jobs == []
    # A reaction that does not name {input} needs no initial.out.
    reaction = set_control_value(set_control_value(field, "thermodynamics_mode", "reaction"),
                                 "thermodynamics_reaction", "1*{N}>>>1*{N}")
    assert sf.entry_problems("thermodynamics", sf.control_as_submitted("thermodynamics", reaction)) == []


def test_the_check_line_says_why_step2_and_the_builder_line_differ(tab):
    refs, ctx = tab
    refs["build_method"].value = "UFF"
    refs["calculation_widget"].value = "goat"
    refs["coords_widget"].value = WATER_XYZ
    line = refs["control_check"].value
    assert "UFF" in line and "smiles_converter=AUTO" in line, line
