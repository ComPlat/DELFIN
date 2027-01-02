"""The Submit tab in four steps: molecule, 3D structure, CONTROL.txt, run.

* ① the job name is suggested from the molecule (its formula, a free folder
  name) and a name of the user's own is never overwritten; the input switch
  offers SMILES, Draw and Batch, and Batch puts the list where the box was.
* ② one method and one BUILD button press the editor's own button for it;
  only MANTA's settings show, and only for MANTA; on a login node the
  metal-complex constructors offer to build in the job instead.
* ③ the calculation (DELFIN workflow -- the default --, global optimisation
  only, Fukui, ...) comes first; the CONTROL stands whole for every one of
  them, with one check under it: the validator's verdict and what the
  calculation takes from the CONTROL, each thing said once. The field
  starts without input_file, NAME, SMILES, PAL and maxcore -- the tab fills
  those -- and an older CONTROL that names PAL or maxcore still works.
* ④ the resources stand above VALIDATE and SUBMIT; SUBMIT checks the CONTROL
  itself, and writes the form's PAL and maxcore into the job's CONTROL.
  A submit nobody pressed in the tab (the agent's /submit, which judged the
  CONTROL text alone) never asks for more than that text implies.
"""

from __future__ import annotations

import types

import pytest

from delfin.config import set_control_value, validate_control_text
from delfin.dashboard import submit_form as sf
from delfin.define import OLD_TEMPLATE, TEMPLATE

WATER_XYZ = "3\nwater\nO 0.000 0.000 0.000\nH 0.000 0.757 0.587\nH 0.000 -0.757 0.587\n"


def _ready_control(text):
    for key, value in (("charge", "0"), ("solvent", "water"), ("method", "classic")):
        text = set_control_value(text, key, value)
    return text


# ---------------------------------------------------------------------------
# submit_form: no widget
# ---------------------------------------------------------------------------

def test_the_field_leaves_out_exactly_the_keys_the_tab_fills():
    field = sf.control_for_the_field(TEMPLATE)
    for key in sf.KEYS_THE_TAB_FILLS:
        assert not any(line.split("=", 1)[0].strip() == key
                       for line in field.splitlines() if "=" in line), key
    kept = [line for line in TEMPLATE.splitlines()
            if not any(line.startswith(f"{key}=") for key in sf.KEYS_THE_TAB_FILLS)]
    assert field.splitlines() == kept
    # Still a whole CONTROL: the template's defaults stand behind what is left out.
    assert validate_control_text(_ready_control(field), converts_smiles=False) == []


def test_resources_are_read_written_and_checked():
    assert sf.resources_in_control("PAL=24\nmaxcore=3000\n") == (24, 3000)
    assert sf.resources_in_control("charge=0\n") == (None, None)
    assert sf.resources_a_reader_of_the_control_sees("charge=0\n") == (48, 4500)
    text = sf.with_resources("charge=0\nPAL=8\n", 16, 2000)
    assert "PAL=16" in text and "maxcore=2000" in text and "PAL=8" not in text
    assert sf.resource_problems(0, 100) and sf.resource_problems(4, "x")
    assert sf.resource_problems(4, 100) == []
    assert sf.asks_for_more_than_was_checked("charge=0\n", 96, 4500)
    assert sf.asks_for_more_than_was_checked("PAL=8\n", 12, 100)
    assert not sf.asks_for_more_than_was_checked("charge=0\n", 24, 2000)


def test_only_the_global_optimisation_from_the_field_or_a_site_template():
    field = _ready_control(sf.control_for_the_field(TEMPLATE))
    field = set_control_value(field, "oxidation_steps", "1,2")
    goat = sf.only_global_optimisation(field)
    for line in ("global_optimizer=GOAT", "calc_initial=no", "method=classic",
                 "oxidation_steps=\n"):
        assert line in goat, line
    crest = sf.only_global_optimisation(set_control_value(field, "global_optimizer", "CREST"))
    assert "global_optimizer=CREST" in crest
    site = "charge=[CHARGE]\nsolvent=[SOLVENT]\nXTB_GOAT=yes\nIMAG_scope=initial\n"
    carried = sf.only_global_optimisation(
        set_control_value(field, "global_opt_method", "mlip:uma"), site)
    assert "charge=0" in carried and "solvent=water" in carried
    assert "global_opt_method=mlip:uma" in carried and "IMAG_scope=initial" in carried
    # A choice list in the field is no value to carry.
    assert "smiles_converter=[" not in carried


def test_the_job_name_is_the_formula_in_a_free_folder():
    assert sf.formula_of("", "xyz", "O 0 0 0\nH 0 0 1\nH 0 1 0") == "H2O"
    assert sf.formula_of("CCO", "smiles", "CCO") == "C2H6O"
    taken = {"C2H6O", "C2H6O_2"}
    assert sf.suggest_job_name("C2H6O", taken=taken.__contains__) == "C2H6O_3"
    assert sf.suggest_job_name("", taken=taken.__contains__) == ""


def test_every_build_method_names_a_button_and_a_converter():
    values = [value for _l, value, _b, _c in sf.BUILD_METHODS]
    assert values[0] == "AUTO" and len(set(values)) == len(values)
    # Convert and Convert + UFF are previews only (31.12.2026): no job converter
    assert sf.converter_for("CONVERT") is None and sf.converter_for("UFF") is None
    assert sf.offers_the_cluster("MANTA", True) and not sf.offers_the_cluster("MANTA", False)
    assert not sf.offers_the_cluster("QUICK", True)


# ---------------------------------------------------------------------------
# The tab
# ---------------------------------------------------------------------------

class _Backend:
    def __init__(self):
        self.calls = []

    def submit_delfin(self, **kw):
        self.calls.append(kw)
        return types.SimpleNamespace(returncode=0, stdout="Submitted batch job 4242",
                                     stderr="")


@pytest.fixture()
def tab(tmp_path, monkeypatch):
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
    ctx.backend = _Backend()
    _widget, refs = tab_submit.create_tab(ctx)
    return refs, ctx


def _out(refs, capsys):
    """What the run's output says: captured by the widget under a kernel,
    printed straight through without one."""
    captured = "".join(str(o.get("text", "")) for o in refs["output_area"].outputs)
    return captured + capsys.readouterr().out


def test_the_field_starts_without_the_keys_the_tab_fills(tab):
    refs, _ctx = tab
    text = refs["control_widget"].value
    assert "charge=" in text and "functional=" in text
    for key in sf.KEYS_THE_TAB_FILLS:
        assert f"\n{key}=" not in "\n" + text, key


def test_one_method_one_button_and_only_its_settings(tab):
    refs, _ctx = tab
    pressed = []
    refs["manta_button"].on_click(lambda _b: pressed.append("MANTA"))
    refs["convert_smiles_quick_button"].on_click(lambda _b: pressed.append("QUICK"))
    refs["auto_button"].on_click(lambda _b: pressed.append("AUTO"))
    assert refs["build_method"].value == "AUTO"
    refs["build_button"].click()
    refs["build_method"].value = "MANTA"
    refs["build_button"].click()
    assert pressed == ["AUTO", "MANTA"]


def test_building_in_the_job_is_step2_and_start_smiles(tab, monkeypatch):
    # No "Build it in the job" button (user, 24.12.2026: fewer buttons):
    # choosing the method in step ② already writes its converter, and
    # Compute = Start SMILES sends the SMILES for the job to build. On a
    # login node the heavy methods say so in a hint, without a button.
    refs, _ctx = tab
    from delfin import hpc_guard
    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: True)
    refs["build_method"].value = "RXEMBED"
    assert refs["cluster_row"].layout.display == ""
    assert "Start SMILES" in refs["cluster_row"].children[0].value
    assert "smiles_converter=RXEMBED" in refs["control_widget"].value
    refs["build_method"].value = "QUICK"
    assert refs["cluster_row"].layout.display == "none"


def test_no_validate_and_no_build_in_job_button(tab):
    # The line under the CONTROL checks live and SUBMIT validates anyway;
    # step ② writes the builder. Neither button is left, nor a way to reach
    # it through the tab's references.
    import ipywidgets as widgets

    from delfin.dashboard import tab_submit
    refs, ctx = tab
    for name in ("handle_validate_control", "build_in_job_button", "validate_button"):
        assert name not in refs, name
    widget, _refs = tab_submit.create_tab(ctx)
    seen, todo = [], [widget]
    while todo:
        node = todo.pop()
        if isinstance(node, widgets.Button):
            seen.append(node.description)
        todo.extend(getattr(node, "children", ()) or ())
    assert "SUBMIT JOB" in seen
    assert "VALIDATE CONTROL" not in seen and "Build it in the job" not in seen


def test_the_check_line_shows_every_error_and_no_dead_reference():
    from delfin.dashboard import submit_steps
    errors = ["Placeholder [CHARGE] must be replaced", "Placeholder [SOLVENT] must be replaced",
              "Placeholder [METHOD] must be set"]
    line = submit_steps.control_check_html("delfin", "", errors)
    for error in errors:
        assert error.split()[1] in line
    assert "VALIDATE" not in line and "more" not in line


def test_batch_is_the_third_way_in(tab):
    refs, _ctx = tab
    mode = refs["submit_input_mode"]
    assert [value for _l, value in mode.options] == ["text", "draw", "batch"]
    mode.value = "batch"
    assert refs["batch_panel"].layout.display == ""
    assert refs["coords_widget"].layout.display == "none"
    assert refs["structure_step"].layout.display == "none"
    mode.value = "text"
    assert refs["batch_panel"].layout.display == "none"
    assert refs["coords_widget"].layout.display == ""
    # A list filled from elsewhere (the agent's /batch) is shown where it is used.
    refs["smiles_batch_widget"].value = "w1;O\n"
    assert mode.value == "batch"


def test_each_calculation_brings_its_resources(tab):
    refs, _ctx = tab
    calc = refs["calculation_widget"]
    assert (refs["pal_widget"].value, refs["maxcore_widget"].value) == (48, 4500)
    calc.value = "goat"
    assert (refs["pal_widget"].value, refs["maxcore_widget"].value) == (12, 600)
    assert refs["job_type_widget"].value == "24h"
    calc.value = "fukui"
    assert (refs["pal_widget"].value, refs["maxcore_widget"].value) == (4, 3000)
    assert refs["job_type_widget"].value == "Custom"
    assert refs["fukui_skip_cubes"].layout.display == ""
    calc.value = "delfin"
    assert refs["fukui_skip_cubes"].layout.display == "none"


def test_an_older_control_with_pal_still_sets_the_run(tab):
    refs, _ctx = tab
    refs["control_widget"].value = refs["control_widget"].value + "\nPAL=24\nmaxcore=3000\n"
    assert (refs["pal_widget"].value, refs["maxcore_widget"].value) == (24, 3000)


def test_the_job_name_is_suggested_and_a_typed_one_stays(tab):
    refs, ctx = tab
    refs["coords_widget"].value = WATER_XYZ
    assert refs["job_name_widget"].value == "H2O"
    (ctx.calc_dir / "H2O").mkdir()
    refs["coords_widget"].value = WATER_XYZ + "\n"
    assert refs["job_name_widget"].value == "H2O_2"
    refs["job_name_widget"].value = "my_water"
    refs["coords_widget"].value = WATER_XYZ
    assert refs["job_name_widget"].value == "my_water"


def test_submit_waits_for_an_input(tab):
    refs, _ctx = tab
    assert refs["submit_button"].disabled
    refs["coords_widget"].value = WATER_XYZ
    assert not refs["submit_button"].disabled


def test_submit_checks_the_control_and_writes_the_forms_resources(tab, capsys):
    refs, ctx = tab
    refs["coords_widget"].value = WATER_XYZ
    refs["handle_submit"](object())                 # pressed, CONTROL not ready
    assert "CONTROL.txt validation failed" in _out(refs, capsys)
    assert ctx.backend.calls == []
    refs["control_widget"].value = _ready_control(refs["control_widget"].value)
    refs["pal_widget"].value = 16
    refs["maxcore_widget"].value = 2000
    refs["job_name_widget"].value = "w"
    refs["handle_submit"](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    call = ctx.backend.calls[0]
    assert (call["pal"], call["maxcore"]) == (16, 2000)
    written = (ctx.calc_dir / "w" / "CONTROL.txt").read_text()
    assert "PAL=16" in written and "maxcore=2000" in written


def _converter_lines(text):
    return [line for line in text.splitlines() if line.startswith("smiles_converter=")]


# ---------------------------------------------------------------------------
# One truth for the builder: the CONTROL's smiles_converter line (user,
# 24.12.2026: "what if step ② is skipped and one goes straight to the
# CONTROL -- then it has to be defined there"). Step ② and the line follow
# each other; the job builds with the line.
# ---------------------------------------------------------------------------

def _sent_control_of(refs, ctx, capsys, name, box=None, field=None):
    """SUBMIT with *box* in the input (and *field* in the CONTROL); the
    first job's CONTROL as written."""
    refs["control_widget"].value = _ready_control(field or refs["control_widget"].value)
    if box is not None:
        refs["coords_widget"].value = box
    refs["job_name_widget"].value = name
    refs["handle_submit"](object())
    assert ctx.backend.calls, _out(refs, capsys)
    folder = next(p for p in sorted(ctx.calc_dir.iterdir()) if p.name.startswith(name))
    return (folder / "CONTROL.txt").read_text()


def test_the_untouched_field_is_not_rewritten_on_show(tab):
    refs, ctx = tab
    assert refs["control_widget"].value == sf.control_for_the_field(ctx.default_control)
    assert refs["build_method"].value == "AUTO"


def test_step2_writes_the_builder_line_of_the_field(tab):
    refs, _ctx = tab
    control = refs["control_widget"]
    refs["build_method"].value = "MANTA"
    assert _converter_lines(control.value) == ["smiles_converter=MANTA"]
    refs["build_method"].value = "QUICK"
    assert _converter_lines(control.value) == ["smiles_converter=QUICK"]
    refs["build_method"].value = "UFF"                     # a preview: no write
    assert _converter_lines(control.value) == ["smiles_converter=QUICK"]
    refs["build_method"].value = "CONVERT"                 # a preview: no write
    assert _converter_lines(control.value) == ["smiles_converter=QUICK"]


def test_the_builder_line_of_the_field_moves_step2(tab):
    refs, _ctx = tab
    control, method = refs["control_widget"], refs["build_method"]
    control.value = set_control_value(control.value, "smiles_converter", "RXEMBED")
    assert method.value == "RXEMBED"
    control.value = set_control_value(control.value, "smiles_converter", "QUICK")
    assert method.value == "QUICK"
    # NORMAL has no step-② builder since Convert is a preview: step ② stays
    control.value = set_control_value(control.value, "smiles_converter", "NORMAL")
    assert method.value == "QUICK"
    control.value = set_control_value(control.value, "smiles_converter", "GUPPY")
    assert method.value == "MANTA"
    assert _converter_lines(control.value) == ["smiles_converter=GUPPY"]  # not rewritten
    method.value = "UFF"
    control.value = set_control_value(control.value, "charge", "1")  # another line
    assert method.value == "UFF"                           # the builder line did not move


def test_step2_skipped_the_job_builds_with_the_fields_line(tab, capsys):
    refs, ctx = tab
    field = set_control_value(refs["control_widget"].value, "smiles_converter", "MANTA")
    written = _sent_control_of(refs, ctx, capsys, "m", "CCO", field)
    assert _converter_lines(written) == ["smiles_converter=MANTA"]


def test_a_placeholder_builder_takes_step2s_in_sight(tab, capsys, monkeypatch):
    # Submitting a typed SMILES over the template's choice list used to fail
    # validation; the tab writes step ②'s builder into the field first, where
    # the person sees it.
    from delfin.dashboard import tab_submit
    monkeypatch.setattr(tab_submit.threading, "Timer", _timer_that_fires_now)
    refs, ctx = tab
    control = refs["control_widget"]
    assert _converter_lines(control.value)[0].startswith("smiles_converter=[")
    refs["coords_widget"].value = "CCO"
    control.value = _ready_control(control.value)
    # Before SUBMIT, the line under the CONTROL says which builder goes in.
    assert "AUTO" in refs["control_check"].value and "SUBMIT" in refs["control_check"].value
    refs["keep_input_checkbox"].value = True              # the field stays to be seen
    written = _sent_control_of(refs, ctx, capsys, "p", "CCO")
    assert _converter_lines(written) == ["smiles_converter=AUTO"]
    assert _converter_lines(control.value) == ["smiles_converter=AUTO"]


def test_a_batch_builds_with_the_fields_line_too(tab, capsys):
    refs, ctx = tab
    field = set_control_value(refs["control_widget"].value, "smiles_converter", "RXEMBED")
    refs["submit_input_mode"].value = "batch"
    refs["smiles_batch_widget"].value = "b1;CCO\n"
    written = _sent_control_of(refs, ctx, capsys, "b1", field=field)
    assert _converter_lines(written) == ["smiles_converter=RXEMBED"]


def test_coordinates_keep_the_control_byte_for_byte(tab, capsys):
    # The job builds nothing from an XYZ: the choice list stays as it was.
    refs, ctx = tab
    field = refs["control_widget"].value
    written = _sent_control_of(refs, ctx, capsys, "x", WATER_XYZ)
    assert _converter_lines(written) == _converter_lines(field)
    assert _converter_lines(refs["control_widget"].value) == _converter_lines(field)


def test_global_optimisation_only_is_the_control_without_redox(tab, capsys):
    refs, ctx = tab
    refs["control_widget"].value = _ready_control(refs["control_widget"].value)
    refs["coords_widget"].value = WATER_XYZ
    refs["job_name_widget"].value = "g"
    refs["calculation_widget"].value = "goat"
    refs["handle_submit"](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    written = (ctx.calc_dir / "g" / "CONTROL.txt").read_text()
    assert "global_optimizer=GOAT" in written and "calc_initial=no" in written
    assert "PAL=12" in written and "maxcore=600" in written


def _timer_that_fires_now(_delay, function):
    """threading.Timer for the CONTROL line: the check runs on start()."""
    return types.SimpleNamespace(start=function, cancel=lambda: None, daemon=False)


def test_the_line_under_the_control_checks_what_validate_checks(tab, capsys, monkeypatch):
    # The global optimisation shows its short field; the method and the
    # module lines are completed at submit (submit_form.control_as_submitted),
    # and VALIDATE checks what is sent: it passes once charge and solvent are
    # answered -- and so must the line.
    from delfin.dashboard import tab_submit
    monkeypatch.setattr(tab_submit.threading, "Timer", _timer_that_fires_now)
    refs, _ctx = tab
    refs["coords_widget"].value = WATER_XYZ
    refs["calculation_widget"].value = "goat"
    field = refs["control_widget"].value
    assert "global_optimizer=" in field
    assert "method=" not in field.replace("global_opt_method=", "")
    assert "calc_initial=" not in field
    for key, value in (("charge", "0"), ("solvent", "water")):
        field = set_control_value(field, key, value)
    refs["control_widget"].value = field
    assert "✓ CONTROL looks valid" in refs["control_check"].value, refs["control_check"].value
    # Back on the workflow from an untouched GOAT template: the field shows
    # the workflow's template again, whose method=[classic|manually|OCCUPIER]
    # is still to be answered -- the line says so.
    refs["control_widget"].value = sf.control_for_the_field(sf.calculation_templates()["goat"])
    refs["calculation_widget"].value = "delfin"
    assert refs["control_widget"].value == sf.control_for_the_field(_ctx.default_control)
    assert "✗" in refs["control_check"].value and "METHOD" in refs["control_check"].value.upper()


def test_back_on_the_workflow_the_field_shows_the_big_template_again(tab):
    """delfin -> goat -> delfin: a GOAT-only CONTROL left in the field would
    send the workflow as a bare global optimisation (calc_initial=no)."""
    refs, ctx = tab
    big = sf.control_for_the_field(ctx.default_control)
    assert refs["control_widget"].value == big
    refs["calculation_widget"].value = "goat"
    assert refs["control_widget"].value == sf.control_for_the_field(
        sf.calculation_templates()["goat"])
    refs["calculation_widget"].value = "delfin"
    assert refs["control_widget"].value == big


def test_an_untouched_small_template_gives_way_to_the_next_one(tab):
    refs, _ctx = tab
    templates = sf.calculation_templates()
    for kind in ("goat", "fukui", "hyperpol_xtb", "tadf_xtb", "co2", "goat"):
        refs["calculation_widget"].value = kind
        assert refs["control_widget"].value == sf.control_for_the_field(templates[kind]), kind


def test_a_changed_control_stays_through_every_switch(tab):
    refs, _ctx = tab
    refs["calculation_widget"].value = "goat"
    typed = set_control_value(refs["control_widget"].value, "charge", "-1")
    refs["control_widget"].value = typed
    for kind in ("fukui", "hyperpol_xtb", "tadf_xtb", "co2", "delfin", "goat"):
        refs["calculation_widget"].value = kind
        assert refs["control_widget"].value == typed, kind


def test_global_optimisation_only_switches_the_other_modules_off(tab, capsys):
    refs, ctx = tab
    field = _ready_control(refs["control_widget"].value)
    for key, value in (("co2_coordination", "on"), ("co2_species_delta", "1"),
                       ("ESD_modul", "yes"), ("calc_prop_of_interest", "yes"),
                       ("hyperpol_xTB", "yes"), ("tadf_xTB", "yes"),
                       ("thermodynamics", "yes")):
        field = set_control_value(field, key, value)
    refs["control_widget"].value = field
    refs["coords_widget"].value = WATER_XYZ
    refs["job_name_widget"].value = "only"
    refs["calculation_widget"].value = "goat"
    refs["handle_submit"](object())
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)
    assert ctx.backend.calls[0]["mode"] == "delfin"
    written = (ctx.calc_dir / "only" / "CONTROL.txt").read_text()
    for line in ("co2_coordination=off", "ESD_modul=no", "calc_prop_of_interest=no",
                 "hyperpol_xTB=no", "tadf_xTB=no", "thermodynamics=no",
                 "global_optimizer=GOAT"):
        assert f"\n{line}\n" in written, line


def test_a_submit_nobody_pressed_never_asks_for_more_than_was_checked(tab, capsys):
    refs, ctx = tab
    refs["control_widget"].value = _ready_control(refs["control_widget"].value)
    refs["coords_widget"].value = WATER_XYZ
    refs["job_name_widget"].value = "a"
    refs["pal_widget"].value = 96                   # the CONTROL text implies 48
    refs["handle_submit"](None)
    assert "Not submitted" in _out(refs, capsys) and ctx.backend.calls == []
    refs["pal_widget"].value = 8                    # less than was judged: fine
    refs["handle_submit"](None)
    assert len(ctx.backend.calls) == 1, _out(refs, capsys)


def test_goat_and_fukui_say_what_they_take_from_the_control():
    text = ("charge=0\nsolvent=[SOLVENT]\nimplicit_solvation_model=CPCM\n"
            "functional=PBE0\nmain_basisset=\n")
    goat = {word: (value, state) for word, value, state in sf.settings_from_control("goat", text)}
    assert goat["charge"] == ("0", "set")
    assert goat["solvent"] == ("[SOLVENT]", "open")       # a choice still to be made
    assert goat["multiplicity"] == ("", "default")         # empty: the run's own
    fukui = {word: (value, state) for word, value, state in sf.settings_from_control("fukui", text)}
    assert fukui["functional"] == ("PBE0", "set")
    assert fukui["basis"] == ("", "open")                  # needed, and empty
    assert sf.settings_from_control("delfin", text) == []  # the workflow reads all of it


def test_a_value_never_reaches_over_a_line_end():
    # The old head (OLD_TEMPLATE) has an empty multiplicity_global_opt= right above
    # a line of dashes; the value of the empty key is empty, not the dashes
    # (user, 24.12.2026: "multiplicity ------").
    assert "multiplicity_global_opt=\n---" in OLD_TEMPLATE
    assert sf._value_of(OLD_TEMPLATE, "multiplicity_global_opt") == ""
    goat = {word: (value, state)
            for word, value, state in sf.settings_from_control("goat", OLD_TEMPLATE)}
    assert goat["multiplicity"] == ("", "default")
    # ...and a site's own only_GOAT.txt never gets the dashes carried in.
    site = "charge=0\nmultiplicity_global_opt=\nglobal_optimizer=GOAT\n"
    assert "multiplicity_global_opt=---" not in sf.only_global_optimisation(OLD_TEMPLATE, site)


def test_any_empty_key_is_empty_whatever_line_follows():
    # Not only a row of dashes: every "key=" without a value read the next
    # line, a normal key=value line included, because \s matches the line end.
    for after in ("solvent=water", "------", "8"):
        text = f"charge=\n{after}\nPAL=\n{after}\nmaxcore=\n{after}\n"
        assert sf._value_of(text, "charge") == "", after
        assert sf.resources_a_reader_of_the_control_sees(text) == \
            sf.resources_a_reader_of_the_control_sees(""), after
        # an emptied charge is still filled from the SMILES
        assert sf._needs_smiles_charge(text, {}) is True, after
        from delfin.dashboard.input_processing import parse_resource_settings
        assert parse_resource_settings(text) == (None, None), after
    for good in ("charge=2\nsolvent=water\n", "  charge = 2 \nx=1\n"):
        assert sf._value_of(good, "charge") == "2"
        assert sf._needs_smiles_charge(good, {}) is False


def test_the_control_is_whole_for_every_calculation(tab):
    # User, 24.12.2026: "einfach immer wie das erste" -- the CONTROL text
    # stands open for every calculation, with no Edit CONTROL.txt button.
    from pathlib import Path

    from delfin.dashboard import submit_steps, tab_submit
    refs, _ctx = tab
    calc, control = refs["calculation_widget"], refs["control_widget"]
    assert "control_fold" not in refs
    for _label, value in sf.CALCULATIONS:
        calc.value = value
        assert control.layout.display != "none", value
    for module in (submit_steps, tab_submit):
        source = Path(module.__file__).read_text(encoding="utf-8")
        assert "Edit CONTROL.txt" not in source and "class ControlFold" not in source


def test_one_check_under_the_control_says_each_thing_once():
    from delfin.dashboard.submit_steps import control_check_html
    text = ("charge=[CHARGE]\nsolvent=[SOLVENT]\nimplicit_solvation_model=CPCM\n"
            "multiplicity_global_opt=\n-----\nglobal_opt_method=XTB2\n")
    errors = ["Placeholder [CHARGE] must be replaced with the total charge"]
    shown = control_check_html("goat", text, errors)
    assert shown.count("[CHARGE]") == 1                    # the validator's, once
    assert "charge not set" not in shown                   # not again below it
    assert "solvation CPCM" in shown and "method XTB2" in shown
    assert "solvent not set" in shown                       # open, and only here
    assert "---" not in shown
    assert "font-size:12px" in shown and "✗" in shown
    assert "From CONTROL.txt" not in shown
    fine = control_check_html("goat", set_control_value(text, "charge", "0"), [])
    assert "✓ CONTROL looks valid" in fine and "charge 0" in fine
    # The workflow reads all of the CONTROL: the check line alone.
    assert control_check_html("delfin", text, []) == \
        "<span style='color:#2e7d32;font-size:12px'>✓ CONTROL looks valid</span>"


def test_the_check_line_names_what_goat_takes(tab, monkeypatch):
    from delfin.dashboard import tab_submit
    monkeypatch.setattr(tab_submit.threading, "Timer", _timer_that_fires_now)
    refs, _ctx = tab
    refs["coords_widget"].value = WATER_XYZ
    refs["calculation_widget"].value = "fukui"
    check = refs["control_check"].value
    assert "functional" in check and "From CONTROL.txt" not in check
    refs["control_widget"].value = set_control_value(
        refs["control_widget"].value, "functional", "PBE0")
    assert "functional PBE0" in refs["control_check"].value


def test_the_run_plan_names_the_builder_of_the_control(tab):
    # One truth: the sentence names the CONTROL's builder line, for a single
    # structure and a batch alike; with the line still a choice list, the
    # builder step ② shows (it goes into the line at SUBMIT); coordinates
    # are computed as they are.
    refs, _ctx = tab
    plan, compute = refs["plan_row"], refs["compute"]
    refs["coords_widget"].value = "CCO"                    # Shown frame, a SMILES
    assert "Builds with AUTO" in plan.sentence.value       # the choice list: step ②'s
    refs["control_widget"].value = set_control_value(
        refs["control_widget"].value, "smiles_converter", "RXEMBED")
    assert "Builds with RXEMBED" in plan.sentence.value
    compute.choose_option("smiles")
    refs["build_method"].value = "MANTA"                   # writes the line
    assert "Builds with MANTA" in plan.sentence.value
    refs["build_method"].value = "UFF"                     # no job converter: line stays
    assert "Builds with MANTA" in plan.sentence.value
    refs["submit_input_mode"].value = "batch"
    refs["smiles_batch_widget"].value = "b1;CCO\n"
    assert "Builds with MANTA" in plan.sentence.value
    refs["submit_input_mode"].value = "text"
    refs["smiles_batch_widget"].value = ""
    refs["coords_widget"].value = WATER_XYZ
    compute.choose_option("shown")
    assert "as it is" in plan.sentence.value


def test_the_viewer_tools_appear_with_a_structure(tab):
    refs, _ctx = tab
    coords = refs["coords_widget"]
    tools = (refs["submit_view_panel"], refs["xyz_copy_row"])
    assert all(t.layout.display == "none" for t in tools)  # empty box
    coords.value = "CCO"
    assert all(t.layout.display == "none" for t in tools)  # a SMILES: nothing to turn yet
    coords.value = WATER_XYZ
    assert all(t.layout.display == "" for t in tools)


# ---------------------------------------------------------------------------
# The user's test findings (df-submit-fix wave): the same three pins the
# wave carries in test_submit_tab_user_findings.py, held here against the
# four-step tab so a mutant cannot quietly undo them in this file's own
# fixture either.
# ---------------------------------------------------------------------------

def test_the_tab_has_no_resolver_line_and_no_tools_panel(tab):
    refs, _ctx = tab
    # The resolver line next to the Method dropdown is gone; AUTO stays
    # first and the default, BEST stands beside MANTA.
    assert "build_versions_label" not in refs
    assert refs["build_method"].value == "AUTO"
    assert [v for _l, v, _b, _c in sf.BUILD_METHODS][0] == "AUTO"
    assert "BEST" in [v for _l, v, _b, _c in sf.BUILD_METHODS]
    # The 'Tools: versions and updates' panel is not built here; Settings
    # hosts it (pinned in test_submit_tab_user_findings.py).
    assert "tool_updates_panel" not in refs


def test_the_tab_textareas_wrap_without_horizontal_overflow(tab):
    refs, _ctx = tab
    for name in ("smiles_batch_widget", "coords_widget", "control_widget"):
        layout = refs[name].layout
        assert layout.overflow == "hidden", f"{name} scrolls left/right"
        assert layout.width == "100%", f"{name} is not full-width"
        assert layout.min_width == "0px", f"{name} can grow wider than its column"
    # The CONTROL keeps its no-spellcheck class (user finding: unchanged).
    assert "delfin-nospell" in refs["control_widget"]._dom_classes
