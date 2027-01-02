"""The Run plan row: one plain sentence and a jump link, no switch.

The row exists ONLY for the DELFIN workflow entry of the Calculation
dropdown. It writes NOTHING into the CONTROL, ever: the builder is step ②'s,
the selection and GOAT are what the CONTROL holds (user, 24.12.2026: "as
few switches as possible"). The one sentence names the builder the job
really uses (step ② for a single structure's SMILES, the CONTROL's
smiles_converter for a batch line or a method without a job converter), the
selection and GOAT as the CONTROL holds them, step ③'s calculation and its
method.
"""
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

submit_plan = importlib.import_module("delfin.dashboard.submit_plan")

from delfin import define  # noqa: E402
from delfin.config import set_control_value  # noqa: E402
from delfin.define import OLD_TEMPLATE, TEMPLATE  # noqa: E402


def _without(text: str, key: str) -> str:
    """*text* without *key*'s line."""
    return "\n".join(line for line in text.splitlines()
                     if not line.lstrip().startswith(f"{key}="))


#: A CONTROL that chooses nothing: no PRESET/SELECTION, GOAT a choice list --
#: the old head's state, whatever NEW_TEMPLATE_READY says.
OLD_HEAD_LIKE = set_control_value(
    _without(_without(TEMPLATE, "PRESET"), "SELECTION"),
    "global_optimizer", "[none|GOAT|CREST]")


def test_module_exists():
    assert hasattr(submit_plan, "read_toggles")
    assert hasattr(submit_plan, "plan_sentence")


def test_the_row_has_no_writer_at_all():
    # User, 24.12.2026: Selection and GOAT switches were unnecessary. The
    # row reads the CONTROL for its sentence and writes nothing: no toggle
    # writer, no key list, no key setter.
    for name in ("apply_toggle", "PLAN_KEYS", "set_key", "row_control_text"):
        assert not hasattr(submit_plan, name), name


def test_read_toggles_on_a_control_that_chooses_nothing():
    toggles = submit_plan.read_toggles(OLD_HEAD_LIKE)
    assert toggles["selection"] == "custom"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_read_toggles_reads_what_the_control_holds():
    text = set_control_value(set_control_value(OLD_HEAD_LIKE, "PRESET", "THOROUGH"),
                             "SELECTION", "WEDDELL")
    assert submit_plan.read_toggles(text)["selection"] == "THOROUGH"
    assert submit_plan.read_toggles(
        set_control_value(OLD_HEAD_LIKE, "SELECTION", "NONE"))["selection"] == "off"
    assert submit_plan.read_toggles(
        set_control_value(OLD_HEAD_LIKE, "global_optimizer", "GOAT"))["goat"] == "on"
    assert submit_plan.read_toggles(
        set_control_value(OLD_HEAD_LIKE, "global_optimizer", "none"))["goat"] == "off"
    assert submit_plan.read_toggles(
        set_control_value(OLD_HEAD_LIKE, "global_optimizer", "CREST"))["goat"] == "custom"
    assert submit_plan.read_toggles(
        set_control_value(OLD_HEAD_LIKE, "SELECTION_TOP_K", "10"))["top_k"] == "10"


def test_read_toggles_on_the_old_template():
    toggles = submit_plan.read_toggles(OLD_TEMPLATE)
    # The head shipped before 23.12.2026 carries NO PRESET/SELECTION keys and
    # a placeholder for global_optimizer and smiles_converter: nothing is
    # chosen, the sentence says "as in CONTROL".
    assert "PRESET=" not in OLD_TEMPLATE
    assert toggles["build"] == "custom"
    assert toggles["selection"] == "custom"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_read_toggles_on_the_shipped_template():
    # The shipped head is the new one: it writes PRESET=STANDARD and leaves
    # SELECTION as its choice list, so the sentence names the preset the run
    # will take; smiles_converter and global_optimizer are still choice lists
    # the user has not answered.
    assert define.NEW_TEMPLATE_READY is True
    assert TEMPLATE == define.NEW_TEMPLATE
    assert submit_plan.value_of(TEMPLATE, "PRESET") == "STANDARD"
    toggles = submit_plan.read_toggles(TEMPLATE)
    assert toggles["build"] == "custom"
    assert toggles["selection"] == "STANDARD"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_unknown_converter_is_custom():
    text = set_control_value(TEMPLATE, "smiles_converter", "FOO")
    assert submit_plan.read_toggles(text)["build"] == "custom"


def test_legal_converter_value_reads_as_its_builder():
    # F2: a legal CONTROL value reads as the builder it stands for; NORMAL,
    # whose step-② method Convert is a preview only since 31.12.2026, has none
    text = set_control_value(TEMPLATE, "smiles_converter", "QUICK")
    assert submit_plan.read_toggles(text)["build"] == "QUICK"
    text = set_control_value(TEMPLATE, 'smiles_converter', 'NORMAL')
    assert submit_plan.read_toggles(text)["build"] == "custom"


# --- the sentence ------------------------------------------------------------


def test_sentence_each_combination():
    base = {"build": "AUTO", "selection": "STANDARD", "goat": "custom",
            "top_k": ""}
    sentence = submit_plan.plan_sentence(base)
    assert "AUTO" in sentence and "WEDDELL" in sentence and "step ③" in sentence
    off = dict(base, selection="off")
    assert "no WEDDELL funnel" in submit_plan.plan_sentence(off)


def test_sentence_names_the_one_frame_goat_gets():
    # With global_optimizer=GOAT the pipeline refines the ONE structure the
    # selection wrote to start.txt (the MANTA_REFINE_TOPK help): one frame,
    # not "top 3".
    on = {"build": "AUTO", "selection": "STANDARD", "goat": "on",
          "top_k": ""}
    sentence = submit_plan.plan_sentence(on)
    assert "one" in sentence and "GOAT" in sentence
    assert "top 3" not in sentence and "top 1" not in sentence


def test_sentence_mentions_goat_with_the_funnel_off_or_custom():
    # The GOAT clause must not vanish when the funnel is off or custom --
    # the CONTROL still runs GOAT.
    for selection in ("off", "custom"):
        on = {"build": "AUTO", "selection": selection, "goat": "on",
              "top_k": ""}
        assert "GOAT" in submit_plan.plan_sentence(on)
        off = dict(on, goat="off")
        assert "no GOAT refinement" in submit_plan.plan_sentence(off)


def test_the_sentence_per_route():
    toggles = {"build": "custom", "selection": "STANDARD", "goat": "custom",
               "top_k": ""}
    builds = submit_plan.plan_sentence(toggles, route=submit_plan.BUILDS,
                                       builder='CONVERT')
    assert builds.startswith('Builds with CONVERT, ')
    assert 'step ②' not in builds and "smiles_converter" not in builds
    # A structure given as coordinates is computed as it is: the job builds
    # nothing, and the funnel (only inside the SMILES build) does not run.
    given = submit_plan.plan_sentence(dict(toggles, goat='on'),
                                      route=submit_plan.GIVEN, builder='AUTO')
    assert 'AUTO' not in given and 'WEDDELL (STANDARD)' not in given
    assert 'as it is' in given and 'GOAT' in given


# --- which builder the run really uses: the CONTROL's line -----------------


def test_control_builder_is_what_the_job_builds_with():
    # smiles_converter set -> that one; unset with a PRESET -> the preset's
    # fill (control_validator.preset_fills, AUTO); unset without -> NORMAL,
    # the pipeline's default (pipeline._resolve_smiles_converter), named as
    # itself (its step-② method Convert is a preview only).
    bare = _without(_without(TEMPLATE, 'PRESET'), 'SELECTION')
    assert submit_plan.control_builder(bare) == "NORMAL"
    assert submit_plan.control_builder(
        set_control_value(bare, 'PRESET', 'STANDARD')) == 'AUTO'
    assert submit_plan.control_builder(
        set_control_value(bare, 'smiles_converter', 'MANTA')) == 'MANTA'
    assert submit_plan.control_builder(
        set_control_value(bare, "smiles_converter", "NORMAL")) == "NORMAL"
    assert submit_plan.control_builder(
        set_control_value(bare, 'smiles_converter', 'GUPPY')) == 'MANTA'


def test_run_builder_is_the_controls_line():
    # One truth (user, 24.12.2026): the CONTROL's line; while it is still a
    # choice list, the builder step ② shows -- SUBMIT writes it in.
    text = set_control_value(TEMPLATE, 'smiles_converter', 'RXEMBED')
    for route in (submit_plan.BUILDS, submit_plan.NOT_YET, submit_plan.GIVEN):
        assert submit_plan.run_builder(route, 'MANTA', text) == 'RXEMBED'
    open_line = _without(_without(TEMPLATE, 'PRESET'), 'SELECTION')
    assert submit_plan.value_of(open_line, 'smiles_converter') == ''
    assert submit_plan.run_builder(submit_plan.BUILDS, 'MANTA', open_line) == 'MANTA'
    # A preview (UFF, CONVERT) writes no line: the CONTROL's own rule (PRESET
    # fill, else NORMAL).
    assert submit_plan.run_builder(submit_plan.BUILDS, "UFF", open_line) == "NORMAL"
    assert submit_plan.run_builder(submit_plan.BUILDS, "CONVERT", open_line) == "NORMAL"


def test_builder_into_fills_only_an_open_line():
    open_line = set_control_value(TEMPLATE, 'smiles_converter', '[AUTO|BEST|MANTA]')
    filled = submit_plan.builder_into(open_line, 'MANTA')
    assert submit_plan.value_of(filled, 'smiles_converter') == 'MANTA'
    # a preview puts the PRESET's builder in (AUTO under STANDARD), nothing
    # without a PRESET
    for preview in ("UFF", "CONVERT"):
        assert submit_plan.value_of(submit_plan.builder_into(open_line, preview),
                                    "smiles_converter") == "AUTO"
        bare = _without(_without(open_line, "PRESET"), "SELECTION")
        assert submit_plan.builder_into(bare, preview) == bare
    set_line = set_control_value(TEMPLATE, 'smiles_converter', 'RXEMBED')
    assert submit_plan.builder_into(set_line, 'MANTA') == set_line


def test_job_route_is_the_submit_rule():
    route = submit_plan.job_route
    yes, no = (lambda: True), (lambda: False)
    assert route(True, yes, "shown", "") == submit_plan.BUILDS        # batch SMILES
    assert route(True, no, "shown", "") == submit_plan.GIVEN          # batch XYZ
    assert route(False, no, "smiles", "CCO") == submit_plan.BUILDS
    assert route(False, no, "shown", "") == submit_plan.NOT_YET
    assert route(False, no, "shown", "CCO") == submit_plan.BUILDS      # typed, not built
    xyz = "3\nwater\nO 0 0 0\nH 0 0.76 0.59\nH 0 -0.76 0.59\n"
    assert route(False, no, "shown", xyz) == submit_plan.GIVEN
    assert route(False, no, "frames", xyz) == submit_plan.GIVEN


# --- the widget row (build_row) -------------------------------------------


def _make_row(starting_text=None, method_value='AUTO'):
    """A row wired like the tab does: build_method carries the step-② choice."""
    import ipywidgets as widgets

    from delfin.dashboard.submit_form import BUILD_METHODS
    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=starting_text if starting_text is not None
                               else TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat', 'fukui'],
                                   value='delfin')
    method = widgets.Dropdown(
        options=[(label, value) for label, value, _b, _c in BUILD_METHODS],
        value=method_value)
    row = build_row(calculation, control, method)
    row.method = method
    return row, calculation, control


def _widgets_in(widget):
    import ipywidgets as widgets
    found = [widget]
    if isinstance(widget, widgets.Box):
        for child in widget.children:
            found += _widgets_in(child)
    return found


def test_the_row_is_one_sentence_and_the_jump_link():
    # User, 24.12.2026: "as intuitive as possible, as few switches as
    # possible" -- no Build, no Selection, no GOAT dropdown: the sentence
    # and the link to step ③, nothing else.
    import ipywidgets as widgets
    row, _calc, _control = _make_row()
    for name in ("build_choice", "selection_choice", "goat_choice",
                 "top_choice", "summary"):
        assert not hasattr(row, name), name
    inner = _widgets_in(row.row)[1:]
    assert inner == [row.sentence, row.step3_link]
    assert not any(isinstance(w, (widgets.Dropdown, widgets.ToggleButton,
                                  widgets.ToggleButtons, widgets.Checkbox))
                   for w in inner)


def test_the_row_never_writes_the_control():
    # Shown, a CONTROL edit, a step-② change, a calculation switch: the
    # CONTROL is byte for byte what the person put there.
    row, calc, control = _make_row()
    assert control.value == TEMPLATE
    edited = set_control_value(set_control_value(TEMPLATE, 'PRESET', 'FAST'),
                               'global_optimizer', 'GOAT')
    control.value = edited
    row.method.value = 'MANTA'
    calc.value = 'goat'
    calc.value = 'delfin'
    row.refresh()
    assert control.value == edited


def test_row_default_byte_identical_on_the_real_field_text():
    # The real field starts from control_for_the_field(DEFAULT_CONTROL).
    from delfin.dashboard.submit_form import control_for_the_field
    field_text = control_for_the_field(TEMPLATE)
    _row, _calc, control = _make_row(field_text)
    assert control.value == field_text


def test_the_sentence_reads_selection_and_goat_from_the_control():
    row, _calc, control = _make_row(OLD_HEAD_LIKE)
    assert 'as in CONTROL' in row.sentence.value
    assert 'custom' not in row.sentence.value and 'WEDDELL' not in row.sentence.value
    control.value = set_control_value(
        set_control_value(OLD_HEAD_LIKE, 'PRESET', 'STANDARD'), 'global_optimizer', 'GOAT')
    assert 'WEDDELL (STANDARD)' in row.sentence.value
    assert 'with GOAT' in row.sentence.value
    control.value = set_control_value(OLD_HEAD_LIKE, 'SELECTION', 'NONE')
    assert 'no WEDDELL funnel' in row.sentence.value


def test_the_sentence_names_the_step2_builder_and_follows_it():
    row, _calc, control = _make_row()
    assert 'AUTO' in row.sentence.value
    row.method.value = 'MANTA'
    assert 'MANTA' in row.sentence.value and 'AUTO' not in row.sentence.value
    assert control.value == TEMPLATE


def test_one_line_says_it_all():
    # One sentence names builder, selection, GOAT, step ③'s calculation and
    # its method.
    row, _calc, control = _make_row()
    sentence = row.sentence.value
    assert sentence.count('AUTO') == 1
    assert 'step ③' in sentence and 'delfin' in sentence
    assert 'method as in CONTROL' in sentence
    control.value = set_control_value(TEMPLATE, 'method', 'OCCUPIER')
    assert 'method OCCUPIER' in row.sentence.value


def test_the_sentence_follows_the_calculation():
    row, calc, _control = _make_row()
    calc.value = 'goat'
    calc.value = 'delfin'
    assert 'step ③ (delfin' in row.sentence.value


def test_row_visible_only_for_delfin_entry():
    assert submit_plan.row_visible_for("delfin") is True
    for value in ("goat", "fukui", "hyperpol_xtb", "tadf_xtb", "co2"):
        assert submit_plan.row_visible_for(value) is False


def test_showing_either_head_writes_nothing():
    # Reading the CONTROL never rewrites the text, whichever head the tab
    # starts from.
    for head in (OLD_TEMPLATE, TEMPLATE):
        _row, _calc, control = _make_row(head)
        assert control.value == head


def test_the_sentence_claims_no_preset_the_old_head_does_not_hold():
    # An untouched old-head text runs no funnel; the sentence must not
    # promise WEDDELL (STANDARD).
    row, _calc, _control = _make_row(OLD_TEMPLATE)
    assert 'WEDDELL' not in row.sentence.value


def test_the_sentence_names_the_preset_the_shipped_head_runs():
    # The untouched shipped head DOES run the funnel (PRESET=STANDARD).
    row, _calc, _control = _make_row()
    assert 'WEDDELL (STANDARD)' in row.sentence.value


def test_row_visible_state_set_at_build():
    # The row starts on a non-delfin entry -> hidden at build, not only
    # after the first switch.
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat'], value='goat')
    built = build_row(calculation, control, widgets.Dropdown())
    assert built.row.layout.display == 'none'


def test_jump_link_target_is_the_calculation_widget():
    # The link scrolls to the Calculation dropdown -- the class the link
    # queries must sit on the widget step ③ shows, so the jump lands there.
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import _JUMP_CLASS, build_row
    calculation = widgets.Dropdown(options=['delfin'], value='delfin')
    built = build_row(calculation, widgets.Textarea(value=TEMPLATE),
                      widgets.Dropdown())
    assert _JUMP_CLASS in calculation._dom_classes
    assert _JUMP_CLASS in built.step3_link.value
