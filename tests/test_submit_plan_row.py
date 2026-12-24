"""The Run plan row: toggles <-> the CONTROL text, the plain sentence.

The row exists ONLY for the DELFIN workflow entry of the Calculation
dropdown; the untouched CONTROL text stays byte for byte what the tab
started with; each toggle writes exactly its own keys and nothing else.
The builder is not a toggle: it is step ②'s, and the one line names the
builder the job really uses (step ② for Start SMILES, the CONTROL's
smiles_converter for a SMILES the job gets otherwise).
"""
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

submit_plan = importlib.import_module("delfin.dashboard.submit_plan")

from delfin.define import TEMPLATE  # the shipped head (NEW_TEMPLATE_READY=False)


def _template_without(key: str) -> str:
    """The shipped CONTROL text with *key*'s line removed, for write tests."""
    return submit_plan.remove_key(TEMPLATE, key)


def test_module_exists():
    assert hasattr(submit_plan, "read_toggles")
    assert hasattr(submit_plan, "apply_toggle")
    assert hasattr(submit_plan, "plan_sentence")


def test_read_toggles_on_the_shipped_template():
    toggles = submit_plan.read_toggles(TEMPLATE)
    # The shipped head (NEW_TEMPLATE_READY=False) carries NO PRESET/SELECTION
    # keys and a placeholder for global_optimizer and smiles_converter: every
    # toggle starts custom — nothing is chosen, nothing is written on show.
    assert toggles["build"] == "custom"
    assert toggles["selection"] == "custom"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_unknown_converter_is_custom():
    text = submit_plan.set_key(TEMPLATE, "smiles_converter", "FOO")
    assert submit_plan.read_toggles(text)["build"] == "custom"


def test_the_row_never_writes_the_converter():
    # The builder is step ②'s (user, 24.12.2026): the row has no build
    # toggle, so smiles_converter is not one of its keys and apply_toggle
    # knows no 'build'.
    assert "smiles_converter" not in submit_plan.PLAN_KEYS
    import pytest
    with pytest.raises(ValueError):
        submit_plan.apply_toggle(TEMPLATE, "build", "BEST")


def test_selection_toggle_writes_preset_and_selection():
    text = submit_plan.apply_toggle(TEMPLATE, "selection", "FAST")
    assert "PRESET=FAST" in text
    assert "SELECTION=WEDDELL" in text


def test_selection_off_writes_none_and_empty_preset():
    text = submit_plan.apply_toggle(TEMPLATE, "selection", "off")
    assert "SELECTION=NONE" in text
    assert submit_plan.value_of(text, "PRESET") == ""


def test_goat_on_writes_only_the_optimizer():
    # Owner note: SELECTION_TOP_K is the funnel's keep count
    # (control_validator.py:2698 -- how many isomers go on under
    # ISOMERS_CONFORMERS), and no CONTROL key means "GOAT on the top k
    # selected frames". So GOAT writes ONLY global_optimizer: on:1/on:3
    # carry no top-k write, and the funnel's own SELECTION_TOP_K stands.
    text = submit_plan.apply_toggle(TEMPLATE, "goat", "on:1")
    assert "global_optimizer=GOAT" in text
    assert "SELECTION_TOP_K" not in _lines_added(text, TEMPLATE)
    text3 = submit_plan.apply_toggle(TEMPLATE, "goat", "on:3")
    assert "SELECTION_TOP_K" not in _lines_added(text3, TEMPLATE)
    assert submit_plan.value_of(text3, "SELECTION_TOP_K") == \
        submit_plan.value_of(TEMPLATE, "SELECTION_TOP_K")


def test_goat_never_writes_guppy_goat():
    # GUPPY_GOAT is MANTA's refinement top-k (control_validator.py:2571),
    # a different stage -- the GOAT toggle never touches it.
    for value in ("on", "on:1", "on:3", "off"):
        text = submit_plan.apply_toggle(TEMPLATE, "goat", value)
        assert "GUPPY_GOAT" not in _lines_added(text, TEMPLATE)


def _lines_added(text: str, original: str) -> list:
    return [line for line in text.splitlines()
            if line not in set(original.splitlines())]


def test_goat_off_writes_none():
    text = submit_plan.apply_toggle(TEMPLATE, "goat", "off")
    assert "global_optimizer=none" in text
    assert "GOAT" not in submit_plan.value_of(text, "global_optimizer")


def test_goat_leaves_global_opt_method_alone():
    text = submit_plan.apply_toggle(TEMPLATE, "goat", "on:1")
    assert submit_plan.value_of(text, "global_opt_method") == \
        submit_plan.value_of(TEMPLATE, "global_opt_method")


def test_unknown_values_show_custom_and_change_nothing():
    crest = submit_plan.set_key(TEMPLATE, "global_optimizer", "CREST")
    assert submit_plan.read_toggles(crest)["goat"] == "custom"
    assert submit_plan.apply_toggle(crest, "selection", "FAST") == \
        submit_plan.set_key(submit_plan.set_key(crest, "PRESET", "FAST"),
                            "SELECTION", "WEDDELL")


def test_untouched_default_is_byte_identical():
    row_text = submit_plan.row_control_text(TEMPLATE)
    assert row_text == TEMPLATE


def test_sentence_each_combination():
    base = {"build": "AUTO", "selection": "STANDARD", "goat": "custom",
            "top_k": ""}
    sentence = submit_plan.plan_sentence(base)
    assert "AUTO" in sentence and "WEDDELL" in sentence and "step ③" in sentence
    off = dict(base, selection="off")
    assert "no WEDDELL funnel" in submit_plan.plan_sentence(off)
    goat3 = dict(base, goat="on:3")
    # on:3 carries no top-k write (no key means "GOAT on the top k selected
    # frames"), so the sentence says the one frame GOAT actually gets.
    sentence3 = submit_plan.plan_sentence(goat3)
    assert "one frame" in sentence3 and "GOAT" in sentence3
    assert "top 3" not in sentence3


def test_sentence_names_the_one_frame_goat_gets():
    # Owner note: with global_optimizer=GOAT the pipeline refines the ONE
    # structure the selection wrote to start.txt (the MANTA_REFINE_TOPK help,
    # control_validator.py:2656 -- "global_optimizer=[GOAT|CREST] then
    # refines that one structure downstream"). The sentence says the truth:
    # one frame, not "top 3".
    on = {"build": "AUTO", "selection": "STANDARD", "goat": "on",
          "top_k": ""}
    sentence = submit_plan.plan_sentence(on)
    assert "one" in sentence and "GOAT" in sentence
    assert "top 3" not in sentence and "top 1" not in sentence


def test_row_has_no_top_dropdown():
    # No existing CONTROL key means "GOAT on the top k selected frames"
    # (SELECTION_TOP_K is the funnel's keep count, GUPPY_GOAT is MANTA's
    # refinement stage) -- so the row carries no top 1/3 sub-choice and
    # build_row's namespace has no top_choice at all.
    row, _calc, _control = _make_row()
    assert not hasattr(row, "top_choice")


def test_row_visible_only_for_delfin_entry():
    assert submit_plan.row_visible_for("delfin") is True
    for value in ("goat", "fukui", "hyperpol_xtb", "tadf_xtb", "co2"):
        assert submit_plan.row_visible_for(value) is False


def test_no_key_outside_the_four_toggles_is_written():
    # Diff by TEXT LINES, not parsed dicts: parse_control_text injects compat
    # defaults (config.py:359 adds XTB_GOAT=no), which would be a hidden state.
    for toggle, value in (("selection", "FAST"), ("goat", "on:1")):
        text = submit_plan.apply_toggle(TEMPLATE, toggle, value)
        changed = []
        for key in ("smiles_converter", "PRESET", "SELECTION",
                    "SELECTION_TOP_K", "global_optimizer"):
            if submit_plan.value_of(TEMPLATE, key) != submit_plan.value_of(text, key):
                changed.append(key)
        assert changed, value  # the toggle wrote SOMETHING
        # every other line stands byte for byte
        untouched = [l for l in TEMPLATE.splitlines()
                     if not any(l.startswith(k + "=") for k in changed)]
        kept = [l for l in text.splitlines()
                if not any(l.startswith(k + "=") for k in changed)]
        assert untouched == kept, changed


# --- the widget row (build_row) -------------------------------------------


def _make_row(starting_text=None):
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=starting_text if starting_text is not None
                               else TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat', 'fukui'],
    value='delfin')
    return build_row(calculation, control, widgets.Dropdown()), calculation, control


def test_row_has_no_build_dropdown():
    # User, 24.12.2026: "Build: custom" beside "Builds with: AUTO" contradicted
    # itself. The builder is step ②'s alone: no Build dropdown in the row.
    import ipywidgets as widgets
    row, _calc, _control = _make_row()
    assert not hasattr(row, "build_choice")

    def dropdowns(widget):
        if isinstance(widget, widgets.Dropdown):
            return [widget.description]
        if isinstance(widget, widgets.Box):
            return [d for child in widget.children for d in dropdowns(child)]
        return []
    assert dropdowns(row.row) == ['Selection:', 'GOAT:']


def test_row_two_way_text_updates_toggles():
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(
        submit_plan.set_key(TEMPLATE, 'PRESET', 'THOROUGH'), 'SELECTION', 'WEDDELL')
    assert row.selection_choice.value == 'THOROUGH'


def test_row_custom_shown_for_unknown():
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(TEMPLATE, 'global_optimizer', 'CREST')
    assert row.goat_choice.value == 'custom'


def test_custom_reads_as_in_control():
    # 'custom' was a word of the code: the dropdowns say "as in CONTROL",
    # the value behind it stays 'custom'.
    row, _calc, _control = _make_row(OLD_HEAD_LIKE)
    assert row.selection_choice.value == 'custom'
    assert row.selection_choice.label == 'as in CONTROL'
    assert row.goat_choice.value == 'custom'
    assert row.goat_choice.label == 'as in CONTROL'
    assert 'custom' not in row.sentence.value


def test_the_sentence_names_the_step2_builder_and_follows_it():
    row, _calc, control = _make_row_with_method()
    assert 'AUTO' in row.sentence.value
    row.method.value = 'MANTA'
    assert 'MANTA' in row.sentence.value and 'AUTO' not in row.sentence.value
    assert control.value == TEMPLATE        # step ② never writes the CONTROL here


def test_one_line_says_it_all():
    # No second line repeating the builder: one sentence names builder,
    # selection, GOAT, step ③'s calculation and its method.
    row, _calc, control = _make_row_with_method()
    assert not hasattr(row, "summary")
    sentence = row.sentence.value
    assert sentence.count('AUTO') == 1
    assert 'step ③' in sentence and 'delfin' in sentence
    assert 'method as in CONTROL' in sentence
    control.value = submit_plan.set_key(TEMPLATE, 'method', 'OCCUPIER')
    assert 'method OCCUPIER' in row.sentence.value


def test_the_sentence_follows_the_calculation():
    row, calc, _control = _make_row_with_method()
    calc.value = 'goat'
    calc.value = 'delfin'
    assert 'step ③ (delfin' in row.sentence.value


# --- which builder the run really uses -------------------------------------


def test_control_builder_is_what_the_job_builds_with():
    # smiles_converter set -> that one; unset with a PRESET -> the preset's
    # fill (control_validator.preset_fills, AUTO); unset without -> NORMAL,
    # the pipeline's default (pipeline._resolve_smiles_converter) = CONVERT.
    bare = submit_plan.remove_key(submit_plan.remove_key(TEMPLATE, 'PRESET'),
                                  'SELECTION')
    assert submit_plan.control_builder(bare) == 'CONVERT'
    assert submit_plan.control_builder(
        submit_plan.set_key(bare, 'PRESET', 'STANDARD')) == 'AUTO'
    assert submit_plan.control_builder(
        submit_plan.set_key(bare, 'smiles_converter', 'MANTA')) == 'MANTA'
    assert submit_plan.control_builder(
        submit_plan.set_key(bare, 'smiles_converter', 'NORMAL')) == 'CONVERT'
    assert submit_plan.control_builder(
        submit_plan.set_key(bare, 'smiles_converter', 'GUPPY')) == 'MANTA'


def test_run_builder_follows_the_submit_rule():
    # tab_submit._control_for_the_jobs: Start SMILES writes step ②'s
    # converter; a method without one (UFF) leaves the CONTROL's.
    text = submit_plan.set_key(TEMPLATE, 'smiles_converter', 'RXEMBED')
    assert submit_plan.run_builder(submit_plan.JOB_STEP2, 'MANTA', text) == 'MANTA'
    assert submit_plan.run_builder(submit_plan.JOB_STEP2, 'UFF', text) == 'RXEMBED'
    assert submit_plan.run_builder(submit_plan.JOB_CONTROL, 'MANTA', text) == 'RXEMBED'
    assert submit_plan.run_builder(submit_plan.NOT_YET, 'MANTA', text) == 'MANTA'


def test_the_sentence_per_route():
    toggles = {"build": "custom", "selection": "STANDARD", "goat": "custom",
               "top_k": ""}
    control = submit_plan.plan_sentence(toggles, route=submit_plan.JOB_CONTROL,
                                        builder='CONVERT')
    assert 'CONVERT' in control and "CONTROL's smiles_converter" in control
    assert 'not step ②' in control
    step2 = submit_plan.plan_sentence(toggles, route=submit_plan.JOB_STEP2,
                                      builder='AUTO')
    assert 'AUTO (step ②)' in step2 and 'in the job' in step2
    # A structure given as coordinates is computed as it is: the job builds
    # nothing, and the funnel (only inside the SMILES build) does not run.
    given = submit_plan.plan_sentence(dict(toggles, goat='on'),
                                      route=submit_plan.GIVEN, builder='AUTO')
    assert 'AUTO' not in given and 'WEDDELL (STANDARD)' not in given
    assert 'as it is' in given and 'GOAT' in given


def test_row_default_is_byte_identical():
    row, _calc, control = _make_row()
    assert control.value == TEMPLATE


def test_row_default_byte_identical_on_the_real_field_text():
    # F7: the real field starts from control_for_the_field(DEFAULT_CONTROL)
    # (tab_submit.py:164), not the raw TEMPLATE — the identity claim is
    # pinned against the shipped field text itself.
    from delfin.dashboard.submit_form import control_for_the_field
    field_text = control_for_the_field(TEMPLATE)  # DEFAULT_CONTROL == TEMPLATE
    row, _calc, control = _make_row(field_text)
    assert control.value == field_text


def test_row_sentence_each_combination():
    row, _calc, control = _make_row()
    row.selection_choice.value = 'STANDARD'
    row.goat_choice.value = 'on'
    assert 'WEDDELL (STANDARD)' in row.sentence.value
    row.selection_choice.value = 'off'
    assert 'no WEDDELL funnel' in row.sentence.value


# --- review findings (independent review, wave ablauf-2112) ---------------------



def _make_row_with_method():
    """A row wired like the tab does: build_method carries the step-② choice."""
    import ipywidgets as widgets

    from delfin.dashboard.submit_form import BUILD_METHODS
    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat', 'fukui'],
                                   value='delfin')
    method = widgets.Dropdown(
        options=[(label, value) for label, value, _b, _c in BUILD_METHODS],
        value='AUTO')
    row = build_row(calculation, control, method, step3_row=None)
    row.method = method
    return row, calculation, control


#: A CONTROL that chooses nothing: no PRESET/SELECTION, GOAT a choice list --
#: the old head's state, whatever NEW_TEMPLATE_READY says.
OLD_HEAD_LIKE = submit_plan.set_key(
    submit_plan.remove_key(submit_plan.remove_key(TEMPLATE, "PRESET"), "SELECTION"),
    "global_optimizer", "[none|GOAT|CREST]")


def test_legal_converter_value_reads_as_its_builder():
    # F2: smiles_converter=NORMAL is a legal CONTROL value (CONVERT's
    # converter); read as the builder it stands for.
    text = submit_plan.set_key(TEMPLATE, 'smiles_converter', 'NORMAL')
    assert submit_plan.read_toggles(text)["build"] == 'CONVERT'


def test_top_k_in_text_is_read_but_never_written():
    # SELECTION_TOP_K=10 is validator-legal (1-200) and stays raw in the
    # read — but no toggle writes it: the GOAT toggle writes only
    # global_optimizer, and the row has no top dropdown at all.
    text10 = submit_plan.set_key(TEMPLATE, 'SELECTION_TOP_K', '10')
    assert submit_plan.read_toggles(text10)["top_k"] == "10"
    row, _calc, control = _make_row()
    control.value = text10
    assert not hasattr(row, "top_choice")
    assert control.value == text10
    row.goat_choice.value = 'on'
    assert submit_plan.value_of(control.value, 'SELECTION_TOP_K') == '10'
    assert submit_plan.value_of(control.value, 'global_optimizer') == 'GOAT'


def test_one_toggle_move_writes_only_that_toggle():
    # F3: moving GOAT must not rewrite the funnel's keys (a set CONTROL key
    # wins over the preset -- the rewrite would silently drop top-k 20 to 1).
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(TEMPLATE, 'PRESET', 'THOROUGH')
    text_before = control.value
    row.goat_choice.value = 'on'
    text_after = control.value
    # the funnel keys the row did not touch stand byte for byte
    assert submit_plan.value_of(text_after, 'PRESET') == \
        submit_plan.value_of(text_before, 'PRESET')
    assert submit_plan.value_of(text_after, 'SELECTION_TOP_K') == \
        submit_plan.value_of(text_before, 'SELECTION_TOP_K')


def test_sentence_custom_selection_does_not_claim_a_preset():
    # F4: the untouched text runs no funnel; the sentence must not promise
    # WEDDELL (STANDARD) while the toggle reads custom.
    row, _calc, control = _make_row()
    assert 'WEDDELL' not in row.sentence.value


def test_calculation_summary_and_jump_link_present():
    # F5: part (d) -- the calculation in the one line, and a link that jumps
    # to step ③.
    row, _calc, control = _make_row()
    assert row.step3_link is not None
    assert 'method' in row.sentence.value.lower()


def test_jump_link_target_is_the_calculation_widget():
    # F5: the link scrolls to the Calculation dropdown -- the class the link
    # queries must sit on the widget step ③ shows, so the jump lands there.
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import _JUMP_CLASS, build_row
    calculation = widgets.Dropdown(options=['delfin'], value='delfin')
    build_row(calculation, widgets.Textarea(value=TEMPLATE),
              widgets.Dropdown())
    assert _JUMP_CLASS in calculation._dom_classes


def test_row_visible_state_set_at_build():
    # F6: the row starts on a non-delfin entry -> hidden at build, not only
    # after the first switch.
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat'], value='goat')
    built = build_row(calculation, control, widgets.Dropdown())
    assert built.row.layout.display == 'none'


def test_sentence_mentions_goat_with_the_funnel_off_or_custom():
    # Review round 2, N1: the GOAT clause must not vanish when the funnel
    # is off or custom -- the CONTROL still runs GOAT.
    for selection in ("off", "custom"):
        on = {"build": "AUTO", "selection": selection, "goat": "on",
              "top_k": ""}
        assert "GOAT" in submit_plan.plan_sentence(on)
        off = dict(on, goat="off")
        assert "no GOAT refinement" in submit_plan.plan_sentence(off)


def test_job_route_is_the_submit_rule():
    route = submit_plan.job_route
    yes, no = (lambda: True), (lambda: False)
    assert route(True, yes, "shown", "AUTO", "") == submit_plan.JOB_CONTROL   # batch SMILES
    assert route(True, no, "shown", "AUTO", "") == submit_plan.GIVEN          # batch XYZ
    assert route(False, no, "smiles", "AUTO", "CCO") == submit_plan.JOB_STEP2
    assert route(False, no, "smiles", "UFF", "CCO") == submit_plan.JOB_CONTROL
    assert route(False, no, "shown", "AUTO", "") == submit_plan.NOT_YET
    assert route(False, no, "shown", "AUTO", "CCO") == submit_plan.JOB_STEP2  # typed, not built
    assert route(False, no, "shown", "UFF", "CCO") == submit_plan.JOB_CONTROL
    xyz = "3\nwater\nO 0 0 0\nH 0 0.76 0.59\nH 0 -0.76 0.59\n"
    assert route(False, no, "shown", "AUTO", xyz) == submit_plan.GIVEN
    assert route(False, no, "frames", "AUTO", xyz) == submit_plan.GIVEN
