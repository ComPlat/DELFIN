"""The Run plan row: toggles <-> the CONTROL text, the plain sentence.

The row exists ONLY for the DELFIN workflow entry of the Calculation
dropdown; the untouched CONTROL text stays byte for byte what the tab
started with; each toggle writes exactly its own keys and nothing else.
"""
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

submit_plan = importlib.import_module("delfin.dashboard.submit_plan")

from delfin import define
# The shipped head (NEW_TEMPLATE_READY=True since 23.12.2026: the new head with
# PRESET=STANDARD) and the head shipped before it; the row must read both.
from delfin.define import TEMPLATE, OLD_TEMPLATE


def _template_without(key: str) -> str:
    """The shipped CONTROL text with *key*'s line removed, for write tests."""
    return submit_plan.remove_key(TEMPLATE, key)


def test_module_exists():
    assert hasattr(submit_plan, "read_toggles")
    assert hasattr(submit_plan, "apply_toggle")
    assert hasattr(submit_plan, "plan_sentence")


def test_read_toggles_on_the_old_template():
    toggles = submit_plan.read_toggles(OLD_TEMPLATE)
    # The head shipped before 23.12.2026 carries NO PRESET/SELECTION keys and
    # a placeholder for global_optimizer and smiles_converter: every toggle
    # starts custom — nothing is chosen, nothing is written on show.
    assert "PRESET=" not in OLD_TEMPLATE
    assert toggles["build"] == "custom"
    assert toggles["selection"] == "custom"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_read_toggles_on_the_shipped_template():
    # The shipped head is the new one: it writes PRESET=STANDARD and leaves
    # SELECTION as its choice list, so the selection toggle shows the preset
    # the run will take; smiles_converter and global_optimizer are still
    # choice lists the user has not answered, so those toggles stay custom.
    assert define.NEW_TEMPLATE_READY is True
    assert TEMPLATE == define.NEW_TEMPLATE
    assert submit_plan.value_of(TEMPLATE, "PRESET") == "STANDARD"
    toggles = submit_plan.read_toggles(TEMPLATE)
    assert toggles["build"] == "custom"
    assert toggles["selection"] == "STANDARD"
    assert toggles["goat"] == "custom"
    assert toggles["top_k"] == ""


def test_showing_either_head_writes_nothing():
    # Reading the toggles never rewrites the text, whichever head the tab
    # starts from.
    for head in (OLD_TEMPLATE, TEMPLATE):
        row, _calc, control = _make_row(head)
        assert control.value == head


def test_unknown_converter_is_custom():
    text = submit_plan.set_key(TEMPLATE, "smiles_converter", "FOO")
    assert submit_plan.read_toggles(text)["build"] == "custom"


def test_build_toggle_writes_only_smiles_converter():
    text = submit_plan.apply_toggle(TEMPLATE, "build", "BEST")
    assert "smiles_converter=BEST" in text
    # exactly one line changed: everything else byte-identical
    assert submit_plan.set_key(TEMPLATE, "smiles_converter", "BEST") == text
    assert "global_optimizer=[none|GOAT|CREST]" in text   # untouched line
    assert submit_plan.value_of(text, "method") == ""
    # every other line stands byte for byte
    old_lines = [l for l in TEMPLATE.splitlines() if not l.startswith("smiles_converter=")]
    new_lines = [l for l in text.splitlines() if not l.startswith("smiles_converter=")]
    assert old_lines == new_lines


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
    assert submit_plan.apply_toggle(crest, "build", "AUTO") == \
        submit_plan.set_key(crest, "smiles_converter", "AUTO")


def test_untouched_default_is_byte_identical():
    row_text = submit_plan.row_control_text(TEMPLATE)
    assert row_text == TEMPLATE


def test_sentence_each_combination():
    base = {"build": "AUTO", "selection": "STANDARD", "goat": "custom",
            "top_k": ""}
    sentence = submit_plan.plan_sentence(base)
    assert "AUTO" in sentence and "WEDDELL" in sentence and "step 3" in sentence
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
    for toggle, value in (("build", "AUTO"), ("selection", "FAST"),
                          ("goat", "on:1")):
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

import delfin.dashboard.submit_plan as _sp


def _make_row(starting_text=None):
    import ipywidgets as widgets

    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=starting_text if starting_text is not None
                               else TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat', 'fukui'],
    value='delfin')
    return build_row(calculation, control, widgets.Dropdown()), calculation, control


def test_row_build_toggle_writes_key():
    row, _calc, control = _make_row()
    row.build_choice.value = 'BEST'
    assert control.value.count('smiles_converter=BEST') == 1


def test_row_two_way_text_updates_toggles():
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(TEMPLATE, 'smiles_converter', 'MANTA')
    assert row.build_choice.value == 'MANTA'


def test_row_custom_shown_for_unknown():
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(TEMPLATE, 'smiles_converter', 'FOO')
    assert row.build_choice.value == 'custom'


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

    from delfin.dashboard.submit_plan import build_row
    control = widgets.Textarea(value=TEMPLATE)
    calculation = widgets.Dropdown(options=['delfin', 'goat', 'fukui'],
                                   value='delfin')
    method = widgets.Dropdown(
        options=[(label, value) for label, value, _b, _c in
                 _sp._build_methods_pairs()], value='AUTO')
    return build_row(calculation, control, method, step3_row=None), calculation, control


def test_build_toggle_without_converter_writes_nothing():
    # F1: UFF has no CONTROL converter (submit_form.py:356, None by design);
    # the tab's own writer returns early (tab_submit.py:1497). The row must
    # write NOTHING for it -- a listed option must not produce a CONTROL the
    # validator rejects (normalize_smiles_converter_mode raises on 'UFF').
    row, _calc, control = _make_row()
    row.build_choice.value = 'UFF'
    assert control.value == TEMPLATE  # nothing written: no converter, no line


def test_build_toggle_row_offers_converters_only():
    # F1 fix direction: skip writes where converter_for is None, as the
    # existing writer does -- the row's own apply_toggle mirrors the guard.
    assert submit_plan.apply_toggle(TEMPLATE, 'build', 'UFF') == TEMPLATE
    assert submit_plan.apply_toggle(TEMPLATE, 'build', 'AUTO') != TEMPLATE


def test_legal_converter_value_reaches_the_right_option():
    # F2: smiles_converter=NORMAL is a legal CONTROL value (CONVERT's
    # converter); the toggle must show CONVERT, not raise TraitError on a
    # value from the converter vocabulary.
    row, _calc, control = _make_row()
    control.value = submit_plan.set_key(TEMPLATE, 'smiles_converter', 'NORMAL')
    assert row.build_choice.value == 'CONVERT'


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
    # F4: an untouched old-head text runs no funnel; the sentence must not
    # promise WEDDELL (STANDARD) while the toggle reads custom.
    row, _calc, control = _make_row(OLD_TEMPLATE)
    assert row.selection_choice.value == 'custom'
    assert 'WEDDELL' not in row.sentence.value


def test_sentence_names_the_preset_the_shipped_head_runs():
    # The other half of F4: the untouched shipped head DOES run the funnel
    # (PRESET=STANDARD), so the sentence names it -- toggle and sentence agree.
    row, _calc, control = _make_row()
    assert row.selection_choice.value == 'STANDARD'
    assert 'WEDDELL (STANDARD)' in row.sentence.value


def test_calculation_summary_and_jump_link_present():
    # F5: part (d) -- a read-only calculation summary and a link that jumps
    # to step ③.
    row, _calc, control = _make_row()
    assert row.step3_link is not None
    assert 'method' in row.summary.value.lower()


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
