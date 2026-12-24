"""The Run plan row: one plain sentence of what the job does, and a link.

The row has no switch (user, 24.12.2026: "as few switches as possible"):
the builder is chosen in step ②, the selection and GOAT are what the CONTROL
holds, and the row writes NOTHING into the CONTROL. It reads the CONTROL
text for its sentence: the builders come from ``submit_form.BUILD_METHODS`` /
``converter_for``, "unset" is ``control_validator._unset_control_value``
(absent, empty or a ``[placeholder]``). The sentence names the builder the
job really uses, by the rule the submit follows (``run_builder``).
"""
from __future__ import annotations

import html
import types
from typing import Callable, Dict, Optional

import ipywidgets as widgets

from delfin.common.control_validator import (
    _unset_control_value, normalize_smiles_converter_mode, preset_fills)
from delfin.config import parse_control_text
from delfin.dashboard.submit_form import BUILD_METHODS, _input_is_a_smiles, converter_for
from delfin.dashboard.submit_frames import SHOWN, SMILES

#: The Calculation dropdown value the row exists for (submit_form.CALCULATIONS).
DELFIN_ENTRY = "delfin"

#: The builders of step ②.
BUILD_VALUES = [value for _label, value, _button, _converter in BUILD_METHODS]

#: The CONTROL's ``smiles_converter`` value -> the builder it stands for:
#: ``NORMAL`` is CONVERT's converter, ``AUTO`` its own builder, and a builder
#: without a converter (UFF) never reaches the CONTROL (submit_form.py:352 —
#: "None where none does").
_CONVERTER_TO_BUILD: Dict[str, str] = {
    converter_for(value): value for value in BUILD_VALUES
    if converter_for(value)
}

#: How the job gets its structure, which decides the builder it uses
#: (tab_submit._control_for_the_jobs and normalize_input_file):
#: NOT_YET     -- nothing in the box yet: step ②'s builder is the plan;
#: JOB_STEP2   -- a single structure's SMILES (Start SMILES, or one typed and
#:                sent as the Shown frame): the job's CONTROL gets step ②'s
#:                converter;
#: JOB_CONTROL -- a batch line, or a step-② method without a job converter
#:                (UFF): the CONTROL's own converter;
#: GIVEN       -- the job gets coordinates: it builds nothing, and the
#:                WEDDELL funnel (only inside the SMILES build) does not run.
NOT_YET, JOB_STEP2, JOB_CONTROL, GIVEN = "not_yet", "job_step2", "job_control", "given"

#: The CSS class the jump link scrolls to: the Calculation dropdown of step ③
#: (or the ``step3_row`` the tab passes), so the link jumps where step 3 lives.
_JUMP_CLASS = "delfin-run-plan-step3"

#: Legal PRESET values (the WEDDELL funnel), straight from the validator's
#: own table.
_PRESETS = ("FAST", "STANDARD", "THOROUGH")


def row_visible_for(calculation: str) -> bool:
    """The row exists only for the DELFIN workflow entry."""
    return calculation == DELFIN_ENTRY


def parse(control_text: str) -> Dict[str, str]:
    """The CONTROL text as a dict of key -> value, unknown keys included."""
    return dict(parse_control_text(control_text))


def value_of(control_text: str, key: str) -> str:
    """One key's value as the text states it; '' where it is unset."""
    config = parse(control_text)
    value = config.get(key, "")
    if _unset_control_value(value):
        return ""
    return str(value).strip()


def read_toggles(control_text: str) -> Dict[str, str]:
    """What the CONTROL holds for the sentence — 'custom' where it holds no
    value the sentence can name (it then says "as in CONTROL").

    Reads only. ``build`` is the builder the CONTROL's own ``smiles_converter``
    names (NORMAL is CONVERT); ``selection`` the PRESET it holds (FAST,
    STANDARD, THOROUGH), 'off' for SELECTION=NONE; ``goat`` 'on' for
    global_optimizer=GOAT, 'off' for none; ``top_k`` SELECTION_TOP_K raw.
    """
    text = str(control_text or "")
    build = value_of(text, "smiles_converter")
    build_state = _CONVERTER_TO_BUILD.get(build, "custom")
    preset = value_of(text, "PRESET").upper()
    selection = value_of(text, "SELECTION").upper()
    if preset in _PRESETS and selection in ("", "WEDDELL"):
        selection_state = preset
    elif selection == "NONE" and preset == "":
        selection_state = "off"
    else:
        selection_state = "custom"
    optimizer = value_of(text, "global_optimizer").upper()
    if optimizer == "NONE":
        goat_state = "off"
    elif optimizer == "GOAT":
        goat_state = "on"
    else:
        goat_state = "custom"         # placeholder, CREST, ... — said as in CONTROL
    top_k = value_of(text, "SELECTION_TOP_K")
    return {"build": build_state, "selection": selection_state,
            "goat": goat_state, "top_k": top_k}


def control_builder(control_text: str) -> str:
    """The builder a job that gets a SMILES uses by the CONTROL alone.

    The order the run itself follows: the ``smiles_converter`` the text sets;
    unset, the PRESET's fill (``control_validator.preset_fills``, which the
    validator applies before anything reads the key); unset without a PRESET,
    NORMAL — the pipeline's default (``pipeline._resolve_smiles_converter``).
    Named as the step-② builder it stands for (NORMAL is CONVERT); a value
    the converter vocabulary does not hold is named as written.
    """
    text = str(control_text or "")
    raw = value_of(text, "smiles_converter")
    if not raw:
        raw = str(preset_fills(parse(text)).get("smiles_converter") or "")
    try:
        mode = normalize_smiles_converter_mode(raw) or "NORMAL"
    except ValueError:
        return raw
    return _CONVERTER_TO_BUILD.get(mode, mode)


def run_builder(route: str, step2_method: str, control_text: str) -> str:
    """The builder the run uses on *route* (see NOT_YET ... GIVEN).

    A single structure's SMILES (Start SMILES, or the Shown frame while the
    box holds one) gets step ②'s converter in the job's CONTROL
    (tab_submit._control_for_the_jobs); a step-② method without one (UFF)
    leaves the CONTROL's. A batch line is built with the CONTROL's own
    converter.
    """
    if route in (NOT_YET, GIVEN):
        return str(step2_method or "")
    if route == JOB_STEP2 and converter_for(step2_method):
        return str(step2_method or "")
    return control_builder(control_text)


def converter_note(step2_method: str) -> str:
    """Start SMILES: which converter the job builds with, or that none is set."""
    converter = converter_for(step2_method)
    if converter:
        return f'(SMILES, built in the job with smiles_converter={converter})'
    return (f'(SMILES; {step2_method} has no job converter, so the CONTROL '
            f'keeps its own smiles_converter)')


def job_route(batch: bool, batch_has_smiles: Callable[[], bool], compute: str,
              step2_method: str, box_text: str) -> str:
    """How the job gets its structure — the rule of
    tab_submit._control_for_the_jobs: while step ② is on screen (no batch),
    every SMILES the job builds — Start SMILES, or one typed and sent as the
    Shown frame — carries step ②'s converter, unless the method has none
    (UFF); a batch line is built with the CONTROL's own (step ② is hidden
    there); coordinates are computed as they are.
    """
    if batch:
        return JOB_CONTROL if batch_has_smiles() else GIVEN
    raw = str(box_text or "").strip()
    if compute != SMILES and not raw:
        return NOT_YET
    if compute == SMILES or (compute == SHOWN and _input_is_a_smiles(raw)):
        return JOB_STEP2 if converter_for(step2_method) else JOB_CONTROL
    return GIVEN


def plan_sentence(toggles: Dict[str, str], *, route: str = NOT_YET,
                  builder: Optional[str] = None,
                  calculation: str = DELFIN_ENTRY, method: str = "") -> str:
    """ONE plain line, plain words, no key names: builder, selection, GOAT,
    step ③'s calculation and its method.

    e.g. "Builds with AUTO (step ②), keeps the best frames by WEDDELL
    (STANDARD), refines the one frame it chose with GOAT, then runs step ③
    (delfin, method OCCUPIER)."
    A toggle on 'custom' never claims a choice the text does not hold: it
    says "as in CONTROL" instead of naming a preset. *route* says how the
    job gets its structure: on GIVEN it builds nothing and the funnel (only
    inside the SMILES build) does not run, so the line names neither.
    """
    selection = toggles.get("selection", "custom")
    goat = toggles.get("goat", "custom")
    if goat.startswith("on:"):        # the spelled value still means GOAT on
        goat = "on"
    if builder is None:
        build = toggles.get("build", "custom")
        builder = build if build != "custom" else "the builder of step ②"

    if route == GIVEN:
        start = "Computes the structure from step ② as it is (the job builds nothing)"
        selection_part = ""
        chose = "it"
    else:
        if route == JOB_STEP2:
            start = "Builds the SMILES in the job with " + builder + " (step ②)"
        elif route == JOB_CONTROL:
            start = ("Builds the SMILES in the job with " + builder
                     + " (the CONTROL's smiles_converter, not step ②)")
        else:
            start = "Builds with " + builder + " (step ②)"
        if selection == "off":
            selection_part = ", no WEDDELL funnel"
        elif selection == "custom":
            selection_part = ", chooses the frames as in CONTROL"
        else:
            selection_part = ", keeps the best frames by WEDDELL (" + selection + ")"
        chose = "the one frame it chose"
    if goat == "on":
        # Truthful to today's code path: the selection writes start.txt and
        # global_optimizer=GOAT refines that ONE structure downstream
        # (the MANTA_REFINE_TOPK help, control_validator.py:2656).
        goat_part = ", refines " + chose + " with GOAT"
    elif goat == "off":
        goat_part = ", no GOAT refinement"
    else:
        goat_part = ", GOAT as in CONTROL"
    method_word = f"method {method}" if method else "method as in CONTROL"
    return (start + selection_part + goat_part + ", then runs step ③ ("
            + str(calculation) + ", " + method_word + ").")


def build_row(calculation_widget, control_widget, build_method,
              step3_row=None, route=None, watch=()):
    """The Run plan row under the molecule step, for the DELFIN workflow only.

    One sentence of what the job does and a link to step ③ -- no switch, and
    it writes NOTHING into the CONTROL: it reads the text for the sentence,
    which follows every edit of it.

    The builder is step ②'s (*build_method*); *route* is a callable that
    says how the job gets its structure (NOT_YET when absent); the line is
    said again when a widget in *watch* (the input, the Compute choice)
    changes, and on ``refresh``.
    """
    sentence = widgets.HTML(value='', layout=widgets.Layout(width='100%'))
    step3_link = widgets.HTML(
        "<a href='#' onclick='var e=document.querySelector(\"."
        + _JUMP_CLASS + "\");"
        "if(e){e.scrollIntoView({behavior:\"smooth\",block:\"center\"});}"
        "return false;'>Jump to step ③ Calculation</a>")
    row = widgets.VBox([sentence, step3_link], layout=widgets.Layout(width='100%'))

    def _show_sentence(change=None):
        text = control_widget.value
        how = route() if route is not None else NOT_YET
        sentence.value = html.escape(plan_sentence(
            read_toggles(text), route=how,
            builder=run_builder(how, build_method.value, text) or None,
            calculation=calculation_widget.value,
            method=value_of(text, "method")))

    for widget in (control_widget, build_method, *watch):
        widget.observe(_show_sentence, names='value')

    def _on_calculation(change=None):
        row.layout.display = (
            '' if calculation_widget.value == DELFIN_ENTRY else 'none')
        _show_sentence()

    calculation_widget.observe(_on_calculation, names='value')
    # The row exists only for the DELFIN workflow entry of the Calculation
    # dropdown: hidden for every other entry — set at build, not only after
    # the first switch — and it owns its own visibility afterwards.
    if step3_row is not None:
        step3_row.add_class(_JUMP_CLASS)
    else:
        calculation_widget.add_class(_JUMP_CLASS)
    _on_calculation()

    return types.SimpleNamespace(row=row, sentence=sentence,
                                 step3_link=step3_link, refresh=_show_sentence)
