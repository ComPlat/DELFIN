"""The Run plan row: one plain sentence of what the job does, and a link.

The row has no switch (user, 24.12.2026: "as few switches as possible") and
writes NOTHING into the CONTROL: it reads the text for its sentence. The
builder is ONE truth, the CONTROL's ``smiles_converter`` line; step ② and
that line follow each other (``couple_builder``, the one writer here, wired
by the tab), and SUBMIT fills an open line with step ②'s builder
(``builder_into``). The builders come from ``submit_form.BUILD_METHODS`` /
``converter_for``; "unset" is ``control_validator._unset_control_value``
(absent, empty or a ``[placeholder]``).
"""
from __future__ import annotations

import html
import types
from typing import Callable, Dict, Optional

import ipywidgets as widgets

from delfin.common.control_validator import (
    _unset_control_value, normalize_smiles_converter_mode, preset_fills)
from delfin.config import parse_control_text, set_control_value
from delfin.dashboard.submit_form import BUILD_METHODS, _input_is_a_smiles, converter_for
from delfin.dashboard.submit_frames import SHOWN, SMILES

#: The Calculation dropdown value the row exists for (submit_form.CALCULATIONS).
DELFIN_ENTRY = "delfin"

#: The builders of step ②.
BUILD_VALUES = [value for _label, value, _button, _converter in BUILD_METHODS]

#: The CONTROL's ``smiles_converter`` value -> the builder it stands for:
#: ``AUTO`` is its own builder, and a preview-only method (Convert,
#: Convert + UFF: no converter) never reaches the CONTROL (submit_form
#: BUILD_METHODS, "None where none does"); a line set to NORMAL names itself.
_CONVERTER_TO_BUILD: Dict[str, str] = {
    converter_for(value): value for value in BUILD_VALUES
    if converter_for(value)
}

#: How the job gets its structure (normalize_input_file): it BUILDS a SMILES
#: (Start SMILES, one typed and sent as the Shown frame, or a batch line) with
#: the CONTROL's builder line, it is GIVEN coordinates and builds nothing (the
#: WEDDELL funnel, only inside the SMILES build, does not run), or NOT_YET:
#: nothing in the box yet.
NOT_YET, BUILDS, GIVEN = "not_yet", "builds", "given"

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
    names (NORMAL, the line Convert wrote before Convert became a preview
    only, names none and reads 'custom'); ``selection`` the PRESET it holds (FAST,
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
    Named as the step-② builder it stands for (a converter without one,
    NORMAL since Convert is a preview only, names itself); a value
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


def builder_into(control_text: str, step2_method: str) -> str:
    """*control_text* with step ②'s converter on an OPEN builder line.

    One truth (user, 24.12.2026): the CONTROL's ``smiles_converter`` line is
    the builder. Only where that line is still open (absent, empty or a
    ``[choice list]``) does the step-② builder go in, so a SMILES never
    meets a choice list at validation; a set line leaves the text byte for
    byte.  A preview-only method (Convert, Convert + UFF: no job converter)
    puts no builder of its own in: an open line gets the builder the CONTROL
    names without it, its PRESET's (AUTO under STANDARD, ``control_builder``),
    and stays open without a PRESET.
    """
    text = str(control_text or "")
    if value_of(text, "smiles_converter"):
        return text
    converter = converter_for(step2_method)
    if not converter:
        converter = str(preset_fills(parse(text)).get("smiles_converter") or "")
        if not converter:
            return text
    return set_control_value(text, "smiles_converter", converter)


def run_builder(route: str, step2_method: str, control_text: str) -> str:
    """The builder the run uses: the CONTROL's line, the same rule for a
    single structure, the Shown frame and a batch. While the line is still
    open, the builder step ② shows (``builder_into`` writes it in at SUBMIT);
    *route* does not change the answer, it only decides whether the job
    builds at all (GIVEN: it does not).
    """
    text = str(control_text or "")
    if value_of(text, "smiles_converter") or not converter_for(step2_method):
        return control_builder(text)
    return str(step2_method or "")


def converter_note(control_text: str, step2_method: str) -> str:
    """Start SMILES: which converter the job builds with."""
    converter = converter_for(run_builder(BUILDS, step2_method, control_text)) \
        or value_of(control_text, "smiles_converter") or "NORMAL"
    return f'(SMILES, built in the job with smiles_converter={converter})'


def why_step2_and_the_line_differ(step2_method: str, control_text: str) -> str:
    """Why step ② and the builder line name two builders, or ``""``.

    A method without a job converter (UFF) writes nothing into the line and
    builds only here; the line, the one builder of a SMILES the job builds,
    keeps its own (a calculation switch moves neither, couple_builder).
    """
    line = value_of(control_text, "smiles_converter")
    if converter_for(step2_method) or not line:
        return ""
    return (f"Step ② {step2_method} is a preview: it builds here only; a SMILES "
            f"the job builds uses smiles_converter={line}")


def job_route(batch: bool, batch_has_smiles: Callable[[], bool], compute: str,
              box_text: str) -> str:
    """How the job gets its structure: BUILDS for a SMILES (Start SMILES,
    one typed and sent as the Shown frame, or a batch line), GIVEN for
    coordinates, NOT_YET while the box is empty.
    """
    if batch:
        return BUILDS if batch_has_smiles() else GIVEN
    raw = str(box_text or "").strip()
    if compute != SMILES and not raw:
        return NOT_YET
    if compute == SMILES or (compute == SHOWN and _input_is_a_smiles(raw)):
        return BUILDS
    return GIVEN


def couple_builder(build_method, control_widget):
    """Step ② and the CONTROL's builder line, two ways.

    A builder chosen in step ② writes its converter into the line (a method
    without one, UFF, writes nothing); a changed line moves step ② to the
    builder it names. The untouched field is not rewritten: a set line moves
    step ② once, at the start, and an open line leaves step ② on its own
    choice (it goes in at SUBMIT, ``builder_into``).

    Returns the coupling; ``shown_by_the_tab(text)`` puts *text* into the
    field without moving step ②: a calculation switch shows the next
    entry's field (with the builder carried over, submit_form.
    template_for_the_switch), which is no line a person changed.
    """
    quiet = {"on": False}

    def _line_builder(text):
        return control_builder(text) if value_of(text, "smiles_converter") else ""

    def _from_step2(change=None):
        converter = converter_for(build_method.value)
        if converter and _line_builder(control_widget.value) != build_method.value:
            control_widget.value = set_control_value(
                control_widget.value, "smiles_converter", converter)

    def _from_the_line(change=None):
        if quiet["on"]:
            return                  # the tab showed a template, nobody changed the line
        if change is not None and (value_of(change["old"], "smiles_converter")
                                   == value_of(change["new"], "smiles_converter")):
            return                  # another line moved, not the builder's
        builder = _line_builder(control_widget.value)
        if builder in BUILD_VALUES and builder != build_method.value:
            build_method.value = builder

    def shown_by_the_tab(text):
        quiet["on"] = True
        try:
            control_widget.value = text
        finally:
            quiet["on"] = False

    _from_the_line()
    build_method.observe(_from_step2, names="value")
    control_widget.observe(_from_the_line, names="value")
    return types.SimpleNamespace(shown_by_the_tab=shown_by_the_tab)


def plan_sentence(toggles: Dict[str, str], *, route: str = NOT_YET,
                  builder: Optional[str] = None,
                  calculation: str = DELFIN_ENTRY, method: str = "") -> str:
    """ONE plain line, plain words, no key names: builder, selection, GOAT,
    step ③'s calculation and its method.

    e.g. "Builds with AUTO, keeps the best frames by WEDDELL (STANDARD),
    refines the one frame it chose with GOAT, then runs step ③ (delfin,
    method OCCUPIER)."
    A value the CONTROL leaves open is said "as in CONTROL", never named.
    *route* says how the job gets its structure: on GIVEN it builds nothing
    and the funnel (only inside the SMILES build) does not run, so the line
    names neither.
    """
    selection = toggles.get("selection", "custom")
    goat = toggles.get("goat", "custom")
    if builder is None:
        build = toggles.get("build", "custom")
        builder = build if build != "custom" else "the builder of step ②"

    if route == GIVEN:
        start = "Computes the structure from step ② as it is (the job builds nothing)"
        selection_part = ""
        chose = "it"
    else:
        start = "Builds with " + builder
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
