"""The Run plan row: toggles <-> the CONTROL text, and the plain sentence.

Everything here is wiring to existing pieces: the key
writer is ``delfin.config.set_control_value`` (the one place that rewrites a
CONTROL line in text form), the builders come from
``submit_form.BUILD_METHODS`` / ``converter_for`` (what the tab already
offers), "unset" is ``control_validator._unset_control_value`` (absent, empty
or a ``[placeholder]``). No new CONTROL keys; no hidden state: the toggles are
a function of the text in the CONTROL box, never of a private variable.

The builder is not a toggle: it is chosen once, in step ②. The sentence
names the builder the job really uses, by the rule the submit follows
(``run_builder``).
"""
from __future__ import annotations

import html
import types
from typing import Callable, Dict, Optional

import ipywidgets as widgets

from delfin.common.control_validator import (
    _unset_control_value, normalize_smiles_converter_mode, preset_fills)
from delfin.config import parse_control_text, set_control_value
from delfin.dashboard.constants import COMMON_STYLE
from delfin.dashboard.submit_form import BUILD_METHODS, _input_is_a_smiles, converter_for
from delfin.dashboard.submit_frames import SHOWN, SMILES

#: The keys the toggles may write — the row touches nothing else. The
#: converter is not among them: the builder is step ②'s.
PLAN_KEYS = ("PRESET", "SELECTION", "SELECTION_TOP_K", "global_optimizer")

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

#: What the dropdowns show for 'custom': the CONTROL decides.
_AS_IN_CONTROL = "as in CONTROL"

#: The CSS class the jump link scrolls to: the Calculation dropdown of step ③
#: (or the ``step3_row`` the tab passes), so the link jumps where step 3 lives.
_JUMP_CLASS = "delfin-run-plan-step3"

#: Legal PRESET values (the WEDDELL funnel), straight from the validator's
#: own table — the row never invents a fourth one.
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


def set_key(control_text: str, key: str, value: str) -> str:
    """One key set through ``set_control_value``, the tab's own writer."""
    return set_control_value(str(control_text or ""), key, value)


def remove_key(control_text: str, key: str) -> str:
    """The text without *key*'s line (test helper for write tests)."""
    text = str(control_text or "")
    return "\n".join(line for line in text.splitlines()
                     if not line.lstrip().startswith(f"{key}="))


def read_toggles(control_text: str) -> Dict[str, str]:
    """What the toggles show for *control_text* — 'custom' (shown as
    "as in CONTROL") where the text holds no value the toggle can express.

    Reads only; never rewrites. ``build`` is the builder the CONTROL's own
    ``smiles_converter`` names (NORMAL is CONVERT), 'custom' where it names
    none; no toggle shows it — the builder is step ②'s. ``SELECTION_TOP_K``
    stays raw — the sentence names the count the text holds. The selection
    toggle shows the PRESET the text holds; a text without PRESET/SELECTION
    keys (whichever template head the field started from) shows 'custom',
    and a first move appends the keys via ``set_control_value``. Either way
    the row writes nothing on show.
    """
    text = str(control_text or "")
    build = value_of(text, "smiles_converter")
    # A placeholder or empty line is no choice: custom, change nothing.
    build_state = _CONVERTER_TO_BUILD.get(build, "custom")
    preset = value_of(text, "PRESET").upper()
    selection = value_of(text, "SELECTION").upper()
    if preset in _PRESETS and selection in ("", "WEDDELL"):
        selection_state = preset
    elif selection == "NONE" and preset == "":
        selection_state = "off"       # the round trip of toggle (b) off
    else:
        selection_state = "custom"
    optimizer = value_of(text, "global_optimizer").upper()
    if optimizer == "NONE":           # explicit none: the round trip of "off"
        goat_state = "off"
    elif optimizer == "GOAT":
        goat_state = "on"
    else:
        goat_state = "custom"         # placeholder, CREST, ... — not expressible
    top_k = value_of(text, "SELECTION_TOP_K")
    return {"build": build_state, "selection": selection_state,
            "goat": goat_state, "top_k": top_k}


def apply_toggle(control_text: str, toggle: str, value: str) -> str:
    """*control_text* with exactly one toggle's keys written.

    ``selection`` -> ``PRESET`` and ``SELECTION``.
    ``goat``   -> ``global_optimizer`` ONLY. No CONTROL key means "GOAT on
                  the top k selected frames": ``SELECTION_TOP_K`` is the
                  funnel's keep count (control_validator.py:2698), and
                  ``GUPPY_GOAT``/``MANTA_REFINE_TOPK`` are the refinement
                  top-k inside MANTA (control_validator.py:2571). GOAT
                  refines the one structure the selection wrote to
                  start.txt — so no top-k is written, and the sentence
                  says one frame.
    The toggle's own keys only — every other line stands byte for byte.
    """
    text = str(control_text or "")
    if toggle == "selection":
        if value == "off":
            text = set_key(text, "PRESET", "")
            return set_key(text, "SELECTION", "NONE")
        text = set_key(text, "PRESET", value)
        return set_key(text, "SELECTION", "WEDDELL")
    if toggle == "goat":
        if value == "off":
            return set_key(text, "global_optimizer", "none")
        if value in ("on", "on:1", "on:3"):
            # The optimizer only: no CONTROL key means "GOAT on the top k
            # selected frames" (SELECTION_TOP_K is the funnel's keep count;
            # GUPPY_GOAT/MANTA_REFINE_TOPK are MANTA's stage), so the
            # on:1/on:3 spellings carry no top-k write — GOAT refines the
            # one structure start.txt holds.
            return set_key(text, "global_optimizer", "GOAT")
        raise ValueError(f"unknown goat value: {value!r}")
    raise ValueError(f"unknown toggle: {toggle!r}")


def row_control_text(control_text: str) -> str:
    """What the CONTROL box holds once the row is shown and untouched:
    byte for byte the text it started with — the row writes nothing on show.
    """
    return str(control_text or "")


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

    Toggles are a function of the CONTROL text: a user edit of the keys in
    the text updates the toggles (two-way), unknown or conflicting values
    show the toggle as "as in CONTROL" and change nothing, and the row writes
    NOTHING until the user moves one — the untouched CONTROL is byte for
    byte the text the tab started with (see tests/test_submit_plan_row.py).

    One move writes that toggle's keys only: the observers know which widget
    moved, so turning GOAT on never rewrites the funnel's own lines.

    The builder is step ②'s (*build_method*); *route* is a callable that
    says how the job gets its structure (NOT_YET when absent); the line is
    said again when a widget in *watch* (the input, the Compute choice)
    changes, and on ``refresh``.
    """
    selection_choice = widgets.Dropdown(
        options=[(_AS_IN_CONTROL, 'custom'), ('off', 'off'), ('FAST', 'FAST'),
                 ('STANDARD', 'STANDARD'), ('THOROUGH', 'THOROUGH')],
        description='Selection:', style=COMMON_STYLE,
        layout=widgets.Layout(width='200px'))
    goat_choice = widgets.Dropdown(
        options=[(_AS_IN_CONTROL, 'custom'), ('off', 'off'), ('on', 'on')],
        description='GOAT:', style=COMMON_STYLE,
        layout=widgets.Layout(width='180px'))
    sentence = widgets.HTML(value='', layout=widgets.Layout(width='100%'))
    step3_link = widgets.HTML(
        "<a href='#' onclick='var e=document.querySelector(\"."
        + _JUMP_CLASS + "\");"
        "if(e){e.scrollIntoView({behavior:\"smooth\",block:\"center\"});}"
        "return false;'>Jump to step ③ Calculation</a>")
    row = widgets.VBox([
        widgets.HBox([selection_choice, goat_choice],
                     layout=widgets.Layout(gap='8px', align_items='center',
                                           flex_flow='row wrap')),
        sentence,
        step3_link,
    ], layout=widgets.Layout(width='100%'))

    # The programmatic echo: _read_and_show assigns the toggles, and each
    # assignment would fire _write — the guard keeps the echo from writing
    # (a text holding SELECTION_TOP_K=10 must survive being read).
    state = {'syncing': False}

    def _show_sentence(change=None):
        text = control_widget.value
        how = route() if route is not None else NOT_YET
        sentence.value = html.escape(plan_sentence(
            read_toggles(text), route=how,
            builder=run_builder(how, build_method.value, text) or None,
            calculation=calculation_widget.value,
            method=value_of(text, "method")))

    def _read_and_show(change=None):
        state['syncing'] = True
        toggles = read_toggles(control_widget.value)
        selection_choice.value = toggles['selection']
        goat_choice.value = toggles['goat']
        _show_sentence()
        state['syncing'] = False

    def _write(change=None):
        if state['syncing']:
            return
        owner = getattr(change, 'owner', None)
        text = control_widget.value
        if owner is selection_choice and selection_choice.value != 'custom':
            text = apply_toggle(text, 'selection', selection_choice.value)
        elif owner is goat_choice and goat_choice.value in ('on', 'off'):
            # GOAT alone: the optimizer only — no CONTROL key means "GOAT on
            # the top k selected frames", so no top-k is ever written.
            text = apply_toggle(text, 'goat', goat_choice.value)
        control_widget.value = text
        _read_and_show()

    for widget in (selection_choice, goat_choice):
        widget.observe(_write, names='value')
    control_widget.observe(_read_and_show, names='value')
    for widget in (build_method, *watch):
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
    _read_and_show()
    _on_calculation()

    return types.SimpleNamespace(
        row=row, selection_choice=selection_choice, goat_choice=goat_choice,
        sentence=sentence, step3_link=step3_link, refresh=_show_sentence)
